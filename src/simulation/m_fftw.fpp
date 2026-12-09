!>
!! @file
!! @brief Contains module m_fftw

#:include 'macros.fpp'

#if defined(MFC_GPU) && defined(__INTEL_LLVM_COMPILER)
#define MFC_ONEMKL_FFT
include "mkl_dfti_omp_offload.f90"
#endif

!> @brief Forward and inverse FFT wrappers (FFTW/cuFFT/hipFFT/oneMKL) for azimuthal Fourier filtering in cylindrical geometries
module m_fftw

    use, intrinsic :: iso_c_binding

    use m_derived_types
    use m_global_parameters
    use m_amr_cyl, only: amr_cyl_j0, amr_cyl_rl
    use m_mpi_proxy
#if defined(MFC_GPU) && defined(__PGI)
    use cufft
#elif defined(MFC_ONEMKL_FFT)
    use mkl_dfti_omp_offload, forget => DFTI_DOUBLE, DFTI_DOUBLE => DFTI_DOUBLE_R
#elif defined(MFC_GPU)
    use hipfort
    use hipfort_check
    use hipfort_hipfft
#endif

    implicit none

    private; public :: s_initialize_fftw_module, s_apply_fourier_filter, s_apply_fourier_filter_block, s_finalize_fftw_module

#if !defined(MFC_GPU)
    include 'fftw3.f03'
#endif

    type(c_ptr)                        :: fwd_plan, bwd_plan
    type(c_ptr)                        :: fftw_real_data, fftw_cmplx_data, fftw_fltr_cmplx_data
    integer                            :: real_size, cmplx_size, x_size, batch_size, Nfq, i2
    real(c_double), pointer            :: data_real(:)        !< Real data
    complex(c_double_complex), pointer :: data_cmplx(:)       !< Complex data in Fourier space
    complex(c_double_complex), pointer :: data_fltr_cmplx(:)  !< Filtered complex data in Fourier space
#if defined(MFC_GPU)
    $:GPU_DECLARE(create='[real_size, cmplx_size, x_size, batch_size, Nfq, i2]')

    real(dp), allocatable, target    :: data_real_gpu(:)
    complex(dp), allocatable, target :: data_cmplx_gpu(:)
    complex(dp), allocatable, target :: data_fltr_cmplx_gpu(:)
    $:GPU_DECLARE(create='[data_real_gpu, data_cmplx_gpu, data_fltr_cmplx_gpu]')

    !> @cond
#if defined(__PGI)
    integer :: fwd_plan_gpu, bwd_plan_gpu
#elif defined(MFC_ONEMKL_FFT)
    type(DFTI_DESCRIPTOR), pointer :: fwd_plan_gpu => null(), bwd_plan_gpu => null()
#else
    !> @endcond
    type(c_ptr) :: fwd_plan_gpu, bwd_plan_gpu
    !> @cond
#endif
    !> @endcond

    integer, allocatable :: gpu_fft_size(:), iembed(:), oembed(:)
    integer              :: istride, ostride, rank
#endif

    !> AMR fine blocks (s_apply_fourier_filter_block): the real-space kernel of each filtered global fine ring (fb_ker(d, jg)), its
    !! kept mode count (fb_nfq), the azimuthal cell count and level ratio they were built for, and the line copies
    real(wp), allocatable :: fb_ker(:,:), fb_tmp(:,:,:,:)
    integer, allocatable  :: fb_nfq(:)
    integer               :: fb_np = -1, fb_rl = -1
    $:GPU_DECLARE(create='[fb_ker, fb_tmp, fb_nfq]')

contains

    !> Modes ring jg keeps out of an azimuth of np cells: 3 on ring 0, min(floor(2 pi jg), np/2 + 1) on the others (np/2 + 1 keeps
    !! them all). The level-0 filter's rule (s_apply_fourier_filter), applied to a ring index of any level.
    pure integer function f_fourier_ring_modes(jg, np) result(nfq)

        integer, intent(in) :: jg, np

        if (jg == 0) then
            nfq = 3
        else
            nfq = min(floor(2._wp*real(jg, wp)*pi), np/2 + 1)
        end if

    end function f_fourier_ring_modes

    !> Swaps the r-theta momentum components of rings 0:nr between the local (r, theta) basis and the Cartesian one. A flow that
    !! crosses the axis has r and theta components that vary as sin/cos around a ring though the vector is smooth; the filter acts
    !! on the Cartesian components, where a uniform momentum is the ring's mode 0. The map is its own inverse.
    subroutine s_cyl_swap_momentum_basis(q_cons_vf, nr)

        type(scalar_field), dimension(sys_size), intent(inout) :: q_cons_vf
        integer, intent(in)                                    :: nr
        integer                                                :: j, k, l
        real(wp)                                               :: a, b, sn, cs

        $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, a, b, sn, cs]', copyin='[nr]')
        do l = 0, p
            do k = 0, nr
                do j = 0, m
                    sn = sin(z_cc(l)); cs = cos(z_cc(l))
                    a = q_cons_vf(eqn_idx%mom%beg + 1)%sf(j, k, l); b = q_cons_vf(eqn_idx%mom%end)%sf(j, k, l)
                    q_cons_vf(eqn_idx%mom%beg + 1)%sf(j, k, l) = a*sn + b*cs
                    q_cons_vf(eqn_idx%mom%end)%sf(j, k, l) = a*cs - b*sn
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_cyl_swap_momentum_basis

    !> The azimuthal filter on an AMR fine block in 3D cylindrical coordinates, whose frame spans the whole azimuth (p + 1 cells).
    !! Its row k is global fine ring jg = amr_cyl_j0 + k of level ratio amr_cyl_rl; rings jg < amr_cyl_rl*(fourier_rings + 1), the
    !! radius level 0 filters, keep f_fourier_ring_modes(jg, p + 1) modes, the level-0 rule at the fine ring index. The FFT plans
    !! are sized for level 0, so the filter is the equivalent real-space convolution with the kernel K(d) = (1 + 2 sum_{f=1}^{nfq-1}
    !! cos(2 pi f d/(p + 1)))/(p + 1), built on the host once per (p, level ratio). Mode 0, the ring's azimuthal mean, is kept, so
    !! the filter conserves.
    impure subroutine s_apply_fourier_filter_block(q_cons_vf)

        type(scalar_field), dimension(sys_size), intent(inout) :: q_cons_vf
        integer                                                :: i, j, k, l, ll, jg, np, nr, nf, j0, f, d
        real(wp)                                               :: acc

        nf = amr_cyl_rl*(fourier_rings + 1)  ! global fine rings 0:nf-1 are filtered
        j0 = amr_cyl_j0
        nr = min(n, nf - 1 - j0)  ! the block's last filtered row
        if (nr < 0) return
        np = p + 1
        if (np /= fb_np .or. amr_cyl_rl /= fb_rl) then
            if (allocated(fb_ker)) then
                @:DEALLOCATE(fb_ker, fb_nfq)
            end if
            @:ALLOCATE(fb_ker(0:np - 1, 0:nf - 1), fb_nfq(0:nf - 1))
            do jg = 0, nf - 1
                fb_nfq(jg) = f_fourier_ring_modes(jg, np)
                do d = 0, np - 1
                    acc = 1._wp
                    do f = 1, fb_nfq(jg) - 1
                        acc = acc + 2._wp*cos(2._wp*pi*real(f*d, wp)/real(np, wp))
                    end do
                    fb_ker(d, jg) = acc/real(np, wp)
                end do
            end do
            $:GPU_UPDATE(device='[fb_ker, fb_nfq]')
            fb_np = np; fb_rl = amr_cyl_rl
        end if
        if (allocated(fb_tmp)) then
            if (size(fb_tmp, 1) < np .or. size(fb_tmp, 2) < m + 1 .or. size(fb_tmp, 3) < nr + 1) then
                @:DEALLOCATE(fb_tmp)
            end if
        end if
        if (.not. allocated(fb_tmp)) then
            @:ALLOCATE(fb_tmp(0:np - 1, 0:m, 0:nr, 1:sys_size))
        end if

        call s_cyl_swap_momentum_basis(q_cons_vf, nr)

        $:GPU_PARALLEL_LOOP(collapse=4, copyin='[np, nr]')
        do i = 1, sys_size
            do k = 0, nr
                do j = 0, m
                    do l = 0, np - 1
                        fb_tmp(l, j, k, i) = real(q_cons_vf(i)%sf(j, k, l), wp)
                    end do
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()
        ! a ring keeping every mode (np/2 + 1) is unchanged
        $:GPU_PARALLEL_LOOP(collapse=4, private='[jg, ll, acc]', copyin='[np, nr, j0]')
        do i = 1, sys_size
            do k = 0, nr
                do j = 0, m
                    do l = 0, np - 1
                        jg = j0 + k
                        if (fb_nfq(jg) < np/2 + 1) then
                            ! about the line's first value: the kernel sums to 1, so a uniform ring stays exact
                            acc = 0._wp
                            $:GPU_LOOP(parallelism='[seq]')
                            do ll = 0, np - 1
                                acc = acc + fb_ker(modulo(l - ll, np), jg)*(fb_tmp(ll, j, k, i) - fb_tmp(0, j, k, i))
                            end do
                            q_cons_vf(i)%sf(j, k, l) = real(fb_tmp(0, j, k, i) + acc, stp)
                        end if
                    end do
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

        call s_cyl_swap_momentum_basis(q_cons_vf, nr)

    end subroutine s_apply_fourier_filter_block

    !> Initialize the FFTW module
    impure subroutine s_initialize_fftw_module

        integer :: ierr  !< Generic flag used to identify and report GPU errors
        ! Size of input array going into DFT

        real_size = p + 1
        ! Size of output array coming out of DFT
        cmplx_size = (p + 1)/2 + 1

        x_size = m + 1
        batch_size = x_size*sys_size

#if defined(MFC_GPU)
        rank = 1; istride = 1; ostride = 1
        allocate (gpu_fft_size(1:rank), iembed(1:rank), oembed(1:rank))

        gpu_fft_size(1) = real_size
        iembed(1) = real_size
        oembed(1) = cmplx_size
        $:GPU_ENTER_DATA(copyin='[real_size, cmplx_size, x_size, sys_size, batch_size, Nfq]')
        $:GPU_UPDATE(device='[real_size, cmplx_size, x_size, sys_size, batch_size]')
#else
        ! Allocate input and output DFT data sizes
        fftw_real_data = fftw_alloc_real(int(real_size, c_size_t))
        fftw_cmplx_data = fftw_alloc_complex(int(cmplx_size, c_size_t))
        fftw_fltr_cmplx_data = fftw_alloc_complex(int(cmplx_size, c_size_t))
        ! Associate input and output data pointers with allocated memory
        call c_f_pointer(fftw_real_data, data_real, [real_size])
        call c_f_pointer(fftw_cmplx_data, data_cmplx, [cmplx_size])
        call c_f_pointer(fftw_fltr_cmplx_data, data_fltr_cmplx, [cmplx_size])

        ! Generate plans for forward and backward DFTs
        fwd_plan = fftw_plan_dft_r2c_1d(real_size, data_real, data_cmplx, FFTW_ESTIMATE)
        bwd_plan = fftw_plan_dft_c2r_1d(real_size, data_fltr_cmplx, data_real, FFTW_ESTIMATE)
#endif

#if defined(MFC_GPU)
        @:ALLOCATE(data_real_gpu(1:real_size*x_size*sys_size))
        @:ALLOCATE(data_cmplx_gpu(1:cmplx_size*x_size*sys_size))
        @:ALLOCATE(data_fltr_cmplx_gpu(1:cmplx_size*x_size*sys_size))

#if defined(__PGI)
        ierr = cufftPlanMany(fwd_plan_gpu, rank, gpu_fft_size, iembed, istride, real_size, oembed, ostride, cmplx_size, &
                             & CUFFT_D2Z, batch_size)
        ierr = cufftPlanMany(bwd_plan_gpu, rank, gpu_fft_size, iembed, istride, cmplx_size, oembed, ostride, real_size, &
                             & CUFFT_Z2D, batch_size)
#elif defined(MFC_ONEMKL_FFT)
        call s_create_dfti_plan(fwd_plan_gpu, real_size, cmplx_size)
        call s_create_dfti_plan(bwd_plan_gpu, cmplx_size, real_size)
#else
        ierr = hipfftPlanMany(fwd_plan_gpu, rank, gpu_fft_size, iembed, istride, real_size, oembed, ostride, cmplx_size, &
                              & HIPFFT_D2Z, batch_size)
        ierr = hipfftPlanMany(bwd_plan_gpu, rank, gpu_fft_size, iembed, istride, cmplx_size, oembed, ostride, real_size, &
                              & HIPFFT_Z2D, batch_size)
#endif
#endif

    end subroutine s_initialize_fftw_module

    !> Apply a Fourier low-pass filter in the azimuthal direction to remove high-frequency content
    impure subroutine s_apply_fourier_filter(q_cons_vf)

        type(scalar_field), dimension(sys_size), intent(inout) :: q_cons_vf
        integer                                                :: i, j, k, l  !< Generic loop iterators
        ! Restrict filter to processors that have cells adjacent to axis

        if (bc_y%beg >= 0) return
        call s_cyl_swap_momentum_basis(q_cons_vf, min(fourier_rings, n))
#if defined(MFC_GPU)
        $:GPU_PARALLEL_LOOP(collapse=3)
        do k = 1, sys_size
            do j = 0, m
                do l = 1, cmplx_size
                    data_fltr_cmplx_gpu(l + j*cmplx_size + (k - 1)*cmplx_size*x_size) = (0_dp, 0_dp)
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

        $:GPU_PARALLEL_LOOP(collapse=3)
        do k = 1, sys_size
            do j = 0, m
                do l = 0, p
                    data_real_gpu(l + j*real_size + 1 + (k - 1)*real_size*x_size) = q_cons_vf(k)%sf(j, 0, l)
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

        call s_gpu_fft_forward()
        Nfq = 3
        $:GPU_UPDATE(device='[Nfq]')

        $:GPU_PARALLEL_LOOP(collapse=3)
        do k = 1, sys_size
            do j = 0, m
                do l = 1, Nfq
                    data_fltr_cmplx_gpu(l + j*cmplx_size + (k - 1)*cmplx_size*x_size) = data_cmplx_gpu(l + j*cmplx_size + (k - 1) &
                                        & *cmplx_size*x_size)
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

        call s_gpu_fft_backward()

        $:GPU_PARALLEL_LOOP(collapse=3)
        do k = 1, sys_size
            do j = 0, m
                do l = 0, p
                    data_real_gpu(l + j*real_size + 1 + (k - 1)*real_size*x_size) = data_real_gpu(l + j*real_size + 1 + (k - 1) &
                                  & *real_size*x_size)/real(real_size, dp)
                    q_cons_vf(k)%sf(j, 0, l) = data_real_gpu(l + j*real_size + 1 + (k - 1)*real_size*x_size)
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

        do i = 1, fourier_rings
            i2 = i
            $:GPU_UPDATE(device='[i2]')

            $:GPU_PARALLEL_LOOP(collapse=3)
            do k = 1, sys_size
                do j = 0, m
                    do l = 1, cmplx_size
                        data_fltr_cmplx_gpu(l + j*cmplx_size + (k - 1)*cmplx_size*x_size) = (0_dp, 0_dp)
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()

            $:GPU_PARALLEL_LOOP(collapse=3)
            do k = 1, sys_size
                do j = 0, m
                    do l = 0, p
                        data_real_gpu(l + j*real_size + 1 + (k - 1)*real_size*x_size) = q_cons_vf(k)%sf(j, i2, l)
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()

            call s_gpu_fft_forward()

            Nfq = min(floor(2_dp*real(i, dp)*pi), cmplx_size)
            $:GPU_UPDATE(device='[Nfq]')

            $:GPU_PARALLEL_LOOP(collapse=3)
            do k = 1, sys_size
                do j = 0, m
                    do l = 1, Nfq
                        data_fltr_cmplx_gpu(l + j*cmplx_size + (k - 1)*cmplx_size*x_size) = data_cmplx_gpu(l + j*cmplx_size + (k &
                                            & - 1)*cmplx_size*x_size)
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()

            call s_gpu_fft_backward()

            $:GPU_PARALLEL_LOOP(collapse=3)
            do k = 1, sys_size
                do j = 0, m
                    do l = 0, p
                        data_real_gpu(l + j*real_size + 1 + (k - 1)*real_size*x_size) = data_real_gpu(l + j*real_size + 1 + (k &
                                      & - 1)*real_size*x_size)/real(real_size, dp)
                        q_cons_vf(k)%sf(j, i2, l) = data_real_gpu(l + j*real_size + 1 + (k - 1)*real_size*x_size)
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
        end do
#else
        Nfq = 3
        do j = 0, m
            do k = 1, sys_size
                data_fltr_cmplx(:) = (0_dp, 0_dp)
                data_real(1:p + 1) = q_cons_vf(k)%sf(j, 0,0:p)
                call fftw_execute_dft_r2c(fwd_plan, data_real, data_cmplx)
                data_fltr_cmplx(1:Nfq) = data_cmplx(1:Nfq)
                call fftw_execute_dft_c2r(bwd_plan, data_fltr_cmplx, data_real)
                data_real(:) = data_real(:)/real(real_size, dp)
                q_cons_vf(k)%sf(j, 0,0:p) = data_real(1:p + 1)
            end do
        end do

        ! Apply Fourier filter to additional rings
        do i = 1, fourier_rings
            Nfq = min(floor(2_dp*real(i, dp)*pi), cmplx_size)
            do j = 0, m
                do k = 1, sys_size
                    data_fltr_cmplx(:) = (0_dp, 0_dp)
                    data_real(1:p + 1) = q_cons_vf(k)%sf(j, i,0:p)
                    call fftw_execute_dft_r2c(fwd_plan, data_real, data_cmplx)
                    data_fltr_cmplx(1:Nfq) = data_cmplx(1:Nfq)
                    call fftw_execute_dft_c2r(bwd_plan, data_fltr_cmplx, data_real)
                    data_real(:) = data_real(:)/real(real_size, dp)
                    q_cons_vf(k)%sf(j, i,0:p) = data_real(1:p + 1)
                end do
            end do
        end do
#endif
        call s_cyl_swap_momentum_basis(q_cons_vf, min(fourier_rings, n))

    end subroutine s_apply_fourier_filter

    !> Finalize the FFTW module
    impure subroutine s_finalize_fftw_module

#if defined(MFC_GPU)
        integer :: ierr  !< Generic flag used to identify and report GPU errors

        @:DEALLOCATE(data_real_gpu, data_fltr_cmplx_gpu, data_cmplx_gpu)
#if defined(__PGI)
        ierr = cufftDestroy(fwd_plan_gpu)
        ierr = cufftDestroy(bwd_plan_gpu)
#elif defined(MFC_ONEMKL_FFT)
        ierr = DftiFreeDescriptor(fwd_plan_gpu)
        ierr = DftiFreeDescriptor(bwd_plan_gpu)
#else
        ierr = hipfftDestroy(fwd_plan_gpu)
        ierr = hipfftDestroy(bwd_plan_gpu)
#endif
#else
        call fftw_free(fftw_real_data)
        call fftw_free(fftw_cmplx_data)
        call fftw_free(fftw_fltr_cmplx_data)

        call fftw_destroy_plan(fwd_plan)
        call fftw_destroy_plan(bwd_plan)
#endif
        if (allocated(fb_ker)) then
            @:DEALLOCATE(fb_ker, fb_nfq)
        end if
        if (allocated(fb_tmp)) then
            @:DEALLOCATE(fb_tmp)
        end if

    end subroutine s_finalize_fftw_module

#if defined(MFC_GPU)
    !> Batched real-to-complex FFT of data_real_gpu into data_cmplx_gpu, on the device
    impure subroutine s_gpu_fft_forward

        integer :: ierr

#if defined(MFC_ONEMKL_FFT)
        $:GPU_DISPATCH()
        ierr = DftiComputeForward(fwd_plan_gpu, data_real_gpu, data_cmplx_gpu)
        if (ierr /= 0) call s_mpi_abort('oneMKL forward FFT failed')
#else
        #:call GPU_HOST_DATA(use_device_addr='[data_real_gpu, data_cmplx_gpu, data_fltr_cmplx_gpu]')
#if defined(__PGI)
            ierr = cufftExecD2Z(fwd_plan_gpu, data_real_gpu, data_cmplx_gpu)
#else
            ierr = hipfftExecD2Z(fwd_plan_gpu, data_real_gpu, data_cmplx_gpu)
            call hipCheck(hipDeviceSynchronize())
#endif
        #:endcall GPU_HOST_DATA
#endif

    end subroutine s_gpu_fft_forward

    !> Batched complex-to-real FFT of data_fltr_cmplx_gpu into data_real_gpu, on the device (unnormalized)
    impure subroutine s_gpu_fft_backward

        integer :: ierr

#if defined(MFC_ONEMKL_FFT)
        $:GPU_DISPATCH()
        ierr = DftiComputeBackward(bwd_plan_gpu, data_fltr_cmplx_gpu, data_real_gpu)
        if (ierr /= 0) call s_mpi_abort('oneMKL backward FFT failed')
#else
        #:call GPU_HOST_DATA(use_device_addr='[data_real_gpu, data_cmplx_gpu, data_fltr_cmplx_gpu]')
#if defined(__PGI)
            ierr = cufftExecZ2D(bwd_plan_gpu, data_fltr_cmplx_gpu, data_real_gpu)
#else
            ierr = hipfftExecZ2D(bwd_plan_gpu, data_fltr_cmplx_gpu, data_real_gpu)
            call hipCheck(hipDeviceSynchronize())
#endif
        #:endcall GPU_HOST_DATA
#endif

    end subroutine s_gpu_fft_backward
#endif

#if defined(MFC_ONEMKL_FFT)
    !> Create and commit, on the device, a batched 1D real DFT plan with the given per-transform input/output strides
    impure subroutine s_create_dfti_plan(plan, in_dist, out_dist)

        type(DFTI_DESCRIPTOR), pointer, intent(inout) :: plan
        integer, intent(in)                           :: in_dist, out_dist
        integer                                       :: ierr, istat

        istat = DftiCreateDescriptor(plan, DFTI_DOUBLE, DFTI_REAL, 1, real_size)
        istat = ior(istat, DftiSetValue(plan, DFTI_CONJUGATE_EVEN_STORAGE, DFTI_COMPLEX_COMPLEX))
        istat = ior(istat, DftiSetValue(plan, DFTI_PLACEMENT, DFTI_NOT_INPLACE))
        istat = ior(istat, DftiSetValue(plan, DFTI_NUMBER_OF_TRANSFORMS, batch_size))
        istat = ior(istat, DftiSetValue(plan, DFTI_INPUT_DISTANCE, in_dist))
        istat = ior(istat, DftiSetValue(plan, DFTI_OUTPUT_DISTANCE, out_dist))
        $:GPU_DISPATCH()
        ierr = DftiCommitDescriptor(plan)
        if (ior(istat, ierr) /= 0) call s_mpi_abort('oneMKL DFTI plan creation failed')

    end subroutine s_create_dfti_plan
#endif
end module m_fftw
