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

    !> The limiter on the filter (s_cyl_limit_filtered_rings): the averages of the unfiltered lines (held in fb_tmp) over chunks of
    !! cells, and the number of chunks on each global ring for an azimuth of fl_np cells
    real(wp), allocatable :: fl_avg(:,:,:,:)
    !> Work arrays of the limiter: the factor each variable allows on a line, the factor of the line, its internal-energy bound, and
    !! a value per cell (the unfiltered internal energy, then the factor that cell allows)
    real(wp), allocatable :: fl_ti(:,:,:), fl_tl(:,:), fl_elo(:,:), fl_e(:,:,:)
    integer, allocatable  :: fl_nc(:)
    integer               :: fl_np = -1
    $:GPU_DECLARE(create='[fl_avg, fl_nc, fl_ti, fl_tl, fl_elo, fl_e]')

    !> Fraction of a ring's range by which the limiter's bounds are widened on a nearly uniform ring
    real(wp), parameter :: fl_relax = 0.05_wp
    !> The bounds are also widened by this fraction of the line's smallest value. A violation then has a size set by the field's
    !! magnitude, not by its range, so a nearly uniform field cannot set the line's factor from round-off.
    real(wp), parameter :: fl_slack = 1.e-4_wp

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

    !> Sizes the line copies for rows 0:nr of the current frame, and sets the limiter's chunk counts for global rings 0:ng.
    impure subroutine s_filter_line_buffers(nr, ng)

        integer, intent(in) :: nr, ng
        integer             :: jg, np, sz, n1, n2, n3

        ! The copies only grow, each extent to the largest asked for so far: with AMR the level and its blocks call in turn with
        ! different extents

        np = p + 1; n1 = np; n2 = m + 1; n3 = nr + 1
        if (allocated(fb_tmp)) then
            n1 = max(n1, size(fb_tmp, 1)); n2 = max(n2, size(fb_tmp, 2)); n3 = max(n3, size(fb_tmp, 3))
            if (size(fb_tmp, 1) < n1 .or. size(fb_tmp, 2) < n2 .or. size(fb_tmp, 3) < n3) then
                @:DEALLOCATE(fb_tmp, fl_avg, fl_ti, fl_tl, fl_elo, fl_e)
            end if
        end if
        if (.not. allocated(fb_tmp)) then
            @:ALLOCATE(fb_tmp(0:n1 - 1, 0:n2 - 1, 0:n3 - 1, 1:sys_size), fl_avg(0:n1 - 1, 0:n2 - 1, 0:n3 - 1, 1:sys_size))
            @:ALLOCATE(fl_ti(0:n2 - 1, 0:n3 - 1, 1:sys_size), fl_tl(0:n2 - 1, 0:n3 - 1), fl_elo(0:n2 - 1, 0:n3 - 1))
            @:ALLOCATE(fl_e(0:n1 - 1, 0:n2 - 1, 0:n3 - 1))
        end if

        if (allocated(fl_nc)) then
            if (np /= fl_np .or. ubound(fl_nc, 1) < ng) then
                @:DEALLOCATE(fl_nc)
            end if
        end if
        if (.not. allocated(fl_nc)) then
            @:ALLOCATE(fl_nc(0:ng))
            ! Chunks about one radial spacing wide: the largest power of two cells no wider than that, and at least 4 chunks
            do jg = 0, ng
                sz = 1
                do while (real(2*sz, wp)*pi*real(2*jg + 1, wp) <= real(np, wp))
                    sz = 2*sz
                end do
                fl_nc(jg) = min(np, max(4, (np + sz - 1)/sz))
            end do
            $:GPU_UPDATE(device='[fl_nc]')
            fl_np = np
        end if

    end subroutine s_filter_line_buffers

    !> Copies rows 0:nr of the conservative variables to the line copies (fb_tmp), for the filter's limiter.
    subroutine s_cyl_save_unfiltered_rings(q_cons_vf, nr)

        type(scalar_field), dimension(sys_size), intent(in) :: q_cons_vf
        integer, intent(in)                                 :: nr
        integer                                             :: i, j, k, l

        $:GPU_PARALLEL_LOOP(collapse=4, copyin='[nr]')
        do i = 1, sys_size
            do k = 0, nr
                do j = 0, m
                    do l = 0, p
                        fb_tmp(l, j, k, i) = real(q_cons_vf(i)%sf(j, k, l), wp)
                    end do
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_cyl_save_unfiltered_rings

    !> Limits the filtered rows 0:nr (row k is global ring j0 + k) against the unfiltered ones in fb_tmp. Truncating the azimuthal
    !! modes of a ring that holds a jump over- and undershoots, which can leave a negative density or a pressure below -p_inf. Each
    !! filtered line is pulled back toward a target T that has the same sum and cannot overshoot, the averages of the unfiltered
    !! line over chunks of cells: q = T + t (q - T), with one t in [0, 1] per line for every variable. t is the largest value that
    !! keeps each partial density and advected variable inside the range it had on the line before filtering, and the energy g
    !! (below) above its smallest value there (g is concave in the conservative variables, so the bound holds along the segment).
    !! The bounds are widened by fl_slack times the line's smallest value, and by fl_relax (min/max)^2 times that range: fl_relax
    !! times the range on a nearly uniform line, where truncating a smooth profile overshoots its extremes slightly, and nothing
    !! across a strong jump. A line whose truncation stays inside the bounds has t = 1 and keeps the plain filter. Momentum is in
    !! Cartesian components here.
    subroutine s_cyl_limit_filtered_rings(q_cons_vf, nr, j0)

        type(scalar_field), dimension(sys_size), intent(inout) :: q_cons_vf
        integer, intent(in)                                    :: nr, j0
        integer                                                :: i, j, k, l, c, nc, l0, l1, np, ii
        real(wp)                                               :: acc, t, r0, r1, lo, hi, tol, qv, tv, rho, ke, e, et, e0, e1, rmx
        real(wp)                                               :: pinf, cr, ct
        logical                                                :: stiff

        np = p + 1
        ! The energy the limiter bounds, g, is concave along the blend, so a lower bound on it holds along the whole segment.
        ! - Stiffened-gas and ideal-gas fluids of the 5- and 6-equation models: g = E - |m|^2/(2 rho) - Pi_inf - q_v + Gamma p_inf
        !   = Gamma (p + p_inf), with p_inf of the stiffest fluid (as s_bound_face_states_zs). Pi_inf, q_v and Gamma are linear
        !   in the volume fractions and partial densities. Keeping g above its smallest value on the line keeps p + p_inf > 0.
        ! - Any other case (a state-dependent equation of state such as Mie-Gruneisen or JWL, whose pressure is not linear in
        !   these variables, or another model): g = E - |m|^2/(2 rho), the internal energy. The filter then creates no new
        !   minimum of the internal energy, but that alone does not bound the pressure of such a fluid.
        stiff = (model_eqns == 2 .or. model_eqns == 3) .and. .not. any_state_dependent_eos; pinf = 0._wp
        if (stiff) pinf = maxval(pi_infs(1:num_fluids)/(gammas(1:num_fluids) + 1._wp))

        ! The target: every cell takes the average of the unfiltered line over its chunk, the cells l with floor(l*nc/np) = c
        $:GPU_PARALLEL_LOOP(collapse=4, private='[i, j, k, l, ii, c, nc, l0, l1, acc]', copyin='[nr, j0, np]')
        do i = 1, sys_size
            do k = 0, nr
                do j = 0, m
                    do l = 0, p
                        nc = fl_nc(j0 + k)
                        c = (l*nc)/np
                        l0 = (c*np + nc - 1)/nc; l1 = ((c + 1)*np + nc - 1)/nc - 1
                        acc = 0._wp
                        $:GPU_LOOP(parallelism='[seq]')
                        do ii = l0, l1
                            acc = acc + fb_tmp(ii, j, k, i)
                        end do
                        fl_avg(l, j, k, i) = acc/real(l1 - l0 + 1, wp)
                    end do
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

        ! Partial densities and volume fractions: the factor that keeps each inside its range on the unfiltered line
        $:GPU_PARALLEL_LOOP(collapse=3, private='[i, j, k, l, ii, t, r0, r1, lo, hi, tol, qv, tv, rho, rmx]', copyin='[nr]')
        do i = 1, sys_size
            do k = 0, nr
                do j = 0, m
                    t = 1._wp
                    if ((i >= eqn_idx%cont%beg .and. i <= eqn_idx%cont%end) .or. (i >= eqn_idx%adv%beg .and. i <= eqn_idx%adv%end) &
                        & ) then
                        r0 = fb_tmp(0, j, k, i); r1 = r0
                        $:GPU_LOOP(parallelism='[seq]')
                        do l = 1, p
                            r0 = min(r0, fb_tmp(l, j, k, i)); r1 = max(r1, fb_tmp(l, j, k, i))
                        end do
                        ! Round-off allowance: relative to the line's largest density for a partial density, and to 1 or the
                        ! line's largest magnitude for an advected variable (a volume fraction, or gamma and pi_inf of the
                        ! gamma-law model)
                        tol = 1.e3_wp*epsilon(1._stp)*max(1._wp, abs(r0), abs(r1))
                        if (i <= eqn_idx%cont%end) then
                            rmx = 0._wp
                            $:GPU_LOOP(parallelism='[seq]')
                            do l = 0, p
                                rho = 0._wp
                                $:GPU_LOOP(parallelism='[seq]')
                                do ii = eqn_idx%cont%beg, eqn_idx%cont%end
                                    rho = rho + fb_tmp(l, j, k, ii)
                                end do
                                rmx = max(rmx, abs(rho))
                            end do
                            tol = tol*rmx
                        end if
                        lo = r0 - tol; hi = r1 + tol
                        if (r0 > 0._wp) then
                            lo = lo - fl_relax*(r1 - r0)*(r0/r1)**2; hi = hi + fl_relax*(r1 - r0)*(r0/r1)**2
                            ! a volume fraction's slack is measured from the nearer of its limits 0 and 1
                            if (i <= eqn_idx%cont%end) then
                                lo = lo - fl_slack*r0; hi = hi + fl_slack*r0
                            else
                                lo = lo - fl_slack*max(min(r0, 1._wp - r1), 0._wp)
                                hi = hi + fl_slack*max(min(r0, 1._wp - r1), 0._wp)
                            end if
                        end if
                        $:GPU_LOOP(parallelism='[seq]')
                        do l = 0, p
                            qv = real(q_cons_vf(i)%sf(j, k, l), wp); tv = fl_avg(l, j, k, i)
                            if (qv < lo) then
                                t = min(t, (tv - lo)/(tv - qv))
                            else if (qv > hi) then
                                t = min(t, (hi - tv)/(qv - tv))
                            end if
                        end do
                    end if
                    fl_ti(j, k, i) = max(t, 0._wp)
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

        ! The energy g of the unfiltered cells
        $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, ii, rho, ke, cr]', copyin='[nr, stiff, pinf]')
        do k = 0, nr
            do j = 0, m
                do l = 0, p
                    rho = 0._wp; ke = 0._wp
                    $:GPU_LOOP(parallelism='[seq]')
                    do ii = eqn_idx%cont%beg, eqn_idx%cont%end
                        rho = rho + fb_tmp(l, j, k, ii)
                    end do
                    $:GPU_LOOP(parallelism='[seq]')
                    do ii = eqn_idx%mom%beg, eqn_idx%mom%end
                        ke = ke + fb_tmp(l, j, k, ii)**2
                    end do
                    cr = 0._wp
                    if (stiff) then
                        $:GPU_LOOP(parallelism='[seq]')
                        do ii = 1, num_fluids
                            cr = cr + fb_tmp(l, j, k, eqn_idx%adv%beg + ii - 1)*(pi_infs(ii) - gammas(ii)*pinf) + fb_tmp(l, j, k, &
                                             & eqn_idx%cont%beg + ii - 1)*qvs(ii)
                        end do
                    end if
                    fl_e(l, j, k) = fb_tmp(l, j, k, eqn_idx%E) - 0.5_wp*ke/max(rho, sgm_eps) - cr
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

        ! The factor of each line so far, and the bound on its energy g: its smallest value on the unfiltered line
        $:GPU_PARALLEL_LOOP(collapse=2, private='[i, j, k, l, t, e0, e1, lo]', copyin='[nr]')
        do k = 0, nr
            do j = 0, m
                t = 1._wp
                $:GPU_LOOP(parallelism='[seq]')
                do i = 1, sys_size
                    t = min(t, fl_ti(j, k, i))
                end do
                e0 = huge(1._wp); e1 = -huge(1._wp)
                $:GPU_LOOP(parallelism='[seq]')
                do l = 0, p
                    e0 = min(e0, fl_e(l, j, k)); e1 = max(e1, fl_e(l, j, k))
                end do
                lo = e0 - 1.e3_wp*epsilon(1._stp)*max(abs(e0), abs(e1))
                if (e0 > 0._wp) lo = lo - fl_relax*(e1 - e0)*(e0/e1)**2 - fl_slack*e0
                fl_tl(j, k) = t; fl_elo(j, k) = lo
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

        ! The further factor each cell allows: its energy g at the line's factor against the target's
        $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, ii, t, lo, rho, ke, e, et, cr, ct]', copyin='[nr, stiff, pinf]')
        do k = 0, nr
            do j = 0, m
                do l = 0, p
                    t = fl_tl(j, k); lo = fl_elo(j, k)
                    rho = 0._wp; ke = 0._wp
                    $:GPU_LOOP(parallelism='[seq]')
                    do ii = eqn_idx%cont%beg, eqn_idx%cont%end
                        rho = rho + fl_avg(l, j, k, ii) + t*(real(q_cons_vf(ii)%sf(j, k, l), wp) - fl_avg(l, j, k, ii))
                    end do
                    $:GPU_LOOP(parallelism='[seq]')
                    do ii = eqn_idx%mom%beg, eqn_idx%mom%end
                        ke = ke + (fl_avg(l, j, k, ii) + t*(real(q_cons_vf(ii)%sf(j, k, l), wp) - fl_avg(l, j, k, ii)))**2
                    end do
                    ! Pi_inf + q_v - Gamma p_inf of the target (ct) and of the filtered cell (cr)
                    cr = 0._wp; ct = 0._wp
                    if (stiff) then
                        $:GPU_LOOP(parallelism='[seq]')
                        do ii = 1, num_fluids
                            ct = ct + fl_avg(l, j, k, eqn_idx%adv%beg + ii - 1)*(pi_infs(ii) - gammas(ii)*pinf) + fl_avg(l, j, k, &
                                             & eqn_idx%cont%beg + ii - 1)*qvs(ii)
                            cr = cr + real(q_cons_vf(eqn_idx%adv%beg + ii - 1)%sf(j, k, l), &
                                           & wp)*(pi_infs(ii) - gammas(ii)*pinf) + real(q_cons_vf(eqn_idx%cont%beg + ii &
                                           & - 1)%sf(j, k, l), wp)*qvs(ii)
                        end do
                    end if
                    e = fl_avg(l, j, k, eqn_idx%E) + t*(real(q_cons_vf(eqn_idx%E)%sf(j, k, l), wp) - fl_avg(l, j, k, &
                               & eqn_idx%E)) - 0.5_wp*ke/max(rho, sgm_eps) - (ct + t*(cr - ct))
                    fl_e(l, j, k) = 1._wp
                    if (e < lo) then
                        rho = 0._wp; ke = 0._wp
                        $:GPU_LOOP(parallelism='[seq]')
                        do ii = eqn_idx%cont%beg, eqn_idx%cont%end
                            rho = rho + fl_avg(l, j, k, ii)
                        end do
                        $:GPU_LOOP(parallelism='[seq]')
                        do ii = eqn_idx%mom%beg, eqn_idx%mom%end
                            ke = ke + fl_avg(l, j, k, ii)**2
                        end do
                        et = fl_avg(l, j, k, eqn_idx%E) - 0.5_wp*ke/max(rho, sgm_eps) - ct
                        if (et > e) fl_e(l, j, k) = max((et - lo)/(et - e), 0._wp)
                    end if
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

        $:GPU_PARALLEL_LOOP(collapse=2, private='[j, k, l, t]', copyin='[nr]')
        do k = 0, nr
            do j = 0, m
                t = 1._wp
                $:GPU_LOOP(parallelism='[seq]')
                do l = 0, p
                    t = min(t, fl_e(l, j, k))
                end do
                fl_tl(j, k) = fl_tl(j, k)*t
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

        $:GPU_PARALLEL_LOOP(collapse=4, private='[i, j, k, l]', copyin='[nr]')
        do i = 1, sys_size
            do k = 0, nr
                do j = 0, m
                    do l = 0, p
                        if (fl_tl(j, k) < 1._wp) then
                            q_cons_vf(i)%sf(j, k, l) = real(fl_avg(l, j, k, i) + fl_tl(j, k)*(real(q_cons_vf(i)%sf(j, k, l), &
                                      & wp) - fl_avg(l, j, k, i)), stp)
                        end if
                    end do
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_cyl_limit_filtered_rings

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
        call s_filter_line_buffers(nr, nf - 1)

        call s_cyl_swap_momentum_basis(q_cons_vf, nr)
        call s_cyl_save_unfiltered_rings(q_cons_vf, nr)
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

        call s_cyl_limit_filtered_rings(q_cons_vf, nr, j0)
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
        call s_filter_line_buffers(min(fourier_rings, n), fourier_rings)
        call s_cyl_swap_momentum_basis(q_cons_vf, min(fourier_rings, n))
        call s_cyl_save_unfiltered_rings(q_cons_vf, min(fourier_rings, n))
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
        call s_cyl_limit_filtered_rings(q_cons_vf, min(fourier_rings, n), 0)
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
        if (allocated(fl_nc)) then
            @:DEALLOCATE(fl_nc)
        end if
        if (allocated(fb_tmp)) then
            @:DEALLOCATE(fb_tmp, fl_avg, fl_ti, fl_tl, fl_elo, fl_e)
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
