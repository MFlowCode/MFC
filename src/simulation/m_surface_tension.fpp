!>
!! @file
!! @brief Contains module m_surface_tension

#:include 'case.fpp'
#:include 'macros.fpp'

!> @brief Computes capillary source fluxes and color-function gradients for the diffuse-interface surface tension model
module m_surface_tension

    use m_derived_types
    use m_global_parameters
    use m_mpi_proxy
    use m_variables_conversion
    use m_weno
    use m_muscl
    use m_helper
    use m_boundary_common
    use m_riemann_state, only: flux_src_rs_vf, s_split_axis_flux

    implicit none

    private; public :: s_initialize_surface_tension_module, s_compute_capillary_source_flux, s_get_capillary, &
        & s_compute_capillary_axis_source, s_compute_capillary_hoop_source, s_finalize_surface_tension_module, f_capillary_face_mom

    !> @name color function gradient components and magnitude
    !> @{
    type(scalar_field), allocatable, dimension(:) :: c_divs
    !> @}
    $:GPU_DECLARE(create='[c_divs]')

    !> @name cell boundary reconstructed gradient components and magnitude
    !> @{
    real(wp), allocatable, dimension(:,:,:,:) :: gL_x, gR_x
    !> @}
    $:GPU_DECLARE(create='[gL_x, gR_x]')

    type(int_bounds_info) :: is1, is2, is3, iv
    $:GPU_DECLARE(create='[is1, is2, is3, iv]')

contains

    !> Allocate and initialize surface tension module arrays
    impure subroutine s_initialize_surface_tension_module

        integer :: j

        @:ALLOCATE(c_divs(1:num_dims + 1))

        do j = 1, num_dims + 1
            @:ALLOCATE(c_divs(j)%sf(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, &
                       & idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end))
            @:ACC_SETUP_SFs(c_divs(j))
        end do

        @:ALLOCATE(gL_x(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, &
                   & idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end, num_dims + 1))
        @:ALLOCATE(gR_x(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, &
                   & idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end, num_dims + 1))

    end subroutine s_initialize_surface_tension_module

    !> Compute the capillary source flux from reconstructed color-gradient fields
    !> Capillary stress tensor of Schmidmayer et al. JCP (2017) for one face. Omega is intent(inout): the entries a given
    !! dimensionality does not define are left as the caller had them, which is what the macro this replaced did.
    subroutine s_compute_capillary_stress_tensor(sigma_c, w1, w2, w3, normW, Omega)

        $:GPU_ROUTINE(function_name='s_compute_capillary_stress_tensor', parallelism='[seq]', cray_inline=True)

        real(wp), intent(in) :: sigma_c, w1, w2, w3, normW
        #:if not MFC_CASE_OPTIMIZATION and USING_AMD
            real(wp), dimension(num_dims_max, num_dims_max), intent(inout) :: Omega
        #:else
            real(wp), dimension(num_dims, num_dims), intent(inout) :: Omega
        #:endif

        Omega(1, 1) = -sigma_c*(w2*w2 + w3*w3)/normW
        #:if not MFC_CASE_OPTIMIZATION or num_dims > 1
            Omega(2, 1) = sigma_c*w1*w2/normW
            Omega(1, 2) = Omega(2, 1)

            Omega(2, 2) = -sigma_c*(w1*w1 + w3*w3)/normW
        #:endif

        if (p > 0) then
            #:if not MFC_CASE_OPTIMIZATION or num_dims > 2
                Omega(3, 1) = sigma_c*w1*w3/normW
                Omega(1, 3) = Omega(3, 1)

                Omega(3, 2) = sigma_c*w2*w3/normW
                Omega(2, 3) = Omega(3, 2)

                Omega(3, 3) = -sigma_c*(w1*w1 + w2*w2)/normW
            #:endif
        end if

    end subroutine s_compute_capillary_stress_tensor

    !> Capillary momentum flux (component i) on face (j, k, l) normal to id, as s_compute_capillary_source_flux adds it: entry (id,
    !! i) of s_compute_capillary_stress_tensor from the averaged face gradient, in the same operation order. The AMR registers
    !! capture it apart from the viscous flux that shares flux_src_rs_vf. (Calling a shared face-gradient routine from those kernels
    !! instead of their inline copy crashes NVHPC 25.5 -mp: fort2 signal 11.)
    function f_capillary_face_mom(id, j, k, l, i) result(om)

        $:GPU_ROUTINE(function_name='f_capillary_face_mom', parallelism='[seq]', cray_inline=True)

        integer, intent(in) :: id, j, k, l, i
        real(wp)            :: om, w1, w2, w3, normW, wa, wb
        integer             :: jr, kr, lr, inw

        inw = 2 + min(n, 1) + min(p, 1)  ! num_dims + 1 (num_dims is not on the device)
        jr = j; kr = k; lr = l
        if (id == 1) jr = j + 1
        if (id == 2) kr = k + 1
        if (id == 3) lr = l + 1
        w1 = (gL_x(j, k, l, 1) + gR_x(jr, kr, lr, 1))/2._wp
        w2 = (gL_x(j, k, l, 2) + gR_x(jr, kr, lr, 2))/2._wp
        w3 = 0._wp
        if (p > 0) w3 = (gL_x(j, k, l, 3) + gR_x(jr, kr, lr, 3))/2._wp
        normW = (gL_x(j, k, l, inw) + gR_x(jr, kr, lr, inw))/2._wp
        om = 0._wp
        if (normW <= capillary_cutoff) return
        if (i == id) then
            if (id == 1) om = -sigma*(w2*w2 + w3*w3)/normW
            if (id == 2) om = -sigma*(w1*w1 + w3*w3)/normW
            if (id == 3) om = -sigma*(w1*w1 + w2*w2)/normW
        else
            ! off-diagonal: the lower index's component first, as the tensor routine
            wa = w1; if (min(id, i) == 2) wa = w2
            wb = w3; if (max(id, i) == 2) wb = w2
            om = sigma*wa*wb/normW
        end if

    end function f_capillary_face_mom

    subroutine s_compute_capillary_source_flux(vSrc_rs_vf, id, isx, isy, isz)

        real(wp), dimension(-1:,-1:,-1:,1:), intent(in) :: vSrc_rs_vf
        integer, intent(in)                             :: id
        type(int_bounds_info), intent(in)               :: isx, isy, isz

        #:if not MFC_CASE_OPTIMIZATION and USING_AMD
            real(wp), dimension(num_dims_max, num_dims_max) :: Omega
        #:else
            real(wp), dimension(num_dims, num_dims) :: Omega
        #:endif
        real(wp) :: w1L, w1R, w2L, w2R, w3L, w3R, w1, w2, w3
        real(wp) :: normWL, normWR, normW
        integer  :: j, k, l, i

        if (id == 1) then
            $:GPU_PARALLEL_LOOP(collapse=3, private='[Omega, w1L, w2L, w3L, w1R, w2R, w3R, w1, w2, w3, normWL, normWR, normW]')
            do l = isz%beg, isz%end
                do k = isy%beg, isy%end
                    do j = isx%beg, isx%end
                        w1L = gL_x(j, k, l, 1)
                        w2L = gL_x(j, k, l, 2)
                        w3L = 0._wp
                        if (p > 0) w3L = gL_x(j, k, l, 3)

                        w1R = gR_x(j + 1, k, l, 1)
                        w2R = gR_x(j + 1, k, l, 2)
                        w3R = 0._wp
                        if (p > 0) w3R = gR_x(j + 1, k, l, 3)

                        normWL = gL_x(j, k, l, num_dims + 1)
                        normWR = gR_x(j + 1, k, l, num_dims + 1)

                        w1 = (w1L + w1R)/2._wp
                        w2 = (w2L + w2R)/2._wp
                        w3 = (w3L + w3R)/2._wp
                        normW = (normWL + normWR)/2._wp

                        if (normW > capillary_cutoff) then
                            call s_compute_capillary_stress_tensor(sigma, w1, w2, w3, normW, Omega)

                            do i = 1, num_dims
                                flux_src_rs_vf(j, k, l, eqn_idx%mom%beg + i - 1) = flux_src_rs_vf(j, k, l, &
                                               & eqn_idx%mom%beg + i - 1) + Omega(1, i)

                                flux_src_rs_vf(j, k, l, eqn_idx%E) = flux_src_rs_vf(j, k, l, eqn_idx%E) + Omega(1, &
                                               & i)*vSrc_rs_vf(j, k, l, i)
                            end do

                            ! Continuum surface force capillary stress, Schmidmayer et al. JCP (2017)
                            flux_src_rs_vf(j, k, l, eqn_idx%E) = flux_src_rs_vf(j, k, l, &
                                           & eqn_idx%E) + sigma*c_divs(num_dims + 1)%sf(j, k, l)*vSrc_rs_vf(j, k, l, 1)
                        end if
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
        else if (id == 2) then
            #:if not MFC_CASE_OPTIMIZATION or num_dims > 1
                ! The 3D cylindrical axis cell takes this face flux in face form
                if (p > 0) call s_split_axis_flux(-1._wp)
                $:GPU_PARALLEL_LOOP(collapse=3, private='[Omega, w1L, w2L, w3L, w1R, w2R, w3R, w1, w2, w3, normWL, normWR, normW]')
                do l = isz%beg, isz%end
                    do k = isy%beg, isy%end
                        do j = isx%beg, isx%end
                            w1L = gL_x(j, k, l, 1)
                            w2L = gL_x(j, k, l, 2)
                            w3L = 0._wp
                            if (p > 0) w3L = gL_x(j, k, l, 3)

                            w1R = gR_x(j, k + 1, l, 1)
                            w2R = gR_x(j, k + 1, l, 2)
                            w3R = 0._wp
                            if (p > 0) w3R = gR_x(j, k + 1, l, 3)

                            normWL = gL_x(j, k, l, num_dims + 1)
                            normWR = gR_x(j, k + 1, l, num_dims + 1)

                            w1 = (w1L + w1R)/2._wp
                            w2 = (w2L + w2R)/2._wp
                            w3 = (w3L + w3R)/2._wp
                            normW = (normWL + normWR)/2._wp

                            if (normW > capillary_cutoff) then
                                call s_compute_capillary_stress_tensor(sigma, w1, w2, w3, normW, Omega)

                                do i = 1, num_dims
                                    flux_src_rs_vf(j, k, l, eqn_idx%mom%beg + i - 1) = flux_src_rs_vf(j, k, l, &
                                                   & eqn_idx%mom%beg + i - 1) + Omega(2, i)

                                    flux_src_rs_vf(j, k, l, eqn_idx%E) = flux_src_rs_vf(j, k, l, eqn_idx%E) + Omega(2, &
                                                   & i)*vSrc_rs_vf(j, k, l, i)
                                end do

                                flux_src_rs_vf(j, k, l, eqn_idx%E) = flux_src_rs_vf(j, k, l, &
                                               & eqn_idx%E) + sigma*c_divs(num_dims + 1)%sf(j, k, l)*vSrc_rs_vf(j, k, l, 2)
                            end if
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
                if (p > 0) call s_split_axis_flux(1._wp)
            #:endif
        else if (id == 3) then
            #:if not MFC_CASE_OPTIMIZATION or num_dims > 2
                $:GPU_PARALLEL_LOOP(collapse=3, private='[Omega, w1L, w2L, w3L, w1R, w2R, w3R, w1, w2, w3, normWL, normWR, normW]')
                do l = isz%beg, isz%end
                    do k = isy%beg, isy%end
                        do j = isx%beg, isx%end
                            w1L = gL_x(j, k, l, 1)
                            w2L = gL_x(j, k, l, 2)
                            w3L = 0._wp
                            if (p > 0) w3L = gL_x(j, k, l, 3)

                            w1R = gR_x(j, k, l + 1, 1)
                            w2R = gR_x(j, k, l + 1, 2)
                            w3R = 0._wp
                            if (p > 0) w3R = gR_x(j, k, l + 1, 3)

                            normWL = gL_x(j, k, l, num_dims + 1)
                            normWR = gR_x(j, k, l + 1, num_dims + 1)

                            w1 = (w1L + w1R)/2._wp
                            w2 = (w2L + w2R)/2._wp
                            w3 = (w3L + w3R)/2._wp
                            normW = (normWL + normWR)/2._wp

                            if (normW > capillary_cutoff) then
                                call s_compute_capillary_stress_tensor(sigma, w1, w2, w3, normW, Omega)

                                do i = 1, num_dims
                                    flux_src_rs_vf(j, k, l, eqn_idx%mom%beg + i - 1) = flux_src_rs_vf(j, k, l, &
                                                   & eqn_idx%mom%beg + i - 1) + Omega(3, i)

                                    flux_src_rs_vf(j, k, l, eqn_idx%E) = flux_src_rs_vf(j, k, l, eqn_idx%E) + Omega(3, &
                                                   & i)*vSrc_rs_vf(j, k, l, i)
                                end do

                                flux_src_rs_vf(j, k, l, eqn_idx%E) = flux_src_rs_vf(j, k, l, &
                                               & eqn_idx%E) + sigma*c_divs(num_dims + 1)%sf(j, k, l)*vSrc_rs_vf(j, k, l, 3)
                            end if
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            #:endif
        end if

    end subroutine s_compute_capillary_source_flux

    !> Cell-centered capillary radial flux for the axis rows of an axisymmetric grid. m_rhs skips the face fluxes of the axis cell
    !! and reads tau_Re_vf(mom%beg:E) there instead. Accumulates: call after the viscous and conduction axis sources; without
    !! either, this routine does the zeroing itself.
    subroutine s_compute_capillary_axis_source(q_prim_vf, tau_Re_vf)

        type(scalar_field), dimension(sys_size), intent(in)      :: q_prim_vf
        type(scalar_field), dimension(1:sys_size), intent(inout) :: tau_Re_vf

        #:if not MFC_CASE_OPTIMIZATION and USING_AMD
            real(wp), dimension(num_dims_max, num_dims_max) :: Omega
        #:else
            real(wp), dimension(num_dims, num_dims) :: Omega
        #:endif
        real(wp) :: w1, w2, normW
        integer  :: j, k, l, i

        $:GPU_PARALLEL_LOOP(collapse=3, private='[Omega, w1, w2, normW, i]')
        do l = 0, p
            do k = -1, 1
                do j = 0, m
                    if (.not. (viscous .or. heat_conduction)) then
                        $:GPU_LOOP(parallelism='[seq]')
                        do i = eqn_idx%mom%beg, eqn_idx%E
                            tau_Re_vf(i)%sf(j, k, l) = 0._wp
                        end do
                    end if

                    w1 = c_divs(1)%sf(j, k, l)
                    w2 = c_divs(2)%sf(j, k, l)
                    normW = c_divs(num_dims + 1)%sf(j, k, l)

                    if (normW > capillary_cutoff) then
                        call s_compute_capillary_stress_tensor(sigma, w1, w2, 0._wp, normW, Omega)

                        $:GPU_LOOP(parallelism='[seq]')
                        do i = 1, num_dims
                            tau_Re_vf(eqn_idx%mom%beg + i - 1)%sf(j, k, l) = tau_Re_vf(eqn_idx%mom%beg + i - 1)%sf(j, k, &
                                      & l) + Omega(2, i)
                            tau_Re_vf(eqn_idx%E)%sf(j, k, l) = tau_Re_vf(eqn_idx%E)%sf(j, k, l) + Omega(2, &
                                      & i)*q_prim_vf(eqn_idx%mom%beg + i - 1)%sf(j, k, l)
                        end do

                        tau_Re_vf(eqn_idx%E)%sf(j, k, l) = tau_Re_vf(eqn_idx%E)%sf(j, k, &
                                  & l) + sigma*normW*q_prim_vf(eqn_idx%mom%beg + 1)%sf(j, k, l)

                        ! m_rhs reads only the axis cell's own value in -tau_Re_vf/r, so its hoop term -Omega_thetatheta
                        ! can ride along, leaving the regular -(Omega_rr - Omega_thetatheta)/r
                        if (k == 0) then
                            tau_Re_vf(eqn_idx%mom%beg + 1)%sf(j, k, l) = tau_Re_vf(eqn_idx%mom%beg + 1)%sf(j, k, l) + sigma*normW
                        end if
                    end if
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_compute_capillary_axis_source

    !> Azimuthal capillary stress Omega_thetatheta/r = -sigma*|grad c|/r on the radial momentum of an axisymmetric grid. The face
    !! fluxes and the geometric source in m_rhs already carry the other cylindrical terms of div(Omega). |grad c| is averaged over
    !! the same two faces as that geometric source, so -(Omega_rr - Omega_thetatheta)/r stays a per-face normal force.
    subroutine s_compute_capillary_hoop_source(rhs_vf)

        type(scalar_field), dimension(sys_size), intent(inout) :: rhs_vf
        real(wp)                                               :: normW, hoop
        integer                                                :: j, k, l, k_beg

        ! The axis cell's hoop term goes through tau_Re_vf, see s_compute_capillary_axis_source. Same condition as m_rhs's axis
        ! branch (s_compute_additional_physics_rhs, idir == 2).

        k_beg = 0
        if ((.not. amr_in_fine_advance) .and. (bc_y%beg == BC_REFLECTIVE .or. bc_y%beg == BC_AXIS)) k_beg = 1

        $:GPU_PARALLEL_LOOP(collapse=3, private='[normW, hoop]')
        do l = 0, p
            do k = k_beg, n
                do j = 0, m
                    hoop = 0._wp

                    normW = (c_divs(num_dims + 1)%sf(j, k - 1, l) + c_divs(num_dims + 1)%sf(j, k, l))/2._wp
                    if (normW > capillary_cutoff) hoop = hoop + normW

                    normW = (c_divs(num_dims + 1)%sf(j, k, l) + c_divs(num_dims + 1)%sf(j, k + 1, l))/2._wp
                    if (normW > capillary_cutoff) hoop = hoop + normW

                    rhs_vf(eqn_idx%mom%beg + 1)%sf(j, k, l) = rhs_vf(eqn_idx%mom%beg + 1)%sf(j, k, l) - 5.e-1_wp*sigma*hoop/y_cc(k)
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_compute_capillary_hoop_source

    !> Compute color-function gradients and reconstruct them at cell boundaries
    impure subroutine s_get_capillary(q_prim_vf, bc_type)

        type(scalar_field), dimension(sys_size), intent(in)        :: q_prim_vf
        type(integer_field), dimension(1:num_dims,1:2), intent(in) :: bc_type
        integer                                                    :: j, k, l, i, g, gy, gz

        g = merge(1, 0, amr_in_fine_advance); gy = g*min(n, 1); gz = g*min(p, 1)  ! ghost layers to compute

        ! compute gradient components

        $:GPU_PARALLEL_LOOP(collapse=3)
        do l = -gz, p + gz
            do k = -gy, n + gy
                do j = -g, m + g
                    c_divs(1)%sf(j, k, l) = 1._wp/(x_cc(j + 1) - x_cc(j - 1))*(q_prim_vf(eqn_idx%c)%sf(j + 1, k, &
                           & l) - q_prim_vf(eqn_idx%c)%sf(j - 1, k, l))
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

        $:GPU_PARALLEL_LOOP(collapse=3)
        do l = -gz, p + gz
            do k = -gy, n + gy
                do j = -g, m + g
                    c_divs(2)%sf(j, k, l) = 1._wp/(y_cc(k + 1) - y_cc(k - 1))*(q_prim_vf(eqn_idx%c)%sf(j, k + 1, &
                           & l) - q_prim_vf(eqn_idx%c)%sf(j, k - 1, l))
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

        if (p > 0) then
            $:GPU_PARALLEL_LOOP(collapse=3)
            do l = -gz, p + gz
                do k = -gy, n + gy
                    do j = -g, m + g
                        c_divs(3)%sf(j, k, l) = 1._wp/(z_cc(l + 1) - z_cc(l - 1))*(q_prim_vf(eqn_idx%c)%sf(j, k, &
                               & l + 1) - q_prim_vf(eqn_idx%c)%sf(j, k, l - 1))
                        ! 3D cylindrical: z is theta, so the gradient is (1/r) dc/dtheta
                        if (grid_geometry == 3) c_divs(3)%sf(j, k, l) = c_divs(3)%sf(j, k, l)/y_cc(k)
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
        end if

        $:GPU_PARALLEL_LOOP(collapse=3)
        do l = -gz, p + gz
            do k = -gy, n + gy
                do j = -g, m + g
                    c_divs(num_dims + 1)%sf(j, k, l) = 0._wp
                    $:GPU_LOOP(parallelism='[seq]')
                    do i = 1, num_dims
                        c_divs(num_dims + 1)%sf(j, k, l) = c_divs(num_dims + 1)%sf(j, k, l) + c_divs(i)%sf(j, k, l)**2._wp
                    end do

                    c_divs(num_dims + 1)%sf(j, k, l) = sqrt(real(c_divs(num_dims + 1)%sf(j, k, l), kind=wp))
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

        ! an AMR fine frame's ghost primitives hold the block's own data, so its first ghost layer was computed above; the coarse
        ! grid's boundary fill would apply at the block faces
        if (.not. amr_in_fine_advance) call s_populate_capillary_buffers(c_divs, bc_type, bc_xyz_info(bc_x, bc_y, bc_z))

        iv%beg = 1; iv%end = num_dims + 1

        ! reconstruct gradient components at cell boundaries
        call s_reconstruct_cell_boundary_values_capillary(c_divs, gL_x, gR_x)

    end subroutine s_get_capillary

    !> Reconstruct left and right cell-boundary values of capillary variables
    subroutine s_reconstruct_cell_boundary_values_capillary(v_vf, vL_x, vR_x)

        type(scalar_field), dimension(iv%beg:iv%end), intent(in)                                  :: v_vf
        real(wp), dimension(idwbuff(1)%beg:,idwbuff(2)%beg:,idwbuff(3)%beg:,iv%beg:), intent(out) :: vL_x
        real(wp), dimension(idwbuff(1)%beg:,idwbuff(2)%beg:,idwbuff(3)%beg:,iv%beg:), intent(out) :: vR_x
        integer                                                                                   :: i, j, k, l

        $:GPU_UPDATE(device='[iv]')

        $:GPU_PARALLEL_LOOP(collapse=4, private='[i, j, k, l]')
        do i = iv%beg, iv%end
            do l = idwbuff(3)%beg, idwbuff(3)%end
                do k = idwbuff(2)%beg, idwbuff(2)%end
                    do j = idwbuff(1)%beg, idwbuff(1)%end
                        vL_x(j, k, l, i) = v_vf(i)%sf(j, k, l)
                        vR_x(j, k, l, i) = v_vf(i)%sf(j, k, l)
                    end do
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_reconstruct_cell_boundary_values_capillary

    !> Finalize the surface tension module
    impure subroutine s_finalize_surface_tension_module

        integer :: j

        do j = 1, num_dims + 1
            @:DEALLOCATE(c_divs(j)%sf)
        end do

        @:DEALLOCATE(c_divs)

        @:DEALLOCATE(gL_x, gR_x)

    end subroutine s_finalize_surface_tension_module

end module m_surface_tension
