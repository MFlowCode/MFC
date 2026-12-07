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
        & s_compute_capillary_axis_source, s_compute_capillary_hoop_source, s_compute_capillary_work, &
        & s_finalize_surface_tension_module, f_capillary_face_mom, f_csf_face_kappa, s_compute_csf_source, csf_pc_face, csf_flux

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

    !> @name balanced-force CSF (surface_tension_model = 2): cell curvature before and after the |grad c|-weighted average, and the
    !! face capillary pressure sigma*kappa_f*c that the HLLC flux takes out of the pressure. csf_pc_face is not allocatable: the
    !! HLLC kernel names it in every run, so it must always be on the device (OpenMP 'present' map); only its %sf is allocated. The
    !! others stay allocatable arrays: as fixed dimension(1) containers, CCE 19 -fopenmp crashes (optcg) on this module.
    !> @{
    type(scalar_field), allocatable, dimension(:) :: csf_cs, csf_kappa_raw, csf_kappa
    type(scalar_field)                            :: csf_pc_face
    !> @}
    $:GPU_DECLARE(create='[csf_cs, csf_kappa_raw, csf_kappa, csf_pc_face]')
    !> Balanced-force model in the HLLC flux. With proj_method it acts on faces in m_projection instead.
    logical               :: csf_flux
    integer, parameter    :: csf_smooth_passes = 2  !< (1, 2, 1) filter passes on the colour function before its normals
    integer, parameter    :: csf_avg_rad = 1        !< half-width of the |grad c|-weighted curvature average
    type(int_bounds_info) :: is1, is2, is3, iv
    $:GPU_DECLARE(create='[is1, is2, is3, iv]')

contains

    !> Allocate and initialize surface tension module arrays
    impure subroutine s_initialize_surface_tension_module

        integer :: j

        csf_flux = surface_tension_model == surface_tension_model_csf .and. .not. proj_method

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

        if (csf_flux .or. curvature_cap > 0._wp) then
            @:ALLOCATE(csf_cs(1:1), csf_kappa_raw(1:1), csf_kappa(1:1))
            @:ALLOCATE(csf_cs(1)%sf(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, &
                       & idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end))
            @:ACC_SETUP_SFs(csf_cs(1))
            @:ALLOCATE(csf_kappa_raw(1)%sf(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, &
                       & idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end))
            @:ACC_SETUP_SFs(csf_kappa_raw(1))
            @:ALLOCATE(csf_kappa(1)%sf(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, &
                       & idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end))
            @:ACC_SETUP_SFs(csf_kappa(1))
        end if
        if (csf_flux) then
            @:ALLOCATE(csf_pc_face%sf(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, &
                       & idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end))
            @:ACC_SETUP_SFs(csf_pc_face)
        end if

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

    !> Derivative at a cell centre from the neighbours hl below and hr above it. Second order on the axisymmetric grid's uneven
    !! stencil about the half-width axis cell, where the plain (fp - fm)/(hl + hr) is first order.
    pure function f_dw_diff(fm, f0, fp, hl, hr) result(d)

        $:GPU_ROUTINE(function_name='f_dw_diff', parallelism='[seq]', cray_inline=True)

        real(wp), intent(in) :: fm, f0, fp, hl, hr
        real(wp)             :: d

        d = ((f0 - fm)*hr/hl + (fp - f0)*hl/hr)/(hl + hr)

    end function f_dw_diff

    !> Weight of cell k + 1 when a cell-centred value is interpolated to the y-face k + 1/2: one half, except on an axisymmetric
    !! grid, whose half-width axis cell puts face 1/2 a third of the way from y_cc(0) to y_cc(1).
    pure function f_face_wt_y(k) result(t)

        $:GPU_ROUTINE(function_name='f_face_wt_y', parallelism='[seq]', cray_inline=True)

        integer, intent(in) :: k
        real(wp)            :: t

        t = 0.5_wp
        if (grid_geometry == 2) t = (y_cb(k) - y_cc(k))/(y_cc(k + 1) - y_cc(k))

    end function f_face_wt_y

    !> Capillary momentum flux (component i) on face (j, k, l) normal to id, as s_compute_capillary_source_flux adds it: entry (id,
    !! i) of s_compute_capillary_stress_tensor from the interpolated face gradient, in the same operation order. The AMR registers
    !! capture it apart from the viscous flux that shares flux_src_rs_vf. (Calling a shared face-gradient routine from those kernels
    !! instead of their inline copy crashes NVHPC 25.5 -mp: fort2 signal 11.)
    function f_capillary_face_mom(id, j, k, l, i) result(om)

        $:GPU_ROUTINE(function_name='f_capillary_face_mom', parallelism='[seq]', cray_inline=True)

        integer, intent(in) :: id, j, k, l, i
        real(wp)            :: om, w1, w2, w3, normW, wa, wb, t
        integer             :: jr, kr, lr, inw

        inw = 2 + min(n, 1) + min(p, 1)  ! num_dims + 1 (num_dims is not on the device)
        jr = j; kr = k; lr = l; t = 0.5_wp
        if (id == 1) jr = j + 1
        if (id == 2) then
            kr = k + 1; t = f_face_wt_y(k)
        end if
        if (id == 3) lr = l + 1
        w1 = (1._wp - t)*gL_x(j, k, l, 1) + t*gR_x(jr, kr, lr, 1)
        w2 = (1._wp - t)*gL_x(j, k, l, 2) + t*gR_x(jr, kr, lr, 2)
        w3 = 0._wp
        if (p > 0) w3 = (1._wp - t)*gL_x(j, k, l, 3) + t*gR_x(jr, kr, lr, 3)
        normW = (1._wp - t)*gL_x(j, k, l, inw) + t*gR_x(jr, kr, lr, inw)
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

    !> Capillary momentum flux Omega (Schmidmayer et al. JCP 2017) on the faces normal to id. Its work enters the energy as a
    !! source, in s_compute_capillary_work.
    subroutine s_compute_capillary_source_flux(id, isx, isy, isz)

        integer, intent(in)               :: id
        type(int_bounds_info), intent(in) :: isx, isy, isz

        #:if not MFC_CASE_OPTIMIZATION and USING_AMD
            real(wp), dimension(num_dims_max, num_dims_max) :: Omega
        #:else
            real(wp), dimension(num_dims, num_dims) :: Omega
        #:endif
        real(wp) :: w1L, w1R, w2L, w2R, w3L, w3R, w1, w2, w3
        real(wp) :: normWL, normWR, normW, t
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
                            end do
                        end if
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
        else if (id == 2) then
            #:if not MFC_CASE_OPTIMIZATION or num_dims > 1
                ! The 3D cylindrical axis cell takes this face flux in face form
                if (p > 0) call s_split_axis_flux(-1._wp)
                $:GPU_PARALLEL_LOOP(collapse=3, &
                                    & private='[Omega, w1L, w2L, w3L, w1R, w2R, w3R, w1, w2, w3, normWL, normWR, normW, t]')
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

                            t = f_face_wt_y(k)
                            w1 = (1._wp - t)*w1L + t*w1R
                            w2 = (1._wp - t)*w2L + t*w2R
                            w3 = (1._wp - t)*w3L + t*w3R
                            normW = (1._wp - t)*normWL + t*normWR

                            if (normW > capillary_cutoff) then
                                call s_compute_capillary_stress_tensor(sigma, w1, w2, w3, normW, Omega)

                                do i = 1, num_dims
                                    flux_src_rs_vf(j, k, l, eqn_idx%mom%beg + i - 1) = flux_src_rs_vf(j, k, l, &
                                                   & eqn_idx%mom%beg + i - 1) + Omega(2, i)
                                end do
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
                                end do
                            end if
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            #:endif
        end if

    end subroutine s_compute_capillary_source_flux

    !> Capillary source of the axis cell of an axisymmetric grid, whose face fluxes m_rhs skips: -d(Omega_r.)/dr - Omega_r./r from
    !! the cell-centred stress at k = -1, 0, 1, and the hoop term Omega_thetatheta/r, on the momenta, and its work u.F on the
    !! energy.
    subroutine s_compute_capillary_axis_source(q_prim_vf, rhs_vf)

        type(scalar_field), dimension(sys_size), intent(in)    :: q_prim_vf
        type(scalar_field), dimension(sys_size), intent(inout) :: rhs_vf

        #:if not MFC_CASE_OPTIMIZATION and USING_AMD
            real(wp), dimension(num_dims_max, num_dims_max) :: Omega
        #:else
            real(wp), dimension(num_dims, num_dims) :: Omega
        #:endif
        real(wp), dimension(-1:1) :: tx, tr  !< radial fluxes of axial and radial momentum
        real(wp)                  :: w1, w2, normW, hoop, hl, hr, fx, fr
        integer                   :: j, k, l

        #:if not MFC_CASE_OPTIMIZATION or num_dims > 1
            $:GPU_PARALLEL_LOOP(collapse=2, private='[Omega, tx, tr, w1, w2, normW, hoop, hl, hr, fx, fr, k]')
            do l = 0, p
                do j = 0, m
                    hl = y_cc(0) - y_cc(-1); hr = y_cc(1) - y_cc(0)
                    hoop = 0._wp
                    $:GPU_LOOP(parallelism='[seq]')
                    do k = -1, 1
                        tx(k) = 0._wp; tr(k) = 0._wp
                        w1 = c_divs(1)%sf(j, k, l)
                        w2 = c_divs(2)%sf(j, k, l)
                        normW = c_divs(num_dims + 1)%sf(j, k, l)
                        if (normW > capillary_cutoff) then
                            call s_compute_capillary_stress_tensor(sigma, w1, w2, 0._wp, normW, Omega)
                            tx(k) = Omega(2, 1); tr(k) = Omega(2, 2)
                            if (k == 0) hoop = sigma*normW  ! -Omega_thetatheta
                        end if
                    end do

                    fx = -f_dw_diff(tx(-1), tx(0), tx(1), hl, hr) - tx(0)/y_cc(0)
                    fr = -f_dw_diff(tr(-1), tr(0), tr(1), hl, hr) - (tr(0) + hoop)/y_cc(0)
                    rhs_vf(eqn_idx%mom%beg)%sf(j, 0, l) = rhs_vf(eqn_idx%mom%beg)%sf(j, 0, l) + fx
                    rhs_vf(eqn_idx%mom%beg + 1)%sf(j, 0, l) = rhs_vf(eqn_idx%mom%beg + 1)%sf(j, 0, l) + fr
                    rhs_vf(eqn_idx%E)%sf(j, 0, l) = rhs_vf(eqn_idx%E)%sf(j, 0, l) + q_prim_vf(eqn_idx%mom%beg)%sf(j, 0, &
                           & l)*fx + q_prim_vf(eqn_idx%mom%beg + 1)%sf(j, 0, l)*fr
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
        #:endif

    end subroutine s_compute_capillary_axis_source

    !> Azimuthal capillary stress Omega_thetatheta/r = -sigma*|grad c|/r on the radial momentum of an axisymmetric grid. The face
    !! fluxes and the geometric source in m_rhs already carry the other cylindrical terms of div(Omega). |grad c| is averaged over
    !! the same two faces as that geometric source, so -(Omega_rr - Omega_thetatheta)/r stays a per-face normal force. Its work
    !! u_r*F_r goes to the energy.
    subroutine s_compute_capillary_hoop_source(q_prim_vf, rhs_vf)

        type(scalar_field), dimension(sys_size), intent(in)    :: q_prim_vf
        type(scalar_field), dimension(sys_size), intent(inout) :: rhs_vf
        real(wp)                                               :: normW, hoop, t
        integer                                                :: j, k, l, k_beg

        ! The axis cell's hoop term is in s_compute_capillary_axis_source. Same condition as m_rhs's axis branch
        ! (s_compute_additional_physics_rhs, idir == 2).

        k_beg = 0
        if ((.not. amr_in_fine_advance) .and. (bc_y%beg == BC_REFLECTIVE .or. bc_y%beg == BC_AXIS)) k_beg = 1

        $:GPU_PARALLEL_LOOP(collapse=3, private='[normW, hoop, t]')
        do l = 0, p
            do k = k_beg, n
                do j = 0, m
                    hoop = 0._wp

                    t = f_face_wt_y(k - 1)
                    normW = (1._wp - t)*c_divs(num_dims + 1)%sf(j, k - 1, l) + t*c_divs(num_dims + 1)%sf(j, k, l)
                    if (normW > capillary_cutoff) hoop = hoop + normW

                    t = f_face_wt_y(k)
                    normW = (1._wp - t)*c_divs(num_dims + 1)%sf(j, k, l) + t*c_divs(num_dims + 1)%sf(j, k + 1, l)
                    if (normW > capillary_cutoff) hoop = hoop + normW

                    hoop = -5.e-1_wp*sigma*hoop/y_cc(k)
                    rhs_vf(eqn_idx%mom%beg + 1)%sf(j, k, l) = rhs_vf(eqn_idx%mom%beg + 1)%sf(j, k, l) + hoop
                    rhs_vf(eqn_idx%E)%sf(j, k, l) = rhs_vf(eqn_idx%E)%sf(j, k, l) + q_prim_vf(eqn_idx%mom%beg + 1)%sf(j, k, l)*hoop
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_compute_capillary_hoop_source

    !> Work of the capillary force on the energy, u.F with the velocity of the cell whose momentum takes F: F is the capillary part
    !! of the momentum change m_rhs makes from this sweep's face fluxes (their difference and, on cylindrical grids, their geometric
    !! terms). As a face flux with the Riemann face velocities, the work differs from u.F wherever the cell and face velocities
    !! differ, as at an interface, and that difference fed the internal energy of the interface cells.
    subroutine s_compute_capillary_work(idir, q_prim_vf, rhs_vf)

        integer, intent(in)                                    :: idir
        type(scalar_field), dimension(sys_size), intent(in)    :: q_prim_vf
        type(scalar_field), dimension(sys_size), intent(inout) :: rhs_vf
        real(wp)                                               :: f, w, fm, fp, inv_ds
        integer                                                :: i, j, k, l, k_beg, k_geo

        ! The axis cell of an axisymmetric grid takes its capillary force (and work) in s_compute_capillary_axis_source; that of a
        ! 3D cylindrical grid takes its outer face's flux in face form (flux_axis_vf). Same condition as m_rhs's axis branch.

        k_beg = 0
        if (idir == 2 .and. cyl_coord .and. (.not. amr_in_fine_advance) .and. (bc_y%beg == BC_REFLECTIVE .or. bc_y%beg == BC_AXIS) &
            & ) k_beg = 1
        ! m_rhs's geometric loop skips row 0 on the axis rank whatever the AMR frame
        k_geo = 0
        if (bc_y%beg == BC_REFLECTIVE .or. bc_y%beg == BC_AXIS) k_geo = 1

        $:GPU_PARALLEL_LOOP(collapse=3, private='[i, j, k, l, f, w, fm, fp, inv_ds]')
        do l = 0, p
            do k = 0, n
                do j = 0, m
                    w = 0._wp
                    $:GPU_LOOP(parallelism='[seq]')
                    do i = 1, num_dims
                        f = 0._wp
                        if (idir == 1) then
                            f = (f_capillary_face_mom(1, j - 1, k, l, i) - f_capillary_face_mom(1, j, k, l, i))/dx(j)
                        else if (idir == 2) then
                            fp = f_capillary_face_mom(2, j, k, l, i)
                            if (k < k_beg) then
                                if (p > 0) f = -(1._wp/dy(0) + 5.e-1_wp/y_cc(0))*fp
                            else
                                fm = f_capillary_face_mom(2, j, k - 1, l, i)
                                f = (fm - fp)/dy(k)
                                if (cyl_coord .and. k >= k_geo) f = f - 5.e-1_wp/y_cc(k)*(fm + fp)
                            end if
                        else
                            inv_ds = 1._wp/dz(l)
                            if (grid_geometry == 3) inv_ds = inv_ds/y_cc(k)
                            f = (f_capillary_face_mom(3, j, k, l - 1, i) - f_capillary_face_mom(3, j, k, l, i))*inv_ds
                            ! Hoop terms of the theta-face fluxes, as m_rhs: +Omega_thetatheta/r on u_r, -Omega_thetar/r on u_theta
                            if (grid_geometry == 3 .and. i == 2) f = f + 5.e-1_wp/y_cc(k)*(f_capillary_face_mom(3, j, k, l - 1, &
                                & 3) + f_capillary_face_mom(3, j, k, l, 3))
                            if (grid_geometry == 3 .and. i == 3) f = f - 5.e-1_wp/y_cc(k)*(f_capillary_face_mom(3, j, k, l - 1, &
                                & 2) + f_capillary_face_mom(3, j, k, l, 2))
                        end if
                        w = w + q_prim_vf(eqn_idx%mom%beg + i - 1)%sf(j, k, l)*f
                    end do
                    rhs_vf(eqn_idx%E)%sf(j, k, l) = rhs_vf(eqn_idx%E)%sf(j, k, l) + w
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_compute_capillary_work

    !> Unit interface normal component i at a cell, from the central gradient of the smoothed colour function csf_cs; zero where
    !! that gradient is below capillary_cutoff
    function f_csf_normal(i, j, k, l) result(nrm)

        $:GPU_ROUTINE(function_name='f_csf_normal', parallelism='[seq]', cray_inline=True)

        integer, intent(in) :: i, j, k, l
        real(wp)            :: nrm, g1, g2, g3, g

        g1 = (csf_cs(1)%sf(j + 1, k, l) - csf_cs(1)%sf(j - 1, k, l))/(x_cc(j + 1) - x_cc(j - 1))
        g2 = 0._wp; g3 = 0._wp
        if (n > 0) then
            if (grid_geometry == 2) then
                g2 = f_dw_diff(csf_cs(1)%sf(j, k - 1, l), csf_cs(1)%sf(j, k, l), csf_cs(1)%sf(j, k + 1, l), &
                               & y_cc(k) - y_cc(k - 1), y_cc(k + 1) - y_cc(k))
            else
                g2 = (csf_cs(1)%sf(j, k + 1, l) - csf_cs(1)%sf(j, k - 1, l))/(y_cc(k + 1) - y_cc(k - 1))
            end if
        end if
        if (p > 0) g3 = (csf_cs(1)%sf(j, k, l + 1) - csf_cs(1)%sf(j, k, l - 1))/(z_cc(l + 1) - z_cc(l - 1))
        g = sqrt(g1*g1 + g2*g2 + g3*g3)
        nrm = 0._wp
        if (g > capillary_cutoff) then
            if (i == 1) nrm = g1/g
            if (i == 2) nrm = g2/g
            if (i == 3) nrm = g3/g
        end if

    end function f_csf_normal

    !> Curvature on the face between cell (j, k, l) and its neighbour above it in direction id: the cell curvatures weighted by
    !! |grad c|, zero where neither cell carries an interface. The HLLC flux and s_compute_csf_source read the same value, which is
    !! what balances the capillary pressure jump against the pressure.
    function f_csf_face_kappa(id, j, k, l) result(kf)

        $:GPU_ROUTINE(function_name='f_csf_face_kappa', parallelism='[seq]', cray_inline=True)

        integer, intent(in) :: id, j, k, l
        real(wp)            :: kf, wl, wr
        integer             :: inw, jr, kr, lr

        inw = 2 + min(n, 1) + min(p, 1)
        jr = j; kr = k; lr = l
        if (id == 1) jr = j + 1
        if (id == 2) kr = k + 1
        if (id == 3) lr = l + 1
        wl = c_divs(inw)%sf(j, k, l); if (wl <= capillary_cutoff) wl = 0._wp
        wr = c_divs(inw)%sf(jr, kr, lr); if (wr <= capillary_cutoff) wr = 0._wp
        kf = 0._wp
        if (wl + wr > 0._wp) kf = (wl*csf_kappa(1)%sf(j, k, l) + wr*csf_kappa(1)%sf(jr, kr, lr))/(wl + wr)

    end function f_csf_face_kappa

    !> Interface curvature kappa = -div(n) for surface_tension_model = 2. The normals n = grad c~/|grad c~| come from c~, the colour
    !! function after csf_smooth_passes passes of the (1, 2, 1)/4 filter in each direction: from c itself the curvature of a WENO-
    !! advected interface carries grid-scale noise, which the capillary force feeds. Then kappa is averaged over the (2 csf_avg_rad
    !! + 1)^d neighbourhood with |grad c| weights, which makes it near uniform across the diffuse interface. The ghost cells come
    !! from the boundary conditions (and the MPI halo).
    impure subroutine s_compute_csf_curvature(q_prim_vf, bc_type)

        type(scalar_field), dimension(sys_size), intent(in)        :: q_prim_vf
        type(integer_field), dimension(1:num_dims,1:2), intent(in) :: bc_type
        real(wp)                                                   :: kap, w, ws, hl, hr, h2
        real(wp), dimension(-1:1)                                  :: wy
        integer                                                    :: j, k, l, jj, kk, ll, inw, it, ry, rz

        inw = num_dims + 1
        ry = csf_avg_rad*min(n, 1); rz = csf_avg_rad*min(p, 1)

        $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]')
        do l = idwbuff(3)%beg, idwbuff(3)%end
            do k = idwbuff(2)%beg, idwbuff(2)%end
                do j = idwbuff(1)%beg, idwbuff(1)%end
                    csf_cs(1)%sf(j, k, l) = q_prim_vf(eqn_idx%c)%sf(j, k, l)
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

        do it = 1, csf_smooth_passes
            $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, jj, kk, ll, w, ws, hl, hr, h2, wy]')
            do l = 0, p
                do k = 0, n
                    do j = 0, m
                        wy(-1) = 1._wp; wy(0) = 2._wp; wy(1) = 1._wp
                        if (grid_geometry == 2) then
                            ! r weights of c + h^2/4 c'' on the non-uniform cells about the half-width axis cell, h the full cell
                            ! width: the (1, 2, 1) weights flatten c~ there and bias the curvature at the poles
                            hl = y_cc(k) - y_cc(k - 1); hr = y_cc(k + 1) - y_cc(k); h2 = max(dy(k), dy(k + 1))**2
                            wy(-1) = 2._wp*h2/(hl*(hl + hr)); wy(1) = 2._wp*h2/(hr*(hl + hr)); wy(0) = 4._wp - wy(-1) - wy(1)
                        end if
                        ws = 0._wp
                        $:GPU_LOOP(parallelism='[seq]')
                        do ll = -min(p, 1), min(p, 1)
                            $:GPU_LOOP(parallelism='[seq]')
                            do kk = -min(n, 1), min(n, 1)
                                $:GPU_LOOP(parallelism='[seq]')
                                do jj = -1, 1
                                    w = real(2 - abs(jj), wp)
                                    if (n > 0) w = w*wy(kk)
                                    if (p > 0) w = w*real(2 - abs(ll), wp)
                                    ws = ws + w*csf_cs(1)%sf(j + jj, k + kk, l + ll)
                                end do
                            end do
                        end do
                        csf_kappa_raw(1)%sf(j, k, l) = ws/real(4**num_dims, wp)
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()

            $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]')
            do l = 0, p
                do k = 0, n
                    do j = 0, m
                        csf_cs(1)%sf(j, k, l) = csf_kappa_raw(1)%sf(j, k, l)
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()

            call s_populate_scalar_buffers(bc_type, csf_cs)
        end do

        $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, kap]')
        do l = 0, p
            do k = 0, n
                do j = 0, m
                    kap = -(f_csf_normal(1, j + 1, k, l) - f_csf_normal(1, j - 1, k, l))/(x_cc(j + 1) - x_cc(j - 1))
                    if (n > 0) then
                        if (grid_geometry == 2) then
                            ! axisymmetric: div(n) = dn_x/dx + dn_r/dr + n_r/r, the r derivative second order about the axis cell
                            kap = kap - f_dw_diff(f_csf_normal(2, j, k - 1, l), f_csf_normal(2, j, k, l), f_csf_normal(2, j, &
                                                  & k + 1, l), y_cc(k) - y_cc(k - 1), y_cc(k + 1) - y_cc(k)) - f_csf_normal(2, j, &
                                                  & k, l)/y_cc(k)
                        else
                            kap = kap - (f_csf_normal(2, j, k + 1, l) - f_csf_normal(2, j, k - 1, l))/(y_cc(k + 1) - y_cc(k - 1))
                        end if
                    end if
                    if (p > 0) then
                        kap = kap - (f_csf_normal(3, j, k, l + 1) - f_csf_normal(3, j, k, l - 1))/(z_cc(l + 1) - z_cc(l - 1))
                    end if
                    csf_kappa_raw(1)%sf(j, k, l) = kap
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

        call s_populate_scalar_buffers(bc_type, csf_kappa_raw)

        $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, jj, kk, ll, kap, w, ws]')
        do l = 0, p
            do k = 0, n
                do j = 0, m
                    kap = 0._wp; ws = 0._wp
                    $:GPU_LOOP(parallelism='[seq]')
                    do ll = -rz, rz
                        $:GPU_LOOP(parallelism='[seq]')
                        do kk = -ry, ry
                            $:GPU_LOOP(parallelism='[seq]')
                            do jj = -csf_avg_rad, csf_avg_rad
                                w = c_divs(inw)%sf(j + jj, k + kk, l + ll)
                                if (w > capillary_cutoff) then
                                    ws = ws + w
                                    kap = kap + w*csf_kappa_raw(1)%sf(j + jj, k + kk, l + ll)
                                end if
                            end do
                        end do
                    end do
                    if (ws > 0._wp) kap = kap/ws
                    if (surface_tension_model == surface_tension_model_csf .and. curvature_cap > 0._wp) then
                        kap = sign(min(abs(kap), curvature_cap/f_cell_width(j, k, l)), kap)
                    end if
                    csf_kappa(1)%sf(j, k, l) = kap
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

        call s_populate_scalar_buffers(bc_type, csf_kappa)

    end subroutine s_compute_csf_curvature

    !> Sources of the balanced-force CSF model for one sweep. The HLLC flux carried the pressure less the face capillary pressure
    !! sigma*kappa_f*c, so the momentum takes back -sigma*c*d(kappa_f)/dx, the part of sigma*kappa*dc/dx that the flux difference of
    !! sigma*kappa_f*c does not hold, and the energy takes the work u.F of the whole capillary force F = d(Pc)/dx -
    !! sigma*c*d(kappa_f)/dx at the cell velocity (the HLLC energy flux carries the physical pressure).
    subroutine s_compute_csf_source(idir, q_prim_vf, rhs_vf)

        integer, intent(in)                                    :: idir
        type(scalar_field), dimension(sys_size), intent(in)    :: q_prim_vf
        type(scalar_field), dimension(sys_size), intent(inout) :: rhs_vf
        real(wp)                                               :: inv_ds, fk, f
        integer                                                :: j, k, l, jm, km, lm

        $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, jm, km, lm, inv_ds, fk, f]')
        do l = 0, p
            do k = 0, n
                do j = 0, m
                    jm = j; km = k; lm = l
                    if (idir == 1) then
                        jm = j - 1; inv_ds = 1._wp/dx(j)
                    else if (idir == 2) then
                        km = k - 1; inv_ds = 1._wp/dy(k)
                    else
                        lm = l - 1; inv_ds = 1._wp/dz(l)
                    end if
                    fk = -sigma*q_prim_vf(eqn_idx%c)%sf(j, k, l)*(f_csf_face_kappa(idir, j, k, l) - f_csf_face_kappa(idir, jm, &
                                          & km, lm))*inv_ds
                    f = (csf_pc_face%sf(j, k, l) - csf_pc_face%sf(jm, km, lm))*inv_ds + fk
                    rhs_vf(eqn_idx%mom%beg + idir - 1)%sf(j, k, l) = rhs_vf(eqn_idx%mom%beg + idir - 1)%sf(j, k, l) + fk
                    rhs_vf(eqn_idx%E)%sf(j, k, l) = rhs_vf(eqn_idx%E)%sf(j, k, l) + q_prim_vf(eqn_idx%mom%beg + idir - 1)%sf(j, &
                           & k, l)*f
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_compute_csf_source

    !> Smallest width of cell (j, k, l), the arc r dtheta in 3D cylindrical coordinates
    function f_cell_width(j, k, l) result(h)

        $:GPU_ROUTINE(function_name='f_cell_width', parallelism='[seq]', cray_inline=True)

        integer, intent(in) :: j, k, l
        real(wp)            :: h

        h = dx(j)
        if (n > 0) h = min(h, dy(k))
        if (p > 0) then
            if (grid_geometry == 3) then
                h = min(h, y_cc(k)*dz(l))
            else
                h = min(h, dz(l))
            end if
        end if

    end function f_cell_width

    !> Curvature cap of the capillary stress model: the stress is homogeneous of degree one in grad c, so scaling grad c by min(1,
    !! curvature_cap/(h |kappa|)) caps the capillary pressure jump at sigma*curvature_cap/h, as surface_tension_model = 2 caps
    !! kappa, while every consumer (the flux, its work, the axis and hoop terms) keeps reading one conservative stress. kappa is the
    !! curvature of the balanced-force model.
    impure subroutine s_cap_capillary_stress(q_prim_vf, bc_type)

        type(scalar_field), dimension(sys_size), intent(in)        :: q_prim_vf
        type(integer_field), dimension(1:num_dims,1:2), intent(in) :: bc_type
        real(wp)                                                   :: f, kh
        integer                                                    :: i, j, k, l

        call s_compute_csf_curvature(q_prim_vf, bc_type)

        $:GPU_PARALLEL_LOOP(collapse=3, private='[i, j, k, l, f, kh]')
        do l = 0, p
            do k = 0, n
                do j = 0, m
                    kh = abs(csf_kappa(1)%sf(j, k, l))*f_cell_width(j, k, l)
                    if (kh > curvature_cap) then
                        f = curvature_cap/kh
                        $:GPU_LOOP(parallelism='[seq]')
                        do i = 1, num_dims + 1
                            c_divs(i)%sf(j, k, l) = f*c_divs(i)%sf(j, k, l)
                        end do
                    end if
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

        call s_populate_capillary_buffers(c_divs, bc_type, bc_xyz_info(bc_x, bc_y, bc_z))

    end subroutine s_cap_capillary_stress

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
                    if (grid_geometry == 2) then
                        c_divs(2)%sf(j, k, l) = f_dw_diff(real(q_prim_vf(eqn_idx%c)%sf(j, k - 1, l), kind=wp), &
                               & real(q_prim_vf(eqn_idx%c)%sf(j, k, l), kind=wp), real(q_prim_vf(eqn_idx%c)%sf(j, k + 1, l), &
                               & kind=wp), y_cc(k) - y_cc(k - 1), y_cc(k + 1) - y_cc(k))
                    else
                        c_divs(2)%sf(j, k, l) = 1._wp/(y_cc(k + 1) - y_cc(k - 1))*(q_prim_vf(eqn_idx%c)%sf(j, k + 1, &
                               & l) - q_prim_vf(eqn_idx%c)%sf(j, k - 1, l))
                    end if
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

        if (surface_tension_model == surface_tension_model_stress .and. curvature_cap > 0._wp) then
            call s_cap_capillary_stress(q_prim_vf, bc_type)
        end if

        iv%beg = 1; iv%end = num_dims + 1

        if (csf_flux) then
            call s_compute_csf_curvature(q_prim_vf, bc_type)
            return
        end if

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

        if (csf_flux .or. curvature_cap > 0._wp) then
            @:DEALLOCATE(csf_cs(1)%sf, csf_kappa_raw(1)%sf, csf_kappa(1)%sf)
            @:DEALLOCATE(csf_cs, csf_kappa_raw, csf_kappa)
        end if
        if (csf_flux) then
            @:DEALLOCATE(csf_pc_face%sf)
        end if

    end subroutine s_finalize_surface_tension_module

end module m_surface_tension
