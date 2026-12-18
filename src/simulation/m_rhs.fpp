!>
!! @file
!! @brief Contains module m_rhs

#:include 'case.fpp'
#! AMD OpenMP: assume allocatables present (see OMP_DEFAULT_STR); name a conditional array only under its condition.
#:set MFC_OMP_PRESENT_ALLOCATABLE = True
#:include 'macros.fpp'

!> @brief Assemble the right-hand side of the governing equations using finite-volume flux differencing, Riemann solvers, and
!! physical source terms
module m_rhs

    use m_derived_types
    use m_global_parameters
    use m_mpi_proxy
    use m_variables_conversion
    use m_eos
    use m_weno
    use m_constants, only: riemann_solver_hll, riemann_solver_hlld, model_eqns_6eq, int_comp_mthinc, recon_type_weno, &
        & recon_type_muscl, coupling_one_way, coupling_two_way
    use m_muscl
    use m_riemann_solvers
    use m_riemann_state, only: flux_rs_vf, flux_src_rs_vf, flux_gsrc_rs_vf, flux_axis_vf, axis_face_split, s_split_axis_flux, &
        & s_populate_riemann_states_variables_buffers, s_initialize_riemann_solver, s_compute_viscous_source_flux, vel_src_rs_vf, &
        & isx, isy, isz
    use m_cbc
    use m_bubbles_EE
    use m_bubbles_EL
    use m_particles_EL
    use m_euler_lagrange, only: f_lag_frame_on
    use m_qbmm
    use m_hypoelastic
    use m_acoustic_src
    use m_viscous
    use m_ibm
    use m_nvtx
    use m_phase_timing
    use m_boundary_common
    use m_helper
    use m_surface_tension
    use m_body_forces
    use m_chemistry
    use m_conduction
    use m_reactive_burn
    use m_igr
    use m_projection
    use m_thinc
    use m_pressure_relaxation
    use m_species_bounds
    use m_amr_registers, only: s_amr_capture_boundary_flux

    implicit none

    private; public :: s_initialize_rhs_module, s_compute_rhs, s_finalize_rhs_module, q_prim_qp

    type(vector_field) :: q_cons_qp  !< WENO-reconstructed cell-average conservative variables at quadrature points
    $:GPU_DECLARE(create='[q_cons_qp]')

    !> Components copied into q_cons_qp each RHS: those q_prim_qp aliases, or all when cons_copy_all
    integer, allocatable, dimension(:) :: cons_copy_idx
    $:GPU_DECLARE(create='[cons_copy_idx]')
    !> Set once at init. True when a q_cons_qp reader is on: qbmm, acoustic_source, bubbles_euler (incl. mpp_lim), euler_lagrange
    !! (bubbles or particles), chemistry, reactive_burn, cont_damage. Each call site below is marked "needs cons_copy_all".
    logical :: cons_copy_all
    !> The current frame's body markers: ib_markers, or ib_markers_fine during the AMR fine advance (set by s_compute_rhs)
    type(integer_field), pointer :: rhs_marks => null()
    type(vector_field)           :: q_prim_qp  !< Primitive variables at cell-interior quadrature points
    $:GPU_DECLARE(create='[q_prim_qp]')

    !> @name The first-order spatial derivatives of the primitive variables at cell- interior Gaussian quadrature points. These are
    !! WENO-reconstructed from their respective cell-average values, obtained through the application of the divergence theorem on
    !! the integral-average cell-boundary values of the primitive variables, located in qK_prim_n, where K = L or R.
    !> @{
    type(vector_field), allocatable, dimension(:) :: dq_prim_dx_qp, dq_prim_dy_qp, dq_prim_dz_qp
    $:GPU_DECLARE(create='[dq_prim_dx_qp, dq_prim_dy_qp, dq_prim_dz_qp]')
    !> @}

    !> @name The left and right WENO-reconstructed cell-boundary values of the cell- average first-order spatial derivatives of the
    !! primitive variables. The cell-average of the first-order spatial derivatives may be found in the variables dq_prim_ds_qp,
    !! where s = x, y or z.
    !> @{
    type(vector_field), allocatable, dimension(:) :: dqL_prim_dx_n, dqL_prim_dy_n, dqL_prim_dz_n
    type(vector_field), allocatable, dimension(:) :: dqR_prim_dx_n, dqR_prim_dy_n, dqR_prim_dz_n
#if defined(MFC_OpenACC)
    $:GPU_DECLARE(create='[dqL_prim_dx_n, dqL_prim_dy_n, dqL_prim_dz_n]')
    $:GPU_DECLARE(create='[dqR_prim_dx_n, dqR_prim_dy_n, dqR_prim_dz_n]')
#endif
    !> @}

    type(scalar_field), allocatable, dimension(:) :: tau_Re_vf
    $:GPU_DECLARE(create='[tau_Re_vf]')

    !> @name The cell-boundary values of the fluxes (src - source, gsrc - geometrical source). These are computed by applying the
    !! chosen Riemann problem solver on the left and right cell-boundary values of the primitive variables
    !> @{
    type(vector_field), allocatable, dimension(:) :: flux_n
    type(vector_field), allocatable, dimension(:) :: flux_src_n
    type(vector_field), allocatable, dimension(:) :: flux_gsrc_n

#if defined(MFC_OpenACC)
    $:GPU_DECLARE(create='[flux_n, flux_src_n, flux_gsrc_n]')
#endif
    !> @}

    type(vector_field), allocatable, dimension(:) :: nc_iface_vel_n
#if defined(MFC_OpenACC)
    $:GPU_DECLARE(create='[nc_iface_vel_n]')
#endif

    !> hat_R-pass interface velocities for fused dual-pass HLLD: the axisymmetric geometric source consumes both passes' face
    !! velocities after the direction loop, so the hat_R values need their own field set (hat_L uses nc_iface_vel_n).
    type(vector_field), allocatable, dimension(:) :: nc_iface_vel_hatR_n
#if defined(MFC_OpenACC)
    $:GPU_DECLARE(create='[nc_iface_vel_hatR_n]')
#endif

    type(vector_field), allocatable, dimension(:) :: qL_prim, qR_prim
#if defined(MFC_OpenACC)
    $:GPU_DECLARE(create='[qL_prim, qR_prim]')
#endif

    type(int_bounds_info) :: iv  !< Vector field indical bounds
    $:GPU_DECLARE(create='[iv]')

    !> @name Indical bounds in the x-, y- and z-directions
    !> @{
    type(int_bounds_info) :: irx, iry, irz
    $:GPU_DECLARE(create='[irx, iry, irz]')

    type(int_bounds_info) :: is1, is2, is3
    !> @}

    type(int_bounds_info) :: cv_int(1:3)  !< Bounds for the convert call (device-resident)
    $:GPU_DECLARE(create='[cv_int]')
    $:GPU_DECLARE(create='[is1, is2, is3]')

    !> @name Saved fluxes for testing
    !> @{
    type(scalar_field) :: alf_sum
    !> @}
    $:GPU_DECLARE(create='[alf_sum]')

    real(wp), allocatable, dimension(:,:,:)   :: blkmod1, blkmod2, alpha1, alpha2, Kterm
    real(wp), allocatable, dimension(:,:,:,:) :: qL_rs_vf, qR_rs_vf
    real(wp), allocatable, dimension(:,:,:,:) :: dqL_rs_vf, dqR_rs_vf
    $:GPU_DECLARE(create='[blkmod1, blkmod2, alpha1, alpha2, Kterm]')
    $:GPU_DECLARE(create='[qL_rs_vf, qR_rs_vf]')
    !> Azimuthal mean of (u_r, u_theta) on each ring of a 3D cylindrical grid, (x, r, component), for the azimuthal reconstruction
    real(wp), allocatable, dimension(:,:,:) :: cyl_vel_mean
    $:GPU_DECLARE(create='[cyl_vel_mean]')
    $:GPU_DECLARE(create='[dqL_rs_vf, dqR_rs_vf]')

    integer :: iglob
    $:GPU_DECLARE(create='[iglob]')

    !> @name Partial right-hand sides of the two anchored passes of dual-pass HLLD
    !> @{
    type(scalar_field), allocatable, dimension(:) :: rhs_hatL_vf, rhs_hatR_vf
    !> @}
    $:GPU_DECLARE(create='[rhs_hatL_vf, rhs_hatR_vf]')

contains

    !> Initialize the RHS module
    impure subroutine s_initialize_rhs_module

        integer :: i, j, k, l, id  !< Generic loop iterators

        $:GPU_ENTER_DATA(copyin='[idwbuff]')
        $:GPU_UPDATE(device='[idwbuff]')

        @:ALLOCATE(q_cons_qp%vf(1:sys_size))
        @:ALLOCATE(q_prim_qp%vf(1:sys_size))

        if (.not. igr) then
            do l = 1, sys_size
                @:ALLOCATE(q_cons_qp%vf(l)%sf(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, &
                           & idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end))
            end do
            do l = eqn_idx%mom%beg, eqn_idx%E
                @:ALLOCATE(q_prim_qp%vf(l)%sf(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, &
                           & idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end))
            end do
        end if

        if (surface_tension) then
            do l = eqn_idx%adv%end + 1, eqn_idx%c - 1
                @:ALLOCATE(q_prim_qp%vf(l)%sf(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, &
                           & idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end))
            end do
        else
            do l = eqn_idx%adv%end + 1, sys_size
                @:ALLOCATE(q_prim_qp%vf(l)%sf(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, &
                           & idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end))
            end do
        end if

        if (.not. igr) then
            @:ACC_SETUP_VFs(q_cons_qp, q_prim_qp)

            do l = 1, eqn_idx%cont%end
                if (relativity) then
                    ! Cons and Prim densities are different for relativity
                    @:ALLOCATE(q_prim_qp%vf(l)%sf(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, &
                               & idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end))
                else
                    q_prim_qp%vf(l)%sf => q_cons_qp%vf(l)%sf
                    $:GPU_ENTER_DATA(copyin='[q_prim_qp%vf(l)%sf]')
                    $:GPU_ENTER_DATA(attach='[q_prim_qp%vf(l)%sf]')
                end if
            end do

            do l = eqn_idx%adv%beg, eqn_idx%adv%end
                q_prim_qp%vf(l)%sf => q_cons_qp%vf(l)%sf
                $:GPU_ENTER_DATA(copyin='[q_prim_qp%vf(l)%sf]')
                $:GPU_ENTER_DATA(attach='[q_prim_qp%vf(l)%sf]')
            end do
        end if

        if (surface_tension) then
            q_prim_qp%vf(eqn_idx%c)%sf => q_cons_qp%vf(eqn_idx%c)%sf
            $:GPU_ENTER_DATA(copyin='[q_prim_qp%vf(eqn_idx%c)%sf]')
            $:GPU_ENTER_DATA(attach='[q_prim_qp%vf(eqn_idx%c)%sf]')
        end if

        if (hyper_cleaning) then
            q_prim_qp%vf(eqn_idx%psi)%sf => q_cons_qp%vf(eqn_idx%psi)%sf
            $:GPU_ENTER_DATA(copyin='[q_prim_qp%vf(eqn_idx%psi)%sf]')
            $:GPU_ENTER_DATA(attach='[q_prim_qp%vf(eqn_idx%psi)%sf]')
        end if

        if (.not. igr) call s_initialize_cons_copy()

        if (hypo_nc_mode == hypo_nc_mode_dual_pass) then
            @:ALLOCATE(flux_n(1:num_dims))
            @:ALLOCATE(flux_src_n(1:num_dims))
            @:ALLOCATE(flux_gsrc_n(1:num_dims))

            do i = 1, num_dims
                @:ALLOCATE(flux_n(i)%vf(1:sys_size))
                @:ALLOCATE(flux_src_n(i)%vf(1:sys_size))
                @:ALLOCATE(flux_gsrc_n(i)%vf(1:sys_size))

                if (i == 1) then
                    do l = 1, sys_size
                        @:ALLOCATE(flux_n(i)%vf(l)%sf(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, &
                                   & idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end))
                        @:ALLOCATE(flux_gsrc_n(i)%vf(l)%sf(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, &
                                   & idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end))
                    end do

                    if (viscous .or. surface_tension .or. heat_conduction) then
                        do l = eqn_idx%mom%beg, eqn_idx%E
                            @:ALLOCATE(flux_src_n(i)%vf(l)%sf(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, &
                                       & idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end))
                        end do
                    end if

                    ! flux_src at adv%beg:adv%end is overloaded by design:
                    !
                    ! adv_src_mode_alpha_iface: flux_src(adv%beg:adv%end) = per-fluid interface alpha values. Each fluid
                    ! gets a separate 3D array.
                    !
                    ! adv_src_mode_vel_iface: flux_src(adv%beg) = one shared face-normal interface velocity.
                    ! adv%beg+1:adv%end are pointer-aliased to adv%beg so loops over adv%beg:adv%end can keep fluid indexing
                    ! while still reading one value. Saves (num_fluids - 1) fields.
                    !
                    ! adv_src_mode_none: flux_src(adv%beg:adv%end) = zeros. No separate NC advection source term. Allocated
                    ! for structural consistency with s_finalize_riemann_solver.
                    @:ALLOCATE(flux_src_n(i)%vf(eqn_idx%adv%beg)%sf(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, &
                               & idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end))

                    if (adv_src_mode == adv_src_mode_alpha_iface .or. adv_src_mode == adv_src_mode_none) then
                        ! Alpha-interface needs separate per-fluid arrays. HLLD (adv_src_mode_none) allocates for structural
                        ! consistency with s_finalize_riemann_solver.
                        do l = eqn_idx%adv%beg + 1, eqn_idx%adv%end
                            @:ALLOCATE(flux_src_n(i)%vf(l)%sf(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, &
                                       & idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end))
                        end do
                    end if

                    if (chemistry) then
                        do l = eqn_idx%species%beg, eqn_idx%species%end
                            @:ALLOCATE(flux_src_n(i)%vf(l)%sf(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, &
                                       & idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end))
                        end do
                        if (chem_params%diffusion .and. .not. (viscous .or. surface_tension .or. heat_conduction)) then
                            @:ALLOCATE(flux_src_n(i)%vf(eqn_idx%E)%sf(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, &
                                       & idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end))
                        end if
                    end if
                else
                    do l = 1, sys_size
                        @:ALLOCATE(flux_gsrc_n(i)%vf(l)%sf(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, &
                                   & idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end))
                    end do
                end if

                @:ACC_SETUP_VFs(flux_n(i))
                @:ACC_SETUP_VFs(flux_src_n(i), flux_gsrc_n(i))

                if (i == 1) then
                    if (adv_src_mode == adv_src_mode_vel_iface) then
                        ! u-interface: flux_src(adv%beg) holds one shared face-normal velocity. Pointer-alias adv%beg+1:adv%end to
                        ! the same memory so loops over adv%beg:adv%end can keep fluid indexing while still reading one value. This
                        ! saves (num_fluids - 1) 3D field allocations
                        do l = eqn_idx%adv%beg + 1, eqn_idx%adv%end
                            flux_src_n(i)%vf(l)%sf => flux_src_n(i)%vf(eqn_idx%adv%beg)%sf
                            $:GPU_ENTER_DATA(attach='[flux_src_n(i)%vf(l)%sf]')
                        end do
                    end if
                else
                    do l = 1, sys_size
                        flux_n(i)%vf(l)%sf => flux_n(1)%vf(l)%sf
                        $:GPU_ENTER_DATA(attach='[flux_n(i)%vf(l)%sf]')
                        flux_src_n(i)%vf(l)%sf => flux_src_n(1)%vf(l)%sf
                        $:GPU_ENTER_DATA(attach='[flux_src_n(i)%vf(l)%sf]')
                    end do
                end if
            end do
        end if

        if ((.not. igr)) then
            @:ALLOCATE(dq_prim_dx_qp(1:1))
            @:ALLOCATE(dq_prim_dy_qp(1:1))
            @:ALLOCATE(dq_prim_dz_qp(1:1))

            @:ALLOCATE(qL_prim(1:num_dims))
            @:ALLOCATE(qR_prim(1:num_dims))

            @:ALLOCATE(dqL_prim_dx_n(1:num_dims))
            @:ALLOCATE(dqL_prim_dy_n(1:num_dims))
            @:ALLOCATE(dqL_prim_dz_n(1:num_dims))
            @:ALLOCATE(dqR_prim_dx_n(1:num_dims))
            @:ALLOCATE(dqR_prim_dy_n(1:num_dims))
            @:ALLOCATE(dqR_prim_dz_n(1:num_dims))

            ! qL_prim/qR_prim stage reconstructed momentum for the viscous path only, so inviscid runs skip the payload;
            ! the vf containers stay allocated so the dummies remain valid
            do i = 1, num_dims
                @:ALLOCATE(qL_prim(i)%vf(1:sys_size))
                @:ALLOCATE(qR_prim(i)%vf(1:sys_size))
                if (viscous) then
                    do l = eqn_idx%mom%beg, eqn_idx%mom%end
                        @:ALLOCATE(qL_prim(i)%vf(l)%sf(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, &
                                   & idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end))
                        @:ALLOCATE(qR_prim(i)%vf(l)%sf(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, &
                                   & idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end))
                        ! Zeroed: the gradient's outer ghost cells read faces the reconstruction never writes
                        qL_prim(i)%vf(l)%sf = 0._wp
                        qR_prim(i)%vf(l)%sf = 0._wp
                    end do
                end if
                @:ACC_SETUP_VFs(qL_prim(i), qR_prim(i))
            end do

            @:ALLOCATE(qL_rs_vf(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, &
                       & idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end, 1:sys_size))
            @:ALLOCATE(qR_rs_vf(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, &
                       & idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end, 1:sys_size))
            if (grid_geometry == 3) then
                @:ALLOCATE(cyl_vel_mean(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, 1:2))
            end if

            if (.not. viscous) then
                do i = 1, num_dims
                    @:ALLOCATE(dqL_prim_dx_n(i)%vf(1:sys_size))
                    @:ALLOCATE(dqL_prim_dy_n(i)%vf(1:sys_size))
                    @:ALLOCATE(dqL_prim_dz_n(i)%vf(1:sys_size))
                    @:ALLOCATE(dqR_prim_dx_n(i)%vf(1:sys_size))
                    @:ALLOCATE(dqR_prim_dy_n(i)%vf(1:sys_size))
                    @:ALLOCATE(dqR_prim_dz_n(i)%vf(1:sys_size))

                    do l = eqn_idx%mom%beg, eqn_idx%mom%end
                        @:ALLOCATE(dqL_prim_dx_n(i)%vf(l)%sf(1:1, 1:1, 1:1))
                        @:ALLOCATE(dqL_prim_dy_n(i)%vf(l)%sf(1:1, 1:1, 1:1))
                        @:ALLOCATE(dqL_prim_dz_n(i)%vf(l)%sf(1:1, 1:1, 1:1))
                        @:ALLOCATE(dqR_prim_dx_n(i)%vf(l)%sf(1:1, 1:1, 1:1))
                        @:ALLOCATE(dqR_prim_dy_n(i)%vf(l)%sf(1:1, 1:1, 1:1))
                        @:ALLOCATE(dqR_prim_dz_n(i)%vf(l)%sf(1:1, 1:1, 1:1))
                    end do
                    @:ACC_SETUP_VFs(dqL_prim_dx_n(i), dqL_prim_dy_n(i), dqL_prim_dz_n(i))
                    @:ACC_SETUP_VFs(dqR_prim_dx_n(i), dqR_prim_dy_n(i), dqR_prim_dz_n(i))
                end do
            end if

            ! The cylindrical axis source reads tau_Re_vf(mom%beg:E), so conduction needs it too,
            ! but without the viscous gradient fields below.
            if (viscous .or. heat_conduction) then
                @:ALLOCATE(tau_Re_vf(1:sys_size))
                do i = 1, num_dims
                    @:ALLOCATE(tau_Re_vf(eqn_idx%cont%end + i)%sf(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, &
                               & idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end))
                    @:ACC_SETUP_SFs(tau_Re_vf(eqn_idx%cont%end + i))
                end do
                @:ALLOCATE(tau_Re_vf(eqn_idx%E)%sf(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, &
                           & idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end))
                @:ACC_SETUP_SFs(tau_Re_vf(eqn_idx%E))
            end if

            if (viscous) then
                @:ALLOCATE(dq_prim_dx_qp(1)%vf(1:sys_size))
                @:ALLOCATE(dq_prim_dy_qp(1)%vf(1:sys_size))
                @:ALLOCATE(dq_prim_dz_qp(1)%vf(1:sys_size))

                do l = eqn_idx%mom%beg, eqn_idx%mom%end
                    @:ALLOCATE(dq_prim_dx_qp(1)%vf(l)%sf(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, &
                               & idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end))
                end do

                @:ACC_SETUP_VFs(dq_prim_dx_qp(1))

                if (n > 0) then
                    do l = eqn_idx%mom%beg, eqn_idx%mom%end
                        @:ALLOCATE(dq_prim_dy_qp(1)%vf(l)%sf(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, &
                                   & idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end))
                    end do

                    @:ACC_SETUP_VFs(dq_prim_dy_qp(1))

                    if (p > 0) then
                        do l = eqn_idx%mom%beg, eqn_idx%mom%end
                            @:ALLOCATE(dq_prim_dz_qp(1)%vf(l)%sf(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, &
                                       & idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end))
                        end do
                        @:ACC_SETUP_VFs(dq_prim_dz_qp(1))
                    end if
                end if

                do i = 1, num_dims
                    @:ALLOCATE(dqL_prim_dx_n(i)%vf(1:sys_size))
                    @:ALLOCATE(dqL_prim_dy_n(i)%vf(1:sys_size))
                    @:ALLOCATE(dqL_prim_dz_n(i)%vf(1:sys_size))
                    @:ALLOCATE(dqR_prim_dx_n(i)%vf(1:sys_size))
                    @:ALLOCATE(dqR_prim_dy_n(i)%vf(1:sys_size))
                    @:ALLOCATE(dqR_prim_dz_n(i)%vf(1:sys_size))
                end do

                do i = 1, num_dims
                    do l = eqn_idx%mom%beg, eqn_idx%mom%end
                        @:ALLOCATE(dqL_prim_dx_n(i)%vf(l)%sf(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, &
                                   & idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end))
                        @:ALLOCATE(dqR_prim_dx_n(i)%vf(l)%sf(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, &
                                   & idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end))
                    end do

                    if (n > 0) then
                        do l = eqn_idx%mom%beg, eqn_idx%mom%end
                            @:ALLOCATE(dqL_prim_dy_n(i)%vf(l)%sf(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, &
                                       & idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end))
                            @:ALLOCATE(dqR_prim_dy_n(i)%vf(l)%sf(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, &
                                       & idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end))
                        end do
                    end if

                    if (p > 0) then
                        do l = eqn_idx%mom%beg, eqn_idx%mom%end
                            @:ALLOCATE(dqL_prim_dz_n(i)%vf(l)%sf(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, &
                                       & idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end))
                            @:ALLOCATE(dqR_prim_dz_n(i)%vf(l)%sf(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, &
                                       & idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end))
                        end do
                    end if

                    @:ACC_SETUP_VFs(dqL_prim_dx_n(i), dqL_prim_dy_n(i), dqL_prim_dz_n(i))
                    @:ACC_SETUP_VFs(dqR_prim_dx_n(i), dqR_prim_dy_n(i), dqR_prim_dz_n(i))
                end do

                if (weno_Re_flux) then
                    @:ALLOCATE(dqL_rs_vf(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, &
                               & idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end, eqn_idx%mom%beg:eqn_idx%mom%end))
                    @:ALLOCATE(dqR_rs_vf(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, &
                               & idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end, eqn_idx%mom%beg:eqn_idx%mom%end))
                end if
            else
                @:ALLOCATE(dq_prim_dx_qp(1)%vf(1:sys_size))
                @:ALLOCATE(dq_prim_dy_qp(1)%vf(1:sys_size))
                @:ALLOCATE(dq_prim_dz_qp(1)%vf(1:sys_size))

                do l = eqn_idx%mom%beg, eqn_idx%mom%end
                    @:ALLOCATE(dq_prim_dx_qp(1)%vf(l)%sf(0, 0, 0))
                    @:ACC_SETUP_VFs(dq_prim_dx_qp(1))
                    if (n > 0) then
                        @:ALLOCATE(dq_prim_dy_qp(1)%vf(l)%sf(0, 0, 0))
                        @:ACC_SETUP_VFs(dq_prim_dy_qp(1))
                        if (p > 0) then
                            @:ALLOCATE(dq_prim_dz_qp(1)%vf(l)%sf(0, 0, 0))
                            @:ACC_SETUP_VFs(dq_prim_dz_qp(1))
                        end if
                    end if
                end do
            end if
        end if

        if (qbmm) then
            @:ALLOCATE(mom_sp(1:nmomsp), mom_3d(0:2, 0:2, nb))

            do i = 0, 2
                do j = 0, 2
                    do k = 1, nb
                        @:ALLOCATE(mom_3d(i, j, k)%sf(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, &
                                   & idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end))
                        @:ACC_SETUP_SFs(mom_3d(i, j, k))
                    end do
                end do
            end do

            do i = 1, nmomsp
                @:ALLOCATE(mom_sp(i)%sf(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, &
                           & idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end))
                @:ACC_SETUP_SFs(mom_sp(i))
            end do
        end if

        if (mpp_lim .and. bubbles_euler) then
            @:ALLOCATE(alf_sum%sf(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, &
                       & idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end))
        end if
        if (use_nc_iface_vel) then
            @:ALLOCATE(nc_iface_vel_n(1:num_dims))
            do i = 1, num_dims
                @:ALLOCATE(nc_iface_vel_n(i)%vf(1:num_dims))
                do l = 1, num_dims
                    @:ALLOCATE(nc_iface_vel_n(i)%vf(l)%sf( idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, &
                               & idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end))
                end do
            end do
            if (num_dims == 2) then
                @:ACC_SETUP_VFs(nc_iface_vel_n(1), nc_iface_vel_n(2))
            else if (num_dims == 3) then
                @:ACC_SETUP_VFs(nc_iface_vel_n(1), nc_iface_vel_n(2), nc_iface_vel_n(3))
            else
                @:ACC_SETUP_VFs(nc_iface_vel_n(1))
            end if
            if (hypo_nc_mode == hypo_nc_mode_dual_pass) then
                @:ALLOCATE(nc_iface_vel_hatR_n(1:num_dims))
                do i = 1, num_dims
                    @:ALLOCATE(nc_iface_vel_hatR_n(i)%vf(1:num_dims))
                    do l = 1, num_dims
                        @:ALLOCATE(nc_iface_vel_hatR_n(i)%vf(l)%sf( idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, &
                                   & idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end))
                    end do
                end do
                if (num_dims == 2) then
                    @:ACC_SETUP_VFs(nc_iface_vel_hatR_n(1), nc_iface_vel_hatR_n(2))
                else if (num_dims == 3) then
                    @:ACC_SETUP_VFs(nc_iface_vel_hatR_n(1), nc_iface_vel_hatR_n(2), nc_iface_vel_hatR_n(3))
                else
                    @:ACC_SETUP_VFs(nc_iface_vel_hatR_n(1))
                end if
            end if
        end if

        if (alt_soundspeed) then
            @:ALLOCATE(blkmod1(0:m_alloc, 0:n_alloc, 0:p_alloc), blkmod2(0:m_alloc, 0:n_alloc, 0:p_alloc), &
                       & alpha1(0:m_alloc, 0:n_alloc, 0:p_alloc), alpha2(0:m_alloc, 0:n_alloc, 0:p_alloc), Kterm(0:m_alloc, 0:n_alloc, 0:p_alloc))
        end if

        if (hypo_nc_mode == hypo_nc_mode_dual_pass) then
            @:ALLOCATE(rhs_hatL_vf(1:sys_size))
            @:ALLOCATE(rhs_hatR_vf(1:sys_size))
            @:PREFER_GPU(rhs_hatL_vf)
            @:PREFER_GPU(rhs_hatR_vf)

            do i = 1, sys_size
                @:ALLOCATE(rhs_hatL_vf(i)%sf(0:m, 0:n, 0:p))
                @:ALLOCATE(rhs_hatR_vf(i)%sf(0:m, 0:n, 0:p))
                @:ACC_SETUP_SFs(rhs_hatL_vf(i))
                @:ACC_SETUP_SFs(rhs_hatR_vf(i))
            end do
        end if

        ! Spatial body force source arrays - sized to include ghost cells so the
        ! same indexing as q_*_vf is valid; iteration is restricted to interior
        ! cells via the `bounds` argument in m_body_forces. Only allocated when the
        ! feature is active (the write/read sites are likewise guarded).
        if (bf_spatial_support) then
            if (n > 0) then
                if (p > 0) then
                    @:ALLOCATE(spbf_source_x(-buff_size:buff_size + m_alloc, -buff_size:buff_size + n_alloc, &
                               & -buff_size:buff_size + p_alloc))
                    @:ALLOCATE(spbf_source_y(-buff_size:buff_size + m_alloc, -buff_size:buff_size + n_alloc, &
                               & -buff_size:buff_size + p_alloc))
                else
                    @:ALLOCATE(spbf_source_x(-buff_size:buff_size + m_alloc, -buff_size:buff_size + n_alloc, 0:0))
                    @:ALLOCATE(spbf_source_y(-buff_size:buff_size + m_alloc, -buff_size:buff_size + n_alloc, 0:0))
                end if
            else
                @:ALLOCATE(spbf_source_x(-buff_size:buff_size + m_alloc, 0:0, 0:0))
                @:ALLOCATE(spbf_source_y(-buff_size:buff_size + m_alloc, 0:0, 0:0))
            end if
            @:PREFER_GPU(spbf_source_x)
            @:PREFER_GPU(spbf_source_y)

            spbf_source_x = 0._wp
            spbf_source_y = 0._wp
            $:GPU_UPDATE(device='[spbf_source_x, spbf_source_y]')
        end if

    end subroutine s_initialize_rhs_module

    !> Select the q_cons_qp components the per-RHS copy fills: only those q_prim_qp aliases need it (ghost layers); otherwise the
    !! conversion reads q_cons_vf directly.
    impure subroutine s_initialize_cons_copy

        integer :: l
        logical :: sel(sys_size)

        cons_copy_all = qbmm .or. acoustic_source .or. bubbles_euler .or. euler_lagrange .or. chemistry .or. reactive_burn &
            & .or. cont_damage
        sel = [(cons_copy_all .or. associated(q_prim_qp%vf(l)%sf, q_cons_qp%vf(l)%sf), l=1, sys_size)]
        @:ALLOCATE(cons_copy_idx(1:count(sel)))
        cons_copy_idx = pack([(l, l=1, sys_size)], sel)
        $:GPU_UPDATE(device='[cons_copy_idx]')

    end subroutine s_initialize_cons_copy

    !> Compute the right-hand side of the semi-discrete governing equations for a single time stage
    impure subroutine s_compute_rhs(q_cons_vf, q_T_sf, q_prim_vf, bc_type, rhs_vf, pb_in, rhs_pb, mv_in, rhs_mv, t_step, stage)

        type(scalar_field), dimension(sys_size), intent(inout)                                     :: q_cons_vf
        type(scalar_field), intent(inout)                                                          :: q_T_sf
        type(scalar_field), dimension(sys_size), intent(inout)                                     :: q_prim_vf
        type(integer_field), dimension(1:num_dims,1:2), intent(in)                                 :: bc_type
        type(scalar_field), dimension(sys_size), intent(inout)                                     :: rhs_vf
        real(stp), dimension(idwbuff(1)%beg:,idwbuff(2)%beg:,idwbuff(3)%beg:,1:,1:), intent(inout) :: pb_in

        ! rhs_pb and rhs_mv are kept as wp: declaring them stp (like pb_in/mv_in) currently fails to compile
        real(wp), dimension(idwbuff(1)%beg:,idwbuff(2)%beg:,idwbuff(3)%beg:,1:,1:), intent(inout) :: rhs_pb
        real(stp), dimension(idwbuff(1)%beg:,idwbuff(2)%beg:,idwbuff(3)%beg:,1:,1:), intent(inout) :: mv_in
        real(wp), dimension(idwbuff(1)%beg:,idwbuff(2)%beg:,idwbuff(3)%beg:,1:,1:), intent(inout) :: rhs_mv
        integer, intent(in) :: t_step
        integer, intent(in) :: stage
        integer :: id
        integer(kind=8) :: i, j, k, l, q  !< Generic loop iterators
        integer :: n_copy
        integer :: copy_beg, copy_end     !< q_prim_vf components refreshed from q_prim_qp

        ! RHS: halo exchange -> reconstruct -> Riemann solve -> flux difference -> source terms

        ! AMR: during the fine advance (amr_in_fine_advance) the grid globals (m/n/p, idwint/idwbuff, x_cb..dz) are swapped to a
        ! block's values. Code reading module-level state precomputed on the coarse grid must guard on .not. amr_in_fine_advance or
        ! read refreshed state (see cv_int below and the swap contract in m_amr_state).

        call nvtxStartRange("COMPUTE-RHS")

        rhs_marks => ib_markers
        if (amr_in_fine_advance) rhs_marks => ib_markers_fine
        cv_int = idwint
        if (amr_cons_ghosts_valid) then  ! the cons halo fills only the rank-boundary faces
            #:for D, X in [(1, 'x'), (2, 'y'), (3, 'z')]
                if (bc_${X}$%beg >= 0) cv_int(${D}$)%beg = idwbuff(${D}$)%beg
                if (bc_${X}$%end >= 0) cv_int(${D}$)%end = idwbuff(${D}$)%end
            #:endfor
        end if
        ! refreshed every call: the AMR fine advance swaps idwint, and CCE OpenACC reads the convert bounds from this device copy
        $:GPU_UPDATE(device='[cv_int]')

        if (.not. igr) then
            ! Association/Population of Working Variables
            n_copy = size(cons_copy_idx)
            $:GPU_PARALLEL_LOOP(private='[i, j, k, l, q]', collapse=3)
            do l = idwbuff(3)%beg, idwbuff(3)%end
                do k = idwbuff(2)%beg, idwbuff(2)%end
                    do j = idwbuff(1)%beg, idwbuff(1)%end
                        $:GPU_LOOP(parallelism='[seq]')
                        do q = 1, n_copy
                            i = cons_copy_idx(q)
                            q_cons_qp%vf(i)%sf(j, k, l) = q_cons_vf(i)%sf(j, k, l)
                        end do
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()

            ! Converting Conservative to Primitive Variables

            if (mpp_lim .and. bubbles_euler) then
                $:GPU_PARALLEL_LOOP(private='[j, k, l]', collapse=3)
                do l = idwbuff(3)%beg, idwbuff(3)%end
                    do k = idwbuff(2)%beg, idwbuff(2)%end
                        do j = idwbuff(1)%beg, idwbuff(1)%end
                            alf_sum%sf(j, k, l) = 0._wp
                            $:GPU_LOOP(parallelism='[seq]')
                            do i = eqn_idx%adv%beg, eqn_idx%adv%end - 1
                                alf_sum%sf(j, k, l) = alf_sum%sf(j, k, l) + q_cons_qp%vf(i)%sf(j, k, l)
                            end do
                            ! Zero only in ghost cells not yet filled before the first step; they are refilled below
                            if (alf_sum%sf(j, k, l) > 0._wp) then
                                $:GPU_LOOP(parallelism='[seq]')
                                do i = eqn_idx%adv%beg, eqn_idx%adv%end - 1
                                    q_cons_qp%vf(i)%sf(j, k, l) = q_cons_qp%vf(i)%sf(j, k, &
                                                 & l)*(1._wp - q_cons_qp%vf(eqn_idx%alf)%sf(j, k, l))/alf_sum%sf(j, k, l)
                                end do
                            end if
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if
        end if

        if (igr) then
            call nvtxStartRange("RHS-COMMUNICATION")
            call s_populate_variables_buffers(bc_type, q_cons_vf, pb_in, mv_in, q_T_sf)
            call nvtxEndRange
        end if
        if (.not. igr) then
            call nvtxStartRange("RHS-CONVERT")
            if (cons_copy_all) then
                call s_convert_conservative_to_primitive_variables(q_cons_qp%vf, q_T_sf, q_prim_qp%vf, cv_int)
            else
                call s_convert_conservative_to_primitive_variables(q_cons_vf, q_T_sf, q_prim_qp%vf, cv_int)
            end if
            call nvtxEndRange
            if (ib .and. chemistry .and. chem_params%diffusion) call s_ibm_conduction_temperature(q_T_sf, .true.)

            call nvtxStartRange("RHS-COMMUNICATION")
            call s_populate_variables_buffers(bc_type, q_prim_qp%vf, pb_in, mv_in, q_T_sf, skip_mpi=amr_cons_ghosts_valid)
            call nvtxEndRange
            if (ib_flux_wall) call s_ib_flux_wall_prepare(q_prim_qp%vf)
        end if

        if (cfl_dt) then
            if (mytime >= t_stop) return
        else
            if (t_step == t_step_stop) return
        end if

        ! needs cons_copy_all
        if (qbmm) call s_mom_inv(q_cons_qp%vf, q_prim_qp%vf, mom_sp, mom_3d, pb_in, rhs_pb, mv_in, rhs_mv, idwbuff(1), &
            & idwbuff(2), idwbuff(3))

        if ((viscous .and. .not. igr)) then
            call nvtxStartRange("RHS-VISCOUS")
            call s_get_viscous(qL_rs_vf, dqL_prim_dx_n, dqL_prim_dy_n, dqL_prim_dz_n, qL_prim, qR_rs_vf, dqR_prim_dx_n, &
                               & dqR_prim_dy_n, dqR_prim_dz_n, qR_prim, q_prim_qp, dq_prim_dx_qp, dq_prim_dy_qp, dq_prim_dz_qp, &
                               & idwbuff(1), idwbuff(2), idwbuff(3))
            call nvtxEndRange
        end if

        if (surface_tension) then
            call nvtxStartRange("RHS-SURFACE-TENSION")
            call s_get_capillary(q_prim_qp%vf, bc_type)
            call nvtxEndRange
        end if

        if (int_comp == int_comp_mthinc .and. n > 0) then
            call nvtxStartRange("RHS-COMPRESSION-NORMALS")
            call s_compute_mthinc_normals(q_prim_qp%vf)
            call nvtxEndRange
        end if

        if (hypo_nc_mode /= hypo_nc_mode_dual_pass) then
            do id = 1, num_dims
                if (igr) then
                    if (id == 1) then
                        $:GPU_PARALLEL_LOOP(private='[i, j, k, l]', collapse=4)
                        do l = -1, p + 1
                            do k = -1, n + 1
                                do j = -1, m + 1
                                    do i = 1, sys_size
                                        rhs_vf(i)%sf(j, k, l) = 0._stp
                                    end do
                                end do
                            end do
                        end do
                        $:END_GPU_PARALLEL_LOOP()
                    end if

                    call nvtxStartRange("IGR_RIEMANN")
                    call s_igr_riemann_solver(q_cons_vf, rhs_vf, id)
                    call nvtxEndRange

                    if (id == 1) then
                        call nvtxStartRange("IGR_Jacobi")
                        call s_igr_iterative_solve(q_cons_vf, bc_type, t_step)
                        call nvtxEndRange

                        call nvtxStartRange("IGR_SIGMA")
                        call s_igr_sigma_x(q_cons_vf, rhs_vf)
                        call nvtxEndRange
                    end if
                end if
                if (.not. igr) then
                    call s_reconstruct_riemann_states(id)

                    if (proj_method) then
                        call s_projection_rhs(id, qR_rs_vf, qL_rs_vf, q_prim_qp%vf, rhs_vf, bc_type)
                        if (viscous .or. surface_tension .or. heat_conduction) call s_projection_source_rhs(id, q_T_sf, rhs_vf)
                        if (ib) then
                            call s_projection_body_flux(id, q_prim_qp%vf)
                            call s_accumulate_ib_face_fluxes(id, stage, q_cons_vf, q_prim_qp%vf, rhs_marks)
                        end if
                        cycle
                    end if

                    call s_compute_directional_rhs(id, rhs_vf, .false.)

                    ! RHS additions for hypoelasticity
                    if (hypo_nc_mode == hypo_nc_mode_finite_diff) then
                        call nvtxStartRange("RHS-HYPOELASTICITY-FD-PER-SWEEP")
                        call s_compute_hypoelastic_rhs_finite_diff_per_sweep(id, q_prim_qp%vf, rhs_vf)
                        call nvtxEndRange
                    end if

                    ! RHS for chemistry species diffusion (face fluxes into flux_src_rs_vf); runs before the AMR capture so
                    ! refluxing sees the total advection+diffusion flux
                    if (chemistry .and. chem_params%diffusion) then
                        call nvtxStartRange("RHS-CHEM-DIFFUSION")
                        if (id == 2 .and. viscous) call s_split_axis_flux(-1._wp)
                        call s_compute_chemistry_diffusion_flux(id, q_prim_qp%vf, flux_src_rs_vf, irx, iry, irz, q_T_sf, &
                                                                & rhs_marks, ib_wall_src(ibw_a), merge(merge(2, 1, ib_flux_wall), &
                                                                & 0, ib))
                        if (id == 2 .and. viscous) call s_split_axis_flux(1._wp)
                        call nvtxEndRange
                    end if

                    ! RHS for Fourier heat conduction
                    if (heat_conduction) then
                        call nvtxStartRange("RHS-CONDUCTION")
                        call s_compute_conduction_source_flux(id, q_prim_qp%vf, q_T_sf, irx, iry, irz)
                        call nvtxEndRange
                    end if

                    ! AMR refluxing: record the c/f boundary-face fluxes as assembled above (after s_cbc and all flux_src
                    ! contributions), before the next direction's sweep overwrites the shared flux_rs_vf
                    if (amr) call s_amr_capture_boundary_flux(id, stage)

                    ! Viscous stress contribution to RHS
                    if (viscous .or. surface_tension .or. chem_params%diffusion .or. heat_conduction) then
                        call nvtxStartRange("RHS-ADD-PHYSICS")
                        call s_compute_additional_physics_rhs(id, q_prim_qp%vf, q_T_sf, rhs_vf, dq_prim_dx_qp(1)%vf, &
                                                              & dq_prim_dy_qp(1)%vf, dq_prim_dz_qp(1)%vf)
                        call nvtxEndRange
                    end if

                    ! Momentum (IB forces) and energy/mass (thermal_bc = 3, ib_heat_wrt) the fluid exchanges with each IB through
                    ! this direction's faces, on every AMR level with that level's markers.
                    call s_accumulate_ib_face_fluxes(id, stage, q_cons_vf, q_prim_qp%vf, rhs_marks)
                    ! inj_tau: the injection ports' mass flow through this direction's faces
                    if (inj_ctl) call s_accumulate_inj_port_flow(id, stage)

                    ! Bubble dynamics source terms
                    if (bubbles_euler) then
                        call nvtxStartRange("RHS-BUBBLES-COMPUTE")
                        call s_compute_bubbles_EE_rhs(id, q_prim_qp%vf, divu)
                        call nvtxEndRange
                    end if

                    ! RHS additions for qbmm bubbles
                    if (qbmm) then
                        call nvtxStartRange("RHS-QBMM")
                        ! needs cons_copy_all
                        call s_compute_qbmm_rhs(id, q_cons_qp%vf, q_prim_qp%vf, rhs_vf, pb_in, rhs_pb)
                        call nvtxEndRange
                    end if
                    ! END: Additional physics and source terms

                    if (hyper_cleaning) then
                        $:GPU_PARALLEL_LOOP(private='[j, k, l]', collapse=3)
                        do l = 0, p
                            do k = 0, n
                                do j = 0, m
                                    rhs_vf(eqn_idx%psi)%sf(j, k, l) = rhs_vf(eqn_idx%psi)%sf(j, k, &
                                           & l) - q_prim_qp%vf(eqn_idx%psi)%sf(j, k, l)/hyper_cleaning_tau
                                end do
                            end do
                        end do
                        $:END_GPU_PARALLEL_LOOP()
                    end if

                    ! END: Additional physics and source terms
                end if
            end do
        else
            ! Fused dual-pass HLLD: per direction, the Riemann states are reconstructed once and ONE fused solve computes both
            ! anchored flux sets (hat_L into flux_n/nc_iface_vel_n through the solver's own finalize; hat_R into the flux_hatR_rs*
            ! buffers). The hat_L partial RHS is assembled first; the hat_R set is then finalized into the same (already consumed)
            ! flux field arrays and assembled. The full RHS is the sum of the two anchored partial RHS's; the axisymmetric
            ! cylindrical completion for the volume fractions and stresses is applied once on the summed RHS, using the cell's own
            ! two anchored radial face traces (hat_L outer face, hat_R inner face).
            do id = 1, num_dims
                call s_reconstruct_riemann_states(id)
                call s_compute_directional_rhs(id, rhs_hatL_vf, .true.)
                call nvtxStartRange("RHS-RIEMANN-FINALIZE-HATR")
                call s_finalize_riemann_solver_hatR(flux_n(id)%vf, flux_gsrc_n(id)%vf, id)
                if (use_nc_iface_vel) then
                    call s_finalize_nc_iface_vel_hatR(nc_iface_vel_hatR_n(id)%vf, id)
                end if
                call nvtxEndRange
                call nvtxStartRange("RHS-ADVECTION-SRC")
                call s_compute_advection_source_term(id, rhs_hatR_vf, q_cons_qp, q_prim_qp, .false.)
                call nvtxEndRange
                ! flux_rs_vf holds the hat_L set and flux_hatR_rs_vf the hat_R set, each the RHS's at its own faces
                call s_accumulate_ib_face_fluxes(id, stage, q_cons_vf, q_prim_qp%vf, rhs_marks)
            end do

            $:GPU_PARALLEL_LOOP(private='[i, j, k, l]', collapse=4)
            do i = 1, sys_size
                do l = 0, p
                    do k = 0, n
                        do j = 0, m
                            rhs_vf(i)%sf(j, k, l) = rhs_hatL_vf(i)%sf(j, k, l) + rhs_hatR_vf(i)%sf(j, k, l)
                        end do
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()

            if (grid_geometry == 2) then
                call nvtxStartRange("RHS-HYPOELASTICITY-AXISYM-HLLD")
                call s_compute_hypoelastic_rhs_axisym_geom_dual_pass(q_prim_qp%vf, rhs_vf, nc_iface_vel_n(2)%vf, &
                    & nc_iface_vel_hatR_n(2)%vf)
                call nvtxEndRange
            end if
        end if
        ! END: Dimensional Splitting Loop

        if (viscous .and. bodyForces .and. .not. igr) call s_remove_mts_dissipation(q_prim_qp%vf, q_T_sf, rhs_vf, &
            & dq_prim_dx_qp(1)%vf, dq_prim_dy_qp(1)%vf, dq_prim_dz_qp(1)%vf, rhs_marks)

        ! RHS additions for hypoelasticity (interface-consistent path, after all sweeps)
        if (hypo_nc_mode == hypo_nc_mode_interface) then
            call nvtxStartRange("RHS-HYPOELASTICITY-IFACE")
            call s_compute_hypoelastic_rhs_iface(q_prim_qp%vf, rhs_vf, nc_iface_vel_n)
            call nvtxEndRange
        end if
        if (ib) call s_zero_rhs_at_body(rhs_marks, rhs_vf)

        ! Additional Physics and Source Terms Additions for acoustic_source
        if (acoustic_source) then
            call nvtxStartRange("RHS-ACOUSTIC-SRC")
            ! needs cons_copy_all
            call s_acoustic_src_calculations(q_cons_qp%vf(1:sys_size), q_prim_qp%vf(1:sys_size), rhs_vf)
            call nvtxEndRange
        end if

        ! Add bubbles source term
        if (bubbles_euler .and. (.not. adap_dt) .and. (.not. qbmm)) then
            call nvtxStartRange("RHS-BUBBLES-SRC")
            ! needs cons_copy_all
            call s_compute_bubble_EE_source(q_cons_qp%vf(1:sys_size), q_prim_qp%vf(1:sys_size), rhs_vf, divu)
            call nvtxEndRange
        end if

        ! ptil is a probe-output diagnostic only, so evaluate it only when probes are on.
        ! This sits outside the source-term branch above so that the qbmm and adap_dt
        ! paths, which skip that branch, still get a filled ptil. The probes read level 0's ptil.
        if (bubbles_euler .and. probe_wrt .and. .not. amr_in_fine_advance) then
            ! needs cons_copy_all
            call s_compute_ptilde(q_cons_qp%vf(1:sys_size), q_prim_qp%vf(1:sys_size))
        end if

        ! Lagrangian bubbles: each frame (level 0, or a block whose footprint the cloud reaches) advances the bubbles it owns
        if (bubbles_lagrange .and. f_lag_frame_on()) then
            call s_bubbles_EL_rhs_frame(.true.)
            if (.not. adap_dt) then
                call nvtxStartRange("RHS-EL-BUBBLES-DYN")
                call s_compute_bubble_EL_dynamics(q_prim_qp%vf(1:sys_size), bc_type)
                call nvtxEndRange
            end if

            if (lag_params%coupling == coupling_two_way) then
                call nvtxStartRange("RHS-EL-BUBBLES-SRC")
                ! needs cons_copy_all
                call s_compute_bubbles_EL_source(q_cons_qp%vf(1:sys_size), q_prim_qp%vf(1:sys_size), rhs_vf)
                call nvtxEndRange
            end if
            call s_bubbles_EL_rhs_frame(.false.)
        end if

        ! The face fluxes are formed: the ghosts' own temperatures back for the reaction source and the split chemistry (the set
        ! call is inside the .not. igr conversion above, and ib is not supported with igr)
        if (ib .and. chemistry .and. chem_params%diffusion .and. .not. igr) call s_ibm_conduction_temperature(q_T_sf, .false.)

        ! Lagrangian particles: as the bubbles
        if (particles_lagrange .and. f_lag_frame_on()) then
            call s_particles_EL_rhs_frame(.true.)
            call nvtxStartRange("RHS-EL-PARTICLES-DYN")
            call s_compute_particles_EL_dynamics(q_prim_qp%vf(1:sys_size), bc_type, stage)
            call nvtxEndRange

            if (particle_params%coupling /= coupling_one_way) then  ! two-way or four-way
                call nvtxStartRange("RHS-EL-PARTICLES-SRC")
                ! needs cons_copy_all
                call s_compute_particles_EL_source(q_cons_qp%vf(1:sys_size), q_prim_qp%vf(1:sys_size), rhs_vf)
                call nvtxEndRange
            end if
            call s_particles_EL_rhs_frame(.false.)
        end if

        ! When reaction_substeps > 0 the reaction source is integrated by operator splitting
        ! after the flow update (s_chemistry_reaction_substep), not added to the flow RHS here.
        if (chemistry .and. chem_params%reactions .and. chem_params%reaction_substeps == 0) then
            call nvtxStartRange("RHS-CHEM-REACTIONS")
            ! needs cons_copy_all
            call s_compute_chemistry_reaction_flux(rhs_vf, q_cons_qp%vf, q_T_sf, q_prim_qp%vf, idwint, run_time_info)
            call nvtxEndRange
        end if

        ! With rburn%substeps > 0 the burn is integrated by operator splitting after the flow
        ! update (s_reactive_burn_substep), not added to the flow RHS here.
        if (reactive_burn .and. rburn%substeps == 0) then
            call nvtxStartRange("RHS-REACTIVE-BURN")
            ! needs cons_copy_all
            call s_compute_reactive_burn(rhs_vf, q_cons_qp%vf, q_prim_qp%vf, idwint)
            call nvtxEndRange
        end if

        ! needs cons_copy_all
        if (cont_damage) call s_compute_damage_state(q_cons_qp%vf, q_prim_qp%vf, rhs_vf)

        ! END: Additional physics and source terms

        ! q_prim_vf is copied out only for its readers: probes, IB, Lagrangian bubbles, synthetic turbulence (m_time_steppers) every
        ! stage, run_time_info after the first; psi is always copied since hyper_cleaning reads the previous stage's copy
        copy_beg = 1
        copy_end = sys_size
        if (.not. (probe_wrt .or. ib .or. euler_lagrange .or. synthetic_turbulence .or. (run_time_info .and. stage == 1))) then
            copy_beg = merge(eqn_idx%psi, 1, hyper_cleaning)
            copy_end = merge(eqn_idx%psi, 0, hyper_cleaning)
        end if
        if (.not. igr) then
            $:GPU_PARALLEL_LOOP(private='[i, j, k, l]', collapse=4)
            do i = copy_beg, copy_end
                do l = idwbuff(3)%beg, idwbuff(3)%end
                    do k = idwbuff(2)%beg, idwbuff(2)%end
                        do j = idwbuff(1)%beg, idwbuff(1)%end
                            q_prim_vf(i)%sf(j, k, l) = q_prim_qp%vf(i)%sf(j, k, l)
                        end do
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
        end if

        call nvtxEndRange

    end subroutine s_compute_rhs

    !> Moves the r-theta velocity of a 3D cylindrical primitive field to (to_cart) or back from the form the azimuthal sweep
    !! reconstructs: each ring's azimuthal mean of (u_r, u_theta) is set aside in cyl_vel_mean, and the remainder is held in
    !! Cartesian components, (u_Y, u_Z) = (u_r sin + u_theta cos, u_r cos - u_theta sin) at the cell's theta (a map that is its own
    !! inverse). An axisymmetric flow is all mean and a uniform flow across the axis is a constant remainder, so the reconstruction
    !! is exact for both.
    subroutine s_cyl_swap_velocity_basis(v_vf, to_cart)

        type(scalar_field), dimension(sys_size), intent(inout) :: v_vf
        logical, intent(in)                                    :: to_cart
        integer                                                :: j, k, l
        real(wp)                                               :: a, b, sn, cs, sum_r, sum_t

        if (to_cart) then
            $:GPU_PARALLEL_LOOP(collapse=2, private='[j, k, l, sum_r, sum_t]')
            do k = idwbuff(2)%beg, idwbuff(2)%end
                do j = idwbuff(1)%beg, idwbuff(1)%end
                    sum_r = 0._wp; sum_t = 0._wp
                    $:GPU_LOOP(parallelism='[seq]')
                    do l = 0, p
                        sum_r = sum_r + v_vf(eqn_idx%mom%beg + 1)%sf(j, k, l)
                        sum_t = sum_t + v_vf(eqn_idx%mom%end)%sf(j, k, l)
                    end do
                    cyl_vel_mean(j, k, 1) = sum_r/real(p + 1, wp)
                    cyl_vel_mean(j, k, 2) = sum_t/real(p + 1, wp)
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
        end if

        $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, a, b, sn, cs]')
        do l = idwbuff(3)%beg, idwbuff(3)%end
            do k = idwbuff(2)%beg, idwbuff(2)%end
                do j = idwbuff(1)%beg, idwbuff(1)%end
                    sn = sin(z_cc(l)); cs = cos(z_cc(l))
                    a = v_vf(eqn_idx%mom%beg + 1)%sf(j, k, l); b = v_vf(eqn_idx%mom%end)%sf(j, k, l)
                    if (to_cart) then
                        a = a - cyl_vel_mean(j, k, 1); b = b - cyl_vel_mean(j, k, 2)
                        v_vf(eqn_idx%mom%beg + 1)%sf(j, k, l) = a*sn + b*cs
                        v_vf(eqn_idx%mom%end)%sf(j, k, l) = a*cs - b*sn
                    else
                        v_vf(eqn_idx%mom%beg + 1)%sf(j, k, l) = a*sn + b*cs + cyl_vel_mean(j, k, 1)
                        v_vf(eqn_idx%mom%end)%sf(j, k, l) = a*cs - b*sn + cyl_vel_mean(j, k, 2)
                    end if
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_cyl_swap_velocity_basis

    !> Turns the azimuthal face states' velocity back to (u_r, u_theta) at the face's theta and restores the ring mean: the left
    !! state of cell l sits at z_cb(l - 1), the right state at z_cb(l). Reads z_cb of the current frame: AMR blocks are advanced one
    !! at a time in 3D cylindrical (amr_bat_lim = 1), since a batch of stacked blocks would not carry each member's cell boundaries.
    subroutine s_cyl_face_velocity_to_polar()

        integer  :: j, k, l, lb, le, kb, ke, jb, je
        real(wp) :: a, b, sn, cs

        lb = idwbuff(3)%beg + merge(weno_polyn, muscl_polyn, recon_type == recon_type_weno)
        le = idwbuff(3)%end - merge(weno_polyn, muscl_polyn, recon_type == recon_type_weno)
        jb = idwbuff(1)%beg; je = idwbuff(1)%end; kb = idwbuff(2)%beg; ke = idwbuff(2)%end
        if (amr_in_fine_advance .and. .not. viscous) then
            jb = 0; je = m; kb = 0; ke = n
        end if

        $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, a, b, sn, cs]', copyin='[lb, le, kb, ke, jb, je]')
        do l = lb, le
            do k = kb, ke
                do j = jb, je
                    sn = sin(z_cb(l - 1)); cs = cos(z_cb(l - 1))
                    a = qL_rs_vf(j, k, l, eqn_idx%mom%beg + 1); b = qL_rs_vf(j, k, l, eqn_idx%mom%end)
                    qL_rs_vf(j, k, l, eqn_idx%mom%beg + 1) = a*sn + b*cs + cyl_vel_mean(j, k, 1)
                    qL_rs_vf(j, k, l, eqn_idx%mom%end) = a*cs - b*sn + cyl_vel_mean(j, k, 2)
                    sn = sin(z_cb(l)); cs = cos(z_cb(l))
                    a = qR_rs_vf(j, k, l, eqn_idx%mom%beg + 1); b = qR_rs_vf(j, k, l, eqn_idx%mom%end)
                    qR_rs_vf(j, k, l, eqn_idx%mom%beg + 1) = a*sn + b*cs + cyl_vel_mean(j, k, 1)
                    qR_rs_vf(j, k, l, eqn_idx%mom%end) = a*cs - b*sn + cyl_vel_mean(j, k, 2)
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_cyl_face_velocity_to_polar

    !> Reconstructs the left/right Riemann states (cell-boundary values) for one sweep direction into the module face buffers
    !! (qL/qR_rs*_vf and, for WENO-reconstructed viscous fluxes, dqL/dqR_rs*_vf). Depends only on q_prim_qp, so it runs once per
    !! sweep direction; both anchored passes of the fused dual-pass HLLD solve in that direction reuse these buffers.
    subroutine s_reconstruct_riemann_states(id)

        integer, intent(in) :: id
        integer             :: i, j, k, l  !< Generic loop iterators
        logical             :: cyl_cart    !< Azimuthal sweep of a 3D cylindrical grid

        call nvtxStartRange("RHS-RECONSTRUCTION")

        ! The (u_r, u_theta) basis turns by dtheta from one cell to the next, so the components of a uniform velocity vary as
        ! sin/cos across an azimuthal stencil and their reconstruction is not the face's velocity. The azimuthal sweep
        ! reconstructs Cartesian components in the r-theta plane instead, less each ring's mean (u_r, u_theta), and turns the
        ! face states back to the face's own basis.
        cyl_cart = grid_geometry == 3 .and. id == 3
        if (cyl_cart) call s_cyl_swap_velocity_basis(q_prim_qp%vf, .true.)

        ! The capillary stress model reconstructs the pressure at first order. The balanced-force model needs it at the order of
        ! the colour function: its flux takes p - sigma*kappa_f*c, uniform at a drop's equilibrium only if p and c are
        ! reconstructed alike.
        if (.not. surface_tension .or. csf_flux) then
            if ((.not. weno_Re_flux) .or. int_comp > 0) then
                ! Reconstruct densitiess
                iv%beg = 1; iv%end = sys_size
                ! q_prim_qp is unchanged across sweeps, so sweeps 2-3 reuse the packed input; WENO viscous fluxes repack it
                call s_reconstruct_cell_boundary_values(q_prim_qp%vf(1:sys_size), qL_rs_vf, qR_rs_vf, id, &
                                                        & packed=id > 1 .and. .not. weno_Re_flux .and. .not. cyl_cart)
            else
                iv%beg = 1; iv%end = eqn_idx%cont%end
                call s_reconstruct_cell_boundary_values(q_prim_qp%vf(iv%beg:iv%end), qL_rs_vf, qR_rs_vf, id)

                iv%beg = eqn_idx%mom%beg; iv%end = eqn_idx%mom%end; iglob = id
                $:GPU_UPDATE(device='[iv, iglob]')

                if (cyl_cart) then
                    ! The viscous module's face velocities were reconstructed in the (u_r, u_theta) basis; the inviscid flux
                    ! takes them from the azimuthal sweep's own form (see above)
                    call s_reconstruct_cell_boundary_values(q_prim_qp%vf(iv%beg:iv%end), qL_rs_vf, qR_rs_vf, id)
                else
                    $:GPU_PARALLEL_LOOP(collapse=4, private='[i, j, k, l]')
                    do i = iv%beg, iv%end
                        do l = idwbuff(3)%beg, idwbuff(3)%end
                            do k = idwbuff(2)%beg, idwbuff(2)%end
                                do j = idwbuff(1)%beg, idwbuff(1)%end
                                    qL_rs_vf(j, k, l, i) = qL_prim(iglob)%vf(i)%sf(j, k, l)
                                    qR_rs_vf(j, k, l, i) = qR_prim(iglob)%vf(i)%sf(j, k, l)
                                end do
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()
                end if

                iv%beg = eqn_idx%E; iv%end = sys_size
                call s_reconstruct_cell_boundary_values(q_prim_qp%vf(iv%beg:iv%end), qL_rs_vf, qR_rs_vf, id)
            end if
        else
            if (int_comp > 0) then
                ! THINC reads cont and adv from v_rs_ws; must reconstruct full sys_size range to populate both
                iv%beg = 1; iv%end = sys_size
                call s_reconstruct_cell_boundary_values(q_prim_qp%vf(1:sys_size), qL_rs_vf, qR_rs_vf, id)
                ! Surface tension requires first-order energy; overwrite the higher-order result from the full pass above
                iv%beg = eqn_idx%E; iv%end = eqn_idx%E
                call s_reconstruct_cell_boundary_values_first_order(q_prim_qp%vf(eqn_idx%E), qL_rs_vf, qR_rs_vf, id)
            else if ((.not. weno_Re_flux)) then
                iv%beg = 1; iv%end = eqn_idx%E - 1
                call s_reconstruct_cell_boundary_values(q_prim_qp%vf(iv%beg:iv%end), qL_rs_vf, qR_rs_vf, id)

                iv%beg = eqn_idx%E; iv%end = eqn_idx%E
                call s_reconstruct_cell_boundary_values_first_order(q_prim_qp%vf(eqn_idx%E), qL_rs_vf, qR_rs_vf, id)

                iv%beg = eqn_idx%E + 1; iv%end = sys_size
                call s_reconstruct_cell_boundary_values(q_prim_qp%vf(iv%beg:iv%end), qL_rs_vf, qR_rs_vf, id)
            else
                iv%beg = 1; iv%end = eqn_idx%cont%end
                call s_reconstruct_cell_boundary_values(q_prim_qp%vf(iv%beg:iv%end), qL_rs_vf, qR_rs_vf, id)

                iv%beg = eqn_idx%mom%beg; iv%end = eqn_idx%mom%end; iglob = id
                $:GPU_UPDATE(device='[iv, iglob]')

                if (cyl_cart) then
                    ! The viscous module's face velocities were reconstructed in the (u_r, u_theta) basis; the inviscid flux
                    ! takes them from the azimuthal sweep's own form (see above)
                    call s_reconstruct_cell_boundary_values(q_prim_qp%vf(iv%beg:iv%end), qL_rs_vf, qR_rs_vf, id)
                else
                    $:GPU_PARALLEL_LOOP(collapse=4, private='[i, j, k, l]')
                    do i = iv%beg, iv%end
                        do l = idwbuff(3)%beg, idwbuff(3)%end
                            do k = idwbuff(2)%beg, idwbuff(2)%end
                                do j = idwbuff(1)%beg, idwbuff(1)%end
                                    qL_rs_vf(j, k, l, i) = qL_prim(iglob)%vf(i)%sf(j, k, l)
                                    qR_rs_vf(j, k, l, i) = qR_prim(iglob)%vf(i)%sf(j, k, l)
                                end do
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()
                end if

                iv%beg = eqn_idx%E; iv%end = eqn_idx%E
                call s_reconstruct_cell_boundary_values_first_order(q_prim_qp%vf(eqn_idx%E), qL_rs_vf, qR_rs_vf, id)

                iv%beg = eqn_idx%E + 1; iv%end = sys_size
                call s_reconstruct_cell_boundary_values(q_prim_qp%vf(iv%beg:iv%end), qL_rs_vf, qR_rs_vf, id)
            end if
        end if

        if (amr_in_fine_advance .and. amr_bat_n > 1) call s_amr_flatten_seam_faces(q_prim_qp%vf, qL_rs_vf, qR_rs_vf, id)
        if (chemistry) call s_bound_species_faces(q_prim_qp%vf, qL_rs_vf, qR_rs_vf, id)
        if (face_bound == 1) call s_bound_face_states(q_prim_qp%vf, qL_rs_vf, qR_rs_vf, id)
        if (face_bound == 2) call s_bound_face_states_zs(q_prim_qp%vf, qL_rs_vf, qR_rs_vf, id)

        if (cyl_cart) then
            call s_cyl_swap_velocity_basis(q_prim_qp%vf, .false.)
            call s_cyl_face_velocity_to_polar()
        end if

        ! Reconstruct viscous derivatives for viscosity
        if (weno_Re_flux) then
            iv%beg = eqn_idx%mom%beg; iv%end = eqn_idx%mom%end
            call s_reconstruct_cell_boundary_values_visc_deriv(dq_prim_dx_qp(1)%vf(iv%beg:iv%end), dqL_rs_vf, dqR_rs_vf, id, &
                & dqL_prim_dx_n(id)%vf(iv%beg:iv%end), dqR_prim_dx_n(id)%vf(iv%beg:iv%end), idwbuff(1), idwbuff(2), idwbuff(3))
            if (n > 0) then
                call s_reconstruct_cell_boundary_values_visc_deriv(dq_prim_dy_qp(1)%vf(iv%beg:iv%end), dqL_rs_vf, dqR_rs_vf, id, &
                    & dqL_prim_dy_n(id)%vf(iv%beg:iv%end), dqR_prim_dy_n(id)%vf(iv%beg:iv%end), idwbuff(1), idwbuff(2), idwbuff(3))
                if (p > 0) then
                    call s_reconstruct_cell_boundary_values_visc_deriv(dq_prim_dz_qp(1)%vf(iv%beg:iv%end), dqL_rs_vf, dqR_rs_vf, &
                        & id, dqL_prim_dz_n(id)%vf(iv%beg:iv%end), dqR_prim_dz_n(id)%vf(iv%beg:iv%end), idwbuff(1), idwbuff(2), &
                        & idwbuff(3))
                end if
            end if
            if (weno_Re_flux_compact) call s_compact_normal_viscous_gradients(q_prim_qp%vf, id, &
                & dqL_prim_dx_n(id)%vf(iv%beg:iv%end), dqR_prim_dx_n(id)%vf(iv%beg:iv%end), dqL_prim_dy_n(id)%vf(iv%beg:iv%end), &
                & dqR_prim_dy_n(id)%vf(iv%beg:iv%end), dqL_prim_dz_n(id)%vf(iv%beg:iv%end), dqR_prim_dz_n(id)%vf(iv%beg:iv%end))
            if (ib_visc_compact) call s_compact_ib_viscous_gradients(q_prim_qp%vf, rhs_marks, id, &
                & dqL_prim_dx_n(id)%vf(iv%beg:iv%end), dqR_prim_dx_n(id)%vf(iv%beg:iv%end), dqL_prim_dy_n(id)%vf(iv%beg:iv%end), &
                & dqR_prim_dy_n(id)%vf(iv%beg:iv%end), dqL_prim_dz_n(id)%vf(iv%beg:iv%end), dqR_prim_dz_n(id)%vf(iv%beg:iv%end))
        end if

        if (particles_lagrange .and. f_lag_frame_on()) call s_compute_particle_gradients(qL_rs_vf, qR_rs_vf, id)

        call nvtxEndRange

    end subroutine s_reconstruct_riemann_states

    !> Batched fine advance: in the ghost band between two stacked members, stencils along the stacked dim span both members' ghosts
    !! and sweeps across it run on ghost rows, which can give unphysical faces (negative pressure). No member's interior reads those
    !! faces, so they take the cell state instead: the whole band for a transverse sweep id, all but each member's first ghost on
    !! either side for the stacked one.
    subroutine s_amr_flatten_seam_faces(q_prim_vf, vL, vR, id)

        type(scalar_field), dimension(sys_size), intent(in)                                    :: q_prim_vf
        real(wp), dimension(idwbuff(1)%beg:,idwbuff(2)%beg:,idwbuff(3)%beg:,1:), intent(inout) :: vL, vR
        integer, intent(in)                                                                    :: id
        type(int_bounds_info), dimension(3)                                                    :: b
        integer                                                                                :: i, j, k, l, r, w, lo, hi, sd

        sd = amr_bat_sd; w = amr_bat_w; b = idwbuff
        lo = amr_bat_ext(sd) + 1; hi = w - 1  ! the band, as offsets in the slab stride
        if (id == sd) then
            lo = lo + 1; hi = hi - 1
        end if
        $:GPU_PARALLEL_LOOP(collapse=4, private='[i, j, k, l, r]', copyin='[b, w, lo, hi, sd]')
        do i = 1, sys_size
            do l = b(3)%beg, b(3)%end
                do k = b(2)%beg, b(2)%end
                    do j = b(1)%beg, b(1)%end
                        r = modulo(merge(j, merge(k, l, sd == 2), sd == 1), w)
                        if (r >= lo .and. r <= hi) then
                            vL(j, k, l, i) = q_prim_vf(i)%sf(j, k, l)
                            vR(j, k, l, i) = q_prim_vf(i)%sf(j, k, l)
                        end if
                    end do
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_amr_flatten_seam_faces

    !> Computes one sweep direction's contribution to the RHS: the Riemann solve on the reconstructed cell-boundary states followed
    !! by the advection source term. For dual-pass HLLD the fused solve computes BOTH anchored flux sets in one call; this routine
    !! assembles the hat_L (is_hat_L=.true.) partial RHS, and the caller finalizes + assembles the hat_R set afterwards. is_hat_L
    !! selects which one-sided flux difference the advection source applies into rhs_vf.
    subroutine s_compute_directional_rhs(id, rhs_vf, is_hat_L)

        integer, intent(in)                                    :: id
        type(scalar_field), dimension(sys_size), intent(inout) :: rhs_vf
        logical, intent(in)                                    :: is_hat_L

        call s_set_face_bounds(id)

        if (ib) call s_body_faces_take_cell_states(rhs_marks, id)

        ! Computing Riemann Solver Flux and Source Flux
        call nvtxStartRange("RHS-RIEMANN-SOLVER")
        if (hypo_nc_mode == hypo_nc_mode_dual_pass) then
            ! Fused dual-pass: one call fills flux_n (hat_L) and flux_hatR_rs* (hat_R, finalized by s_finalize_riemann_solver_hatR)
            call s_hypo_hlld_riemann_solver(qR_rs_vf, dqR_prim_dx_n(id)%vf, dqR_prim_dy_n(id)%vf, dqR_prim_dz_n(id)%vf, &
                                            & qR_prim(id)%vf, qL_rs_vf, dqL_prim_dx_n(id)%vf, dqL_prim_dy_n(id)%vf, &
                                            & dqL_prim_dz_n(id)%vf, qL_prim(id)%vf, q_prim_qp%vf, flux_n(id)%vf, &
                                            & flux_src_n(id)%vf, flux_gsrc_n(id)%vf, id, irx, iry, irz)
        else
            call s_riemann_solver(qR_rs_vf, dqR_prim_dx_n(id)%vf, dqR_prim_dy_n(id)%vf, dqR_prim_dz_n(id)%vf, qR_prim(id)%vf, &
                                  & qL_rs_vf, dqL_prim_dx_n(id)%vf, dqL_prim_dy_n(id)%vf, dqL_prim_dz_n(id)%vf, qL_prim(id)%vf, &
                                  & q_prim_qp%vf, id, irx, iry, irz)
        end if
        call nvtxEndRange

        if (use_nc_iface_vel) then
            call s_finalize_nc_iface_vel(nc_iface_vel_n(id)%vf, id)
        end if

        ! Additional physics and source terms RHS addition for advection source
        call nvtxStartRange("RHS-ADVECTION-SRC")
        call s_compute_advection_source_term(id, rhs_vf, q_cons_qp, q_prim_qp, is_hat_L)
        call nvtxEndRange

    end subroutine s_compute_directional_rhs

    !> Face index ranges of sweep direction id: one extra face on the low side of that direction
    subroutine s_set_face_bounds(id)

        integer, intent(in) :: id

        irx%beg = merge(-1, 0, id == 1)
        iry%beg = merge(-1, 0, id == 2)
        irz%beg = merge(-1, 0, id == 3)
        irx%end = m
        iry%end = n
        irz%end = p

    end subroutine s_set_face_bounds

    !> Viscous, capillary and conduction contributions under the projection: the source fluxes a Riemann solve would build, from the
    !! face data the projection supplies, differenced by the same routine as in the explicit path
    subroutine s_projection_source_rhs(id, q_T_sf, rhs_vf)

        integer, intent(in)                                    :: id
        type(scalar_field), intent(in)                         :: q_T_sf
        type(scalar_field), dimension(sys_size), intent(inout) :: rhs_vf

        call s_set_face_bounds(id)
        call s_populate_riemann_states_variables_buffers(qR_rs_vf, dqR_prim_dx_n(id)%vf, dqR_prim_dy_n(id)%vf, &
            & dqR_prim_dz_n(id)%vf, qL_rs_vf, dqL_prim_dx_n(id)%vf, dqL_prim_dy_n(id)%vf, dqL_prim_dz_n(id)%vf, id, irx, iry, irz)
        call s_initialize_riemann_solver(id)
        call s_projection_face_props(id, qR_rs_vf, qL_rs_vf)

        ! Conduction alone in the energy flux, before the viscous work joins it: it reaches p as heat
        if (heat_conduction) then
            call nvtxStartRange("RHS-CONDUCTION")
            call s_compute_conduction_source_flux(id, q_prim_qp%vf, q_T_sf, irx, iry, irz)
            call nvtxEndRange
            call s_projection_heat(id, q_prim_qp%vf)
        end if

        if (viscous) then
            call s_compute_viscous_source_flux(q_prim_qp%vf(eqn_idx%mom%beg:eqn_idx%mom%end), &
                                               & dqR_prim_dx_n(id)%vf(eqn_idx%mom%beg:eqn_idx%mom%end), &
                                               & dqR_prim_dy_n(id)%vf(eqn_idx%mom%beg:eqn_idx%mom%end), &
                                               & dqR_prim_dz_n(id)%vf(eqn_idx%mom%beg:eqn_idx%mom%end), &
                                               & q_prim_qp%vf(eqn_idx%mom%beg:eqn_idx%mom%end), &
                                               & dqL_prim_dx_n(id)%vf(eqn_idx%mom%beg:eqn_idx%mom%end), &
                                               & dqL_prim_dy_n(id)%vf(eqn_idx%mom%beg:eqn_idx%mom%end), &
                                               & dqL_prim_dz_n(id)%vf(eqn_idx%mom%beg:eqn_idx%mom%end), q_prim_qp%vf, id)
        end if
        ! The balanced-force model applies surface tension on faces in the projection instead
        if (surface_tension .and. surface_tension_model == surface_tension_model_stress) then
            call s_compute_capillary_source_flux(id, isx, isy, isz)
        end if

        call s_compute_additional_physics_rhs(id, q_prim_qp%vf, q_T_sf, rhs_vf, dq_prim_dx_qp(1)%vf, dq_prim_dy_qp(1)%vf, &
                                              & dq_prim_dz_qp(1)%vf)

    end subroutine s_projection_source_rhs

    !> Accumulate advection source contributions from a given coordinate direction into the RHS
    subroutine s_compute_advection_source_term(idir, rhs_vf, q_cons_vf, q_prim_vf, is_hat_L)

        integer, intent(in) :: idir
        type(scalar_field), dimension(sys_size), intent(inout) :: rhs_vf
        type(vector_field), intent(inout) :: q_cons_vf
        type(vector_field), intent(inout) :: q_prim_vf
        logical, intent(in) :: is_hat_L
        integer :: j, k, l, q              !< Loop iterators from original, meaning varies
        integer :: k_loop, l_loop, q_loop  !< Standardized spatial loop iterators 0:m, 0:n, 0:p
        integer :: i_fluid_loop
        real(wp) :: inv_ds, flux_face1, flux_face2
        real(wp) :: advected_qty_val, pressure_val
        real(wp) :: G1_eff, G2_eff, pres_K, alpha_K, alpha_rho_K, blkmod_K
        real(wp) :: rhs_val
        logical :: adv_fused               !< The vel_iface alpha*div(u) term rides in the flux-difference kernel
        integer :: fadv_lo, fadv_hi        !< Its equation range there (empty when not fused)

        adv_fused = adv_src_mode == adv_src_mode_vel_iface .and. hypo_nc_mode /= hypo_nc_mode_dual_pass .and. .not. (idir == 3 &
            & .and. grid_geometry == 3)
        fadv_lo = eqn_idx%adv%beg
        fadv_hi = merge(eqn_idx%adv%end, fadv_lo - 1, adv_fused)

        G1_eff = 0._wp
        G2_eff = 0._wp
        if (hypoelasticity) then
            G1_eff = fluid_pp(1)%G
            G2_eff = fluid_pp(2)%G
        end if

        if (alt_soundspeed) then
            $:GPU_PARALLEL_LOOP(private='[k_loop, l_loop, q_loop, pres_K, alpha_K, alpha_rho_K, blkmod_K]', collapse=3)
            do q_loop = 0, p
                do l_loop = 0, n
                    do k_loop = 0, m
                        ! Scalars in, scalar out: an element of a device-resident array passed by reference to a
                        ! device routine is read or written at the wrong address on Cray OpenACC.
                        pres_K = q_prim_vf%vf(eqn_idx%E)%sf(k_loop, l_loop, q_loop)
                        alpha_K = q_prim_vf%vf(eqn_idx%adv%beg)%sf(k_loop, l_loop, q_loop)
                        alpha_rho_K = q_prim_vf%vf(eqn_idx%cont%beg)%sf(k_loop, l_loop, q_loop)
                        call s_phase_bulk_modulus(pres_K, alpha_K, alpha_rho_K, 1, blkmod_K)
                        blkmod1(k_loop, l_loop, q_loop) = blkmod_K + (4._wp/3._wp)*G1_eff
                        alpha_K = q_prim_vf%vf(eqn_idx%adv%end)%sf(k_loop, l_loop, q_loop)
                        alpha_rho_K = q_prim_vf%vf(eqn_idx%cont%end)%sf(k_loop, l_loop, q_loop)
                        call s_phase_bulk_modulus(pres_K, alpha_K, alpha_rho_K, 2, blkmod_K)
                        blkmod2(k_loop, l_loop, q_loop) = blkmod_K + (4._wp/3._wp)*G2_eff
                        alpha1(k_loop, l_loop, q_loop) = q_cons_vf%vf(eqn_idx%adv%beg)%sf(k_loop, l_loop, q_loop)

                        if (bubbles_euler) then
                            alpha2(k_loop, l_loop, q_loop) = q_cons_vf%vf(eqn_idx%alf - 1)%sf(k_loop, l_loop, q_loop)
                        else
                            alpha2(k_loop, l_loop, q_loop) = q_cons_vf%vf(eqn_idx%adv%end)%sf(k_loop, l_loop, q_loop)
                        end if

                        Kterm(k_loop, l_loop, q_loop) = alpha1(k_loop, l_loop, q_loop)*alpha2(k_loop, l_loop, &
                              & q_loop)*(blkmod2(k_loop, l_loop, q_loop) - blkmod1(k_loop, l_loop, q_loop))/(alpha1(k_loop, &
                              & l_loop, q_loop)*blkmod2(k_loop, l_loop, q_loop) + alpha2(k_loop, l_loop, q_loop)*blkmod1(k_loop, &
                              & l_loop, q_loop))
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
        end if

        select case (idir)
        case (1)  ! x-direction
            if (bc_x%beg <= BC_CHAR_SLIP_WALL .and. bc_x%beg >= BC_CHAR_SUP_OUTFLOW) then
                call s_cbc(q_prim_vf%vf, idir, -1, irx, iry, irz)
            end if
            if (bc_x%end <= BC_CHAR_SLIP_WALL .and. bc_x%end >= BC_CHAR_SUP_OUTFLOW) then
                call s_cbc(q_prim_vf%vf, idir, 1, irx, iry, irz)
            end if

            if (hypo_nc_mode /= hypo_nc_mode_dual_pass) then
                $:GPU_PARALLEL_LOOP(collapse=3,private='[j, k_loop, l_loop, q_loop, inv_ds, flux_face1, flux_face2, rhs_val]')
                do q_loop = 0, p
                    do l_loop = 0, n
                        do k_loop = 0, m
                            inv_ds = 1._wp/dx(k_loop)
                            $:GPU_LOOP(parallelism='[seq]')
                            do j = 1, sys_size
                                flux_face1 = flux_rs_vf(k_loop - 1, l_loop, q_loop, j)
                                flux_face2 = flux_rs_vf(k_loop, l_loop, q_loop, j)
                                rhs_val = inv_ds*(flux_face1 - flux_face2)
                                if (j >= fadv_lo .and. j <= fadv_hi) then
                                    rhs_val = rhs_val + inv_ds*q_cons_vf%vf(j)%sf(k_loop, l_loop, q_loop)*(flux_src_rs_vf(k_loop, &
                                                                            & l_loop, q_loop, &
                                                                            & fadv_lo) - flux_src_rs_vf(k_loop - 1, l_loop, &
                                                                            & q_loop, fadv_lo))
                                end if
                                rhs_vf(j)%sf(k_loop, l_loop, q_loop) = rhs_val
                            end do
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            else if (is_hat_L) then
                $:GPU_PARALLEL_LOOP(collapse=4,private='[j, k_loop, l_loop, q_loop, inv_ds, flux_face2]')
                do j = 1, sys_size
                    do q_loop = 0, p
                        do l_loop = 0, n
                            do k_loop = 0, m
                                inv_ds = 1._wp/dx(k_loop)
                                flux_face2 = flux_n(1)%vf(j)%sf(k_loop, l_loop, q_loop)
                                rhs_vf(j)%sf(k_loop, l_loop, q_loop) = -inv_ds*flux_face2
                            end do
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            else  ! is_hat_R
                $:GPU_PARALLEL_LOOP(collapse=4,private='[j, k_loop, l_loop, q_loop, inv_ds, flux_face1]')
                do j = 1, sys_size
                    do q_loop = 0, p
                        do l_loop = 0, n
                            do k_loop = 0, m
                                inv_ds = 1._wp/dx(k_loop)
                                flux_face1 = flux_n(1)%vf(j)%sf(k_loop - 1, l_loop, q_loop)
                                rhs_vf(j)%sf(k_loop, l_loop, q_loop) = inv_ds*flux_face1
                            end do
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if

            if (model_eqns == model_eqns_6eq) then
                $:GPU_PARALLEL_LOOP(collapse=4,private='[i_fluid_loop, k_loop, l_loop, q_loop, inv_ds, advected_qty_val, &
                                    & pressure_val, flux_face1, flux_face2]')
                do q_loop = 0, p
                    do l_loop = 0, n
                        do k_loop = 0, m
                            do i_fluid_loop = 1, num_fluids
                                inv_ds = 1._wp/dx(k_loop)
                                advected_qty_val = q_cons_vf%vf(i_fluid_loop + eqn_idx%adv%beg - 1)%sf(k_loop, l_loop, q_loop)
                                pressure_val = q_prim_vf%vf(eqn_idx%E)%sf(k_loop, l_loop, q_loop)
                                flux_face1 = flux_src_rs_vf(k_loop, l_loop, q_loop, eqn_idx%adv%beg)
                                flux_face2 = flux_src_rs_vf(k_loop - 1, l_loop, q_loop, eqn_idx%adv%beg)
                                rhs_vf(i_fluid_loop + eqn_idx%int_en%beg - 1)%sf(k_loop, l_loop, &
                                       & q_loop) = rhs_vf(i_fluid_loop + eqn_idx%int_en%beg - 1)%sf(k_loop, l_loop, &
                                       & q_loop) - inv_ds*advected_qty_val*pressure_val*(flux_face1 - flux_face2)
                            end do
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if

            call s_add_directional_advection_source_terms(idir, rhs_vf, q_cons_vf, q_prim_vf, Kterm)
        case (2)  ! y-direction
            if (bc_y%beg <= BC_CHAR_SLIP_WALL .and. bc_y%beg >= BC_CHAR_SUP_OUTFLOW) then
                call s_cbc(q_prim_vf%vf, idir, -1, irx, iry, irz)
            end if
            if (bc_y%end <= BC_CHAR_SLIP_WALL .and. bc_y%end >= BC_CHAR_SUP_OUTFLOW) then
                call s_cbc(q_prim_vf%vf, idir, 1, irx, iry, irz)
            end if

            if (hypo_nc_mode /= hypo_nc_mode_dual_pass) then
                $:GPU_PARALLEL_LOOP(collapse=3,private='[j, k, l, q, inv_ds, flux_face1, flux_face2, rhs_val]')
                do l = 0, p
                    do k = 0, n
                        do q = 0, m
                            inv_ds = 1._wp/dy(k)
                            $:GPU_LOOP(parallelism='[seq]')
                            do j = 1, sys_size
                                flux_face1 = flux_rs_vf(q, k - 1, l, j)
                                flux_face2 = flux_rs_vf(q, k, l, j)
                                rhs_val = rhs_vf(j)%sf(q, k, l) + inv_ds*(flux_face1 - flux_face2)
                                if (j >= fadv_lo .and. j <= fadv_hi) then
                                    rhs_val = rhs_val + inv_ds*q_cons_vf%vf(j)%sf(q, k, l)*(flux_src_rs_vf(q, k, l, &
                                                                            & fadv_lo) - flux_src_rs_vf(q, k - 1, l, fadv_lo))
                                end if
                                rhs_vf(j)%sf(q, k, l) = rhs_val
                            end do
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            else if (is_hat_L) then
                $:GPU_PARALLEL_LOOP(collapse=4,private='[j, k, l, q, inv_ds, flux_face2]')
                do j = 1, sys_size
                    do l = 0, p
                        do k = 0, n
                            do q = 0, m
                                inv_ds = 1._wp/dy(k)
                                flux_face2 = flux_n(2)%vf(j)%sf(q, k, l)
                                rhs_vf(j)%sf(q, k, l) = rhs_vf(j)%sf(q, k, l) - inv_ds*flux_face2
                            end do
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            else  ! is_hat_R
                $:GPU_PARALLEL_LOOP(collapse=4,private='[j, k, l, q, inv_ds, flux_face1]')
                do j = 1, sys_size
                    do l = 0, p
                        do k = 0, n
                            do q = 0, m
                                inv_ds = 1._wp/dy(k)
                                flux_face1 = flux_n(2)%vf(j)%sf(q, k - 1, l)
                                rhs_vf(j)%sf(q, k, l) = rhs_vf(j)%sf(q, k, l) + inv_ds*flux_face1
                            end do
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if

            if (model_eqns == model_eqns_6eq) then
                $:GPU_PARALLEL_LOOP(collapse=4,private='[i_fluid_loop, k, l, q, inv_ds, advected_qty_val, pressure_val, &
                                    & flux_face1, flux_face2]')
                do l = 0, p
                    do k = 0, n
                        do q = 0, m
                            do i_fluid_loop = 1, num_fluids
                                inv_ds = 1._wp/dy(k)
                                advected_qty_val = q_cons_vf%vf(i_fluid_loop + eqn_idx%adv%beg - 1)%sf(q, k, l)
                                pressure_val = q_prim_vf%vf(eqn_idx%E)%sf(q, k, l)
                                flux_face1 = flux_src_rs_vf(q, k, l, eqn_idx%adv%beg)
                                flux_face2 = flux_src_rs_vf(q, k - 1, l, eqn_idx%adv%beg)
                                rhs_vf(i_fluid_loop + eqn_idx%int_en%beg - 1)%sf(q, k, &
                                       & l) = rhs_vf(i_fluid_loop + eqn_idx%int_en%beg - 1)%sf(q, k, &
                                       & l) - inv_ds*advected_qty_val*pressure_val*(flux_face1 - flux_face2)
                                if (cyl_coord) then
                                    rhs_vf(i_fluid_loop + eqn_idx%int_en%beg - 1)%sf(q, k, &
                                           & l) = rhs_vf(i_fluid_loop + eqn_idx%int_en%beg - 1)%sf(q, k, &
                                           & l) - 5.e-1_wp/y_cc(k)*advected_qty_val*pressure_val*(flux_face1 + flux_face2)
                                end if
                            end do
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if

            if (cyl_coord) then
                if (hypo_nc_mode == hypo_nc_mode_dual_pass) then
                    ! Cell-owned anchored geometry: the hat_L pass owns the cell's outer radial face and the hat_R pass its
                    ! inner face (the same anchor ownership as the one-sided flux differences above), so the summed RHS
                    ! carries -(H_outer + H_inner)/(2*y_cc) with both faces anchored to the cell itself. With midpoint cell
                    ! centers this equals the annular finite-volume divergence (r_+ F_+ - r_- F_-)/(y_cc*dy) for the rows
                    ! whose geometric flux is the full radial flux.
                    if (is_hat_L) then
                        $:GPU_PARALLEL_LOOP(collapse=4,private='[j, k, l, q, flux_face2]')
                        do j = 1, sys_size
                            do l = 0, p
                                do k = 0, n
                                    do q = 0, m
                                        flux_face2 = flux_gsrc_n(2)%vf(j)%sf(q, k, l)
                                        rhs_vf(j)%sf(q, k, l) = rhs_vf(j)%sf(q, k, l) - 5.e-1_wp/y_cc(k)*flux_face2
                                    end do
                                end do
                            end do
                        end do
                        $:END_GPU_PARALLEL_LOOP()
                    else  ! is_hat_R
                        $:GPU_PARALLEL_LOOP(collapse=4,private='[j, k, l, q, flux_face1]')
                        do j = 1, sys_size
                            do l = 0, p
                                do k = 0, n
                                    do q = 0, m
                                        flux_face1 = flux_gsrc_n(2)%vf(j)%sf(q, k - 1, l)
                                        rhs_vf(j)%sf(q, k, l) = rhs_vf(j)%sf(q, k, l) - 5.e-1_wp/y_cc(k)*flux_face1
                                    end do
                                end do
                            end do
                        end do
                        $:END_GPU_PARALLEL_LOOP()
                    end if
                else
                    $:GPU_PARALLEL_LOOP(collapse=4,private='[j, k, l, q, flux_face1, flux_face2]')
                    do j = 1, sys_size
                        do l = 0, p
                            do k = 0, n
                                do q = 0, m
                                    flux_face1 = flux_gsrc_rs_vf(q, k - 1, l, j)
                                    flux_face2 = flux_gsrc_rs_vf(q, k, l, j)
                                    rhs_vf(j)%sf(q, k, l) = rhs_vf(j)%sf(q, k, l) - 5.e-1_wp/y_cc(k)*(flux_face1 + flux_face2)
                                end do
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()
                end if
            end if

            call s_add_directional_advection_source_terms(idir, rhs_vf, q_cons_vf, q_prim_vf, Kterm)
        case (3)  ! z-direction
            if (bc_z%beg <= BC_CHAR_SLIP_WALL .and. bc_z%beg >= BC_CHAR_SUP_OUTFLOW) then
                call s_cbc(q_prim_vf%vf, idir, -1, irx, iry, irz)
            end if
            if (bc_z%end <= BC_CHAR_SLIP_WALL .and. bc_z%end >= BC_CHAR_SUP_OUTFLOW) then
                call s_cbc(q_prim_vf%vf, idir, 1, irx, iry, irz)
            end if

            if (grid_geometry == 3) then  ! Cylindrical Coordinates
                ! A cell is a wedge whose azimuthal faces are turned by -/+ dtheta/2 from the cell's basis. Projecting their
                ! flux vectors on that basis with the exact half angle (not its small-angle limit) replaces r*dtheta by
                ! 2 r sin(dtheta/2) for the scalar rows and by 2 r tan(dtheta/2) for the r and theta momentum rows, and leaves
                ! the hoop and Coriolis terms below as they are. A uniform flow then has zero residual at any dtheta; with
                ! r*dtheta its momentum residual is O(dtheta^2/r), O(1) at the axis.
                $:GPU_PARALLEL_LOOP(collapse=4,private='[j, k, l, q, inv_ds, flux_face1, flux_face2]')
                do j = 1, sys_size
                    do k = 0, p
                        do q = 0, n
                            do l = 0, m
                                if (j == eqn_idx%mom%beg + 1 .or. j == eqn_idx%mom%end) then
                                    inv_ds = 1._wp/(2._wp*tan(5.e-1_wp*dz(k))*y_cc(q))
                                else
                                    inv_ds = 1._wp/(2._wp*sin(5.e-1_wp*dz(k))*y_cc(q))
                                end if
                                flux_face1 = flux_rs_vf(l, q, k - 1, j)
                                flux_face2 = flux_rs_vf(l, q, k, j)
                                rhs_vf(j)%sf(l, q, k) = rhs_vf(j)%sf(l, q, k) + inv_ds*(flux_face1 - flux_face2)
                            end do
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
                $:GPU_PARALLEL_LOOP(collapse=4,private='[j, k, l, q, flux_face1, flux_face2]')
                do j = 1, sys_size
                    do k = 0, p
                        do q = 0, n
                            do l = 0, m
                                flux_face1 = flux_gsrc_rs_vf(l, q, k - 1, j)
                                flux_face2 = flux_gsrc_rs_vf(l, q, k, j)
                                rhs_vf(j)%sf(l, q, k) = rhs_vf(j)%sf(l, q, k) - 5.e-1_wp/y_cc(q)*(flux_face1 + flux_face2)
                            end do
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            else  ! Cartesian Coordinates
                if (hypo_nc_mode /= hypo_nc_mode_dual_pass) then
                    $:GPU_PARALLEL_LOOP(collapse=3,private='[j, k, l, q, inv_ds, flux_face1, flux_face2, rhs_val]')
                    do k = 0, p
                        do q = 0, n
                            do l = 0, m
                                inv_ds = 1._wp/dz(k)
                                $:GPU_LOOP(parallelism='[seq]')
                                do j = 1, sys_size
                                    flux_face1 = flux_rs_vf(l, q, k - 1, j)
                                    flux_face2 = flux_rs_vf(l, q, k, j)
                                    rhs_val = rhs_vf(j)%sf(l, q, k) + inv_ds*(flux_face1 - flux_face2)
                                    if (j >= fadv_lo .and. j <= fadv_hi) then
                                        rhs_val = rhs_val + inv_ds*q_cons_vf%vf(j)%sf(l, q, k)*(flux_src_rs_vf(l, q, k, &
                                                                                & fadv_lo) - flux_src_rs_vf(l, q, k - 1, fadv_lo))
                                    end if
                                    rhs_vf(j)%sf(l, q, k) = rhs_val
                                end do
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()
                else if (is_hat_L) then
                    $:GPU_PARALLEL_LOOP(collapse=4,private='[j, k, l, q, inv_ds, flux_face2]')
                    do j = 1, sys_size
                        do k = 0, p
                            do q = 0, n
                                do l = 0, m
                                    inv_ds = 1._wp/dz(k)
                                    flux_face2 = flux_n(3)%vf(j)%sf(l, q, k)
                                    rhs_vf(j)%sf(l, q, k) = rhs_vf(j)%sf(l, q, k) - inv_ds*flux_face2
                                end do
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()
                else  ! is_hat_R
                    $:GPU_PARALLEL_LOOP(collapse=4,private='[j, k, l, q, inv_ds, flux_face1]')
                    do j = 1, sys_size
                        do k = 0, p
                            do q = 0, n
                                do l = 0, m
                                    inv_ds = 1._wp/dz(k)
                                    flux_face1 = flux_n(3)%vf(j)%sf(l, q, k - 1)
                                    rhs_vf(j)%sf(l, q, k) = rhs_vf(j)%sf(l, q, k) + inv_ds*flux_face1
                                end do
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()
                end if
            end if

            if (model_eqns == model_eqns_6eq) then
                $:GPU_PARALLEL_LOOP(collapse=4,private='[i_fluid_loop, k, l, q, inv_ds, advected_qty_val, pressure_val, &
                                    & flux_face1, flux_face2]')
                do k = 0, p
                    do q = 0, n
                        do l = 0, m
                            do i_fluid_loop = 1, num_fluids
                                inv_ds = 1._wp/dz(k)
                                advected_qty_val = q_cons_vf%vf(i_fluid_loop + eqn_idx%adv%beg - 1)%sf(l, q, k)
                                pressure_val = q_prim_vf%vf(eqn_idx%E)%sf(l, q, k)
                                flux_face1 = flux_src_rs_vf(l, q, k, eqn_idx%adv%beg)
                                flux_face2 = flux_src_rs_vf(l, q, k - 1, eqn_idx%adv%beg)
                                rhs_vf(i_fluid_loop + eqn_idx%int_en%beg - 1)%sf(l, q, &
                                       & k) = rhs_vf(i_fluid_loop + eqn_idx%int_en%beg - 1)%sf(l, q, &
                                       & k) - inv_ds*advected_qty_val*pressure_val*(flux_face1 - flux_face2)
                            end do
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if

            call s_add_directional_advection_source_terms(idir, rhs_vf, q_cons_vf, q_prim_vf, Kterm)
        end select

    contains

        !> Add the advection source flux-difference terms for a single coordinate direction to the RHS
        subroutine s_add_directional_advection_source_terms(current_idir, rhs_vf_arg, q_cons_vf_arg, q_prim_vf_arg, Kterm_arg)

            integer, intent(in)                                    :: current_idir
            type(scalar_field), dimension(sys_size), intent(inout) :: rhs_vf_arg
            type(vector_field), intent(in)                         :: q_cons_vf_arg
            type(vector_field), intent(in)                         :: q_prim_vf_arg
            real(wp), allocatable, dimension(:,:,:), intent(in)    :: Kterm_arg
            integer                                                :: j_adv, k_idx, l_idx, q_idx
            real(wp)                                               :: local_inv_ds, local_term_coeff, local_flux1, local_flux2
            real(wp)                                               :: local_k_term_val

            ! Three mutually exclusive modes for the NC volume fraction advection source term:

            ! adv_src_mode_alpha_iface - HLL Method 1: flux_src carries per-fluid interface alpha_k

            ! adv_src_mode_vel_iface   - HLLC, HLL Method 2, Exact, LF: flux_src carries shared face-normal velocity

            ! adv_src_mode_none        - HLLD: MHD has no volume fractions; hypo uses dual-pass Riemann flux

            select case (current_idir)
            case (1)  ! x-direction
                if (adv_src_mode == adv_src_mode_alpha_iface) then
                    ! Alpha-interface: flux_src(j_adv) supplies interface alpha_k. RHS applies velocity * d(alpha_k)/dx.
                    $:GPU_PARALLEL_LOOP(collapse=4,private='[j_adv, k_idx, l_idx, q_idx, local_inv_ds, local_term_coeff, &
                                        & local_flux1, local_flux2]')
                    do j_adv = eqn_idx%adv%beg, eqn_idx%adv%end
                        do q_idx = 0, p  ! z_extent
                            do l_idx = 0, n  ! y_extent
                                do k_idx = 0, m  ! x_extent
                                    local_inv_ds = 1._wp/dx(k_idx)
                                    local_term_coeff = q_prim_vf_arg%vf(eqn_idx%cont%end + current_idir)%sf(k_idx, l_idx, q_idx)
                                    local_flux1 = flux_src_rs_vf(k_idx - 1, l_idx, q_idx, j_adv)
                                    local_flux2 = flux_src_rs_vf(k_idx, l_idx, q_idx, j_adv)
                                    rhs_vf_arg(j_adv)%sf(k_idx, l_idx, q_idx) = rhs_vf_arg(j_adv)%sf(k_idx, l_idx, &
                                               & q_idx) + local_inv_ds*local_term_coeff*(local_flux1 - local_flux2)
                                end do
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()
                    if (alt_soundspeed) then  ! K*div(u) correction
                        $:GPU_PARALLEL_LOOP(collapse=3, private='[k_idx, l_idx, q_idx, local_inv_ds, local_k_term_val, &
                                            & local_flux1, local_flux2]')
                        do q_idx = 0, p; do l_idx = 0, n; do k_idx = 0, m
                            local_inv_ds = 1._wp/dx(k_idx)
                            local_k_term_val = Kterm_arg(k_idx, l_idx, q_idx)
                            local_flux1 = nc_iface_vel_n(1)%vf(1)%sf(k_idx, l_idx, q_idx)
                            local_flux2 = nc_iface_vel_n(1)%vf(1)%sf(k_idx - 1, l_idx, q_idx)
                            rhs_vf_arg(eqn_idx%adv%beg)%sf(k_idx, l_idx, q_idx) = rhs_vf_arg(eqn_idx%adv%beg)%sf(k_idx, l_idx, &
                                       & q_idx) + local_k_term_val*local_inv_ds*(local_flux1 - local_flux2)
                            rhs_vf_arg(eqn_idx%adv%end)%sf(k_idx, l_idx, q_idx) = rhs_vf_arg(eqn_idx%adv%end)%sf(k_idx, l_idx, &
                                       & q_idx) - local_k_term_val*local_inv_ds*(local_flux1 - local_flux2)
                        end do; end do; end do
                        $:END_GPU_PARALLEL_LOOP()
                    end if
                else if (adv_src_mode == adv_src_mode_vel_iface) then
                    ! u-interface: flux_src(adv%beg) supplies one shared face-normal velocity. RHS applies alpha_k * du/dx.
                    if (.not. adv_fused) then  ! otherwise added in the flux-difference kernel
                        $:GPU_PARALLEL_LOOP(collapse=4, private='[j_adv, k_idx, l_idx, q_idx, local_inv_ds, local_term_coeff, &
                                            & local_flux1, local_flux2]')
                        do j_adv = eqn_idx%adv%beg, eqn_idx%adv%end
                            do q_idx = 0, p; do l_idx = 0, n; do k_idx = 0, m
                                local_inv_ds = 1._wp/dx(k_idx)
                                local_term_coeff = q_cons_vf_arg%vf(j_adv)%sf(k_idx, l_idx, q_idx)
                                local_flux1 = flux_src_rs_vf(k_idx, l_idx, q_idx, eqn_idx%adv%beg)
                                local_flux2 = flux_src_rs_vf(k_idx - 1, l_idx, q_idx, eqn_idx%adv%beg)
                                rhs_vf_arg(j_adv)%sf(k_idx, l_idx, q_idx) = rhs_vf_arg(j_adv)%sf(k_idx, l_idx, &
                                           & q_idx) + local_inv_ds*local_term_coeff*(local_flux1 - local_flux2)
                            end do; end do; end do
                        end do
                        $:END_GPU_PARALLEL_LOOP()
                    end if
                    if (alt_soundspeed) then  ! K*div(u) correction
                        $:GPU_PARALLEL_LOOP(collapse=3, private='[k_idx, l_idx, q_idx, local_inv_ds, local_k_term_val, &
                                            & local_flux1, local_flux2]')
                        do q_idx = 0, p; do l_idx = 0, n; do k_idx = 0, m
                            local_inv_ds = 1._wp/dx(k_idx)
                            local_k_term_val = Kterm_arg(k_idx, l_idx, q_idx)
                            local_flux1 = flux_src_rs_vf(k_idx, l_idx, q_idx, eqn_idx%adv%beg)
                            local_flux2 = flux_src_rs_vf(k_idx - 1, l_idx, q_idx, eqn_idx%adv%beg)
                            rhs_vf_arg(eqn_idx%adv%beg)%sf(k_idx, l_idx, q_idx) = rhs_vf_arg(eqn_idx%adv%beg)%sf(k_idx, l_idx, &
                                       & q_idx) + local_k_term_val*local_inv_ds*(local_flux1 - local_flux2)
                            rhs_vf_arg(eqn_idx%adv%end)%sf(k_idx, l_idx, q_idx) = rhs_vf_arg(eqn_idx%adv%end)%sf(k_idx, l_idx, &
                                       & q_idx) - local_k_term_val*local_inv_ds*(local_flux1 - local_flux2)
                        end do; end do; end do
                        $:END_GPU_PARALLEL_LOOP()
                    end if
                end if
            case (2)  ! y-direction
                if (adv_src_mode == adv_src_mode_alpha_iface) then
                    ! Alpha-interface: flux_src(j_adv) supplies interface alpha_k. RHS applies velocity * d(alpha_k)/dy.
                    $:GPU_PARALLEL_LOOP(collapse=4, private='[j_adv, k_idx, l_idx, q_idx, local_inv_ds, local_term_coeff, &
                                        & local_flux1, local_flux2]')
                    do j_adv = eqn_idx%adv%beg, eqn_idx%adv%end
                        do l_idx = 0, p  ! z_extent
                            do k_idx = 0, n  ! y_extent
                                do q_idx = 0, m  ! x_extent
                                    local_inv_ds = 1._wp/dy(k_idx)
                                    local_term_coeff = q_prim_vf_arg%vf(eqn_idx%cont%end + current_idir)%sf(q_idx, k_idx, l_idx)
                                    local_flux1 = flux_src_rs_vf(q_idx, k_idx - 1, l_idx, j_adv)
                                    local_flux2 = flux_src_rs_vf(q_idx, k_idx, l_idx, j_adv)
                                    rhs_vf_arg(j_adv)%sf(q_idx, k_idx, l_idx) = rhs_vf_arg(j_adv)%sf(q_idx, k_idx, &
                                               & l_idx) + local_inv_ds*local_term_coeff*(local_flux1 - local_flux2)
                                end do
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()
                    if (alt_soundspeed) then  ! K*div(u) correction
                        $:GPU_PARALLEL_LOOP(collapse=3, private='[k_idx, l_idx, q_idx, local_inv_ds, local_k_term_val, &
                                            & local_flux1, local_flux2]')
                        do l_idx = 0, p; do k_idx = 0, n; do q_idx = 0, m
                            local_inv_ds = 1._wp/dy(k_idx)
                            local_k_term_val = Kterm_arg(q_idx, k_idx, l_idx)
                            local_flux1 = nc_iface_vel_n(2)%vf(2)%sf(q_idx, k_idx, l_idx)
                            local_flux2 = nc_iface_vel_n(2)%vf(2)%sf(q_idx, k_idx - 1, l_idx)
                            rhs_vf_arg(eqn_idx%adv%beg)%sf(q_idx, k_idx, l_idx) = rhs_vf_arg(eqn_idx%adv%beg)%sf(q_idx, k_idx, &
                                       & l_idx) + local_k_term_val*local_inv_ds*(local_flux1 - local_flux2)
                            rhs_vf_arg(eqn_idx%adv%end)%sf(q_idx, k_idx, l_idx) = rhs_vf_arg(eqn_idx%adv%end)%sf(q_idx, k_idx, &
                                       & l_idx) - local_k_term_val*local_inv_ds*(local_flux1 - local_flux2)
                        end do; end do; end do
                        $:END_GPU_PARALLEL_LOOP()
                        if (cyl_coord) then
                            $:GPU_PARALLEL_LOOP(collapse=3, private='[k_idx, l_idx, q_idx, local_k_term_val]')
                            do l_idx = 0, p; do k_idx = 0, n; do q_idx = 0, m
                                local_k_term_val = Kterm_arg(q_idx, k_idx, l_idx)
                                rhs_vf_arg(eqn_idx%adv%beg)%sf(q_idx, k_idx, l_idx) = rhs_vf_arg(eqn_idx%adv%beg)%sf(q_idx, &
                                           & k_idx, l_idx) + local_k_term_val*q_prim_vf_arg%vf(eqn_idx%mom%beg + 1)%sf(q_idx, &
                                           & k_idx, l_idx)/y_cc(k_idx)
                                rhs_vf_arg(eqn_idx%adv%end)%sf(q_idx, k_idx, l_idx) = rhs_vf_arg(eqn_idx%adv%end)%sf(q_idx, &
                                           & k_idx, l_idx) - local_k_term_val*q_prim_vf_arg%vf(eqn_idx%mom%beg + 1)%sf(q_idx, &
                                           & k_idx, l_idx)/y_cc(k_idx)
                            end do; end do; end do
                            $:END_GPU_PARALLEL_LOOP()
                        end if
                    end if
                else if (adv_src_mode == adv_src_mode_vel_iface) then
                    ! u-interface: flux_src(adv%beg) supplies one shared face-normal velocity. RHS applies alpha_k * du/dy.
                    if (.not. adv_fused) then  ! otherwise added in the flux-difference kernel
                        $:GPU_PARALLEL_LOOP(collapse=4, private='[j_adv, k_idx, l_idx, q_idx, local_inv_ds, local_term_coeff, &
                                            & local_flux1, local_flux2]')
                        do j_adv = eqn_idx%adv%beg, eqn_idx%adv%end
                            do l_idx = 0, p; do k_idx = 0, n; do q_idx = 0, m
                                local_inv_ds = 1._wp/dy(k_idx)
                                local_term_coeff = q_cons_vf_arg%vf(j_adv)%sf(q_idx, k_idx, l_idx)
                                local_flux1 = flux_src_rs_vf(q_idx, k_idx, l_idx, eqn_idx%adv%beg)
                                local_flux2 = flux_src_rs_vf(q_idx, k_idx - 1, l_idx, eqn_idx%adv%beg)
                                rhs_vf_arg(j_adv)%sf(q_idx, k_idx, l_idx) = rhs_vf_arg(j_adv)%sf(q_idx, k_idx, &
                                           & l_idx) + local_inv_ds*local_term_coeff*(local_flux1 - local_flux2)
                            end do; end do; end do
                        end do
                        $:END_GPU_PARALLEL_LOOP()
                    end if
                    if (alt_soundspeed) then  ! K*div(u) correction
                        $:GPU_PARALLEL_LOOP(collapse=3, private='[k_idx, l_idx, q_idx, local_inv_ds, local_k_term_val, &
                                            & local_flux1, local_flux2]')
                        do l_idx = 0, p; do k_idx = 0, n; do q_idx = 0, m
                            local_inv_ds = 1._wp/dy(k_idx)
                            local_k_term_val = Kterm_arg(q_idx, k_idx, l_idx)
                            local_flux1 = flux_src_rs_vf(q_idx, k_idx, l_idx, eqn_idx%adv%beg)
                            local_flux2 = flux_src_rs_vf(q_idx, k_idx - 1, l_idx, eqn_idx%adv%beg)
                            rhs_vf_arg(eqn_idx%adv%beg)%sf(q_idx, k_idx, l_idx) = rhs_vf_arg(eqn_idx%adv%beg)%sf(q_idx, k_idx, &
                                       & l_idx) + local_k_term_val*local_inv_ds*(local_flux1 - local_flux2)
                            rhs_vf_arg(eqn_idx%adv%end)%sf(q_idx, k_idx, l_idx) = rhs_vf_arg(eqn_idx%adv%end)%sf(q_idx, k_idx, &
                                       & l_idx) - local_k_term_val*local_inv_ds*(local_flux1 - local_flux2)
                        end do; end do; end do
                        $:END_GPU_PARALLEL_LOOP()
                        if (cyl_coord) then
                            $:GPU_PARALLEL_LOOP(collapse=3, &
                                                & private='[k_idx, l_idx, q_idx, local_k_term_val, local_flux1, local_flux2]')
                            do l_idx = 0, p; do k_idx = 0, n; do q_idx = 0, m
                                local_k_term_val = Kterm_arg(q_idx, k_idx, l_idx)
                                local_flux1 = flux_src_rs_vf(q_idx, k_idx, l_idx, eqn_idx%adv%beg)
                                local_flux2 = flux_src_rs_vf(q_idx, k_idx - 1, l_idx, eqn_idx%adv%beg)
                                rhs_vf_arg(eqn_idx%adv%beg)%sf(q_idx, k_idx, l_idx) = rhs_vf_arg(eqn_idx%adv%beg)%sf(q_idx, &
                                           & k_idx, l_idx) + (local_k_term_val/(2._wp*y_cc(k_idx)))*(local_flux1 + local_flux2)
                                rhs_vf_arg(eqn_idx%adv%end)%sf(q_idx, k_idx, l_idx) = rhs_vf_arg(eqn_idx%adv%end)%sf(q_idx, &
                                           & k_idx, l_idx) - (local_k_term_val/(2._wp*y_cc(k_idx)))*(local_flux1 + local_flux2)
                            end do; end do; end do
                            $:END_GPU_PARALLEL_LOOP()
                        end if
                    end if
                end if
            case (3)  ! z-direction
                if (grid_geometry == 3) then
                    if (adv_src_mode == adv_src_mode_alpha_iface) then
                        $:GPU_PARALLEL_LOOP(collapse=4, private='[j_adv, k_idx, l_idx, q_idx, local_inv_ds, local_term_coeff, &
                                            & local_flux1, local_flux2]')
                        do j_adv = eqn_idx%adv%beg, eqn_idx%adv%end
                            do k_idx = 0, p  ! z_extent
                                do q_idx = 0, n  ! y_extent
                                    do l_idx = 0, m  ! x_extent
                                        local_inv_ds = 1._wp/(2._wp*sin(5.e-1_wp*dz(k_idx))*y_cc(q_idx))
                                        local_term_coeff = q_prim_vf_arg%vf(eqn_idx%cont%end + current_idir)%sf(l_idx, q_idx, k_idx)
                                        local_flux1 = flux_src_rs_vf(l_idx, q_idx, k_idx - 1, j_adv)
                                        local_flux2 = flux_src_rs_vf(l_idx, q_idx, k_idx, j_adv)
                                        rhs_vf_arg(j_adv)%sf(l_idx, q_idx, k_idx) = rhs_vf_arg(j_adv)%sf(l_idx, q_idx, &
                                                   & k_idx) + local_inv_ds*local_term_coeff*(local_flux1 - local_flux2)
                                    end do
                                end do
                            end do
                        end do
                        $:END_GPU_PARALLEL_LOOP()
                        if (alt_soundspeed) then  ! K*div(u) correction
                            $:GPU_PARALLEL_LOOP(collapse=3, private='[k_idx, l_idx, q_idx, local_inv_ds, local_k_term_val, &
                                                & local_flux1, local_flux2]')
                            do k_idx = 0, p; do q_idx = 0, n; do l_idx = 0, m
                                local_inv_ds = 1._wp/(2._wp*sin(5.e-1_wp*dz(k_idx))*y_cc(q_idx))
                                local_k_term_val = Kterm_arg(l_idx, q_idx, k_idx)
                                local_flux1 = nc_iface_vel_n(3)%vf(3)%sf(l_idx, q_idx, k_idx)
                                local_flux2 = nc_iface_vel_n(3)%vf(3)%sf(l_idx, q_idx, k_idx - 1)
                                rhs_vf_arg(eqn_idx%adv%beg)%sf(l_idx, q_idx, k_idx) = rhs_vf_arg(eqn_idx%adv%beg)%sf(l_idx, &
                                           & q_idx, k_idx) + local_k_term_val*local_inv_ds*(local_flux1 - local_flux2)
                                rhs_vf_arg(eqn_idx%adv%end)%sf(l_idx, q_idx, k_idx) = rhs_vf_arg(eqn_idx%adv%end)%sf(l_idx, &
                                           & q_idx, k_idx) - local_k_term_val*local_inv_ds*(local_flux1 - local_flux2)
                            end do; end do; end do
                            $:END_GPU_PARALLEL_LOOP()
                        end if
                    else if (adv_src_mode == adv_src_mode_vel_iface) then
                        ! u-interface: flux_src(adv%beg) supplies one shared face-normal velocity. RHS applies alpha_k * du/dz.
                        $:GPU_PARALLEL_LOOP(collapse=4, private='[j_adv, k_idx, l_idx, q_idx, local_inv_ds, local_term_coeff, &
                                            & local_flux1, local_flux2]')
                        do j_adv = eqn_idx%adv%beg, eqn_idx%adv%end
                            do k_idx = 0, p; do q_idx = 0, n; do l_idx = 0, m
                                local_inv_ds = 1._wp/(2._wp*sin(5.e-1_wp*dz(k_idx))*y_cc(q_idx))
                                local_term_coeff = q_cons_vf_arg%vf(j_adv)%sf(l_idx, q_idx, k_idx)
                                local_flux1 = flux_src_rs_vf(l_idx, q_idx, k_idx, eqn_idx%adv%beg)
                                local_flux2 = flux_src_rs_vf(l_idx, q_idx, k_idx - 1, eqn_idx%adv%beg)
                                rhs_vf_arg(j_adv)%sf(l_idx, q_idx, k_idx) = rhs_vf_arg(j_adv)%sf(l_idx, q_idx, &
                                           & k_idx) + local_inv_ds*local_term_coeff*(local_flux1 - local_flux2)
                            end do; end do; end do
                        end do
                        $:END_GPU_PARALLEL_LOOP()
                        if (alt_soundspeed) then  ! K*div(u) correction
                            $:GPU_PARALLEL_LOOP(collapse=3, private='[k_idx, l_idx, q_idx, local_inv_ds, local_k_term_val, &
                                                & local_flux1, local_flux2]')
                            do k_idx = 0, p; do q_idx = 0, n; do l_idx = 0, m
                                local_inv_ds = 1._wp/(2._wp*sin(5.e-1_wp*dz(k_idx))*y_cc(q_idx))
                                local_k_term_val = Kterm_arg(l_idx, q_idx, k_idx)
                                local_flux1 = flux_src_rs_vf(l_idx, q_idx, k_idx, eqn_idx%adv%beg)
                                local_flux2 = flux_src_rs_vf(l_idx, q_idx, k_idx - 1, eqn_idx%adv%beg)
                                rhs_vf_arg(eqn_idx%adv%beg)%sf(l_idx, q_idx, k_idx) = rhs_vf_arg(eqn_idx%adv%beg)%sf(l_idx, &
                                           & q_idx, k_idx) + local_k_term_val*local_inv_ds*(local_flux1 - local_flux2)
                                rhs_vf_arg(eqn_idx%adv%end)%sf(l_idx, q_idx, k_idx) = rhs_vf_arg(eqn_idx%adv%end)%sf(l_idx, &
                                           & q_idx, k_idx) - local_k_term_val*local_inv_ds*(local_flux1 - local_flux2)
                            end do; end do; end do
                            $:END_GPU_PARALLEL_LOOP()
                        end if
                    end if
                else  ! non-cylindrical z-direction
                    if (adv_src_mode == adv_src_mode_alpha_iface) then
                        ! Alpha-interface: flux_src(j_adv) supplies interface alpha_k. RHS applies velocity * d(alpha_k)/dz.
                        $:GPU_PARALLEL_LOOP(collapse=4, private='[j_adv, k_idx, l_idx, q_idx, local_inv_ds, local_term_coeff, &
                                            & local_flux1, local_flux2]')
                        do j_adv = eqn_idx%adv%beg, eqn_idx%adv%end
                            do k_idx = 0, p  ! z_extent
                                do q_idx = 0, n  ! y_extent
                                    do l_idx = 0, m  ! x_extent
                                        local_inv_ds = 1._wp/dz(k_idx)
                                        local_term_coeff = q_prim_vf_arg%vf(eqn_idx%cont%end + current_idir)%sf(l_idx, q_idx, k_idx)
                                        local_flux1 = flux_src_rs_vf(l_idx, q_idx, k_idx - 1, j_adv)
                                        local_flux2 = flux_src_rs_vf(l_idx, q_idx, k_idx, j_adv)
                                        rhs_vf_arg(j_adv)%sf(l_idx, q_idx, k_idx) = rhs_vf_arg(j_adv)%sf(l_idx, q_idx, &
                                                   & k_idx) + local_inv_ds*local_term_coeff*(local_flux1 - local_flux2)
                                    end do
                                end do
                            end do
                        end do
                        $:END_GPU_PARALLEL_LOOP()
                        if (alt_soundspeed) then  ! K*div(u) correction
                            $:GPU_PARALLEL_LOOP(collapse=3, private='[k_idx, l_idx, q_idx, local_inv_ds, local_k_term_val, &
                                                & local_flux1, local_flux2]')
                            do k_idx = 0, p; do q_idx = 0, n; do l_idx = 0, m
                                local_inv_ds = 1._wp/dz(k_idx)
                                local_k_term_val = Kterm_arg(l_idx, q_idx, k_idx)
                                local_flux1 = nc_iface_vel_n(3)%vf(3)%sf(l_idx, q_idx, k_idx)
                                local_flux2 = nc_iface_vel_n(3)%vf(3)%sf(l_idx, q_idx, k_idx - 1)
                                rhs_vf_arg(eqn_idx%adv%beg)%sf(l_idx, q_idx, k_idx) = rhs_vf_arg(eqn_idx%adv%beg)%sf(l_idx, &
                                           & q_idx, k_idx) + local_k_term_val*local_inv_ds*(local_flux1 - local_flux2)
                                rhs_vf_arg(eqn_idx%adv%end)%sf(l_idx, q_idx, k_idx) = rhs_vf_arg(eqn_idx%adv%end)%sf(l_idx, &
                                           & q_idx, k_idx) - local_k_term_val*local_inv_ds*(local_flux1 - local_flux2)
                            end do; end do; end do
                            $:END_GPU_PARALLEL_LOOP()
                        end if
                    else if (adv_src_mode == adv_src_mode_vel_iface) then
                        ! u-interface: flux_src(adv%beg) supplies one shared face-normal velocity. RHS applies alpha_k * du/dz.
                        if (.not. adv_fused) then  ! otherwise added in the flux-difference kernel
                            $:GPU_PARALLEL_LOOP(collapse=4, private='[j_adv, k_idx, l_idx, q_idx, local_inv_ds, local_term_coeff, &
                                                & local_flux1, local_flux2]')
                            do j_adv = eqn_idx%adv%beg, eqn_idx%adv%end
                                do k_idx = 0, p; do q_idx = 0, n; do l_idx = 0, m
                                    local_inv_ds = 1._wp/dz(k_idx)
                                    local_term_coeff = q_cons_vf_arg%vf(j_adv)%sf(l_idx, q_idx, k_idx)
                                    local_flux1 = flux_src_rs_vf(l_idx, q_idx, k_idx, eqn_idx%adv%beg)
                                    local_flux2 = flux_src_rs_vf(l_idx, q_idx, k_idx - 1, eqn_idx%adv%beg)
                                    rhs_vf_arg(j_adv)%sf(l_idx, q_idx, k_idx) = rhs_vf_arg(j_adv)%sf(l_idx, q_idx, &
                                               & k_idx) + local_inv_ds*local_term_coeff*(local_flux1 - local_flux2)
                                end do; end do; end do
                            end do
                            $:END_GPU_PARALLEL_LOOP()
                        end if
                        if (alt_soundspeed) then  ! K*div(u) correction
                            $:GPU_PARALLEL_LOOP(collapse=3, private='[k_idx, l_idx, q_idx, local_inv_ds, local_k_term_val, &
                                                & local_flux1, local_flux2]')
                            do k_idx = 0, p; do q_idx = 0, n; do l_idx = 0, m
                                local_inv_ds = 1._wp/dz(k_idx)
                                local_k_term_val = Kterm_arg(l_idx, q_idx, k_idx)
                                local_flux1 = flux_src_rs_vf(l_idx, q_idx, k_idx, eqn_idx%adv%beg)
                                local_flux2 = flux_src_rs_vf(l_idx, q_idx, k_idx - 1, eqn_idx%adv%beg)
                                rhs_vf_arg(eqn_idx%adv%beg)%sf(l_idx, q_idx, k_idx) = rhs_vf_arg(eqn_idx%adv%beg)%sf(l_idx, &
                                           & q_idx, k_idx) + local_k_term_val*local_inv_ds*(local_flux1 - local_flux2)
                                rhs_vf_arg(eqn_idx%adv%end)%sf(l_idx, q_idx, k_idx) = rhs_vf_arg(eqn_idx%adv%end)%sf(l_idx, &
                                           & q_idx, k_idx) - local_k_term_val*local_inv_ds*(local_flux1 - local_flux2)
                            end do; end do; end do
                            $:END_GPU_PARALLEL_LOOP()
                        end if
                    end if
                end if
            end select

        end subroutine s_add_directional_advection_source_terms

    end subroutine s_compute_advection_source_term

    !> Add viscous, surface-tension, species-diffusion, and heat-conduction source flux contributions to the RHS for a direction
    subroutine s_compute_additional_physics_rhs(idir, q_prim_vf, q_T_sf, rhs_vf, dq_prim_dx_vf, dq_prim_dy_vf, dq_prim_dz_vf)

        integer, intent(in)                                    :: idir
        type(scalar_field), dimension(sys_size), intent(in)    :: q_prim_vf
        type(scalar_field), intent(in)                         :: q_T_sf
        type(scalar_field), dimension(sys_size), intent(inout) :: rhs_vf
        type(scalar_field), dimension(sys_size), intent(in)    :: dq_prim_dx_vf, dq_prim_dy_vf, dq_prim_dz_vf
        real(wp)                                               :: inv_ds
        integer                                                :: i, j, k, l

        if (idir == 1) then  ! x-direction
            if (surface_tension) then
                $:GPU_PARALLEL_LOOP(private='[j, k, l]', collapse=3)
                do l = 0, p
                    do k = 0, n
                        do j = 0, m
                            rhs_vf(eqn_idx%c)%sf(j, k, l) = rhs_vf(eqn_idx%c)%sf(j, k, &
                                   & l) + 1._wp/dx(j)*q_prim_vf(eqn_idx%c)%sf(j, k, l)*(flux_src_rs_vf(j, k, l, &
                                   & eqn_idx%adv%beg) - flux_src_rs_vf(j - 1, k, l, eqn_idx%adv%beg))
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if

            if ((surface_tension .or. viscous) .or. chem_params%diffusion .or. heat_conduction) then
                $:GPU_PARALLEL_LOOP(private='[j, k, l]', collapse=3)
                do l = 0, p
                    do k = 0, n
                        do j = 0, m
                            if (surface_tension .or. viscous .or. heat_conduction) then
                                $:GPU_LOOP(parallelism='[seq]')
                                do i = eqn_idx%mom%beg, eqn_idx%E
                                    rhs_vf(i)%sf(j, k, l) = rhs_vf(i)%sf(j, k, l) + 1._wp/dx(j)*(flux_src_rs_vf(j - 1, k, l, &
                                           & i) - flux_src_rs_vf(j, k, l, i))
                                end do
                            end if

                            if (chem_params%diffusion) then
                                $:GPU_LOOP(parallelism='[seq]')
                                do i = eqn_idx%species%beg, eqn_idx%species%end
                                    rhs_vf(i)%sf(j, k, l) = rhs_vf(i)%sf(j, k, l) + 1._wp/dx(j)*(flux_src_rs_vf(j - 1, k, l, &
                                           & i) - flux_src_rs_vf(j, k, l, i))
                                end do

                                if (.not. (viscous .or. surface_tension .or. heat_conduction)) then
                                    rhs_vf(eqn_idx%E)%sf(j, k, l) = rhs_vf(eqn_idx%E)%sf(j, k, &
                                           & l) + 1._wp/dx(j)*(flux_src_rs_vf(j - 1, k, l, eqn_idx%E) - flux_src_rs_vf(j, k, l, &
                                           & eqn_idx%E))
                                end if
                            end if
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if
        else if (idir == 2) then  ! y-direction
            if (surface_tension) then
                $:GPU_PARALLEL_LOOP(private='[j, k, l]', collapse=3)
                do l = 0, p
                    do k = 0, n
                        do j = 0, m
                            rhs_vf(eqn_idx%c)%sf(j, k, l) = rhs_vf(eqn_idx%c)%sf(j, k, &
                                   & l) + 1._wp/dy(k)*q_prim_vf(eqn_idx%c)%sf(j, k, l)*(flux_src_rs_vf(j, k, l, &
                                   & eqn_idx%adv%beg) - flux_src_rs_vf(j, k - 1, l, eqn_idx%adv%beg))
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if

            ! the axis-singularity stress treatment belongs to the physical axis only (an AMR frame sets bc_y%beg to the axis code
            ! only on a block resting on the axis)
            if (cyl_coord .and. ((bc_y%beg == -2) .or. (bc_y%beg == -14))) then
                if (viscous) then
                    call s_compute_viscous_stress_cylindrical_boundary(q_prim_vf, dq_prim_dx_vf(eqn_idx%mom%beg:eqn_idx%mom%end), &
                        & dq_prim_dy_vf(eqn_idx%mom%beg:eqn_idx%mom%end), dq_prim_dz_vf(eqn_idx%mom%beg:eqn_idx%mom%end), &
                        & tau_Re_vf, idwbuff(1), idwbuff(2), idwbuff(3))
                end if

                if (heat_conduction) then
                    call s_compute_conduction_axis_source(q_prim_vf, q_T_sf, tau_Re_vf, idwbuff(1), idwbuff(2), idwbuff(3))
                end if

                if (surface_tension .and. grid_geometry == 2 .and. surface_tension_model == surface_tension_model_stress) &
                    & call s_compute_capillary_axis_source(q_prim_vf, rhs_vf)

                if (viscous .or. heat_conduction) then
                    $:GPU_PARALLEL_LOOP(private='[i, j, l]', collapse=2)
                    do l = 0, p
                        do j = 0, m
                            $:GPU_LOOP(parallelism='[seq]')
                            do i = eqn_idx%mom%beg, eqn_idx%E
                                rhs_vf(i)%sf(j, 0, l) = rhs_vf(i)%sf(j, 0, l) + 1._wp/(y_cc(1) - y_cc(-1))*(tau_Re_vf(i)%sf(j, &
                                       & -1, l) - tau_Re_vf(i)%sf(j, 1, l))
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()
                end if

                ! Face form of the split-off axis flux, divergence and geometric term (the r = 0 face has no area)
                if (axis_face_split) then
                    $:GPU_PARALLEL_LOOP(private='[i, j, l]', collapse=2)
                    do l = 0, p
                        do j = 0, m
                            $:GPU_LOOP(parallelism='[seq]')
                            do i = eqn_idx%mom%beg, eqn_idx%E
                                rhs_vf(i)%sf(j, 0, l) = rhs_vf(i)%sf(j, 0, l) - (1._wp/dy(0) + 5.e-1_wp/y_cc(0))*flux_axis_vf(j, &
                                       & l, i)
                                flux_axis_vf(j, l, i) = 0._wp
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()
                end if

                $:GPU_PARALLEL_LOOP(private='[i, j, k, l]', collapse=3)
                do l = 0, p
                    do k = 1, n
                        do j = 0, m
                            $:GPU_LOOP(parallelism='[seq]')
                            do i = eqn_idx%mom%beg, eqn_idx%E
                                rhs_vf(i)%sf(j, k, l) = rhs_vf(i)%sf(j, k, l) + 1._wp/dy(k)*(flux_src_rs_vf(j, k - 1, l, &
                                       & i) - flux_src_rs_vf(j, k, l, i))
                            end do
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()

                ! Species diffusion uses the face form down to the axis cell: its r = 0 face flux cancels against the geometric
                ! source below. Without viscosity the axis cell's energy row takes the same form; with viscosity its diffusive
                ! energy flux comes through flux_axis_vf above.
                if (chem_params%diffusion) then
                    $:GPU_PARALLEL_LOOP(private='[i, j, k, l]', collapse=3)
                    do l = 0, p
                        do k = 0, n
                            do j = 0, m
                                $:GPU_LOOP(parallelism='[seq]')
                                do i = eqn_idx%species%beg, eqn_idx%species%end
                                    rhs_vf(i)%sf(j, k, l) = rhs_vf(i)%sf(j, k, l) + 1._wp/dy(k)*(flux_src_rs_vf(j, k - 1, l, &
                                           & i) - flux_src_rs_vf(j, k, l, i))
                                end do
                                if (k == 0 .and. .not. (viscous .or. heat_conduction)) then
                                    rhs_vf(eqn_idx%E)%sf(j, k, l) = rhs_vf(eqn_idx%E)%sf(j, k, &
                                           & l) + 1._wp/dy(k)*(flux_src_rs_vf(j, k - 1, l, eqn_idx%E) - flux_src_rs_vf(j, k, l, &
                                           & eqn_idx%E)) - 5.e-1_wp/y_cc(k)*(flux_src_rs_vf(j, k - 1, l, &
                                           & eqn_idx%E) + flux_src_rs_vf(j, k, l, eqn_idx%E))
                                end if
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()
                end if
            else
                if ((surface_tension .or. viscous) .or. chem_params%diffusion .or. heat_conduction) then
                    $:GPU_PARALLEL_LOOP(private='[i, j, k, l]', collapse=3)
                    do l = 0, p
                        do k = 0, n
                            do j = 0, m
                                if (surface_tension .or. viscous .or. heat_conduction) then
                                    $:GPU_LOOP(parallelism='[seq]')
                                    do i = eqn_idx%mom%beg, eqn_idx%E
                                        rhs_vf(i)%sf(j, k, l) = rhs_vf(i)%sf(j, k, l) + 1._wp/dy(k)*(flux_src_rs_vf(j, k - 1, l, &
                                               & i) - flux_src_rs_vf(j, k, l, i))
                                    end do
                                end if

                                if (chem_params%diffusion) then
                                    $:GPU_LOOP(parallelism='[seq]')
                                    do i = eqn_idx%species%beg, eqn_idx%species%end
                                        rhs_vf(i)%sf(j, k, l) = rhs_vf(i)%sf(j, k, l) + 1._wp/dy(k)*(flux_src_rs_vf(j, k - 1, l, &
                                               & i) - flux_src_rs_vf(j, k, l, i))
                                    end do
                                    if (.not. (viscous .or. surface_tension .or. heat_conduction)) then
                                        rhs_vf(eqn_idx%E)%sf(j, k, l) = rhs_vf(eqn_idx%E)%sf(j, k, &
                                               & l) + 1._wp/dy(k)*(flux_src_rs_vf(j, k - 1, l, eqn_idx%E) - flux_src_rs_vf(j, k, &
                                               & l, eqn_idx%E))
                                    end if
                                end if
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()
                end if
            end if

            ! Applying the geometrical viscous Riemann source fluxes calculated as average of values at cell boundaries
            if (cyl_coord) then
                if (viscous .and. grid_geometry == 2) then
                    call s_compute_axisym_viscous_hoop(q_prim_vf, dq_prim_dx_vf(eqn_idx%mom%beg:eqn_idx%mom%end), &
                                                       & dq_prim_dy_vf(eqn_idx%mom%beg:eqn_idx%mom%end), &
                                                       & dq_prim_dz_vf(eqn_idx%mom%beg:eqn_idx%mom%end), rhs_vf)
                end if
                if ((bc_y%beg == -2) .or. (bc_y%beg == -14)) then
                    $:GPU_PARALLEL_LOOP(private='[i, j, k, l]', collapse=3)
                    do l = 0, p
                        do k = 1, n
                            do j = 0, m
                                $:GPU_LOOP(parallelism='[seq]')
                                do i = eqn_idx%mom%beg, eqn_idx%E
                                    rhs_vf(i)%sf(j, k, l) = rhs_vf(i)%sf(j, k, l) - 5.e-1_wp/y_cc(k)*(flux_src_rs_vf(j, k - 1, l, &
                                           & i) + flux_src_rs_vf(j, k, l, i))
                                end do
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()

                    if (viscous .or. heat_conduction) then
                        $:GPU_PARALLEL_LOOP(private='[i, j, l]', collapse=2)
                        do l = 0, p
                            do j = 0, m
                                $:GPU_LOOP(parallelism='[seq]')
                                do i = eqn_idx%mom%beg, eqn_idx%E
                                    rhs_vf(i)%sf(j, 0, l) = rhs_vf(i)%sf(j, 0, l) - 1._wp/y_cc(0)*tau_Re_vf(i)%sf(j, 0, l)
                                end do
                            end do
                        end do
                        $:END_GPU_PARALLEL_LOOP()
                    end if
                else
                    $:GPU_PARALLEL_LOOP(private='[i, j, k, l]', collapse=3)
                    do l = 0, p
                        do k = 0, n
                            do j = 0, m
                                $:GPU_LOOP(parallelism='[seq]')
                                do i = eqn_idx%mom%beg, eqn_idx%E
                                    rhs_vf(i)%sf(j, k, l) = rhs_vf(i)%sf(j, k, l) - 5.e-1_wp/y_cc(k)*(flux_src_rs_vf(j, k - 1, l, &
                                           & i) + flux_src_rs_vf(j, k, l, i))
                                end do
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()
                end if

                if (chem_params%diffusion) then
                    $:GPU_PARALLEL_LOOP(private='[i, j, k, l]', collapse=3)
                    do l = 0, p
                        do k = 0, n
                            do j = 0, m
                                $:GPU_LOOP(parallelism='[seq]')
                                do i = eqn_idx%species%beg, eqn_idx%species%end
                                    rhs_vf(i)%sf(j, k, l) = rhs_vf(i)%sf(j, k, l) - 5.e-1_wp/y_cc(k)*(flux_src_rs_vf(j, k - 1, l, &
                                           & i) + flux_src_rs_vf(j, k, l, i))
                                end do
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()
                end if
            end if

            if (surface_tension .and. grid_geometry == 2 .and. surface_tension_model == surface_tension_model_stress) &
                & call s_compute_capillary_hoop_source(q_prim_vf, rhs_vf)
        else if (idir == 3) then  ! z-direction
            ! In 3D cylindrical z is theta (dz in radians). The colour function's c div(u) term takes the metric of its advective
            ! flux, 2 r sin(dz/2), so the two cancel for a uniform c. The viscous, capillary, heat and diffusion fluxes below keep
            ! (1/r) dF/dtheta with r dz, which differs from it at second order in dz.
            if (surface_tension) then
                $:GPU_PARALLEL_LOOP(private='[j, k, l, inv_ds]', collapse=3)
                do l = 0, p
                    do k = 0, n
                        do j = 0, m
                            inv_ds = 1._wp/dz(l)
                            if (grid_geometry == 3) inv_ds = 1._wp/(2._wp*sin(5.e-1_wp*dz(l))*y_cc(k))
                            rhs_vf(eqn_idx%c)%sf(j, k, l) = rhs_vf(eqn_idx%c)%sf(j, k, l) + inv_ds*q_prim_vf(eqn_idx%c)%sf(j, k, &
                                   & l)*(flux_src_rs_vf(j, k, l, eqn_idx%adv%beg) - flux_src_rs_vf(j, k, l - 1, eqn_idx%adv%beg))
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if

            if ((surface_tension .or. viscous) .or. chem_params%diffusion .or. heat_conduction) then
                $:GPU_PARALLEL_LOOP(private='[i, j, k, l, inv_ds]', collapse=3)
                do l = 0, p
                    do k = 0, n
                        do j = 0, m
                            inv_ds = 1._wp/dz(l)
                            if (grid_geometry == 3) inv_ds = inv_ds/y_cc(k)
                            if (surface_tension .or. viscous .or. heat_conduction) then
                                $:GPU_LOOP(parallelism='[seq]')
                                do i = eqn_idx%mom%beg, eqn_idx%E
                                    rhs_vf(i)%sf(j, k, l) = rhs_vf(i)%sf(j, k, l) + inv_ds*(flux_src_rs_vf(j, k, l - 1, &
                                           & i) - flux_src_rs_vf(j, k, l, i))
                                end do
                            end if

                            if (chem_params%diffusion) then
                                $:GPU_LOOP(parallelism='[seq]')
                                do i = eqn_idx%species%beg, eqn_idx%species%end
                                    rhs_vf(i)%sf(j, k, l) = rhs_vf(i)%sf(j, k, l) + inv_ds*(flux_src_rs_vf(j, k, l - 1, &
                                           & i) - flux_src_rs_vf(j, k, l, i))
                                end do
                                if (.not. (viscous .or. surface_tension .or. heat_conduction)) then
                                    rhs_vf(eqn_idx%E)%sf(j, k, l) = rhs_vf(eqn_idx%E)%sf(j, k, l) + inv_ds*(flux_src_rs_vf(j, k, &
                                           & l - 1, eqn_idx%E) - flux_src_rs_vf(j, k, l, eqn_idx%E))
                                end if
                            end if
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if

            ! Hoop stresses from the theta-face fluxes (-tau_theta_theta/r on u_r, +tau_r_theta/r on u_theta)
            if (grid_geometry == 3) then
                $:GPU_PARALLEL_LOOP(private='[j, k, l]', collapse=3)
                do l = 0, p
                    do k = 0, n
                        do j = 0, m
                            rhs_vf(eqn_idx%mom%beg + 1)%sf(j, k, l) = rhs_vf(eqn_idx%mom%beg + 1)%sf(j, k, &
                                   & l) + 5.e-1_wp/y_cc(k)*(flux_src_rs_vf(j, k, l - 1, eqn_idx%mom%end) + flux_src_rs_vf(j, k, &
                                   & l, eqn_idx%mom%end))

                            rhs_vf(eqn_idx%mom%end)%sf(j, k, l) = rhs_vf(eqn_idx%mom%end)%sf(j, k, &
                                   & l) - 5.e-1_wp/y_cc(k)*(flux_src_rs_vf(j, k, l - 1, eqn_idx%mom%beg + 1) + flux_src_rs_vf(j, &
                                   & k, l, eqn_idx%mom%beg + 1))
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if
        end if

        ! The projection rebuilds the energy from its pressure and applies the balanced-force model on faces
        if (surface_tension .and. .not. proj_method) then
            if (csf_flux) then
                call s_compute_csf_source(idir, q_prim_vf, rhs_vf)
            else
                call s_compute_capillary_work(idir, q_prim_vf, rhs_vf)
            end if
        end if

    end subroutine s_compute_additional_physics_rhs

    !> Reconstruct left and right cell-boundary values from cell-averaged variables. The direction setup is shared with
    !! s_reconstruct_cell_boundary_values_first_order; keep the two in sync.
    subroutine s_reconstruct_cell_boundary_values(v_vf, vL_x, vR_x, norm_dir, packed)

        type(scalar_field), dimension(iv%beg:iv%end), intent(in) :: v_vf
        real(wp), dimension(idwbuff(1)%beg:,idwbuff(2)%beg:,idwbuff(3)%beg:,1:), intent(inout) :: vL_x
        real(wp), dimension(idwbuff(1)%beg:,idwbuff(2)%beg:,idwbuff(3)%beg:,1:), intent(inout) :: vR_x
        integer, intent(in) :: norm_dir
        logical, optional, intent(in) :: packed  !< The scheme's input buffer already holds v_vf
        integer :: recon_dir                     !< Coordinate direction of the reconstruction
        integer :: i, j, k, l

        #:for SCHEME, TYPE in [('weno','recon_type_weno'), ('muscl','recon_type_muscl')]
            if (recon_type == ${TYPE}$) then
                ! Reconstruction in s1-direction
                if (norm_dir == 1) then
                    is1 = idwbuff(1); is2 = idwbuff(2); is3 = idwbuff(3)
                    recon_dir = 1; is1%beg = is1%beg + ${SCHEME}$_polyn
                    is1%end = is1%end - ${SCHEME}$_polyn
                else if (norm_dir == 2) then
                    is1 = idwbuff(2); is2 = idwbuff(1); is3 = idwbuff(3)
                    recon_dir = 2; is1%beg = is1%beg + ${SCHEME}$_polyn
                    is1%end = is1%end - ${SCHEME}$_polyn
                else
                    is1 = idwbuff(3); is2 = idwbuff(2); is3 = idwbuff(1)
                    recon_dir = 3; is1%beg = is1%beg + ${SCHEME}$_polyn
                    is1%end = is1%end - ${SCHEME}$_polyn
                end if

                if (amr_in_fine_advance .and. .not. viscous) then
                    ! A fine block (or batched slab) has ghost shells on every side whose transverse reconstructions feed nothing
                    ! (Riemann faces and flux differences stay inside the block), so clip the window to the interior (0:m/n/p, not
                    ! idwint, which the batched advance widens) in the transverse directions. The normal direction keeps its shell;
                    ! viscous runs keep the full window (stress gradients read the transverse shells).
                    if (norm_dir == 1) then
                        is2%beg = 0; is2%end = n; is3%beg = 0; is3%end = p
                    else if (norm_dir == 2) then
                        is2%beg = 0; is2%end = m; is3%beg = 0; is3%end = p
                    else
                        is2%beg = 0; is2%end = n; is3%beg = 0; is3%end = m
                    end if
                end if

                call s_${SCHEME}$ (v_vf(iv%beg:iv%end), vL_x(:,:,:,iv%beg:iv%end), vR_x(:,:,:,iv%beg:iv%end), recon_dir, is1, &
                                   & is2, is3, packed)
            end if
        #:endfor

    end subroutine s_reconstruct_cell_boundary_values

    !> Perform first-order (piecewise constant) reconstruction of left and right cell-boundary values. The direction setup is shared
    !! with s_reconstruct_cell_boundary_values; keep the two in sync.
    subroutine s_reconstruct_cell_boundary_values_first_order(v_vf, vL_x, vR_x, norm_dir)

        type(scalar_field), dimension(iv%beg:iv%end), intent(in) :: v_vf
        real(wp), dimension(idwbuff(1)%beg:,idwbuff(2)%beg:,idwbuff(3)%beg:,1:), intent(inout) :: vL_x
        real(wp), dimension(idwbuff(1)%beg:,idwbuff(2)%beg:,idwbuff(3)%beg:,1:), intent(inout) :: vR_x
        integer, intent(in) :: norm_dir
        integer :: recon_dir  !< Coordinate direction of the reconstruction
        integer :: i, j, k, l
        ! Reconstruction in s1-direction

        #:for SCHEME, TYPE in [('weno','recon_type_weno'), ('muscl', 'recon_type_muscl')]
            if (recon_type == ${TYPE}$) then
                if (norm_dir == 1) then
                    is1 = idwbuff(1); is2 = idwbuff(2); is3 = idwbuff(3)
                    recon_dir = 1; is1%beg = is1%beg + ${SCHEME}$_polyn
                    is1%end = is1%end - ${SCHEME}$_polyn
                else if (norm_dir == 2) then
                    is1 = idwbuff(2); is2 = idwbuff(1); is3 = idwbuff(3)
                    recon_dir = 2; is1%beg = is1%beg + ${SCHEME}$_polyn
                    is1%end = is1%end - ${SCHEME}$_polyn
                else
                    is1 = idwbuff(3); is2 = idwbuff(2); is3 = idwbuff(1)
                    recon_dir = 3; is1%beg = is1%beg + ${SCHEME}$_polyn
                    is1%end = is1%end - ${SCHEME}$_polyn
                end if

                $:GPU_UPDATE(device='[is1, is2, is3, iv]')
            end if
        #:endfor

        if (recon_dir == 1) then
            $:GPU_PARALLEL_LOOP(collapse=4)
            do i = iv%beg, iv%end
                do l = is3%beg, is3%end
                    do k = is2%beg, is2%end
                        do j = is1%beg, is1%end
                            vL_x(j, k, l, i) = v_vf(i)%sf(j, k, l)
                            vR_x(j, k, l, i) = v_vf(i)%sf(j, k, l)
                        end do
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
        else if (recon_dir == 2) then
            $:GPU_PARALLEL_LOOP(collapse=4)
            do i = iv%beg, iv%end
                do l = is3%beg, is3%end
                    do j = is1%beg, is1%end
                        do k = is2%beg, is2%end
                            vL_x(k, j, l, i) = v_vf(i)%sf(k, j, l)
                            vR_x(k, j, l, i) = v_vf(i)%sf(k, j, l)
                        end do
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
        else if (recon_dir == 3) then
            $:GPU_PARALLEL_LOOP(collapse=4)
            do i = iv%beg, iv%end
                do j = is1%beg, is1%end
                    do k = is2%beg, is2%end
                        do l = is3%beg, is3%end
                            vL_x(l, k, j, i) = v_vf(i)%sf(l, k, j)
                            vR_x(l, k, j, i) = v_vf(i)%sf(l, k, j)
                        end do
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
        end if

    end subroutine s_reconstruct_cell_boundary_values_first_order

    !> Module deallocation and/or disassociation procedures
    impure subroutine s_finalize_rhs_module

        integer :: i, j, l

        if (.not. igr) then
            do j = eqn_idx%cont%beg, eqn_idx%cont%end
                if (relativity) then
                    ! Cons and Prim densities are different for relativity
                    @:DEALLOCATE(q_cons_qp%vf(j)%sf)
                    @:DEALLOCATE(q_prim_qp%vf(j)%sf)
                else
                    nullify (q_prim_qp%vf(j)%sf)
                end if
            end do

            do j = eqn_idx%adv%beg, eqn_idx%adv%end
                nullify (q_prim_qp%vf(j)%sf)
            end do

            do j = eqn_idx%mom%beg, eqn_idx%E
                @:DEALLOCATE(q_cons_qp%vf(j)%sf)
                @:DEALLOCATE(q_prim_qp%vf(j)%sf)
            end do
        end if

        @:DEALLOCATE(q_cons_qp%vf, q_prim_qp%vf)
        if (.not. igr) then
            @:DEALLOCATE(cons_copy_idx)
        end if

        if (.not. igr) then
            @:DEALLOCATE(qL_rs_vf, qR_rs_vf)
            if (grid_geometry == 3) then
                @:DEALLOCATE(cyl_vel_mean)
            end if

            if (viscous) then
                do l = eqn_idx%mom%beg, eqn_idx%mom%end
                    @:DEALLOCATE(dq_prim_dx_qp(1)%vf(l)%sf)
                end do

                if (n > 0) then
                    do l = eqn_idx%mom%beg, eqn_idx%mom%end
                        @:DEALLOCATE(dq_prim_dy_qp(1)%vf(l)%sf)
                    end do

                    if (p > 0) then
                        do l = eqn_idx%mom%beg, eqn_idx%mom%end
                            @:DEALLOCATE(dq_prim_dz_qp(1)%vf(l)%sf)
                        end do
                    end if
                end if

                @:DEALLOCATE(dq_prim_dx_qp(1)%vf)
                @:DEALLOCATE(dq_prim_dy_qp(1)%vf)
                @:DEALLOCATE(dq_prim_dz_qp(1)%vf)

                do i = num_dims, 1, -1
                    do l = eqn_idx%mom%beg, eqn_idx%mom%end
                        @:DEALLOCATE(dqL_prim_dx_n(i)%vf(l)%sf)
                        @:DEALLOCATE(dqR_prim_dx_n(i)%vf(l)%sf)
                    end do

                    if (n > 0) then
                        do l = eqn_idx%mom%beg, eqn_idx%mom%end
                            @:DEALLOCATE(dqL_prim_dy_n(i)%vf(l)%sf)
                            @:DEALLOCATE(dqR_prim_dy_n(i)%vf(l)%sf)
                        end do
                    end if

                    if (p > 0) then
                        do l = eqn_idx%mom%beg, eqn_idx%mom%end
                            @:DEALLOCATE(dqL_prim_dz_n(i)%vf(l)%sf)
                            @:DEALLOCATE(dqR_prim_dz_n(i)%vf(l)%sf)
                        end do
                    end if

                    @:DEALLOCATE(dqL_prim_dx_n(i)%vf)
                    @:DEALLOCATE(dqL_prim_dy_n(i)%vf)
                    @:DEALLOCATE(dqL_prim_dz_n(i)%vf)
                    @:DEALLOCATE(dqR_prim_dx_n(i)%vf)
                    @:DEALLOCATE(dqR_prim_dy_n(i)%vf)
                    @:DEALLOCATE(dqR_prim_dz_n(i)%vf)
                end do

                if (weno_Re_flux) then
                    @:DEALLOCATE(dqL_rs_vf, dqR_rs_vf)
                end if
            end if

            if (viscous .or. heat_conduction) then
                do i = 1, num_dims
                    @:DEALLOCATE(tau_Re_vf(eqn_idx%cont%end + i)%sf)
                end do
                @:DEALLOCATE(tau_Re_vf(eqn_idx%E)%sf)
                @:DEALLOCATE(tau_Re_vf)
            end if

            @:DEALLOCATE(dqL_prim_dx_n, dqL_prim_dy_n, dqL_prim_dz_n)
            @:DEALLOCATE(dqR_prim_dx_n, dqR_prim_dy_n, dqR_prim_dz_n)
        end if

        if (mpp_lim .and. bubbles_euler) then
            @:DEALLOCATE(alf_sum%sf)
        end if

        if (hypo_nc_mode == hypo_nc_mode_dual_pass) then
            do i = num_dims, 1, -1
                if (i /= 1) then
                    do l = 1, sys_size
                        nullify (flux_n(i)%vf(l)%sf)
                        nullify (flux_src_n(i)%vf(l)%sf)
                        @:DEALLOCATE(flux_gsrc_n(i)%vf(l)%sf)
                    end do
                else
                    do l = 1, sys_size
                        @:DEALLOCATE(flux_n(i)%vf(l)%sf)
                        @:DEALLOCATE(flux_gsrc_n(i)%vf(l)%sf)
                    end do

                    if (viscous .or. surface_tension .or. heat_conduction) then
                        do l = eqn_idx%mom%beg, eqn_idx%E
                            @:DEALLOCATE(flux_src_n(i)%vf(l)%sf)
                        end do
                    end if

                    if (chemistry) then
                        do l = eqn_idx%species%beg, eqn_idx%species%end
                            @:DEALLOCATE(flux_src_n(i)%vf(l)%sf)
                        end do
                        if (chem_params%diffusion .and. .not. (viscous .or. surface_tension .or. heat_conduction)) then
                            @:DEALLOCATE(flux_src_n(i)%vf(eqn_idx%E)%sf)
                        end if
                    end if

                    if (adv_src_mode == adv_src_mode_alpha_iface .or. adv_src_mode == adv_src_mode_none) then
                        do l = eqn_idx%adv%beg + 1, eqn_idx%adv%end
                            @:DEALLOCATE(flux_src_n(i)%vf(l)%sf)
                        end do
                    else
                        do l = eqn_idx%adv%beg + 1, eqn_idx%adv%end
                            nullify (flux_src_n(i)%vf(l)%sf)
                        end do
                    end if

                    @:DEALLOCATE(flux_src_n(i)%vf(eqn_idx%adv%beg)%sf)
                end if

                @:DEALLOCATE(flux_n(i)%vf, flux_src_n(i)%vf, flux_gsrc_n(i)%vf)
            end do

            @:DEALLOCATE(flux_n, flux_src_n, flux_gsrc_n)
        end if
        if (.not. igr) then
            do i = 1, num_dims
                if (viscous) then
                    do l = eqn_idx%mom%beg, eqn_idx%mom%end
                        @:DEALLOCATE(qL_prim(i)%vf(l)%sf)
                        @:DEALLOCATE(qR_prim(i)%vf(l)%sf)
                    end do
                end if
                @:DEALLOCATE(qL_prim(i)%vf, qR_prim(i)%vf)
            end do
            @:DEALLOCATE(qL_prim, qR_prim)
        end if

        if (alt_soundspeed) then
            @:DEALLOCATE(blkmod1, blkmod2, alpha1, alpha2, Kterm)
        end if

        if (qbmm) then
            do i = 0, 2
                do j = 0, 2
                    do l = 1, nb
                        @:DEALLOCATE(mom_3d(i, j, l)%sf)
                    end do
                end do
            end do
            do i = 1, nmomsp
                @:DEALLOCATE(mom_sp(i)%sf)
            end do
            @:DEALLOCATE(mom_sp, mom_3d)
        end if

        if (use_nc_iface_vel) then
            do i = 1, num_dims
                do l = 1, num_dims
                    @:DEALLOCATE(nc_iface_vel_n(i)%vf(l)%sf)
                end do
                @:DEALLOCATE(nc_iface_vel_n(i)%vf)
            end do
            @:DEALLOCATE(nc_iface_vel_n)
            if (hypo_nc_mode == hypo_nc_mode_dual_pass) then
                do i = 1, num_dims
                    do l = 1, num_dims
                        @:DEALLOCATE(nc_iface_vel_hatR_n(i)%vf(l)%sf)
                    end do
                    @:DEALLOCATE(nc_iface_vel_hatR_n(i)%vf)
                end do
                @:DEALLOCATE(nc_iface_vel_hatR_n)
            end if
        end if

        if (hypo_nc_mode == hypo_nc_mode_dual_pass) then
            do i = 1, sys_size
                @:DEALLOCATE(rhs_hatL_vf(i)%sf)
                @:DEALLOCATE(rhs_hatR_vf(i)%sf)
            end do
            @:DEALLOCATE(rhs_hatL_vf)
            @:DEALLOCATE(rhs_hatR_vf)
        end if

        if (bf_spatial_support) then
            @:DEALLOCATE(spbf_source_x, spbf_source_y)
        end if

    end subroutine s_finalize_rhs_module

    !> Zero the RHS at the body cells of the installed grid frame (marker /= 0).
    !> A face between two body cells takes its cells' own states. Only body cells see it, and s_zero_rhs_at_body discards their RHS,
    !! but a reconstruction across a thin body can give unphysical states there (a negative WENO density, #2510).
    subroutine s_body_faces_take_cell_states(mk, id)

        type(integer_field), intent(in) :: mk
        integer, intent(in)             :: id
        integer                         :: i, j, k, l, dj, dk, dl

        dj = merge(1, 0, id == 1); dk = merge(1, 0, id == 2); dl = merge(1, 0, id == 3)

        ! The face between cells c and c + e_id: the solver's left state is qR_rs_vf(c), its right state qL_rs_vf(c + e_id)
        $:GPU_PARALLEL_LOOP(private='[i, j, k, l]', collapse=3, copyin='[dj, dk, dl]')
        do l = 0, p - dl
            do k = 0, n - dk
                do j = 0, m - dj
                    if (mk%sf(j, k, l) /= 0 .and. mk%sf(j + dj, k + dk, l + dl) /= 0) then
                        $:GPU_LOOP(parallelism='[seq]')
                        do i = 1, sys_size
                            qR_rs_vf(j, k, l, i) = q_prim_qp%vf(i)%sf(j, k, l)
                            qL_rs_vf(j + dj, k + dk, l + dl, i) = q_prim_qp%vf(i)%sf(j + dj, k + dk, l + dl)
                        end do
                    end if
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_body_faces_take_cell_states

    subroutine s_zero_rhs_at_body(mk, rhs_vf)

        type(integer_field), intent(in)                        :: mk
        type(scalar_field), dimension(sys_size), intent(inout) :: rhs_vf
        integer                                                :: i, j, k, l

        $:GPU_PARALLEL_LOOP(private='[i, j, k, l]', collapse=3)
        do l = 0, p
            do k = 0, n
                do j = 0, m
                    if (mk%sf(j, k, l) /= 0) then
                        do i = 1, sys_size
                            rhs_vf(i)%sf(j, k, l) = 0._wp
                        end do
                    end if
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_zero_rhs_at_body

end module m_rhs
