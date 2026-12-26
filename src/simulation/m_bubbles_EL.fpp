!>
!! @file
!! @brief Contains module @ref m_bubbles_el "m_bubbles_EL"

#:include 'macros.fpp'

!> Real fields of a bubble MPI slot, as (names, indices, count) in pack order. Used by both pack and unpack routines to ensure
! consistent ordering of the fields.
#:set LAG_BUBBLE_REALS = [(['bub_R0', 'Rmax_stats', 'Rmin_stats', 'gas_mg', 'gas_betaT', 'gas_betaC', 'bub_dphidt'], '(k)', '1'), &
                        & (['gas_p', 'gas_mv', 'intfc_rad', 'intfc_vel'], '(k, 1:2)', '2'), &
                        & (['mtn_pos', 'mtn_posPrev', 'mtn_vel', 'mtn_s'], '(k, 1:3, 1:2)', '6')]
!> @brief Tracks Lagrangian bubbles and couples their dynamics to the Eulerian flow via volume averaging
module m_bubbles_EL

    use m_global_parameters
    use m_mpi_proxy
    use m_bubbles_EL_kernels
    use m_euler_lagrange
    use m_bubbles
    use m_variables_conversion
    use m_eos
    use m_compile_specific
    use m_boundary_common
    use m_helper_basic
    use m_sim_helpers
    use m_helper
    use m_mpi_common
    use m_ibm
    use m_finite_differences
    use ieee_arithmetic
    use m_constants, only: time_stepper_rk1, time_stepper_rk2, time_stepper_rk3, precision_single, coupling_one_way, &
        & coupling_two_way

    implicit none

    ! (nBub)
    integer, allocatable, dimension(:,:) :: lag_id      !< Global and local IDs
    real(wp), allocatable, dimension(:)  :: bub_R0      !< Initial bubble radius
    real(wp), allocatable, dimension(:)  :: Rmax_stats  !< Maximum radius
    real(wp), allocatable, dimension(:)  :: Rmin_stats  !< Minimum radius
    $:GPU_DECLARE(create='[lag_id, bub_R0, Rmax_stats, Rmin_stats]')

    real(wp), allocatable, dimension(:) :: gas_mg      !< Bubble's gas mass
    real(wp), allocatable, dimension(:) :: gas_betaT   !< heatflux model (Preston et al., 2007)
    real(wp), allocatable, dimension(:) :: gas_betaC   !< massflux model (Preston et al., 2007)
    real(wp), allocatable, dimension(:) :: bub_dphidt  !< subgrid velocity potential (Maeda & Colonius, 2018)
    $:GPU_DECLARE(create='[gas_mg, gas_betaT, gas_betaC, bub_dphidt]')

    ! (nBub, 1 -> actual val or 2 -> temp val)
    real(wp), allocatable, dimension(:,:) :: gas_p      !< Pressure in the bubble
    real(wp), allocatable, dimension(:,:) :: gas_mv     !< Vapor mass in the bubble
    real(wp), allocatable, dimension(:,:) :: intfc_rad  !< Bubble radius
    real(wp), allocatable, dimension(:,:) :: intfc_vel  !< Velocity of the bubble interface
    $:GPU_DECLARE(create='[gas_p, gas_mv, intfc_rad, intfc_vel]')
    ! (nBub, 1-> x or 2->y or 3 ->z, 1 -> actual or 2 -> temporal val)
    real(wp), allocatable, dimension(:,:,:) :: mtn_pos      !< Bubble's position
    real(wp), allocatable, dimension(:,:,:) :: mtn_posPrev  !< Bubble's previous position
    real(wp), allocatable, dimension(:,:,:) :: mtn_vel      !< Bubble's velocity
    real(wp), allocatable, dimension(:,:,:) :: mtn_s        !< Bubble's computational cell position in real format
    $:GPU_DECLARE(create='[mtn_pos, mtn_posPrev, mtn_vel, mtn_s]')
    ! RHS of the current RK stage: (nBub) or (nBub, 1-> x or 2->y or 3 ->z)
    real(wp), allocatable, dimension(:)   :: intfc_draddt  !< Time derivative of bubble's radius
    real(wp), allocatable, dimension(:)   :: intfc_dveldt  !< Time derivative of bubble's interface velocity
    real(wp), allocatable, dimension(:)   :: gas_dpdt      !< Time derivative of gas pressure
    real(wp), allocatable, dimension(:)   :: gas_dmvdt     !< Time derivative of the vapor mass in the bubble
    real(wp), allocatable, dimension(:,:) :: mtn_dposdt    !< Time derivative of the bubble's position
    real(wp), allocatable, dimension(:,:) :: mtn_dveldt    !< Time derivative of the bubble's velocity
    $:GPU_DECLARE(create='[intfc_draddt, intfc_dveldt, gas_dpdt, gas_dmvdt, mtn_dposdt, mtn_dveldt]')

    real(wp) :: Rmax_glb, Rmin_glb  !< Maximum and minimum bubbe size in the local domain
    !> Projection of the Lagrangian bubbles in the Eulerian framework
    type(scalar_field), dimension(:), allocatable :: q_beta
    type(scalar_field), dimension(:), allocatable :: kahan_comp  !< Kahan compensation for q_beta accumulation

    $:GPU_DECLARE(create='[Rmax_glb, Rmin_glb, q_beta, kahan_comp]')

    integer, allocatable, dimension(:)   :: keep_bubble
    integer, allocatable, dimension(:,:) :: wrap_bubble_loc  !< Periodic crossing per direction: -1 beg, 1 end, 0 none
    $:GPU_DECLARE(create='[keep_bubble]')
    $:GPU_DECLARE(create='[wrap_bubble_loc]')

contains

    !> Initialize the Lagrangian subgrid bubble solver with this rank's n_loc bubbles from rows (input file, with global IDs ids, or
    !! restart).
    impure subroutine s_initialize_bubbles_EL_module(q_cons_vf, bc_type, rows, ids, n_loc)

        type(scalar_field), dimension(sys_size), intent(inout)     :: q_cons_vf
        type(integer_field), dimension(1:num_dims,1:2), intent(in) :: bc_type
        real(wp), dimension(:,:), intent(in)                       :: rows
        integer, dimension(:), intent(in)                          :: ids
        integer, intent(in)                                        :: n_loc
        integer                                                    :: nBubs_glb, i

        if (lag_params%coupling /= coupling_one_way .and. lag_params%coupling /= coupling_two_way) then
            call s_mpi_abort('Please check the lag_params%coupling input')
        end if

        call s_set_lag_comm_coords()

        call s_initialize_lag_gradient(3)  ! Second-order source-term gradients

        ! Allocate space for the Eulerian fields needed to map the effect of the bubbles
        @:ALLOCATE(q_beta(1:bub_q_idx%num))
        if (lag_params%kahan_summation) then
            @:ALLOCATE(kahan_comp(1:bub_q_idx%num))
        end if

        do i = 1, bub_q_idx%num
            @:ALLOCATE(q_beta(i)%sf(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, &
                       & idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end))
            @:ACC_SETUP_SFs(q_beta(i))
            if (lag_params%kahan_summation) then
                @:ALLOCATE(kahan_comp(i)%sf(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, &
                           & idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end))
                @:ACC_SETUP_SFs(kahan_comp(i))
            end if
        end do

        ! Allocating space for lagrangian variables
        nBubs_glb = lag_params%nBubs_glb

        @:ALLOCATE(bub_R0(1:nBubs_glb))
        @:ALLOCATE(Rmax_stats(1:nBubs_glb))
        @:ALLOCATE(Rmin_stats(1:nBubs_glb))
        @:ALLOCATE(gas_mg(1:nBubs_glb))
        @:ALLOCATE(gas_betaT(1:nBubs_glb))
        @:ALLOCATE(gas_betaC(1:nBubs_glb))
        @:ALLOCATE(bub_dphidt(1:nBubs_glb))
        @:ALLOCATE(lag_id(1:nBubs_glb, 1:2))
        @:ALLOCATE(gas_p(1:nBubs_glb, 1:2))
        @:ALLOCATE(gas_mv(1:nBubs_glb, 1:2))
        @:ALLOCATE(intfc_rad(1:nBubs_glb, 1:2))
        @:ALLOCATE(intfc_vel(1:nBubs_glb, 1:2))
        @:ALLOCATE(mtn_pos(1:nBubs_glb, 1:3, 1:2))
        @:ALLOCATE(mtn_posPrev(1:nBubs_glb, 1:3, 1:2))
        @:ALLOCATE(mtn_vel(1:nBubs_glb, 1:3, 1:2))
        @:ALLOCATE(mtn_s(1:nBubs_glb, 1:3, 1:2))
        @:ALLOCATE(intfc_draddt(1:nBubs_glb))
        @:ALLOCATE(intfc_dveldt(1:nBubs_glb))
        @:ALLOCATE(gas_dpdt(1:nBubs_glb))
        @:ALLOCATE(gas_dmvdt(1:nBubs_glb))
        @:ALLOCATE(mtn_dposdt(1:nBubs_glb, 1:3))
        @:ALLOCATE(mtn_dveldt(1:nBubs_glb, 1:3))

        @:ALLOCATE(keep_bubble(1:nBubs_glb))
        @:ALLOCATE(wrap_bubble_loc(1:nBubs_glb, 1:num_dims))

        if (adap_dt .and. f_is_default(adap_dt_tol)) adap_dt_tol = dflt_adap_dt_tol

        ! Bubble MPI slot: 7 constants and 16 values per time level (s_pack_lag_bubble)
        if (num_procs > 1) call s_initialize_lag_entity_mpi(7 + 16*2, 0, lag_params%nBubs_glb)

        if (lag_params%vel_model > 0) then
            moving_lag_bubbles = .true.
            lag_pressure_force = lag_params%pressure_force
            lag_gravity_force = lag_params%gravity_force
            lag_vel_model = lag_params%vel_model
            lag_drag_model = lag_params%drag_model
        end if
        $:GPU_UPDATE(device='[moving_lag_bubbles, lag_pressure_force, lag_gravity_force, lag_vel_model, lag_drag_model]')

        if (lag_params%vel_model > 0 .and. lag_params%pressure_force) then
            @:ALLOCATE(grad_p_x(0:m_alloc, 0:n_alloc, 0:p_alloc))
            ! s_compute_finite_difference_coefficients always extends fd_number beyond the interior on each side
            @:ALLOCATE(fd_coeff_x_pgrad(-fd_number:fd_number,-fd_number:m_alloc + fd_number))
            if (n > 0) then
                @:ALLOCATE(grad_p_y(0:m_alloc, 0:n_alloc, 0:p_alloc))
                @:ALLOCATE(fd_coeff_y_pgrad(-fd_number:fd_number,-fd_number:n_alloc + fd_number))
            end if
            if (num_dims == 3) then
                @:ALLOCATE(grad_p_z(0:m_alloc, 0:n_alloc, 0:p_alloc))
                @:ALLOCATE(fd_coeff_z_pgrad(-fd_number:fd_number,-fd_number:p_alloc + fd_number))
            end if
            call s_pgrad_coeffs()
        end if

        @:ALLOCATE(cell_list_start(0:m_alloc, 0:n_alloc, 0:p_alloc))
        @:ALLOCATE(cell_list_count(0:m_alloc, 0:n_alloc, 0:p_alloc))
        @:ALLOCATE(cell_list_idx(1:lag_params%nBubs_glb))
        call s_lag_own_alloc(nBubs_glb)

        call s_load_bubbles(q_cons_vf, bc_type, rows, ids, n_loc)

    end subroutine s_initialize_bubbles_EL_module

    !> Store this rank's n_loc bubbles: on a fresh start rows hold the input-file columns with global IDs ids, on a restart the
    !! restart-file columns.
    impure subroutine s_load_bubbles(q_cons_vf, bc_type, rows, ids, n_loc)

        type(scalar_field), dimension(sys_size), intent(inout)     :: q_cons_vf
        type(integer_field), dimension(1:num_dims,1:2), intent(in) :: bc_type
        real(wp), dimension(:,:), intent(in)                       :: rows
        integer, dimension(:), intent(in)                          :: ids
        integer, intent(in)                                        :: n_loc
        real(wp)                                                   :: qtime
        integer                                                    :: k, save_count

        call s_get_lag_restart_point(save_count, qtime)

        if (save_count == 0) then
            do k = 1, n_loc
                call s_add_bubbles(rows(k,:), q_cons_vf, k)
                call s_apply_cloud_density(ids(k), k)
                lag_id(k, 1) = ids(k)  ! global ID
                lag_id(k, 2) = k  ! local ID
            end do
        else
            call s_restart_bubbles(rows, n_loc)
        end if
        n_el_bubs_loc = n_loc

        call s_count_lag_entities_glb(n_el_bubs_loc, n_el_bubs_glb, lag_params%input_path)

        $:GPU_UPDATE(device='[bubbles_lagrange, lag_params]')

        $:GPU_UPDATE(device='[lag_id, bub_R0, Rmax_stats, Rmin_stats, gas_mg, gas_betaT, gas_betaC, bub_dphidt, gas_p, gas_mv, &
                     & intfc_rad, intfc_vel, mtn_pos, mtn_posPrev, mtn_vel, mtn_s, n_el_bubs_loc]')

        Rmax_glb = min(dflt_real, -dflt_real)
        Rmin_glb = max(dflt_real, -dflt_real)
        $:GPU_UPDATE(device='[Rmax_glb, Rmin_glb]')

        $:GPU_UPDATE(device='[dx, dy, dz, x_cb, x_cc, y_cb, y_cc, z_cb, z_cc]')

        ! Populate temporal variables
        call s_copy_bubble_time_level(dest=2, src=1)
        call s_smear_voidfraction(bc_type)

    end subroutine s_load_bubbles

    !> Add a new bubble from input data for a fresh start
    impure subroutine s_add_bubbles(inputBubble, q_cons_vf, bub_id)

        type(scalar_field), dimension(sys_size), intent(in)        :: q_cons_vf
        real(wp), dimension(num_lag_bubble_input_vars), intent(in) :: inputBubble
        integer, intent(in)                                        :: bub_id
        integer                                                    :: i
        real(wp)                                                   :: pliq, volbubble, concvap, totalmass, kbubble, cpbubble
        real(wp)                                                   :: omegaN_local, PeG, PeT, rhol, qv, gamma, pi_inf, dynP
        integer, dimension(3)                                      :: cell
        real(wp), dimension(2)                                     :: Re
        real(wp)                                                   :: massflag, heatflag, Re_trans, Im_trans

        massflag = 0._wp
        heatflag = 0._wp
        if (lag_params%massTransfer_model) massflag = 1._wp
        if (lag_params%heatTransfer_model) heatflag = 1._wp

        bub_R0(bub_id) = inputBubble(7)
        Rmax_stats(bub_id) = min(dflt_real, -dflt_real)
        Rmin_stats(bub_id) = max(dflt_real, -dflt_real)
        bub_dphidt(bub_id) = 0._wp
        intfc_rad(bub_id, 1) = inputBubble(7)
        intfc_vel(bub_id, 1) = inputBubble(8)
        mtn_pos(bub_id,1:3,1) = inputBubble(1:3)
        mtn_posPrev(bub_id,1:3,1) = mtn_pos(bub_id,1:3,1)
        mtn_vel(bub_id,1:3,1) = inputBubble(4:6)

        if (cyl_coord .and. num_dims < 3) then
            mtn_pos(bub_id, 2, 1) = sqrt(mtn_pos(bub_id, 2, 1)**2._wp + mtn_pos(bub_id, 3, 1)**2._wp)
            ! Storing azimuthal angle (-Pi to Pi)) into the third coordinate variable
            mtn_pos(bub_id, 3, 1) = atan2(inputBubble(3), inputBubble(2))
            mtn_posPrev(bub_id,1:3,1) = mtn_pos(bub_id,1:3,1)
        end if

        call s_locate_cell(mtn_pos(bub_id,1:3,1), cell, mtn_s(bub_id,1:3,1))

        ! Check if the bubble is located in the ghost cell of a symmetric, or wall boundary
        if (f_lag_entity_in_wall(cell)) then
            call s_mpi_abort("Lagrange bubble is in the ghost cells of a symmetric or wall boundary.")
        end if

        call s_convert_to_mixture_variables(q_cons_vf, cell(1), cell(2), cell(3), rhol, gamma, pi_inf, qv, Re)
        dynP = 0._wp
        do i = 1, num_dims
            dynP = dynP + 0.5_wp*q_cons_vf(eqn_idx%cont%end + i)%sf(cell(1), cell(2), cell(3))**2/rhol
        end do
        pliq = f_pressure(q_cons_vf(eqn_idx%E)%sf(cell(1), cell(2), cell(3)) - dynP, gamma, pi_inf, qv)
        if (pliq < 0) print *, "Negative pressure", proc_rank, q_cons_vf(eqn_idx%E)%sf(cell(1), cell(2), cell(3)), pi_inf, gamma, &
            & pliq, cell, dynP

        ! Initial bubble pressure
        gas_p(bub_id, 1) = pliq + 2._wp*(1._wp/Web)/bub_R0(bub_id)

        ! Initial bubble mass
        volbubble = 4._wp/3._wp*pi*bub_R0(bub_id)**3._wp  ! volume
        gas_mv(bub_id, 1) = pv*volbubble*(1._wp/(R_v*Tw))*(massflag)  ! vapermass
        gas_mg(bub_id) = (gas_p(bub_id, 1) - pv*(massflag))*volbubble*(1._wp/(R_g*Tw))  ! gasmass
        if (gas_mg(bub_id) <= 0._wp) then
            call s_mpi_abort("The initial mass of gas inside the bubble is negative. Check the initial conditions.")
        end if
        totalmass = gas_mg(bub_id) + gas_mv(bub_id, 1)  ! totalmass

        ! Bubble natural frequency
        concvap = gas_mv(bub_id, 1)/(gas_mv(bub_id, 1) + gas_mg(bub_id))
        omegaN_local = (3._wp*(gas_p(bub_id, 1) - pv*(massflag)) + 4._wp*(1._wp/Web)/bub_R0(bub_id))/rhol
        if (pv*(massflag) > gas_p(bub_id, 1)) then
            call s_mpi_abort("Lagrange bubble initially located in a region with pressure below the vapor pressure.")
        end if
        omegaN_local = sqrt(omegaN_local/bub_R0(bub_id)**2._wp)

        cpbubble = concvap*cp_v + (1._wp - concvap)*cp_g
        kbubble = concvap*k_vl + (1._wp - concvap)*k_gl

        ! Mass and heat transfer coefficients (based on Preston 2007)
        PeT = totalmass/volbubble*cpbubble*bub_R0(bub_id)**2._wp*omegaN_local/kbubble
        call s_transcoeff(1._wp, PeT, Re_trans, Im_trans)
        gas_betaT(bub_id) = Re_trans*(heatflag)*kbubble

        PeG = bub_R0(bub_id)**2._wp*omegaN_local/vd
        call s_transcoeff(1._wp, PeG, Re_trans, Im_trans)
        gas_betaC(bub_id) = Re_trans*(massflag)*vd

        if (gas_mg(bub_id) <= 0._wp) then
            call s_mpi_abort("Negative gas mass in the bubble, check if the bubble is in the domain.")
        end if

    end subroutine s_add_bubbles

    !> Gives a rigid EL cloud particle (bubble_model = 0) its cloud's density times its volume as mass; row is its input file row
    subroutine s_apply_cloud_density(row, bub_id)

        integer, intent(in) :: row, bub_id
        integer             :: cloud_idx

        if (bubble_model /= 0) return
        cloud_idx = f_particle_cloud_index(row, PARTICLE_TYPE_EL_BUBBLE)
        if (cloud_idx == 0) return
        if (f_is_default(particle_cloud(cloud_idx)%density)) return

        gas_mg(bub_id) = particle_cloud(cloud_idx)%density*4._wp/3._wp*pi*bub_R0(bub_id)**3
        gas_mv(bub_id, 1) = 0._wp

    end subroutine s_apply_cloud_density

    !> Store this rank's n_loc bubbles from the restart file columns io_data.
    impure subroutine s_restart_bubbles(io_data, n_loc)

        real(wp), dimension(:,:), intent(in) :: io_data
        integer, intent(in)                  :: n_loc
        integer, dimension(3)                :: cell
        integer                              :: i

        do i = 1, n_loc
            lag_id(i, 1) = int(io_data(i, 1))
            mtn_pos(i,1:3,1) = io_data(i,2:4)
            mtn_posPrev(i,1:3,1) = io_data(i,5:7)
            mtn_vel(i,1:3,1) = io_data(i,8:10)
            intfc_rad(i, 1) = io_data(i, 11)
            intfc_vel(i, 1) = io_data(i, 12)
            bub_R0(i) = io_data(i, 13)
            Rmax_stats(i) = io_data(i, 14)
            Rmin_stats(i) = io_data(i, 15)
            bub_dphidt(i) = io_data(i, 16)
            gas_p(i, 1) = io_data(i, 17)
            gas_mv(i, 1) = io_data(i, 18)
            gas_mg(i) = io_data(i, 19)
            gas_betaT(i) = io_data(i, 20)
            gas_betaC(i) = io_data(i, 21)
            call s_locate_cell(mtn_pos(i,1:3,1), cell, mtn_s(i,1:3,1))
        end do

    end subroutine s_restart_bubbles

    !> Contains the bubble dynamics subroutines.
    subroutine s_compute_bubble_EL_dynamics(q_prim_vf, bc_type)

        type(scalar_field), dimension(sys_size), intent(inout)     :: q_prim_vf
        type(integer_field), dimension(1:num_dims,1:2), intent(in) :: bc_type
        real(wp)                                                   :: myVapFlux
        real(wp)                                                   :: preterm1, term2, paux, pint, Romega, term1_fac
        real(wp)                                                   :: myR_m, mygamma_m, myPb, myMass_n, myMass_v
        real(wp)                                                   :: myR, myV, myBeta_c, myBeta_t, myR0, myPbdot, myMvdot
        real(wp)                                                   :: myPinf, aux1, aux2, myCson, myRho
        real(wp), dimension(3)                                     :: myPos, myVel
        real(wp)                                                   :: gamma, pi_inf, qv, f_b, myRe

        #:if not MFC_CASE_OPTIMIZATION and FIXED_BOUNDS
            real(wp), dimension(amd_num_fluids_max) :: myalpha_rho, myalpha
        #:else
            real(wp), dimension(num_fluids) :: myalpha_rho, myalpha
        #:endif
        real(wp), dimension(2) :: Re
        integer, dimension(3) :: cell
        integer :: adap_dt_stop_sum, adap_dt_stop                     !< Fail-safe exit if max iteration count reached
        real(wp) :: dmalf, dmntait, dmBtait, dm_bub_adv_src, dm_divu  !< Dummy variables for unified subgrid bubble subroutines
        integer :: k, l

        ! Subgrid p_inf model based on Maeda and Colonius (2018).
        if (lag_params%pressure_corrector) then
            call nvtxStartRange("LAGRANGE-BUBBLE-PINF-CORRECTION")
            ! Calculate velocity potentials (valid for one bubble per cell)
            $:GPU_PARALLEL_LOOP(private='[k, cell, paux, preterm1, term2, Romega, myR0, myR, myV, myPb, pint, term1_fac]')
            do k = 1, n_el_bubs_loc + n_lag_guest
                if (lag_own(k) /= lag_frame) cycle
                call s_get_pinf(k, q_prim_vf, 2, paux, cell, preterm1, term2, Romega)
                myR0 = bub_R0(k)
                myR = intfc_rad(k, 2)
                myV = intfc_vel(k, 2)
                myPb = gas_p(k, 2)
                pint = f_cpbw_KM(myR0, myR, myV, myPb)
                pint = pint + 0.5_wp*myV**2._wp
                if (lag_params%cluster_type == 2) then
                    bub_dphidt(k) = (paux - pint) + term2
                    ! Accounting for the potential induced by the bubble averaged over the control volume Note that this is based on
                    ! the incompressible flow assumption near the bubble.
                    term1_fac = 3._wp/2._wp*(myR*(Romega**2._wp - myR**2._wp))/(Romega**3._wp - myR**3._wp)
                    bub_dphidt(k) = bub_dphidt(k)/(1._wp - term1_fac)
                end if
            end do
            $:END_GPU_PARALLEL_LOOP()
            call nvtxEndRange()
        end if

        ! Precompute cell-centered pressure gradients for translational motion
        if (moving_lag_bubbles .and. lag_pressure_force) then
            call nvtxStartRange("LAGRANGE-BUBBLE-PRESSURE-GRADIENT")
            call s_compute_pressure_gradients(q_prim_vf)
            call nvtxEndRange()
        end if

        call nvtxStartRange("LAGRANGE-BUBBLE-DYNAMICS")
        ! Radial motion model
        adap_dt_stop_sum = 0
        $:GPU_PARALLEL_LOOP(private='[k, myalpha_rho, myalpha, Re, cell, myVapFlux, preterm1, term2, paux, pint, Romega, &
                            & term1_fac, myR_m, mygamma_m, myPb, myMass_n, myMass_v, myR, myV, myBeta_c, myBeta_t, myR0, myPbdot, &
                            & myMvdot, myPinf, aux1, aux2, myCson, myRho, gamma, pi_inf, qv, dmalf, dmntait, dmBtait, &
                            & dm_bub_adv_src, dm_divu, adap_dt_stop, myPos, myVel]', copy='[adap_dt_stop_sum]')
        do k = 1, n_el_bubs_loc + n_lag_guest
            if (lag_own(k) /= lag_frame) cycle
            ! Keller-Miksis model

            ! Current bubble state
            myPb = gas_p(k, 2)
            myMass_n = gas_mg(k)
            myMass_v = gas_mv(k, 2)
            myR = intfc_rad(k, 2)
            myV = intfc_vel(k, 2)
            myBeta_c = gas_betaC(k)
            myBeta_t = gas_betaT(k)
            myR0 = bub_R0(k)
            myPos = mtn_pos(k,:,2)
            myVel = mtn_vel(k,:,2)

            ! Vapor and heat fluxes
            call s_vflux(myR, myV, myPb, myMass_v, k, myVapFlux, myMass_n, myBeta_c, myR_m, mygamma_m)
            myPbdot = f_bpres_dot(myVapFlux, myR, myV, myPb, myMass_v, k, myBeta_t, myR_m, mygamma_m)
            myMvdot = 4._wp*pi*myR**2._wp*myVapFlux

            ! Obtaining driving pressure
            call s_get_pinf(k, q_prim_vf, 1, myPinf, cell, aux1, aux2)

            ! Obtain liquid density and computing speed of sound from pinf
            call s_compute_species_fraction(q_prim_vf, cell(1), cell(2), cell(3), myalpha_rho, myalpha)
            call s_convert_species_to_mixture_variables_kernel(myRho, gamma, pi_inf, qv, myalpha, myalpha_rho, Re)
            myCson = sqrt(f_bulk_modulus(myPinf, gamma, pi_inf)/myRho)

            ! Adaptive time stepping
            adap_dt_stop = 0

            if (adap_dt) then
                mtn_posPrev(k,:,2) = myPos

                myRe = Re(1)
                adap_dt_stop = f_advance_step(myRho, myPinf, myR, myV, myR0, myPb, myPbdot, dmalf, dmntait, dmBtait, &
                                              & dm_bub_adv_src, dm_divu, k, myMass_v, myMass_n, myBeta_c, myBeta_t, myCson, myRe, &
                                              & myPos, myVel, cell, q_prim_vf)

                ! Update bubble state
                intfc_rad(k, 2) = myR
                intfc_vel(k, 2) = myV
                gas_p(k, 2) = myPb
                gas_mv(k, 2) = myMass_v
                mtn_pos(k,:,2) = myPos
                mtn_vel(k,:,2) = myVel
            else
                ! Radial acceleration from bubble models
                intfc_dveldt(k) = f_rddot(myRho, myPinf, myR, myV, myR0, myPb, myPbdot, dmalf, dmntait, dmBtait, dm_bub_adv_src, &
                             & dm_divu, myCson)

                intfc_draddt(k) = myV
                gas_dmvdt(k) = myMvdot
                gas_dpdt(k) = myPbdot

                if (moving_lag_bubbles) then
                    do l = 1, num_dims
                        mtn_dposdt(k, l) = 0._wp
                        mtn_dveldt(k, l) = 0._wp
                        select case (lag_vel_model)
                        case (1)
                            mtn_dposdt(k, l) = f_interpolate_velocity(myPos(l), cell, l, q_prim_vf)
                            mtn_dveldt(k, l) = 0._wp
                            mtn_vel(k, l, 1) = mtn_dposdt(k, l)
                        case (2)
                            mtn_dposdt(k, l) = myVel(l)
                            f_b = f_get_bubble_force(myPos(l), myR, myV, myVel(l), myMass_n, myMass_v, Re(1), myRho, cell, l, &
                                                     & q_prim_vf)
                            mtn_dveldt(k, l) = f_b/(myMass_n + myMass_v)
                        case default
                            mtn_dposdt(k, l) = 0._wp
                            mtn_dveldt(k, l) = 0._wp
                        end select
                    end do
                end if
            end if

            $:GPU_ATOMIC(atomic='update')
            adap_dt_stop_sum = adap_dt_stop_sum + adap_dt_stop
        end do
        $:END_GPU_PARALLEL_LOOP()
        call nvtxEndRange

        if (adap_dt .and. adap_dt_stop_sum > 0) call s_mpi_abort("Adaptive time stepping failed to converge.")

        if (adap_dt) then
            if (moving_lag_bubbles) call s_enforce_EL_bubbles_boundary_conditions(q_prim_vf)
            call s_copy_bubble_time_level(dest=1, src=2)
            call s_smear_voidfraction(bc_type)
        end if

    end subroutine s_compute_bubble_EL_dynamics

    !> Compute the Lagrangian bubble source terms and add them to the RHS
    subroutine s_compute_bubbles_EL_source(q_cons_vf, q_prim_vf, rhs_vf)

        type(scalar_field), dimension(sys_size), intent(inout) :: q_cons_vf
        type(scalar_field), dimension(sys_size), intent(inout) :: q_prim_vf
        type(scalar_field), dimension(sys_size), intent(inout) :: rhs_vf
        real(wp)                                               :: div_pu
        integer                                                :: i, j, k, l

        call nvtxStartRange("LAGRANGE-BUBBLE-EL-SOURCE")
        ! (q / (1 - beta)) * d(beta)/dt source
        if (lag_params%cluster_type >= 4) then
            $:GPU_PARALLEL_LOOP(private='[i, j, k, l]', collapse=4)
            do k = idwint(3)%beg, idwint(3)%end
                do j = idwint(2)%beg, idwint(2)%end
                    do i = idwint(1)%beg, idwint(1)%end
                        do l = 1, eqn_idx%E
                            if (q_beta(bub_q_idx%alphaf)%sf(i, j, k) > (1._wp - lag_params%valmaxvoid)) then
                                rhs_vf(l)%sf(i, j, k) = rhs_vf(l)%sf(i, j, k) + q_cons_vf(l)%sf(i, j, &
                                       & k)*(q_beta(bub_q_idx%dbetadt)%sf(i, j, k) + q_beta(bub_q_idx%beta_dbetadt)%sf(i, j, k))
                            end if
                        end do
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
        else
            $:GPU_PARALLEL_LOOP(private='[i, j, k, l]', collapse=4)
            do k = idwint(3)%beg, idwint(3)%end
                do j = idwint(2)%beg, idwint(2)%end
                    do i = idwint(1)%beg, idwint(1)%end
                        do l = 1, eqn_idx%E
                            if (q_beta(bub_q_idx%alphaf)%sf(i, j, k) > (1._wp - lag_params%valmaxvoid)) then
                                rhs_vf(l)%sf(i, j, k) = rhs_vf(l)%sf(i, j, k) + (q_cons_vf(l)%sf(i, j, &
                                       & k)/q_beta(bub_q_idx%alphaf)%sf(i, j, k))*q_beta(bub_q_idx%dbetadt)%sf(i, j, k)
                            end if
                        end do
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
        end if

        do l = 1, num_dims
            call s_lag_gradient_dir(q_prim_vf(eqn_idx%E)%sf, q_beta(bub_q_idx%src_tmp)%sf, l)

            ! (q / (1 - beta)) * d(beta)/dt source
            $:GPU_PARALLEL_LOOP(private='[i, j, k]', collapse=3)
            do k = idwint(3)%beg, idwint(3)%end
                do j = idwint(2)%beg, idwint(2)%end
                    do i = idwint(1)%beg, idwint(1)%end
                        if (q_beta(bub_q_idx%alphaf)%sf(i, j, k) > (1._wp - lag_params%valmaxvoid)) then
                            rhs_vf(eqn_idx%cont%end + l)%sf(i, j, k) = rhs_vf(eqn_idx%cont%end + l)%sf(i, j, &
                                   & k) - (1._wp - q_beta(bub_q_idx%alphaf)%sf(i, j, k))/q_beta(bub_q_idx%alphaf)%sf(i, j, &
                                   & k)*q_beta(bub_q_idx%src_tmp)%sf(i, j, k)
                        end if
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()

            ! source in energy
            $:GPU_PARALLEL_LOOP(private='[i, j, k]', collapse=3)
            do k = idwbuff(3)%beg, idwbuff(3)%end
                do j = idwbuff(2)%beg, idwbuff(2)%end
                    do i = idwbuff(1)%beg, idwbuff(1)%end
                        q_beta(bub_q_idx%src_tmp)%sf(i, j, k) = q_prim_vf(eqn_idx%E)%sf(i, j, &
                               & k)*q_prim_vf(eqn_idx%cont%end + l)%sf(i, j, k)
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()

            call s_lag_gradient_dir(q_beta(bub_q_idx%src_tmp)%sf, q_beta(bub_q_idx%dsrc_tmp)%sf, l)

            ! (beta / (1 - beta)) * div(Pu) source, with the axisymmetric P u_r / r
            $:GPU_PARALLEL_LOOP(private='[i, j, k, div_pu]', collapse=3)
            do k = idwint(3)%beg, idwint(3)%end
                do j = idwint(2)%beg, idwint(2)%end
                    do i = idwint(1)%beg, idwint(1)%end
                        if (q_beta(bub_q_idx%alphaf)%sf(i, j, k) > (1._wp - lag_params%valmaxvoid)) then
                            div_pu = q_beta(bub_q_idx%dsrc_tmp)%sf(i, j, k)
                            if (cyl_coord .and. l == 2) div_pu = div_pu + q_beta(bub_q_idx%src_tmp)%sf(i, j, k)/y_cc(j)
                            rhs_vf(eqn_idx%E)%sf(i, j, k) = rhs_vf(eqn_idx%E)%sf(i, j, &
                                   & k) - div_pu*(1._wp - q_beta(bub_q_idx%alphaf)%sf(i, j, k))/q_beta(bub_q_idx%alphaf)%sf(i, j, k)
                        end if
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
        end do
        call nvtxEndRange

    end subroutine s_compute_bubbles_EL_source

    !> Smear the bubble effects onto the level-0 grid. With AMR the blocks' bubbles are folded in first (lag_smear_hook) and the
    !! blocks' injection values are taken once the rank halos are exchanged.
    subroutine s_smear_voidfraction(bc_type)

        type(integer_field), dimension(1:num_dims,1:2), intent(in) :: bc_type

        if (associated(lag_smear_hook)) call lag_smear_hook()
        call nvtxStartRange("BUBBLES-LAGRANGE-SMEARING")
        call s_gather_beta()
        if (lag_fp_n > 0) call s_lag_fp_add(q_beta, 1, bub_q_idx%num, 0)

        call nvtxStartRange("BUBBLES-LAGRANGE-BETA-COMM")
        if (lag_params%cluster_type >= 4) then
            call s_populate_beta_buffers(q_beta, kahan_comp, bc_type, 3, [bub_q_idx%alphaf, bub_q_idx%dbetadt, &
                                         & bub_q_idx%beta_dbetadt])
        else
            call s_populate_beta_buffers(q_beta, kahan_comp, bc_type, 2, [bub_q_idx%alphaf, bub_q_idx%dbetadt])
        end if
        call nvtxEndRange

        if (lag_fp_n > 0) call s_lag_fp_fill(q_beta, 1, bub_q_idx%num, .true.)
        call s_beta_to_alphaf()
        call nvtxEndRange  ! BUBBLES-LAGRANGE-SMEARING

    end subroutine s_smear_voidfraction

    !> Block frame lag_frame: smear its own bubbles, then fold them into its footprint (fold) or add the footprint's level-0
    !! injection (the RHS frame).
    impure subroutine s_bubbles_EL_frame_smear(fold)

        logical, intent(in)    :: fold
        integer                :: ifp, k
        integer, dimension(3)  :: cell
        real(wp), dimension(3) :: pos, s_loc

        ! the frame's own bubbles in its cell coordinates

        $:GPU_PARALLEL_LOOP(private='[k, cell, pos, s_loc]')
        do k = 1, n_el_bubs_loc + n_lag_guest
            if (lag_own(k) /= lag_frame) cycle
            pos = mtn_pos(k,1:3,2)
            call s_locate_cell(pos, cell, s_loc)
            mtn_s(k,1:3,2) = s_loc
        end do
        $:END_GPU_PARALLEL_LOOP()
        call s_gather_beta()
        ifp = lag_fp_of(lag_frame)
        if (fold) then
            call s_lag_fp_fold(q_beta, 1, bub_q_idx%num, ifp, .false., 0)
            return
        end if
        call s_lag_fp_inject(q_beta, 1, bub_q_idx%num, ifp)
        call s_beta_to_alphaf()

    end subroutine s_bubbles_EL_frame_smear

    !> Zero the projected fields over the frame and gather the frame's own bubbles into them.
    subroutine s_gather_beta()

        integer :: i, j, k, l

        $:GPU_PARALLEL_LOOP(private='[i, j, k, l]', collapse=4)
        do i = 1, bub_q_idx%num
            do l = idwbuff(3)%beg, idwbuff(3)%end
                do k = idwbuff(2)%beg, idwbuff(2)%end
                    do j = idwbuff(1)%beg, idwbuff(1)%end
                        q_beta(i)%sf(j, k, l) = 0._wp
                        if (lag_params%kahan_summation) kahan_comp(i)%sf(j, k, l) = 0._wp
                    end do
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

        ! Build cell list before smearing (CPU-side counting sort)
        call s_build_cell_list(n_el_bubs_loc + n_lag_guest, mtn_s)

        call s_smoothfunction(n_el_bubs_loc + n_lag_guest, intfc_rad, intfc_vel, mtn_s, mtn_pos, q_beta, kahan_comp)

    end subroutine s_gather_beta

    !> Store 1 - beta, limited by the maximum void fraction.
    subroutine s_beta_to_alphaf()

        integer :: j, k, l

        $:GPU_PARALLEL_LOOP(private='[j, k, l]', collapse=3)
        do l = idwbuff(3)%beg, idwbuff(3)%end
            do k = idwbuff(2)%beg, idwbuff(2)%end
                do j = idwbuff(1)%beg, idwbuff(1)%end
                    q_beta(bub_q_idx%alphaf)%sf(j, k, l) = 1._wp - q_beta(bub_q_idx%alphaf)%sf(j, k, l)
                    ! Limiting void fraction given max value
                    q_beta(bub_q_idx%alphaf)%sf(j, k, l) = max(q_beta(bub_q_idx%alphaf)%sf(j, k, l), 1._wp - lag_params%valmaxvoid)
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_beta_to_alphaf

    !> RHS hooks on the current frame: refresh the frame's grid weights, and on a block frame smear its bubbles with the footprint's
    !! injection (begin) or put the RHS bounds back (end).
    impure subroutine s_bubbles_EL_rhs_frame(begin)

        logical, intent(in) :: begin
        logical             :: changed

        call s_lag_rhs_frame(begin, changed)
        if (changed .and. lag_params%vel_model > 0 .and. lag_params%pressure_force) call s_pgrad_coeffs()
        if (begin .and. lag_frame > 0) call s_bubbles_EL_frame_smear(.false.)

    end subroutine s_bubbles_EL_rhs_frame

    !> Pressure-gradient finite-difference coefficients on the installed grid.
    impure subroutine s_pgrad_coeffs()

        call s_compute_finite_difference_coefficients(m, x_cc, fd_coeff_x_pgrad, buff_size, fd_number, fd_order)
        $:GPU_UPDATE(device='[fd_coeff_x_pgrad]')
        if (n > 0) then
            call s_compute_finite_difference_coefficients(n, y_cc, fd_coeff_y_pgrad, buff_size, fd_number, fd_order)
            $:GPU_UPDATE(device='[fd_coeff_y_pgrad]')
        end if
        if (num_dims == 3) then
            call s_compute_finite_difference_coefficients(p, z_cc, fd_coeff_z_pgrad, buff_size, fd_number, fd_order)
            $:GPU_UPDATE(device='[fd_coeff_z_pgrad]')
        end if

    end subroutine s_pgrad_coeffs

    !> Compute the bubble driving pressure p_inf
    subroutine s_get_pinf(bub_id, q_prim_vf, ptype, f_pinfl, cell, preterm1, term2, Romega)

        $:GPU_ROUTINE(function_name='s_get_pinf',parallelism='[seq]', cray_inline=True)

        integer, intent(in)                                 :: bub_id, ptype
        type(scalar_field), dimension(sys_size), intent(in) :: q_prim_vf
        real(wp), intent(out)                               :: f_pinfl
        integer, dimension(3), intent(out)                  :: cell
        real(wp), intent(out), optional                     :: preterm1, term2, Romega
        real(wp), dimension(3)                              :: scoord, psi_pos, psi_x, psi_y, psi_z, pos_loc
        real(wp)                                            :: xi, eta, zeta
        real(wp)                                            :: dc, vol, aux
        real(wp)                                            :: volgas, term1, Rbeq, denom
        real(wp)                                            :: charvol, charpres, charvol2, charpres2
        integer, dimension(3)                               :: cellaux
        integer                                             :: i, j, k
        integer                                             :: smearGrid, smearGridz

        f_pinfl = 0._wp

        if (moving_lag_bubbles) then
            ! through contiguous locals: amdflang passes zeros for strided array-section actuals in device code
            pos_loc = mtn_pos(bub_id,1:3,2)
            call s_locate_cell(pos_loc, cell, scoord)
            mtn_s(bub_id,1:3,2) = scoord
        else
            scoord = mtn_s(bub_id,1:3,2)
            call s_get_cell(scoord, cell)
        end if

        if ((lag_params%cluster_type == 1)) then
            !> Getting p_cell in terms of only the current cell by interpolation

            if (fd_order == 2) then  ! Bilinear interpolation
                call s_get_char_vol(cell(1), cell(2), cell(3), lag_params%charwidth, vol)

                !> Obtain bilinear interpolation coefficients, based on the current location of the bubble.
                psi_pos(1) = (scoord(1) - real(cell(1)))*dx(cell(1)) + x_cb(cell(1) - 1)
                psi_pos(1) = abs((psi_pos(1) - x_cc(cell(1)))/(x_cc(cell(1) + 1) - x_cc(cell(1))))

                psi_pos(2) = (scoord(2) - real(cell(2)))*dy(cell(2)) + y_cb(cell(2) - 1)
                psi_pos(2) = abs((psi_pos(2) - y_cc(cell(2)))/(y_cc(cell(2) + 1) - y_cc(cell(2))))

                if (num_dims == 3) then
                    psi_pos(3) = (scoord(3) - real(cell(3)))*dz(cell(3)) + z_cb(cell(3) - 1)
                    psi_pos(3) = abs((psi_pos(3) - z_cc(cell(3)))/(z_cc(cell(3) + 1) - z_cc(cell(3))))
                else
                    psi_pos(3) = 0._wp
                end if

                ! Calculate bilinear basis functions for each direction For normalized coordinate xi in [0, 1], the two basis
                ! functions are: phi_0(xi) = 1 - xi, phi_1(xi) = xi

                ! X-direction basis functions
                psi_x(1) = 1._wp - psi_pos(1)  ! Left basis function
                psi_x(2) = psi_pos(1)  ! Right basis function

                ! Y-direction basis functions
                psi_y(1) = 1._wp - psi_pos(2)  ! Left basis function
                psi_y(2) = psi_pos(2)  ! Right basis function

                if (num_dims == 3) then
                    ! Z-direction basis functions
                    psi_z(1) = 1._wp - psi_pos(3)  ! Left basis function
                    psi_z(2) = psi_pos(3)  ! Right basis function
                else  ! 3D
                    psi_z(1) = 1._wp
                    psi_z(2) = 0._wp
                end if

                !> Perform bilinear interpolation
                f_pinfl = 0._wp

                if (num_dims < 3) then
                    do j = 1, 2
                        do i = 1, 2
                            f_pinfl = f_pinfl + q_prim_vf(eqn_idx%E)%sf(cell(1) + i - 1, cell(2) + j - 1, cell(3))*psi_x(i)*psi_y(j)
                        end do
                    end do
                else
                    do k = 1, 2
                        do j = 1, 2
                            do i = 1, 2
                                f_pinfl = f_pinfl + q_prim_vf(eqn_idx%E)%sf(cell(1) + i - 1, cell(2) + j - 1, &
                                                              & cell(3) + k - 1)*psi_x(i)*psi_y(j)*psi_z(k)
                            end do
                        end do
                    end do
                end if
            else if (fd_order == 4) then  ! Biquadratic interpolation
                call s_get_char_vol(cell(1), cell(2), cell(3), lag_params%charwidth, vol)

                !> Obtain biquadratic interpolation coefficients, based on the current location of the bubble.
                ! For biquadratic interpolation, we need coefficients for 3 points in each direction
                psi_pos(1) = (scoord(1) - real(cell(1)))*dx(cell(1)) + x_cb(cell(1) - 1)
                psi_pos(1) = (psi_pos(1) - x_cc(cell(1)))/(x_cc(cell(1) + 1) - x_cc(cell(1)))

                psi_pos(2) = (scoord(2) - real(cell(2)))*dy(cell(2)) + y_cb(cell(2) - 1)
                psi_pos(2) = (psi_pos(2) - y_cc(cell(2)))/(y_cc(cell(2) + 1) - y_cc(cell(2)))

                if (num_dims == 3) then
                    psi_pos(3) = (scoord(3) - real(cell(3)))*dz(cell(3)) + z_cb(cell(3) - 1)
                    psi_pos(3) = (psi_pos(3) - z_cc(cell(3)))/(z_cc(cell(3) + 1) - z_cc(cell(3)))
                else
                    psi_pos(3) = 0._wp
                end if

                ! Calculate biquadratic basis functions for each direction For normalized coordinate xi in [-1, 1], the three basis
                ! functions are: phi_0(xi) = xi*(xi-1)/2, phi_1(xi) = (1-xi)*(1+xi), phi_2(xi) = xi*(xi+1)/2

                ! X-direction basis functions
                xi = 2._wp*psi_pos(1) - 1._wp  ! Convert to [-1, 1] range
                psi_x(1) = xi*(xi - 1._wp)/2._wp  ! Left basis function
                psi_x(2) = (1._wp - xi)*(1._wp + xi)  ! Center basis function
                psi_x(3) = xi*(xi + 1._wp)/2._wp  ! Right basis function

                ! Y-direction basis functions
                eta = 2._wp*psi_pos(2) - 1._wp  ! Convert to [-1, 1] range
                psi_y(1) = eta*(eta - 1._wp)/2._wp  ! Left basis function
                psi_y(2) = (1._wp - eta)*(1._wp + eta)  ! Center basis function
                psi_y(3) = eta*(eta + 1._wp)/2._wp  ! Right basis function

                if (num_dims == 3) then
                    ! Z-direction basis functions
                    zeta = 2._wp*psi_pos(3) - 1._wp  ! Convert to [-1, 1] range
                    psi_z(1) = zeta*(zeta - 1._wp)/2._wp  ! Left basis function
                    psi_z(2) = (1._wp - zeta)*(1._wp + zeta)  ! Center basis function
                    psi_z(3) = zeta*(zeta + 1._wp)/2._wp  ! Right basis function
                else
                    psi_z(1) = 0._wp
                    psi_z(2) = 1._wp
                    psi_z(3) = 0._wp
                end if

                !> Perform biquadratic interpolation
                f_pinfl = 0._wp

                if (num_dims < 3) then  ! 2D
                    do j = 1, 3
                        do i = 1, 3
                            f_pinfl = f_pinfl + q_prim_vf(eqn_idx%E)%sf(cell(1) + i - 2, cell(2) + j - 2, cell(3))*psi_x(i)*psi_y(j)
                        end do
                    end do
                else
                    do k = 1, 3
                        do j = 1, 3
                            do i = 1, 3
                                f_pinfl = f_pinfl + q_prim_vf(eqn_idx%E)%sf(cell(1) + i - 2, cell(2) + j - 2, &
                                                              & cell(3) + k - 2)*psi_x(i)*psi_y(j)*psi_z(k)
                            end do
                        end do
                    end do
                end if
            end if

            ! R_Omega
            dc = (3._wp*vol/(4._wp*pi))**(1._wp/3._wp)
        else if (lag_params%cluster_type >= 2) then
            ! Bubble dynamic closure from Maeda and Colonius (2018)

            ! Include the cell that contains the bubble (mapCells+1+mapCells)
            smearGrid = mapCells - (-mapCells) + 1
            smearGridz = smearGrid
            if (num_dims < 3) smearGridz = 1

            charvol = 0._wp
            charpres = 0._wp
            charvol2 = 0._wp
            charpres2 = 0._wp
            vol = 0._wp

            $:GPU_LOOP(parallelism='[seq]')
            do i = 1, smearGrid
                $:GPU_LOOP(parallelism='[seq]')
                do j = 1, smearGrid
                    $:GPU_LOOP(parallelism='[seq]')
                    do k = 1, smearGridz
                        cellaux(1) = cell(1) + i - (mapCells + 1)
                        cellaux(2) = cell(2) + j - (mapCells + 1)
                        cellaux(3) = cell(3) + k - (mapCells + 1)
                        if (num_dims < 3) cellaux(3) = 0
                        ! Ghost rows below the axis mirror rings already in the stencil
                        if (cyl_coord .and. y_cc(cellaux(2)) < 0._wp) cycle

                        !> Obtaining the cell volume
                        call s_get_char_vol(cellaux(1), cellaux(2), cellaux(3), lag_params%charwidth, vol)

                        !> Update values
                        charvol = charvol + vol
                        charpres = charpres + q_prim_vf(eqn_idx%E)%sf(cellaux(1), cellaux(2), cellaux(3))*vol
                        charvol2 = charvol2 + vol*q_beta(bub_q_idx%alphaf)%sf(cellaux(1), cellaux(2), cellaux(3))
                        charpres2 = charpres2 + q_prim_vf(eqn_idx%E)%sf(cellaux(1), cellaux(2), &
                                                          & cellaux(3))*vol*q_beta(bub_q_idx%alphaf)%sf(cellaux(1), cellaux(2), &
                                                          & cellaux(3))
                    end do
                end do
            end do
            f_pinfl = charpres2/charvol2
            vol = charvol
            dc = (3._wp*abs(vol)/(4._wp*pi))**(1._wp/3._wp)
        end if

        if (lag_params%pressure_corrector) then
            ! Valid if only one bubble exists per cell
            volgas = intfc_rad(bub_id, 2)**3._wp
            denom = intfc_rad(bub_id, 2)**2._wp
            term1 = bub_dphidt(bub_id)*intfc_rad(bub_id, 2)**2._wp
            term2 = intfc_vel(bub_id, 2)*intfc_rad(bub_id, 2)**2._wp

            Rbeq = volgas**(1._wp/3._wp)  ! surrogate bubble radius
            aux = dc**3._wp - Rbeq**3._wp
            term2 = term2/denom
            term2 = 3._wp/2._wp*term2**2._wp*Rbeq**3._wp*(1._wp - Rbeq/dc)/aux
            preterm1 = 3._wp/2._wp*Rbeq*(dc**2._wp - Rbeq**2._wp)/(aux*denom)

            ! Control volume radius
            if (ptype == 2) Romega = dc

            ! Getting p_inf
            if (ptype == 1) then
                f_pinfl = f_pinfl + preterm1*term1 + term2
            end if
        end if

    end subroutine s_get_pinf

    !> Advance the bubbles by one TVD RK stage with the stage coefficients coef (a row of rk_coef) and apply the boundaries. The
    !! last stage commits the step and updates the radius statistics.
    impure subroutine s_update_lagrange_tdv_rk(q_prim_vf, bc_type, stage, coef)

        type(scalar_field), dimension(sys_size), intent(in)        :: q_prim_vf
        type(integer_field), dimension(1:num_dims,1:2), intent(in) :: bc_type
        integer, intent(in)                                        :: stage
        real(wp), dimension(4), intent(in)                         :: coef
        integer                                                    :: k, q, cur

        cur = merge(1, 2, stage == 1)  ! Stage 1 starts from the committed level, later stages from the stage level
        $:GPU_PARALLEL_LOOP(private='[k, q]', copyin='[coef, cur, stage]')
        do k = 1, n_el_bubs_loc
            intfc_rad(k, 2) = f_lag_rk_stage(intfc_rad(k, cur), intfc_rad(k, 1), intfc_draddt(k), coef)
            intfc_vel(k, 2) = f_lag_rk_stage(intfc_vel(k, cur), intfc_vel(k, 1), intfc_dveldt(k), coef)
            gas_p(k, 2) = f_lag_rk_stage(gas_p(k, cur), gas_p(k, 1), gas_dpdt(k), coef)
            gas_mv(k, 2) = f_lag_rk_stage(gas_mv(k, cur), gas_mv(k, 1), gas_dmvdt(k), coef)
            if (moving_lag_bubbles) then
                do q = 1, num_dims
                    mtn_posPrev(k, q, 2) = mtn_pos(k, q, cur)
                    mtn_pos(k, q, 2) = f_lag_rk_stage(mtn_pos(k, q, cur), mtn_pos(k, q, 1), mtn_dposdt(k, q), coef)
                    mtn_vel(k, q, 2) = f_lag_rk_stage(mtn_vel(k, q, cur), mtn_vel(k, q, 1), mtn_dveldt(k, q), coef)
                end do
            end if
        end do
        $:END_GPU_PARALLEL_LOOP()

        if (moving_lag_bubbles) call s_enforce_EL_bubbles_boundary_conditions(q_prim_vf)
        if (stage == time_stepper) call s_copy_bubble_time_level(dest=1, src=2)
        call s_smear_voidfraction(bc_type)
        if (stage == time_stepper .and. lag_params%write_bubbles_stats) call s_calculate_lag_bubble_stats()

    end subroutine s_update_lagrange_tdv_rk

    !> Hand bubbles over between ranks, apply the domain boundaries and remove bubbles that left the liquid.
    impure subroutine s_enforce_EL_bubbles_boundary_conditions(q_prim_vf)

        type(scalar_field), dimension(sys_size), intent(in) :: q_prim_vf
        integer                                             :: k, dir, n_kept
        integer, dimension(3)                               :: cell
        real(wp), dimension(3)                              :: pos, s_loc

        call nvtxStartRange("LAG-BC")
        call nvtxStartRange("LAG-BC-DEV2HOST")
        $:GPU_UPDATE(host='[bub_R0, Rmax_stats, Rmin_stats, gas_mg, gas_betaT, gas_betaC, bub_dphidt, lag_id, gas_p, gas_mv, &
                     & intfc_rad, intfc_vel, mtn_pos, mtn_posPrev, mtn_vel, mtn_s, keep_bubble, n_el_bubs_loc, wrap_bubble_loc]')
        call nvtxEndRange

        ! Handle MPI transfer of bubbles going to another processor's local domain
        if (num_procs > 1) then
            call nvtxStartRange("LAG-BC-TRANSFER-LIST")
            call s_add_lag_entities_to_transfer_list(n_el_bubs_loc, mtn_pos(:,:,2), mtn_posPrev(:,:,2))
            call nvtxEndRange

            call nvtxStartRange("LAG-BC-SENDRECV")
            call s_mpi_sendrecv_lag_bubbles()
            call nvtxEndRange
        end if

        call nvtxStartRange("LAG-BC-HOST2DEV")
        $:GPU_UPDATE(device='[bub_R0, Rmax_stats, Rmin_stats, gas_mg, gas_betaT, gas_betaC, bub_dphidt, lag_id, gas_p, gas_mv, &
                     & intfc_rad, intfc_vel, mtn_pos, mtn_posPrev, mtn_vel, mtn_s, n_el_bubs_loc]')
        call nvtxEndRange

        $:GPU_PARALLEL_LOOP(private='[k, dir, cell, pos, s_loc]')
        do k = 1, n_el_bubs_loc
            keep_bubble(k) = 1
            do dir = 1, num_dims
                call s_apply_lag_entity_domain_bc(dir, mtn_pos(k, dir, 2), mtn_posPrev(k, dir, 2), intfc_rad(k, 2), &
                                                  & keep_bubble(k), wrap_bubble_loc(k, dir))
            end do

            if (keep_bubble(k) == 1) then
                ! Remove bubbles that are no longer in a liquid
                pos = mtn_pos(k,1:3,2)
                call s_locate_cell(pos, cell, s_loc)
                mtn_s(k,1:3,2) = s_loc

                if (q_prim_vf(eqn_idx%adv%beg)%sf(cell(1), cell(2), cell(3)) < (1._wp - lag_params%valmaxvoid)) then
                    keep_bubble(k) = 0
                end if
            end if
        end do
        $:END_GPU_PARALLEL_LOOP()

        if (n_el_bubs_loc > 0) then
            call nvtxStartRange("LAG-BC-DEV2HOST")
            $:GPU_UPDATE(host='[bub_R0, Rmax_stats, Rmin_stats, gas_mg, gas_betaT, gas_betaC, bub_dphidt, lag_id, gas_p, gas_mv, &
                         & intfc_rad, intfc_vel, mtn_pos, mtn_posPrev, mtn_vel, mtn_s, keep_bubble, n_el_bubs_loc, wrap_bubble_loc]')
            call nvtxEndRange

            ! Remove the entities with keep = 0 by moving the kept ones down
            n_kept = 0
            do k = 1, n_el_bubs_loc
                if (keep_bubble(k) == 1) then
                    n_kept = n_kept + 1
                    if (n_kept /= k) call s_copy_lag_bubble(n_kept, k)
                end if
            end do
            n_el_bubs_loc = n_kept
            call s_wrap_lag_entities_periodic(n_el_bubs_loc, wrap_bubble_loc, mtn_pos, mtn_posPrev)

            call nvtxStartRange("LAG-BC-HOST2DEV")
            $:GPU_UPDATE(device='[bub_R0, Rmax_stats, Rmin_stats, gas_mg, gas_betaT, gas_betaC, bub_dphidt, lag_id, gas_p, &
                         & gas_mv, intfc_rad, intfc_vel, mtn_pos, mtn_posPrev, mtn_vel, mtn_s, n_el_bubs_loc]')
            call nvtxEndRange
        end if

        $:GPU_PARALLEL_LOOP(private='[k, cell, pos, s_loc]')
        do k = 1, n_el_bubs_loc
            pos = mtn_pos(k,1:3,2)
            call s_locate_cell(pos, cell, s_loc)
            mtn_s(k,1:3,2) = s_loc
        end do
        $:END_GPU_PARALLEL_LOOP()

        call nvtxEndRange  ! LAG-BC

    end subroutine s_enforce_EL_bubbles_boundary_conditions

    !> Copy time level src into dest (1: committed u^n, 2: stage value)
    impure subroutine s_copy_bubble_time_level(dest, src)

        integer, intent(in) :: dest, src
        integer             :: k, ld, ls

        ! Local copies workaround ICE in NVHPC < 26.3

        ld = dest; ls = src
        $:GPU_PARALLEL_LOOP(private='[k]', copyin='[ld, ls]')
        do k = 1, n_el_bubs_loc
            gas_p(k, ld) = gas_p(k, ls)
            gas_mv(k, ld) = gas_mv(k, ls)
            intfc_rad(k, ld) = intfc_rad(k, ls)
            intfc_vel(k, ld) = intfc_vel(k, ls)
            mtn_pos(k,1:3,ld) = mtn_pos(k,1:3,ls)
            mtn_posPrev(k,1:3,ld) = mtn_posPrev(k,1:3,ls)
            mtn_vel(k,1:3,ld) = mtn_vel(k,1:3,ls)
            mtn_s(k,1:3,ld) = mtn_s(k,1:3,ls)
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_copy_bubble_time_level

    !> Bring the bubble state and void fraction to the host for a save, aborting on a negative or NaN radius.
    impure subroutine s_sync_bubbles_for_save()

        integer :: k

        $:GPU_UPDATE(host='[lag_id, mtn_pos, mtn_posPrev, mtn_vel, intfc_rad, intfc_vel, bub_R0, Rmax_stats, Rmin_stats, &
                     & bub_dphidt, gas_p, gas_mv, gas_mg, gas_betaT, gas_betaC]')
        $:GPU_UPDATE(host='[q_beta(bub_q_idx%alphaf)%sf]')

        do k = 1, n_el_bubs_loc
            if (ieee_is_nan(intfc_rad(k, 1)) .or. intfc_rad(k, 1) <= 0._wp) then
                call s_mpi_abort("Bubble radius is negative or NaN, please reduce dt.")
            end if
        end do

    end subroutine s_sync_bubbles_for_save

    !> Rank-local bounding box of Lagrangian bubble positions; pmin > pmax when the rank holds none.
    impure subroutine s_lag_cloud_bbox_local(pmin, pmax)

        real(wp), dimension(3), intent(out) :: pmin, pmax
        real(wp)                            :: x1n, x2n, x3n, x1x, x2x, x3x
        integer                             :: k

        x1n = huge(1._wp); x2n = huge(1._wp); x3n = huge(1._wp)
        x1x = -huge(1._wp); x2x = -huge(1._wp); x3x = -huge(1._wp)
        $:GPU_PARALLEL_LOOP(private='[k]', reduction='[[x1n, x2n, x3n], [x1x, x2x, x3x]]', reductionOp='[MIN, MAX]', copy='[x1n, &
                            & x2n, x3n, x1x, x2x, x3x]')
        do k = 1, n_el_bubs_loc
            x1n = min(x1n, mtn_pos(k, 1, 1)); x1x = max(x1x, mtn_pos(k, 1, 1))
            x2n = min(x2n, mtn_pos(k, 2, 1)); x2x = max(x2x, mtn_pos(k, 2, 1))
            x3n = min(x3n, mtn_pos(k, 3, 1)); x3x = max(x3x, mtn_pos(k, 3, 1))
        end do
        $:END_GPU_PARALLEL_LOOP()
        pmin = [x1n, x2n, x3n]; pmax = [x1x, x2x, x3x]

    end subroutine s_lag_cloud_bbox_local

    !> Compute the maximum and minimum radius of each bubble
    subroutine s_calculate_lag_bubble_stats()

        integer :: k

        $:GPU_PARALLEL_LOOP(private='[k]', reduction='[[Rmax_glb], [Rmin_glb]]', reductionOp='[MAX, MIN]', &
                            & copy='[Rmax_glb, Rmin_glb]')
        do k = 1, n_el_bubs_loc
            Rmax_glb = max(Rmax_glb, intfc_rad(k, 1)/bub_R0(k))
            Rmin_glb = min(Rmin_glb, intfc_rad(k, 1)/bub_R0(k))
            Rmax_stats(k) = max(Rmax_stats(k), intfc_rad(k, 1)/bub_R0(k))
            Rmin_stats(k) = min(Rmin_stats(k), intfc_rad(k, 1)/bub_R0(k))
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_calculate_lag_bubble_stats

    !> Send the bubbles on the transfer list to their new ranks and append the bubbles received from the neighbors (host data).
    impure subroutine s_mpi_sendrecv_lag_bubbles()

        integer :: q, n_send, n_recv

        call s_begin_lag_entity_exchange(n_send, n_recv)
        do q = 1, n_send
            call s_pack_lag_bubble(lag_send_ids(q), q)
        end do
        call s_exchange_lag_entities()
        do q = 1, n_recv
            n_el_bubs_loc = n_el_bubs_loc + 1
            call s_unpack_lag_bubble(n_el_bubs_loc, q)
            lag_id(n_el_bubs_loc, 2) = n_el_bubs_loc
        end do

        if (any(periodic_bc)) call s_wrap_lag_entity_positions(mtn_pos, mtn_posPrev, n_el_bubs_loc, 2)

    end subroutine s_mpi_sendrecv_lag_bubbles

    !> Pack bubble k into MPI send slot q, in the field order of s_unpack_lag_bubble
    impure subroutine s_pack_lag_bubble(k, q)

        integer, intent(in) :: k, q
        integer             :: offset, pos, ierr

#ifdef MFC_MPI
        offset = (q - 1)*p_var_size
        pos = 0
        call MPI_Pack(lag_id(k, 1), 1, MPI_INTEGER, p_send_buff(offset), p_var_size, pos, MPI_COMM_WORLD, ierr)
        #:for VARS, IDX, COUNT in LAG_BUBBLE_REALS
            #:for VAR in VARS
                call MPI_Pack(${VAR}$${IDX}$, ${COUNT}$, mpi_p, p_send_buff(offset), p_var_size, pos, MPI_COMM_WORLD, ierr)
            #:endfor
        #:endfor
#endif

    end subroutine s_pack_lag_bubble

    !> Unpack bubble k from MPI receive slot q, in the field order of s_pack_lag_bubble
    impure subroutine s_unpack_lag_bubble(k, q)

        integer, intent(in) :: k, q
        integer             :: offset, pos, ierr

#ifdef MFC_MPI
        offset = (q - 1)*p_var_size
        pos = 0
        call MPI_Unpack(p_recv_buff(offset), p_var_size, pos, lag_id(k, 1), 1, MPI_INTEGER, MPI_COMM_WORLD, ierr)
        #:for VARS, IDX, COUNT in LAG_BUBBLE_REALS
            #:for VAR in VARS
                call MPI_Unpack(p_recv_buff(offset), p_var_size, pos, ${VAR}$${IDX}$, ${COUNT}$, mpi_p, MPI_COMM_WORLD, ierr)
            #:endfor
        #:endfor
#endif

    end subroutine s_unpack_lag_bubble

    !> AMR, several ranks: copy each bubble that a block on another rank owns to that rank, a guest there for the stage.
    impure subroutine s_bubbles_EL_ship_guests()

        integer              :: q, ns, nr
        integer, allocatable :: idx(:), dest(:), tag(:,:), src(:), tin(:,:)

        n_lag_guest = 0
        if (num_procs == 1) return
        $:GPU_UPDATE(host='[bub_R0, Rmax_stats, Rmin_stats, gas_mg, gas_betaT, gas_betaC, bub_dphidt, lag_id, gas_p, gas_mv, &
                     & intfc_rad, intfc_vel, mtn_pos, mtn_posPrev, mtn_vel, mtn_s]')
        call s_lag_guest_sends(n_el_bubs_loc, ns, idx, dest, tag)
        call s_lag_reserve_send(ns)
        do q = 1, ns
            call s_pack_lag_bubble(idx(q), q)
        end do
        call s_lag_entity_alltoall(ns, dest, tag, nr, src, tin)
        do q = 1, nr
            call s_unpack_lag_bubble(n_el_bubs_loc + q, q)
        end do
        call s_lag_guest_keep(n_el_bubs_loc, nr, src, tin)
        $:GPU_UPDATE(device='[bub_R0, Rmax_stats, Rmin_stats, gas_mg, gas_betaT, gas_betaC, bub_dphidt, lag_id, gas_p, gas_mv, &
                     & intfc_rad, intfc_vel, mtn_pos, mtn_posPrev, mtn_vel, mtn_s]')

    end subroutine s_bubbles_EL_ship_guests

    !> AMR, several ranks: return the guests' stage results to the ranks holding them.
    impure subroutine s_bubbles_EL_return_guests()

        integer              :: g, k, nr, pos, offset, ierr
        integer, allocatable :: dest(:), tag(:,:), src(:), tin(:,:)

        if (num_procs == 1) return
        $:GPU_UPDATE(host='[intfc_draddt, intfc_dveldt, gas_dpdt, gas_dmvdt, bub_dphidt, mtn_dposdt, mtn_dveldt, mtn_vel]')
        call s_lag_reserve_send(n_lag_guest)
        allocate (dest(max(n_lag_guest, 1)), tag(2, max(n_lag_guest, 1)))
#ifdef MFC_MPI
        do g = 1, n_lag_guest
            k = n_el_bubs_loc + g
            dest(g) = lag_guest_src(g); tag(:,g) = [lag_guest_home(g), 0]
            offset = (g - 1)*p_var_size; pos = 0
            call MPI_Pack(intfc_draddt(k), 1, mpi_p, p_send_buff(offset), p_var_size, pos, MPI_COMM_WORLD, ierr)
            call MPI_Pack(intfc_dveldt(k), 1, mpi_p, p_send_buff(offset), p_var_size, pos, MPI_COMM_WORLD, ierr)
            call MPI_Pack(gas_dpdt(k), 1, mpi_p, p_send_buff(offset), p_var_size, pos, MPI_COMM_WORLD, ierr)
            call MPI_Pack(gas_dmvdt(k), 1, mpi_p, p_send_buff(offset), p_var_size, pos, MPI_COMM_WORLD, ierr)
            call MPI_Pack(bub_dphidt(k), 1, mpi_p, p_send_buff(offset), p_var_size, pos, MPI_COMM_WORLD, ierr)
            call MPI_Pack(mtn_dposdt(k,1:3), 3, mpi_p, p_send_buff(offset), p_var_size, pos, MPI_COMM_WORLD, ierr)
            call MPI_Pack(mtn_dveldt(k,1:3), 3, mpi_p, p_send_buff(offset), p_var_size, pos, MPI_COMM_WORLD, ierr)
            ! advected bubbles: the committed velocity is the fluid's (a guest's own committed state is stale on a last stage)
            if (lag_vel_model == 1) call MPI_Pack(mtn_vel(k,1:3,1), 3, mpi_p, p_send_buff(offset), p_var_size, pos, &
                & MPI_COMM_WORLD, ierr)
        end do
#endif
        call s_lag_entity_alltoall(n_lag_guest, dest, tag, nr, src, tin)
#ifdef MFC_MPI
        do g = 1, nr
            k = tin(1, g)
            offset = (g - 1)*p_var_size; pos = 0
            call MPI_Unpack(p_recv_buff(offset), p_var_size, pos, intfc_draddt(k), 1, mpi_p, MPI_COMM_WORLD, ierr)
            call MPI_Unpack(p_recv_buff(offset), p_var_size, pos, intfc_dveldt(k), 1, mpi_p, MPI_COMM_WORLD, ierr)
            call MPI_Unpack(p_recv_buff(offset), p_var_size, pos, gas_dpdt(k), 1, mpi_p, MPI_COMM_WORLD, ierr)
            call MPI_Unpack(p_recv_buff(offset), p_var_size, pos, gas_dmvdt(k), 1, mpi_p, MPI_COMM_WORLD, ierr)
            call MPI_Unpack(p_recv_buff(offset), p_var_size, pos, bub_dphidt(k), 1, mpi_p, MPI_COMM_WORLD, ierr)
            call MPI_Unpack(p_recv_buff(offset), p_var_size, pos, mtn_dposdt(k,1:3), 3, mpi_p, MPI_COMM_WORLD, ierr)
            call MPI_Unpack(p_recv_buff(offset), p_var_size, pos, mtn_dveldt(k,1:3), 3, mpi_p, MPI_COMM_WORLD, ierr)
            if (lag_vel_model == 1) call MPI_Unpack(p_recv_buff(offset), p_var_size, pos, mtn_vel(k,1:3,1), 3, mpi_p, &
                & MPI_COMM_WORLD, ierr)
        end do
#endif
        n_lag_guest = 0
        $:GPU_UPDATE(device='[intfc_draddt, intfc_dveldt, gas_dpdt, gas_dmvdt, bub_dphidt, mtn_dposdt, mtn_dveldt, mtn_vel]')

    end subroutine s_bubbles_EL_return_guests

    !> Copy a lag bubble from a src index to a destination index
    impure subroutine s_copy_lag_bubble(dest, src)

        integer, intent(in) :: src, dest

        bub_R0(dest) = bub_R0(src)
        Rmax_stats(dest) = Rmax_stats(src)
        Rmin_stats(dest) = Rmin_stats(src)
        gas_mg(dest) = gas_mg(src)
        gas_betaT(dest) = gas_betaT(src)
        gas_betaC(dest) = gas_betaC(src)
        bub_dphidt(dest) = bub_dphidt(src)
        lag_id(dest, 1) = lag_id(src, 1)
        gas_p(dest,1:2) = gas_p(src,1:2)
        gas_mv(dest,1:2) = gas_mv(src,1:2)
        intfc_rad(dest,1:2) = intfc_rad(src,1:2)
        intfc_vel(dest,1:2) = intfc_vel(src,1:2)
        mtn_vel(dest,1:3,1:2) = mtn_vel(src,1:3,1:2)
        mtn_s(dest,1:3,1:2) = mtn_s(src,1:3,1:2)
        mtn_pos(dest,1:3,1:2) = mtn_pos(src,1:3,1:2)
        mtn_posPrev(dest,1:3,1:2) = mtn_posPrev(src,1:3,1:2)
        wrap_bubble_loc(dest,:) = wrap_bubble_loc(src,:)

    end subroutine s_copy_lag_bubble

    impure subroutine s_finalize_lagrangian_solver()

        integer :: i

        do i = 1, bub_q_idx%num
            @:DEALLOCATE(q_beta(i)%sf)
            if (lag_params%kahan_summation) then
                @:DEALLOCATE(kahan_comp(i)%sf)
            end if
        end do
        @:DEALLOCATE(q_beta)
        if (lag_params%kahan_summation) then
            @:DEALLOCATE(kahan_comp)
        end if

        ! Deallocating space
        @:DEALLOCATE(lag_id)
        @:DEALLOCATE(bub_R0)
        @:DEALLOCATE(Rmax_stats)
        @:DEALLOCATE(Rmin_stats)
        @:DEALLOCATE(gas_mg)
        @:DEALLOCATE(gas_betaT)
        @:DEALLOCATE(gas_betaC)
        @:DEALLOCATE(bub_dphidt)
        @:DEALLOCATE(gas_p)
        @:DEALLOCATE(gas_mv)
        @:DEALLOCATE(intfc_rad)
        @:DEALLOCATE(intfc_vel)
        @:DEALLOCATE(mtn_pos)
        @:DEALLOCATE(mtn_posPrev)
        @:DEALLOCATE(mtn_vel)
        @:DEALLOCATE(mtn_s)
        @:DEALLOCATE(intfc_draddt)
        @:DEALLOCATE(intfc_dveldt)
        @:DEALLOCATE(gas_dpdt)
        @:DEALLOCATE(gas_dmvdt)
        @:DEALLOCATE(mtn_dposdt)
        @:DEALLOCATE(mtn_dveldt)

        call s_finalize_lag_gradient()
        @:DEALLOCATE(keep_bubble)
        @:DEALLOCATE(wrap_bubble_loc)

        if (lag_params%vel_model > 0 .and. lag_params%pressure_force) then
            @:DEALLOCATE(grad_p_x)
            @:DEALLOCATE(fd_coeff_x_pgrad)
            if (n > 0) then
                @:DEALLOCATE(grad_p_y)
                @:DEALLOCATE(fd_coeff_y_pgrad)
                if (num_dims == 3) then
                    @:DEALLOCATE(grad_p_z)
                    @:DEALLOCATE(fd_coeff_z_pgrad)
                end if
            end if
        end if

        @:DEALLOCATE(cell_list_start)
        @:DEALLOCATE(cell_list_count)
        @:DEALLOCATE(cell_list_idx)

    end subroutine s_finalize_lagrangian_solver

end module m_bubbles_EL
