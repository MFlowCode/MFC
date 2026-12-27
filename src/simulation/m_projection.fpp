!>
!! @file
!! @brief Contains module m_projection

#:include 'case.fpp'
#:include 'macros.fpp'

!> @brief All-Mach pressure projection, Fuster and Popinet JCP (2018): advection by a persistent face velocity, then the face-based
!! pressure equation p - rho*c^2*tau^2*div(rho_f^-1 grad p) = p_adv - rho*c^2*tau*div(u*_f), solved by m_multigrid
module m_projection

    use m_derived_types
    use m_global_parameters
    use m_mpi_proxy
    use m_variables_conversion
    use m_boundary_common
    use m_eos
    use m_body_forces
    use m_riemann_state
    use m_projection_helpers
    use m_multigrid
    use m_multigrid_levels, only: mg_lev, f_seam_rank
    use m_nvtx
    use m_constants
    use m_ibm, only: ib_markers, ib_pres_ft, f_ib_face_area, f_ib_stage_weight, moving_immersed_boundary_flag
    use m_ib_patches, only: s_decode_patch_periodicity, s_get_neighborhood_idx
    use m_helper, only: s_cross_product

    implicit none

    private; public :: s_initialize_projection_module, s_projection_rhs, s_projection_face_props, s_projection_heat, &
        & s_projection_apply, s_projection_dt_begin, s_finalize_projection_module

    real(wp), allocatable, dimension(:,:,:,:) :: u_face             !< face velocity; index j is the face between cells j and j+1
    real(wp), allocatable, dimension(:,:,:,:) :: u0_face            !< the face velocity that transported the current stage
    real(wp), allocatable, dimension(:,:,:)   :: divu_face, p_rate  !< div of u_face, and the pressure transport rate
    !> upwind pressure flux on the faces of one direction, then their acceleration in the correction
    real(wp), allocatable, dimension(:,:,:) :: face_flux
    real(wp), allocatable, dimension(:,:,:) :: p_stage, p_step0
    real(wp), allocatable, dimension(:,:,:) :: rhostar  !< star density with one ghost layer
    !> Right-hand side of the SPD pressure system. Its operator is assembled in the multigrid's finest level, mg_lev(1): the
    !! diagonal D_c in diag, and the face conductances A_f/(rho_f d_f) in cond_x, cond_y and cond_z, each cell holding its low faces
    real(wp), allocatable, dimension(:,:,:)          :: p_sys_rhs
    real(wp), allocatable, dimension(:,:,:)          :: p_guess   !< pressure-solve initial guess, then solution
    real(stp), allocatable, dimension(:,:,:), target :: p_solved  !< solved pressure, with ghosts for the halo
    type(scalar_field), dimension(1)                 :: p_solved_sf
    $:GPU_DECLARE(create='[p_solved_sf]')
    $:GPU_DECLARE(create='[u_face, u0_face, divu_face, p_rate, face_flux, p_stage, p_step0, rhostar, p_sys_rhs, p_guess]')
    $:GPU_DECLARE(create='[p_solved]')
    !> Well-balanced surface tension, set over one ghost layer: curvature (1) and |grad c| (2), both zero outside the interface band
    real(wp), allocatable, dimension(:,:,:,:) :: curv
    !> grad(alpha_1) (1:num_dims) and its magnitude (0), set over two ghost layers
    real(wp), allocatable, dimension(:,:,:,:) :: grad_alpha
    $:GPU_DECLARE(create='[curv, grad_alpha]')

    !> Boundary code of each domain face, low (1) and high (2) side, copied from bc_type: walls and boundary patches per face
    integer, allocatable, dimension(:,:,:) :: bc_face_x, bc_face_y, bc_face_z
    $:GPU_DECLARE(create='[bc_face_x, bc_face_y, bc_face_z]')
    !> Extrapolation (-3) faces with bc_[x,y,z]%pres_out set are pressure outlets: the solve couples them to a ghost at pres_out
    logical, dimension(3)  :: has_pres_out
    real(wp), dimension(3) :: pres_out
    logical, dimension(3)  :: seam_lo, seam_hi  !< that side couples to another rank or, periodically, to this one
    $:GPU_DECLARE(create='[has_pres_out, pres_out, seam_lo, seam_hi]')
    !> Nonzero in immersed-boundary cells, ghosts included. A face touching one is a wall to the projection (f_face_code); the
    !! ghost-cell method sets the velocity condition at the true surface
    integer, allocatable, dimension(:,:,:) :: body_cell
    $:GPU_DECLARE(create='[body_cell]')
    logical :: faces_ready       !< u_face has been seeded from the cell velocities
    logical :: well_balanced_st  !< well-balanced surface tension
    $:GPU_DECLARE(create='[well_balanced_st]')
    !> Loop bounds by direction d: face_bounds(:, d) spans the d faces (-1 to m, n, p along d); plane_bounds(:, d, plane_*) one
    !! plane normal to d (m_constants)
    type(int_bounds_info), dimension(3, 3)                                         :: face_bounds
    type(int_bounds_info), dimension(3, 3,proj_plane_ghost_lo:proj_plane_ghost_hi) :: plane_bounds
    !> The cells and g ghost layers (g = 1, 2) in each active direction: ghost_bounds(:, g)
    type(int_bounds_info), dimension(3, 2) :: ghost_bounds
    $:GPU_DECLARE(create='[face_bounds, plane_bounds, ghost_bounds]')

contains

    !> Allocates the projection's face and pressure arrays and sets its boundary data and loop bounds
    impure subroutine s_initialize_projection_module()

        integer :: n_ghost

        @:ALLOCATE(u_face(idwbuff(1)%beg:idwbuff(1)%end, idwbuff(2)%beg:idwbuff(2)%end, idwbuff(3)%beg:idwbuff(3)%end, 1:num_dims))
        @:ALLOCATE(u0_face(idwbuff(1)%beg:idwbuff(1)%end, idwbuff(2)%beg:idwbuff(2)%end, idwbuff(3)%beg:idwbuff(3)%end, 1:num_dims))
        @:ALLOCATE(divu_face(0:m, 0:n, 0:p), p_rate(0:m, 0:n, 0:p), p_stage(0:m, 0:n, 0:p), p_step0(0:m, 0:n, 0:p))
        @:ALLOCATE(face_flux(idwbuff(1)%beg:idwbuff(1)%end, idwbuff(2)%beg:idwbuff(2)%end, idwbuff(3)%beg:idwbuff(3)%end), &
                   & rhostar(idwbuff(1)%beg:idwbuff(1)%end, idwbuff(2)%beg:idwbuff(2)%end, idwbuff(3)%beg:idwbuff(3)%end))
        @:ALLOCATE(p_sys_rhs(0:m, 0:n, 0:p), p_guess(0:m, 0:n, 0:p))
        @:ALLOCATE(p_solved(idwbuff(1)%beg:idwbuff(1)%end, idwbuff(2)%beg:idwbuff(2)%end, idwbuff(3)%beg:idwbuff(3)%end))

        ! Zeroed so that copying u_face over the whole buffer (s_projection_apply) never moves unset values
        u_face = 0._wp
        $:GPU_UPDATE(device='[u_face]')

        p_solved_sf(1)%sf => p_solved  ! Alias to reuse existing buffer population routine
        $:GPU_ENTER_DATA(copyin='[p_solved_sf(1)%sf]')
        $:GPU_ENTER_DATA(attach='[p_solved_sf(1)%sf]')

        #:for NORM_DIR, XYZ in [(1, 'x'), (2, 'y'), (3, 'z')]
            seam_lo(${NORM_DIR}$) = f_seam_rank(bc_${XYZ}$%beg, num_dims >= ${NORM_DIR}$) >= 0
            seam_hi(${NORM_DIR}$) = f_seam_rank(bc_${XYZ}$%end, num_dims >= ${NORM_DIR}$) >= 0
            has_pres_out(${NORM_DIR}$) = .not. f_is_default(bc_${XYZ}$%pres_out) .and. num_dims >= ${NORM_DIR}$
            pres_out(${NORM_DIR}$) = merge(bc_${XYZ}$%pres_out, 0._wp, has_pres_out(${NORM_DIR}$))
        #:endfor
        $:GPU_UPDATE(device='[has_pres_out, pres_out, seam_lo, seam_hi, proj_woods_modulus]')
        call s_initialize_multigrid_module()

        @:ALLOCATE(bc_face_x(0:n, 0:p, 1:2), bc_face_y(0:merge(m, 0, n > 0), 0:p, 1:2), bc_face_z(0:merge(m, 0, p > 0), &
                   & 0:merge(n, 0, p > 0), 1:2))
        faces_ready = .false.
        ! Zero without bodies. Kernels read it and pass the values on: a device routine reading it saw no bodies (NVHPC)
        @:ALLOCATE(body_cell(idwbuff(1)%beg:idwbuff(1)%end, idwbuff(2)%beg:idwbuff(2)%end, idwbuff(3)%beg:idwbuff(3)%end))
        body_cell = 0
        $:GPU_UPDATE(device='[body_cell]')
        do n_ghost = 1, 2
            ghost_bounds(:,n_ghost)%beg = 0
            ghost_bounds(1, n_ghost)%end = m
            ghost_bounds(2, n_ghost)%end = n
            ghost_bounds(3, n_ghost)%end = p
        end do
        #:for NORM_DIR, LAST in [(1, 'm'), (2, 'n'), (3, 'p')]
            if (num_dims >= ${NORM_DIR}$) then
                call s_proj_set_bounds(${NORM_DIR}$, -1, ${LAST}$, face_bounds(:,${NORM_DIR}$))
                call s_proj_set_bounds(${NORM_DIR}$, -1, -1, plane_bounds(:,${NORM_DIR}$, proj_plane_ghost_lo))
                call s_proj_set_bounds(${NORM_DIR}$, 0, 0, plane_bounds(:,${NORM_DIR}$, proj_plane_first))
                call s_proj_set_bounds(${NORM_DIR}$, ${LAST}$, ${LAST}$, plane_bounds(:,${NORM_DIR}$, proj_plane_last))
                call s_proj_set_bounds(${NORM_DIR}$, ${LAST}$ + 1, ${LAST}$ + 1, plane_bounds(:,${NORM_DIR}$, proj_plane_ghost_hi))
                do n_ghost = 1, 2
                    ghost_bounds(${NORM_DIR}$, n_ghost)%beg = -n_ghost
                    ghost_bounds(${NORM_DIR}$, n_ghost)%end = ${LAST}$ + n_ghost
                end do
            end if
        #:endfor
        $:GPU_UPDATE(device='[face_bounds, plane_bounds, ghost_bounds]')

        well_balanced_st = surface_tension .and. surface_tension_model == surface_tension_model_csf
        $:GPU_UPDATE(device='[well_balanced_st]')
        if (well_balanced_st) then
            @:ALLOCATE(curv(idwbuff(1)%beg:idwbuff(1)%end, idwbuff(2)%beg:idwbuff(2)%end, idwbuff(3)%beg:idwbuff(3)%end, 1:2))
            @:ALLOCATE(grad_alpha(idwbuff(1)%beg:idwbuff(1)%end, idwbuff(2)%beg:idwbuff(2)%end, idwbuff(3)%beg:idwbuff(3)%end, 0:3))
        else
            @:ALLOCATE(curv(0:0, 0:0, 0:0, 1:2), grad_alpha(0:0, 0:0, 0:0, 0:3))
        end if

        ! The adaptive step starts acoustic-limited, so it always ramps up to its advective size
        if (cfl_adap_dt .and. ramp_ratio <= 0._wp) ramp_ratio = proj_ramp_default

    end subroutine s_initialize_projection_module

    !> Before the cell loop of s_compute_dt: the sound-speed divisor (the acoustics are implicit, so only the flow limits dt, up to
    !! an optional cap of proj_max_acfl times the acoustic step; 0 drops the sound speed), whether this is the acoustic seeding
    !! step, and the body-force bound on the inviscid candidate
    impure subroutine s_projection_dt_begin(c_div, seeding, icfl_dt)

        real(wp), intent(out)   :: c_div
        real(wp), intent(inout) :: icfl_dt
        logical, intent(out)    :: seeding
        real(wp)                :: amax, hmin

        ! The first adaptive step of a fresh start is acoustic-limited: from rest nothing bounds the pressure-driven accelerations.
        ! A restart resumes at mytime > 0 and takes its first step from its state

        seeding = cfl_adap_dt .and. mytime <= 0._wp
        c_div = merge(1._wp, max(proj_max_acfl, 0._wp), seeding)

        ! A body force, not the sound speed, bounds dt for fluid starting from rest: a parcel accelerated from rest over one step
        ! then moves at most cfl_target**2/2 cells
        if (bodyForces) then
            amax = 0._wp
            #:for XYZ in ['x', 'y', 'z']
                if (bf_${XYZ}$) amax = amax + (abs(g_${XYZ}$) + abs(k_${XYZ}$))**2
            #:endfor
            hmin = minval(dx(0:m))
            if (n > 0) hmin = min(hmin, minval(dy(0:n)))
            if (p > 0) hmin = min(hmin, minval(dz(0:p)))
            if (amax > 0._wp) icfl_dt = min(icfl_dt, cfl_target*sqrt(hmin/sqrt(amax)))
        end if

    end subroutine s_projection_dt_begin

    !> Copy each domain face's boundary code from bc_type and the body cells from ib_markers, both set on the host
    impure subroutine s_projection_face_codes(bc_type)

        type(integer_field), dimension(1:num_dims,1:2), intent(in) :: bc_type
        integer                                                    :: side

        do side = 1, 2
            bc_face_x(:,:,side) = int(bc_type(1, side)%sf(0,:,:))
            if (num_dims > 1) bc_face_y(:,:,side) = int(bc_type(2, side)%sf(0:m,0,:))
            if (num_dims > 2) bc_face_z(:,:,side) = int(bc_type(3, side)%sf(0:m,0:n,0))
        end do
        $:GPU_UPDATE(device='[bc_face_x, bc_face_y, bc_face_z]')

        ! Mark the body cells
        if (ib) then
            body_cell = ib_markers%sf(idwbuff(1)%beg:idwbuff(1)%end,idwbuff(2)%beg:idwbuff(2)%end,idwbuff(3)%beg:idwbuff(3)%end)
            $:GPU_UPDATE(device='[body_cell]')
        end if

    end subroutine s_projection_face_codes

    !> Face velocity from the average of the cell velocities either side (primitive velocities, with ghosts)
    subroutine s_projection_init_faces(q_prim_vf)

        type(scalar_field), dimension(sys_size), intent(in) :: q_prim_vf
        integer                                             :: mom_idx, j, k, l

        #:for NORM_DIR, STENCIL_VAR, COORDS in &
                [(1, 'j', '{STENCIL_IDX}, k, l'), &
                 (2, 'k', 'j, {STENCIL_IDX}, l'), &
                 (3, 'l', 'j, k, {STENCIL_IDX}')]
            #:set SV = STENCIL_VAR
            #:set SF = lambda offs: COORDS.format(STENCIL_IDX = SV + offs)
            if (num_dims >= ${NORM_DIR}$) then
                mom_idx = eqn_idx%mom%beg + ${NORM_DIR - 1}$
                $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]')
                do l = face_bounds(3, ${NORM_DIR}$)%beg, face_bounds(3, ${NORM_DIR}$)%end
                    do k = face_bounds(2, ${NORM_DIR}$)%beg, face_bounds(2, ${NORM_DIR}$)%end
                        do j = face_bounds(1, ${NORM_DIR}$)%beg, face_bounds(1, ${NORM_DIR}$)%end
                            u_face(j, k, l, ${NORM_DIR}$) = 0.5_wp*(real(q_prim_vf(mom_idx)%sf(j, k, l), &
                                   & wp) + real(q_prim_vf(mom_idx)%sf(${SF(' + 1')}$), wp))
                            if (f_wall_face(f_face_code(f_face_bc(${NORM_DIR}$, j, k, l), body_cell(j, k, l), &
                                & body_cell(${SF(' + 1')}$)))) u_face(j, k, l, ${NORM_DIR}$) = 0._wp
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if
        #:endfor

    end subroutine s_projection_init_faces

    !> A Dirichlet (-17) face carries the normal velocity of its ghost cell, which s_dirichlet sets from the boundary buffer and its
    !! inflow ramp
    subroutine s_dirichlet_faces(q_prim_vf)

        type(scalar_field), dimension(sys_size), intent(in) :: q_prim_vf
        integer                                             :: mom_idx, j, k, l

        #:for NORM_DIR, XYZ, STENCIL_VAR, COORDS, BC_COORDS in &
                [(1, 'x', 'j', '{STENCIL_IDX}, k, l', 'k, l'), &
                 (2, 'y', 'k', 'j, {STENCIL_IDX}, l', 'j, l'), &
                 (3, 'z', 'l', 'j, k, {STENCIL_IDX}', 'j, k')]
            #:set SV = STENCIL_VAR
            #:set SF = lambda offs: COORDS.format(STENCIL_IDX = SV + offs)
            if (num_dims >= ${NORM_DIR}$) then
                mom_idx = eqn_idx%mom%beg + ${NORM_DIR - 1}$
                #:for S, IP, GHOST in [(1, 'proj_plane_ghost_lo', ''), (2, 'proj_plane_last', ' + 1')]
                    $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]')
                    do l = plane_bounds(3, ${NORM_DIR}$, ${IP}$)%beg, plane_bounds(3, ${NORM_DIR}$, ${IP}$)%end
                        do k = plane_bounds(2, ${NORM_DIR}$, ${IP}$)%beg, plane_bounds(2, ${NORM_DIR}$, ${IP}$)%end
                            do j = plane_bounds(1, ${NORM_DIR}$, ${IP}$)%beg, plane_bounds(1, ${NORM_DIR}$, ${IP}$)%end
                                if (bc_face_${XYZ}$(${BC_COORDS}$, ${S}$) == BC_DIRICHLET) then
                                    u_face(j, k, l, ${NORM_DIR}$) = real(q_prim_vf(mom_idx)%sf(${SF(GHOST)}$), wp)
                                end if
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()
                #:endfor
            end if
        #:endfor

    end subroutine s_dirichlet_faces

    !> Boundary code of the face between cell (j, k, l) and the next one in direction dir: negative on a physical boundary,
    !! non-negative inside the domain (0) and on rank seams (the neighboring rank)
    pure function f_face_bc(dir, j, k, l) result(code)

        $:GPU_ROUTINE(function_name='f_face_bc', parallelism='[seq]', cray_inline=True)

        integer, intent(in) :: dir, j, k, l
        integer             :: code

        code = 0
        select case (dir)
        case (1)
            if (j == -1) code = bc_face_x(k, l, 1)
            if (j == m) code = bc_face_x(k, l, 2)
        case (2)
            if (k == -1) code = bc_face_y(j, l, 1)
            if (k == n) code = bc_face_y(j, l, 2)
        case (3)
            if (l == -1) code = bc_face_z(j, k, 1)
            if (l == p) code = bc_face_z(j, k, 2)
        end select

    end function f_face_bc

    !> Advective RHS of one direction sweep, upwinded on the face velocity; energy is rebuilt from p after the pressure solve
    subroutine s_projection_rhs(id, qL_prim_rs_vf, qR_prim_rs_vf, q_prim_vf, rhs_vf, bc_type)

        integer, intent(in) :: id
        real(wp), dimension(idwbuff(1)%beg:,idwbuff(2)%beg:,idwbuff(3)%beg:,1:), intent(in) :: qL_prim_rs_vf, qR_prim_rs_vf
        type(scalar_field), dimension(sys_size), intent(in) :: q_prim_vf
        type(scalar_field), dimension(sys_size), intent(inout) :: rhs_vf
        type(integer_field), dimension(1:num_dims,1:2), intent(in) :: bc_type
        real(wp) :: u_f, alpha_up, alpha_rho_up, mass_flux
        logical :: upwind_l, body_stencil, near_body
        integer :: i, j, k, l, offs, n_recon

        if (id == 1) then
            if (.not. faces_ready) then
                call s_projection_face_codes(bc_type)
                call s_projection_init_faces(q_prim_vf)
                faces_ready = .true.
            end if
            $:GPU_PARALLEL_LOOP(collapse=3, private='[i, j, k, l]')
            do l = 0, p
                do k = 0, n
                    do j = 0, m
                        divu_face(j, k, l) = f_div_u_face(j, k, l)
                        p_stage(j, k, l) = real(q_prim_vf(eqn_idx%E)%sf(j, k, l), wp)
                        ! Transport sources q*div(u), which make alpha and p advect rather than compress
                        p_rate(j, k, l) = p_stage(j, k, l)*divu_face(j, k, l)
                        $:GPU_LOOP(parallelism='[seq]')
                        do i = 1, sys_size
                            rhs_vf(i)%sf(j, k, l) = 0._stp
                        end do
                        $:GPU_LOOP(parallelism='[seq]')
                        do i = eqn_idx%adv%beg, eqn_idx%adv%end
                            rhs_vf(i)%sf(j, k, l) = real(real(q_prim_vf(i)%sf(j, k, l), wp)*divu_face(j, k, l), stp)
                        end do
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
            call s_dirichlet_faces(q_prim_vf)
        end if

        ! With several fluids, a cell whose reconstruction stencil reaches an immersed boundary sends its own partial densities
        ! and volume fractions through its outflow faces: face states built from the ghost cells can drain a phase past empty
        body_stencil = ib .and. num_fluids > 1
        n_recon = merge(weno_polyn, muscl_polyn, recon_type == recon_type_weno)

        #:for NORM_DIR, XYZ, STENCIL_VAR, COORDS in &
                [(1, 'x', 'j', '{STENCIL_IDX}, k, l'), &
                 (2, 'y', 'k', 'j, {STENCIL_IDX}, l'), &
                 (3, 'z', 'l', 'j, k, {STENCIL_IDX}')]
            #:set SV = STENCIL_VAR
            #:set SF = lambda offs: COORDS.format(STENCIL_IDX = SV + offs)
            if (id == ${NORM_DIR}$) then
                ! Face fluxes. Left state of a face is the right edge of the cell before it, right state the left edge of the next
                $:GPU_PARALLEL_LOOP(collapse=3, private='[i, j, k, l, offs, u_f, alpha_up, alpha_rho_up, mass_flux, upwind_l, &
                                    & near_body]', firstprivate='[body_stencil, n_recon]')
                do l = face_bounds(3, ${NORM_DIR}$)%beg, face_bounds(3, ${NORM_DIR}$)%end
                    do k = face_bounds(2, ${NORM_DIR}$)%beg, face_bounds(2, ${NORM_DIR}$)%end
                        do j = face_bounds(1, ${NORM_DIR}$)%beg, face_bounds(1, ${NORM_DIR}$)%end
                            u_f = u_face(j, k, l, ${NORM_DIR}$)
                            upwind_l = u_f >= 0._wp
                            ! Does the upwind cell's stencil reach a body
                            near_body = .false.
                            if (body_stencil) then
                                $:GPU_LOOP(parallelism='[seq]')
                                do offs = -n_recon, n_recon
                                    if (upwind_l) then
                                        near_body = near_body .or. body_cell(${SF(' + offs')}$) /= 0
                                    else
                                        near_body = near_body .or. body_cell(${SF(' + 1 + offs')}$) /= 0
                                    end if
                                end do
                            end if
                            mass_flux = 0._wp
                            $:GPU_LOOP(parallelism='[seq]')
                            do i = 1, num_fluids
                                ! Upwind the partial densities directly: alpha_rho/alpha is a ratio of round-off where a phase
                                ! vanishes, and injects mass
                                if (near_body .and. upwind_l) then
                                    alpha_up = real(q_prim_vf(eqn_idx%adv%beg + i - 1)%sf(j, k, l), wp)
                                    alpha_rho_up = real(q_prim_vf(i)%sf(j, k, l), wp)
                                else if (near_body) then
                                    alpha_up = real(q_prim_vf(eqn_idx%adv%beg + i - 1)%sf(${SF(' + 1')}$), wp)
                                    alpha_rho_up = real(q_prim_vf(i)%sf(${SF(' + 1')}$), wp)
                                else if (upwind_l) then
                                    alpha_up = qL_prim_rs_vf(j, k, l, eqn_idx%adv%beg + i - 1)
                                    alpha_rho_up = qL_prim_rs_vf(j, k, l, i)
                                else
                                    alpha_up = qR_prim_rs_vf(${SF(' + 1')}$, eqn_idx%adv%beg + i - 1)
                                    alpha_rho_up = qR_prim_rs_vf(${SF(' + 1')}$, i)
                                end if
                                flux_rs_vf(j, k, l, eqn_idx%adv%beg + i - 1) = alpha_up*u_f
                                flux_rs_vf(j, k, l, i) = alpha_rho_up*u_f
                                mass_flux = mass_flux + alpha_rho_up*u_f
                            end do
                            ! Momentum rides on the summed mass flux, so mass and momentum move with one operator
                            $:GPU_LOOP(parallelism='[seq]')
                            do i = 1, num_dims
                                if (upwind_l) then
                                    flux_rs_vf(j, k, l, eqn_idx%mom%beg + i - 1) = mass_flux*qL_prim_rs_vf(j, k, l, &
                                               & eqn_idx%mom%beg + i - 1)
                                else
                                    flux_rs_vf(j, k, l, eqn_idx%mom%beg + i - 1) = mass_flux*qR_prim_rs_vf(${SF(' + 1')}$, &
                                               & eqn_idx%mom%beg + i - 1)
                                end if
                            end do
                            if (upwind_l) then
                                face_flux(j, k, l) = u_f*qL_prim_rs_vf(j, k, l, eqn_idx%E)
                            else
                                face_flux(j, k, l) = u_f*qR_prim_rs_vf(${SF(' + 1')}$, eqn_idx%E)
                            end if
                            ! The color function is not reconstructed; upwind its cell value
                            if (surface_tension) then
                                if (upwind_l) then
                                    flux_rs_vf(j, k, l, eqn_idx%c) = u_f*real(q_prim_vf(eqn_idx%c)%sf(j, k, l), wp)
                                else
                                    flux_rs_vf(j, k, l, eqn_idx%c) = u_f*real(q_prim_vf(eqn_idx%c)%sf(${SF(' + 1')}$), wp)
                                end if
                            end if
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()

                $:GPU_PARALLEL_LOOP(collapse=3, private='[i, j, k, l]')
                do l = 0, p
                    do k = 0, n
                        do j = 0, m
                            $:GPU_LOOP(parallelism='[seq]')
                            do i = 1, sys_size
                                ! Energy is rebuilt from the solved pressure, not transported
                                if (i /= eqn_idx%E .and. .not. (model_eqns == model_eqns_6eq .and. i >= eqn_idx%int_en%beg &
                                    & .and. i <= eqn_idx%int_en%end)) then
                                    rhs_vf(i)%sf(j, k, l) = rhs_vf(i)%sf(j, k, l) + real((flux_rs_vf(${SF(' - 1')}$, &
                                           & i) - flux_rs_vf(j, k, l, i))/d${XYZ}$(${SV}$), stp)
                                end if
                            end do
                            p_rate(j, k, l) = p_rate(j, k, l) + (face_flux(${SF(' - 1')}$) - face_flux(j, k, l))/d${XYZ}$(${SV}$)
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if
        #:endfor

    end subroutine s_projection_rhs

    !> Face data that the viscous and capillary source fluxes otherwise take from a Riemann solve: interface Reynolds numbers, the
    !! mean face velocity, and for surface tension the face velocity whose divergence makes the color function advect
    subroutine s_projection_face_props(id, qL_prim_rs_vf, qR_prim_rs_vf)

        integer, intent(in)                                                                 :: id
        real(wp), dimension(idwbuff(1)%beg:,idwbuff(2)%beg:,idwbuff(3)%beg:,1:), intent(in) :: qL_prim_rs_vf, qR_prim_rs_vf

        #:if not MFC_CASE_OPTIMIZATION and FIXED_BOUNDS
            real(wp), dimension(3) :: alpha_L, alpha_R
        #:else
            real(wp), dimension(num_fluids) :: alpha_L, alpha_R
        #:endif
        real(wp), dimension(2) :: Re_L, Re_R
        integer                :: i, j, k, l

        #:for NORM_DIR, STENCIL_VAR, COORDS in &
                [(1, 'j', '{STENCIL_IDX}, k, l'), &
                 (2, 'k', 'j, {STENCIL_IDX}, l'), &
                 (3, 'l', 'j, k, {STENCIL_IDX}')]
            #:set SV = STENCIL_VAR
            #:set SF = lambda offs: COORDS.format(STENCIL_IDX = SV + offs)
            if (id == ${NORM_DIR}$) then
                $:GPU_PARALLEL_LOOP(collapse=3, private='[i, j, k, l, alpha_L, alpha_R, Re_L, Re_R]')
                do l = face_bounds(3, ${NORM_DIR}$)%beg, face_bounds(3, ${NORM_DIR}$)%end
                    do k = face_bounds(2, ${NORM_DIR}$)%beg, face_bounds(2, ${NORM_DIR}$)%end
                        do j = face_bounds(1, ${NORM_DIR}$)%beg, face_bounds(1, ${NORM_DIR}$)%end
                            if (viscous) then
                                $:GPU_LOOP(parallelism='[seq]')
                                do i = 1, num_fluids
                                    alpha_L(i) = qL_prim_rs_vf(j, k, l, eqn_idx%adv%beg + i - 1)
                                    alpha_R(i) = qR_prim_rs_vf(${SF(' + 1')}$, eqn_idx%adv%beg + i - 1)
                                end do
                                call s_compute_interface_reynolds(alpha_L, Re_L)
                                call s_compute_interface_reynolds(alpha_R, Re_R)
                                $:GPU_LOOP(parallelism='[seq]')
                                do i = 1, 2
                                    Re_avg_rs_vf(j, k, l, i) = 2._wp/(1._wp/Re_L(i) + 1._wp/Re_R(i))
                                end do
                            end if
                            $:GPU_LOOP(parallelism='[seq]')
                            do i = 1, num_vels
                                vel_src_rs_vf(j, k, l, i) = 0.5_wp*(qL_prim_rs_vf(j, k, l, &
                                              & eqn_idx%mom%beg + i - 1) + qR_prim_rs_vf(${SF(' + 1')}$, eqn_idx%mom%beg + i - 1))
                            end do
                            if (surface_tension) flux_src_rs_vf(j, k, l, eqn_idx%adv%beg) = u_face(j, k, l, ${NORM_DIR}$)
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if
        #:endfor

    end subroutine s_projection_face_props

    !> Conduction heating of one sweep: p_rate gains -div(flux_src_rs_vf(E))/Gamma, since d(rho e) = Gamma dp at fixed alpha and
    !! densities
    subroutine s_projection_heat(id, q_prim_vf)

        integer, intent(in)                                 :: id
        type(scalar_field), dimension(sys_size), intent(in) :: q_prim_vf
        real(wp)                                            :: rho, gamma, pi_inf, qv

        #:if not MFC_CASE_OPTIMIZATION and FIXED_BOUNDS
            real(wp), dimension(3) :: alpha_rho, alpha
        #:else
            real(wp), dimension(num_fluids) :: alpha_rho, alpha
        #:endif
        integer :: j, k, l

        #:for NORM_DIR, XYZ, STENCIL_VAR, COORDS in &
                [(1, 'x', 'j', '{STENCIL_IDX}, k, l'), &
                 (2, 'y', 'k', 'j, {STENCIL_IDX}, l'), &
                 (3, 'z', 'l', 'j, k, {STENCIL_IDX}')]
            #:set SV = STENCIL_VAR
            #:set SF = lambda offs: COORDS.format(STENCIL_IDX = SV + offs)
            if (id == ${NORM_DIR}$) then
                $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, rho, gamma, pi_inf, qv, alpha_rho, alpha]')
                do l = 0, p
                    do k = 0, n
                        do j = 0, m
                            call s_compute_species_fraction(q_prim_vf, j, k, l, alpha_rho, alpha)
                            call s_compute_mixture_coefficients(alpha_rho, alpha, rho, gamma, pi_inf, qv)
                            p_rate(j, k, l) = p_rate(j, k, l) + (flux_src_rs_vf(${SF(' - 1')}$, eqn_idx%E) - flux_src_rs_vf(j, k, &
                                   & l, eqn_idx%E))/(d${XYZ}$(${SV}$)*gamma)
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if
        #:endfor

    end subroutine s_projection_heat

    !> Divergence of the face velocity in cell (j, k, l): the one operator the transport sources and the pressure equation share
    pure function f_div_u_face(j, k, l) result(div_u)

        $:GPU_ROUTINE(function_name='f_div_u_face', parallelism='[seq]', cray_inline=True)

        integer, intent(in) :: j, k, l
        real(wp)            :: div_u

        div_u = (u_face(j, k, l, 1) - u_face(j - 1, k, l, 1))/dx(j)
        if (num_dims > 1) div_u = div_u + (u_face(j, k, l, 2) - u_face(j, k - 1, l, 2))/dy(k)
        if (num_dims > 2) div_u = div_u + (u_face(j, k, l, 3) - u_face(j, k, l - 1, 3))/dz(l)

    end function f_div_u_face

    !> Six-equation mixture modulus of a cell at pressure pres
    function f_six_eqn_modulus(alpha_rho, alpha, pres) result(kmix)

        $:GPU_ROUTINE(function_name='f_six_eqn_modulus', parallelism='[seq]', cray_inline=True)

        #:if not MFC_CASE_OPTIMIZATION and FIXED_BOUNDS
            real(wp), dimension(3), intent(in) :: alpha_rho, alpha
        #:else
            real(wp), dimension(num_fluids), intent(in) :: alpha_rho, alpha
        #:endif
        real(wp), intent(in) :: pres
        real(wp)             :: kmix, kk, a, r
        integer              :: i

        kmix = 0._wp
        $:GPU_LOOP(parallelism='[seq]')
        do i = 1, num_fluids
            a = alpha(i); r = alpha_rho(i)
            call s_phase_bulk_modulus(pres, a, r, i, kk)
            if (proj_woods_modulus) then
                kmix = kmix + max(a, 0._wp)/max(kk, sgm_eps)
            else
                kmix = kmix + max(a, 0._wp)*kk
            end if
        end do
        if (proj_woods_modulus) kmix = 1._wp/max(kmix, sgm_eps)
        kmix = max(kmix, sgm_eps)

    end function f_six_eqn_modulus

    !> Capillary acceleration of the face between cells (j, k, l) and (j2, k2, l2), their centres dist apart
    pure function f_face_capillary(j, k, l, j2, k2, l2, dist, q_cons_vf) result(acc)

        $:GPU_ROUTINE(function_name='f_face_capillary', parallelism='[seq]', cray_inline=True)

        integer, intent(in)                                 :: j, k, l, j2, k2, l2
        real(wp), intent(in)                                :: dist
        type(scalar_field), dimension(sys_size), intent(in) :: q_cons_vf
        real(wp)                                            :: acc

        acc = f_capillary_accel(curv(j, k, l, 1), curv(j2, k2, l2, 1), curv(j, k, l, 2), curv(j2, k2, l2, 2), &
                                & real(q_cons_vf(eqn_idx%adv%beg)%sf(j, k, l), wp), real(q_cons_vf(eqn_idx%adv%beg)%sf(j2, k2, &
                                & l2), wp), rhostar(j, k, l), rhostar(j2, k2, l2), dist)

    end function f_face_capillary

    !> Interface normal component d at cell (j, k, l), from grad_alpha
    pure function f_interface_normal(d, j, k, l) result(n_d)

        $:GPU_ROUTINE(function_name='f_interface_normal', parallelism='[seq]', cray_inline=True)

        integer, intent(in) :: d, j, k, l
        real(wp)            :: n_d

        n_d = f_normal(grad_alpha(j, k, l, d), grad_alpha(j, k, l, 0))

    end function f_interface_normal

    !> Curvature kappa = -div(n) in the interface band, with n = grad(alpha_1)/|grad(alpha_1)|.
    subroutine s_compute_curvature(q_cons_vf)

        type(scalar_field), dimension(sys_size), intent(in) :: q_cons_vf
        real(wp)                                            :: curv_c
        integer                                             :: j, k, l, adv_idx

        adv_idx = eqn_idx%adv%beg
        $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]')
        do l = ghost_bounds(3, 2)%beg, ghost_bounds(3, 2)%end
            do k = ghost_bounds(2, 2)%beg, ghost_bounds(2, 2)%end
                do j = ghost_bounds(1, 2)%beg, ghost_bounds(1, 2)%end
                    grad_alpha(j, k, l, 1) = real(q_cons_vf(adv_idx)%sf(j + 1, k, l) - q_cons_vf(adv_idx)%sf(j - 1, k, l), &
                               & wp)/(x_cc(j + 1) - x_cc(j - 1))
                    grad_alpha(j, k, l, 2) = 0._wp
                    grad_alpha(j, k, l, 3) = 0._wp
                    if (num_dims > 1) grad_alpha(j, k, l, 2) = real(q_cons_vf(adv_idx)%sf(j, k + 1, l) - q_cons_vf(adv_idx)%sf(j, &
                        & k - 1, l), wp)/(y_cc(k + 1) - y_cc(k - 1))
                    if (num_dims > 2) grad_alpha(j, k, l, 3) = real(q_cons_vf(adv_idx)%sf(j, k, l + 1) - q_cons_vf(adv_idx)%sf(j, &
                        & k, l - 1), wp)/(z_cc(l + 1) - z_cc(l - 1))
                    grad_alpha(j, k, l, 0) = sqrt(grad_alpha(j, k, l, 1)**2 + grad_alpha(j, k, l, 2)**2 + grad_alpha(j, k, l, 3)**2)
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

        $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, curv_c]')
        do l = ghost_bounds(3, 1)%beg, ghost_bounds(3, 1)%end
            do k = ghost_bounds(2, 1)%beg, ghost_bounds(2, 1)%end
                do j = ghost_bounds(1, 1)%beg, ghost_bounds(1, 1)%end
                    curv(j, k, l, 1) = 0._wp
                    curv(j, k, l, 2) = 0._wp
                    if (grad_alpha(j, k, l, 0) > capillary_cutoff) then
                        curv_c = -(f_interface_normal(1, j + 1, k, l) - f_interface_normal(1, j - 1, k, &
                                   & l))/(x_cc(j + 1) - x_cc(j - 1))
                        if (num_dims > 1) curv_c = curv_c - (f_interface_normal(2, j, k + 1, l) - f_interface_normal(2, j, k - 1, &
                            & l))/(y_cc(k + 1) - y_cc(k - 1))
                        if (num_dims > 2) curv_c = curv_c - (f_interface_normal(3, j, k, l + 1) - f_interface_normal(3, j, k, &
                            & l - 1))/(z_cc(l + 1) - z_cc(l - 1))
                        curv(j, k, l, 1) = curv_c
                        curv(j, k, l, 2) = grad_alpha(j, k, l, 0)
                    end if
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_compute_curvature

    !> Pressure solve and correction on the blended (star) state of one RK stage
    impure subroutine s_projection_apply(q_cons_vf, bc_type, pb_in, mv_in, q_T_sf, rkc, stage)

        type(scalar_field), dimension(sys_size), intent(inout)                                     :: q_cons_vf
        type(integer_field), dimension(1:num_dims,1:2), intent(in)                                 :: bc_type
        real(stp), dimension(idwbuff(1)%beg:,idwbuff(2)%beg:,idwbuff(3)%beg:,1:,1:), intent(inout) :: pb_in, mv_in
        type(scalar_field), intent(inout)                                                          :: q_T_sf
        real(wp), dimension(4), intent(in)                                                         :: rkc
        integer, intent(in)                                                                        :: stage
        real(wp)                                                                                   :: tau
        real(wp), dimension(3)                                                                     :: accel

        tau = rkc(3)*dt/rkc(4)

        call s_populate_variables_buffers(bc_type, q_cons_vf, pb_in, mv_in, q_T_sf)

        accel = 0._wp
        if (bodyForces) then
            call s_compute_acceleration(t_rhs)
            #:for D, XYZ in [(1, 'x'), (2, 'y'), (3, 'z')]
                if (bf_${XYZ}$) accel(${D}$) = accel_bf(${D}$)
            #:endfor
        end if

        call s_face_predictor(q_cons_vf, tau, accel)
        call s_assemble_pressure_system(q_cons_vf, tau, rkc, stage)

        if (stage == 1) then
            proj_pcg_iters = 0
            proj_pcg_res = 0._wp
        end if
        call nvtxStartRange("PROJ-PCG")
        call s_pressure_solve(bc_type)
        call nvtxEndRange
        if (ib) call s_projection_body_force(stage)

        ! Momentum moves before the correction so both sides of a rank seam upwind the same state
        if (proj_lag_corr == 2) call s_mass_lag(q_cons_vf, tau, .true.)
        call s_correct_faces(q_cons_vf, tau, accel)
        if (proj_lag_corr > 0) call s_mass_lag(q_cons_vf, tau, .false.)
        call s_rebuild_energy(q_cons_vf, tau)

    end subroutine s_projection_apply

    !> Add the pressure solved in RK stage `stage` on the fluid-body faces, times the stage's weight, to each local IB's force and
    !! torque (ib_pres_ft; stage 1 starts afresh): the RHS fluxes carry none. Faces and owners as in s_accumulate_ib_face_fluxes
    subroutine s_projection_body_force(stage)

        integer, intent(in)    :: stage
        real(wp), dimension(3) :: f, r, tq
        real(wp)               :: w
        integer                :: i, j, k, l, jn, kn, ln, ci, cj, ck, fj, fk, fl, side, ib_id, ib_tmp, xp, yp, zp, idir, j0, k0, l0

        if (num_ibs == 0 .or. .not. (moving_immersed_boundary_flag .or. ib_state_wrt .or. ib_force_wrt)) return
        w = f_ib_stage_weight(stage)

        ! Reset the step's sum
        if (stage == 1) then
            $:GPU_PARALLEL_LOOP(private='[i, l]', collapse=2)
            do i = 1, num_ibs
                do l = 1, 6
                    ib_pres_ft(l, i) = 0._wp
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
        end if

        do idir = 1, num_dims
            ! Start at the low domain face along idir
            j0 = 0; k0 = 0; l0 = 0
            if (idir == 1) j0 = -1
            if (idir == 2) k0 = -1
            if (idir == 3) l0 = -1

            $:GPU_PARALLEL_LOOP(collapse=3, private='[i, j, k, l, jn, kn, ln, ci, cj, ck, fj, fk, fl, side, ib_id, ib_tmp, xp, &
                                & yp, zp, f, r, tq]', firstprivate='[w, idir]')
            do l = l0, p
                do k = k0, n
                    do j = j0, m
                        ! Next cell across the face
                        jn = j; kn = k; ln = l
                        if (idir == 1) jn = j + 1
                        if (idir == 2) kn = k + 1
                        if (idir == 3) ln = l + 1
                        ! side = +1: body on the far side; -1: on the near side. A face counts on the rank owning its fluid cell
                        side = 0
                        if (jn <= m .and. kn <= n .and. ln <= p) then
                            if (body_cell(j, k, l) == 0 .and. body_cell(jn, kn, ln) /= 0) then
                                if (j >= 0 .and. k >= 0 .and. l >= 0) side = 1
                            else if (body_cell(j, k, l) /= 0 .and. body_cell(jn, kn, ln) == 0) then
                                side = -1
                            end if
                        else if (body_cell(j, k, l) == 0 .and. body_cell(jn, kn, ln) /= 0) then
                            side = 1
                        end if
                        if (side /= 0) then
                            ! Body cell (ci, cj, ck) and fluid cell (fj, fk, fl)
                            ci = jn; cj = kn; ck = ln
                            fj = j; fk = k; fl = l
                            if (side == -1) then
                                ci = j; cj = k; ck = l
                                fj = jn; fk = kn; fl = ln
                            end if
                            call s_decode_patch_periodicity(body_cell(ci, cj, ck), ib_tmp, xp, yp, zp)
                            call s_get_neighborhood_idx(ib_tmp, ib_id)
                            if (ib_id > 0) then
                                ! Lever arm: face centre minus the centroid of the body's periodic image
                                r = 0._wp
                                r(1) = merge(x_cb(j), x_cc(j), idir == 1) - (patch_ib(ib_id)%x_centroid + real(xp, &
                                  & wp)*(glb_bounds(1)%end - glb_bounds(1)%beg))
                                r(2) = merge(y_cb(k), y_cc(k), idir == 2) - (patch_ib(ib_id)%y_centroid + real(yp, &
                                  & wp)*(glb_bounds(2)%end - glb_bounds(2)%beg))
                                if (num_dims == 3) r(3) = merge(z_cb(l), z_cc(l), &
                                    & idir == 3) - (patch_ib(ib_id)%z_centroid + real(zp, &
                                    & wp)*(glb_bounds(3)%end - glb_bounds(3)%beg))
                                ! Pressure force on the body, along idir
                                f = 0._wp
                                f(idir) = real(side, wp)*w*f_ib_face_area(idir, j, k, l)*real(p_solved(fj, fk, fl), wp)
                                call s_cross_product(r, f, tq)
                                ! Add force and torque
                                do i = 1, 3
                                    $:GPU_ATOMIC(atomic='update')
                                    ib_pres_ft(i, ib_id) = ib_pres_ft(i, ib_id) + f(i)
                                    $:GPU_ATOMIC(atomic='update')
                                    ib_pres_ft(i + 3, ib_id) = ib_pres_ft(i + 3, ib_id) + tq(i)
                                end do
                            end if
                        end if
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
        end do

    end subroutine s_projection_body_force

    !> Star density and the face predictor u_face from the star cell velocities, keeping the transport velocity in u0_face
    subroutine s_face_predictor(q_cons_vf, tau, accel)

        type(scalar_field), dimension(sys_size), intent(in) :: q_cons_vf
        real(wp), intent(in)                                :: tau
        real(wp), dimension(3), intent(in)                  :: accel
        real(wp)                                            :: dvel_bf
        integer                                             :: i, j, k, l, mom_idx, bc_code

        ! Keep the face velocity this stage was transported with, for s_mass_lag

        if (proj_lag_corr > 0) then
            $:GPU_PARALLEL_LOOP(collapse=4, private='[i, j, k, l]')
            do i = 1, num_dims
                do l = idwbuff(3)%beg, idwbuff(3)%end
                    do k = idwbuff(2)%beg, idwbuff(2)%end
                        do j = idwbuff(1)%beg, idwbuff(1)%end
                            u0_face(j, k, l, i) = u_face(j, k, l, i)
                        end do
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
        end if

        ! Star density with its ghosts, and the face predictor from the star cell velocities
        $:GPU_PARALLEL_LOOP(collapse=3, private='[i, j, k, l]')
        do l = idwbuff(3)%beg, idwbuff(3)%end
            do k = idwbuff(2)%beg, idwbuff(2)%end
                do j = idwbuff(1)%beg, idwbuff(1)%end
                    rhostar(j, k, l) = 0._wp
                    $:GPU_LOOP(parallelism='[seq]')
                    do i = 1, num_fluids
                        rhostar(j, k, l) = rhostar(j, k, l) + real(q_cons_vf(i)%sf(j, k, l), wp)
                    end do
                    rhostar(j, k, l) = max(rhostar(j, k, l), sgm_eps)
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

        if (well_balanced_st) call s_compute_curvature(q_cons_vf)

        ! Body forces and well-balanced surface tension enter on faces, where they meet the pressure gradient that balances them.
        ! A Dirichlet face keeps its prescribed velocity and the normal velocity vanishes on walls
        #:for NORM_DIR, XYZ, STENCIL_VAR, COORDS, BC_COORDS, LAST in &
                [(1, 'x', 'j', '{STENCIL_IDX}, k, l', 'k, l', 'm'), &
                 (2, 'y', 'k', 'j, {STENCIL_IDX}, l', 'j, l', 'n'), &
                 (3, 'z', 'l', 'j, k, {STENCIL_IDX}', 'j, k', 'p')]
            #:set SV = STENCIL_VAR
            #:set SF = lambda offs: COORDS.format(STENCIL_IDX = SV + offs)
            if (num_dims >= ${NORM_DIR}$) then
                mom_idx = eqn_idx%mom%beg + ${NORM_DIR - 1}$
                dvel_bf = tau*accel(${NORM_DIR}$)
                $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, bc_code]')
                do l = face_bounds(3, ${NORM_DIR}$)%beg, face_bounds(3, ${NORM_DIR}$)%end
                    do k = face_bounds(2, ${NORM_DIR}$)%beg, face_bounds(2, ${NORM_DIR}$)%end
                        do j = face_bounds(1, ${NORM_DIR}$)%beg, face_bounds(1, ${NORM_DIR}$)%end
                            bc_code = f_face_code(f_face_bc(${NORM_DIR}$, j, k, l), body_cell(j, k, l), body_cell(${SF(' + 1')}$))
                            if (f_wall_face(bc_code)) then
                                u_face(j, k, l, ${NORM_DIR}$) = 0._wp
                            else if (bc_code /= BC_DIRICHLET) then
                                u_face(j, k, l, ${NORM_DIR}$) = 0.5_wp*(real(q_cons_vf(mom_idx)%sf(j, k, l), wp)/rhostar(j, k, &
                                       & l) + real(q_cons_vf(mom_idx)%sf(${SF(' + 1')}$), wp)/rhostar(${SF(' + 1')}$)) + dvel_bf
                                if (well_balanced_st) u_face(j, k, l, ${NORM_DIR}$) = u_face(j, k, l, &
                                    & ${NORM_DIR}$) + tau*f_face_capillary(j, k, l, ${SF(' + 1')}$, &
                                    & 0.5_wp*(d${XYZ}$(${SV}$) + d${XYZ}$(${SV}$ + 1)), q_cons_vf)
                            end if
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if
        #:endfor

    end subroutine s_face_predictor

    !> Diagonal (in mg_lev(1)%diag), right-hand side p_sys_rhs and initial guess p_guess of the stage's pressure system
    subroutine s_assemble_pressure_system(q_cons_vf, tau, rkc, stage)

        type(scalar_field), dimension(sys_size), intent(in) :: q_cons_vf
        real(wp), intent(in)                                :: tau
        real(wp), dimension(4), intent(in)                  :: rkc
        integer, intent(in)                                 :: stage
        real(wp)                                            :: rho, gamma, pi_inf, qv, rho_c2, div_u, vol, ps

        #:if not MFC_CASE_OPTIMIZATION and FIXED_BOUNDS
            real(wp), dimension(3) :: alpha_rho, alpha
        #:else
            real(wp), dimension(num_fluids) :: alpha_rho, alpha
        #:endif
        integer :: j, k, l

        ! SPD system D_c p + sum_f K_f (p - p_nb) = b, the Helmholtz row scaled by V_c/(rho c^2 tau^2)
        $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, rho, gamma, pi_inf, qv, rho_c2, div_u, vol, alpha_rho, alpha, ps]', &
                            & copyin='[rkc]')
        do l = 0, p
            do k = 0, n
                do j = 0, m
                    if (stage == 1) p_step0(j, k, l) = p_stage(j, k, l)
                    call s_compute_species_fraction(q_cons_vf, j, k, l, alpha_rho, alpha)
                    call s_compute_mixture_coefficients(alpha_rho, alpha, rho, gamma, pi_inf, qv)
                    if (model_eqns == model_eqns_6eq) then
                        ps = p_stage(j, k, l)
                        rho_c2 = f_six_eqn_modulus(alpha_rho, alpha, ps)
                    else
                        rho_c2 = max(f_bulk_modulus(p_stage(j, k, l), gamma, pi_inf), sgm_eps)
                    end if
                    div_u = f_div_u_face(j, k, l)
                    vol = dx(j)
                    if (num_dims > 1) vol = vol*dy(k)
                    if (num_dims > 2) vol = vol*dz(l)
                    mg_lev(1)%diag(j, k, l) = vol/(rho_c2*tau*tau)
                    p_sys_rhs(j, k, l) = mg_lev(1)%diag(j, k, l)*((rkc(1)*p_stage(j, k, l) + rkc(2)*p_step0(j, k, &
                              & l) + rkc(3)*dt*p_rate(j, k, l))/rkc(4) - rho_c2*tau*div_u)
                    p_guess(j, k, l) = p_stage(j, k, l)
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_assemble_pressure_system

    !> Correct u_face and the cell momenta by the solved pressure
    subroutine s_correct_faces(q_cons_vf, tau, accel)

        type(scalar_field), dimension(sys_size), intent(inout) :: q_cons_vf
        real(wp), intent(in)                                   :: tau
        real(wp), dimension(3), intent(in)                     :: accel
        real(wp)                                               :: dvel_bf, dvel_p
        integer                                                :: j, k, l, mom_idx, bc_code

        ! Face correction with the operator's own conductance (area 1), so div(u_face) matches the solved pressure exactly. Cells
        ! take the mean of their faces' net acceleration (body force less pressure gradient, zero on walls): a hydrostatic balance
        ! on the faces then leaves the cells at rest too, and for uniform density this is the centered pressure gradient

        #:for NORM_DIR, XYZ, STENCIL_VAR, COORDS, BC_COORDS, LAST in &
                [(1, 'x', 'j', '{STENCIL_IDX}, k, l', 'k, l', 'm'), &
                 (2, 'y', 'k', 'j, {STENCIL_IDX}, l', 'j, l', 'n'), &
                 (3, 'z', 'l', 'j, k, {STENCIL_IDX}', 'j, k', 'p')]
            #:set SV = STENCIL_VAR
            #:set SF = lambda offs: COORDS.format(STENCIL_IDX = SV + offs)
            if (num_dims >= ${NORM_DIR}$) then
                mom_idx = eqn_idx%mom%beg + ${NORM_DIR - 1}$
                dvel_bf = tau*accel(${NORM_DIR}$)
                $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, dvel_p, bc_code]')
                do l = face_bounds(3, ${NORM_DIR}$)%beg, face_bounds(3, ${NORM_DIR}$)%end
                    do k = face_bounds(2, ${NORM_DIR}$)%beg, face_bounds(2, ${NORM_DIR}$)%end
                        do j = face_bounds(1, ${NORM_DIR}$)%beg, face_bounds(1, ${NORM_DIR}$)%end
                            dvel_p = f_face_dvel_p(rhostar(j, k, l), rhostar(${SF(' + 1')}$), &
                                                   & 0.5_wp*(d${XYZ}$(${SV}$) + d${XYZ}$(${SV}$ + 1)), real(p_solved(j, k, l), &
                                                   & wp), real(p_solved(${SF(' + 1')}$), wp), tau)
                            u_face(j, k, l, ${NORM_DIR}$) = u_face(j, k, l, ${NORM_DIR}$) - dvel_p
                            face_flux(j, k, l) = dvel_bf - dvel_p
                            if (well_balanced_st) face_flux(j, k, l) = face_flux(j, k, l) + tau*f_face_capillary(j, k, l, &
                                & ${SF(' + 1')}$, 0.5_wp*(d${XYZ}$(${SV}$) + d${XYZ}$(${SV}$ + 1)), q_cons_vf)
                            bc_code = f_face_code(f_face_bc(${NORM_DIR}$, j, k, l), body_cell(j, k, l), body_cell(${SF(' + 1')}$))
                            if (f_wall_face(bc_code)) u_face(j, k, l, ${NORM_DIR}$) = 0._wp
                            if (f_wall_face(bc_code) .or. bc_code == BC_DIRICHLET) face_flux(j, k, l) = 0._wp
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()

                $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]')
                do l = 0, p
                    do k = 0, n
                        do j = 0, m
                            q_cons_vf(mom_idx)%sf(j, k, l) = real(real(q_cons_vf(mom_idx)%sf(j, k, l), wp) + rhostar(j, k, &
                                      & l)*0.5_wp*(face_flux(${SF(' - 1')}$) + face_flux(j, k, l)), stp)
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if
        #:endfor

    end subroutine s_correct_faces

    !> Total energy from the solved pressure and the corrected state
    subroutine s_rebuild_energy(q_cons_vf, tau)

        type(scalar_field), dimension(sys_size), intent(inout) :: q_cons_vf
        real(wp), intent(in)                                   :: tau
        real(wp)                                               :: rho, gamma, pi_inf, qv, dyn_pres
        real(wp)                                               :: ps, kmix, k_ph, tdiv, p_ph, e_ph, e_tot, a1, r1

        #:if not MFC_CASE_OPTIMIZATION and FIXED_BOUNDS
            real(wp), dimension(3) :: alpha_rho, alpha
        #:else
            real(wp), dimension(num_fluids) :: alpha_rho, alpha
        #:endif
        integer :: i, j, k, l

        $:GPU_PARALLEL_LOOP(collapse=3, private='[i, j, k, l, rho, gamma, pi_inf, qv, dyn_pres, alpha_rho, alpha, ps, kmix, k_ph, &
                            & tdiv, p_ph, e_ph, e_tot, a1, r1]')
        do l = 0, p
            do k = 0, n
                do j = 0, m
                    call s_compute_species_fraction(q_cons_vf, j, k, l, alpha_rho, alpha)
                    call s_compute_mixture_coefficients(alpha_rho, alpha, rho, gamma, pi_inf, qv)
                    dyn_pres = 0._wp
                    $:GPU_LOOP(parallelism='[seq]')
                    do i = eqn_idx%mom%beg, eqn_idx%mom%end
                        dyn_pres = dyn_pres + 0.5_wp*real(q_cons_vf(i)%sf(j, k, l), wp)*(real(q_cons_vf(i)%sf(j, k, l), wp)/rho)
                    end do
                    if (model_eqns == model_eqns_6eq) then
                        ps = p_stage(j, k, l)
                        kmix = f_six_eqn_modulus(alpha_rho, alpha, ps)
                        tdiv = tau*f_div_u_face(j, k, l)
                        e_tot = dyn_pres
                        $:GPU_LOOP(parallelism='[seq]')
                        do i = 1, num_fluids
                            a1 = alpha(i); r1 = alpha_rho(i)
                            call s_phase_bulk_modulus(ps, a1, r1, i, k_ph)
                            p_ph = real(p_solved(j, k, l), wp) + (kmix - k_ph)*tdiv
                            call s_phase_internal_energy(p_ph, a1, r1, i, e_ph)
                            q_cons_vf(eqn_idx%int_en%beg + i - 1)%sf(j, k, l) = real(e_ph, stp)
                            e_tot = e_tot + e_ph
                        end do
                        q_cons_vf(eqn_idx%E)%sf(j, k, l) = real(e_tot, stp)
                    else
                        q_cons_vf(eqn_idx%E)%sf(j, k, l) = real(gamma*real(p_solved(j, k, l), wp) + pi_inf + qv + dyn_pres, stp)
                    end if
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_rebuild_energy

    !> Move the densities and alpha, or the momentum (mom), by the correction u_face - u0_face; uses p_rate as scratch
    subroutine s_mass_lag(q_cons_vf, tau, mom)

        type(scalar_field), dimension(sys_size), intent(inout) :: q_cons_vf
        real(wp), intent(in)                                   :: tau
        logical, intent(in)                                    :: mom
        real(wp)                                               :: lag_div_q, lag_div_u, du_face, u_f
        integer                                                :: lag_var, q_idx, j, k, l, n_alpha, var_beg, var_end

        ! A lone fluid's alpha is 1, which the difference leaves unchanged

        n_alpha = merge(0, num_fluids, num_fluids == 1)
        var_beg = merge(num_fluids + n_alpha + 1, 1, mom)
        var_end = merge(num_fluids + n_alpha + num_dims, num_fluids + n_alpha, mom)
        do lag_var = var_beg, var_end
            if (lag_var <= num_fluids) then
                q_idx = lag_var
            else if (lag_var <= num_fluids + n_alpha) then
                q_idx = eqn_idx%adv%beg + lag_var - num_fluids - 1
            else
                q_idx = eqn_idx%mom%beg + lag_var - num_fluids - n_alpha - 1
            end if
            $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, lag_div_q, lag_div_u, du_face, u_f]')
            do l = 0, p
                do k = 0, n
                    do j = 0, m
                        lag_div_q = 0._wp
                        lag_div_u = 0._wp
                        #:for NORM_DIR, XYZ, STENCIL_VAR, COORDS, BC_COORDS, LAST in &
                                [(1, 'x', 'j', '{STENCIL_IDX}, k, l', 'k, l', 'm'), &
                                 (2, 'y', 'k', 'j, {STENCIL_IDX}, l', 'j, l', 'n'), &
                                 (3, 'z', 'l', 'j, k, {STENCIL_IDX}', 'j, k', 'p')]
                            #:set SV = STENCIL_VAR
                            #:set SF = lambda offs: COORDS.format(STENCIL_IDX = SV + offs)
                            if (num_dims >= ${NORM_DIR}$) then
                                ! High face: between this cell and the next
                                u_f = u_face(j, k, l, ${NORM_DIR}$)
                                ! The correction
                                if (mom) u_f = u_f - f_face_dvel_p(rhostar(j, k, l), rhostar(${SF(' + 1')}$), &
                                    & 0.5_wp*(d${XYZ}$(${SV}$) + d${XYZ}$(${SV}$ + 1)), real(p_solved(j, k, l), wp), &
                                    & real(p_solved(${SF(' + 1')}$), wp), tau)
                                if (f_wall_face(f_face_code(f_face_bc(${NORM_DIR}$, j, k, l), body_cell(j, k, l), &
                                    & body_cell(${SF(' + 1')}$)))) u_f = 0._wp
                                du_face = u_f - u0_face(j, k, l, ${NORM_DIR}$)
                                lag_div_q = lag_div_q + du_face*real(merge(q_cons_vf(q_idx)%sf(j, k, l), &
                                                                     & q_cons_vf(q_idx)%sf(${SF(' + 1')}$), u_f >= 0._wp), &
                                                                     & wp)/d${XYZ}$(${SV}$)
                                lag_div_u = lag_div_u + du_face/d${XYZ}$(${SV}$)
                                ! Low face: between the previous cell and this one
                                u_f = u_face(${SF(' - 1')}$, ${NORM_DIR}$)
                                if (mom) u_f = u_f - f_face_dvel_p(rhostar(${SF(' - 1')}$), rhostar(j, k, l), &
                                    & 0.5_wp*(d${XYZ}$(${SV}$ - 1) + d${XYZ}$(${SV}$)), real(p_solved(${SF(' - 1')}$), wp), &
                                    & real(p_solved(j, k, l), wp), tau)
                                if (f_wall_face(f_face_code(f_face_bc(${NORM_DIR}$, ${SF(' - 1')}$), body_cell(${SF(' - 1')}$), &
                                    & body_cell(j, k, l)))) u_f = 0._wp
                                du_face = u_f - u0_face(${SF(' - 1')}$, ${NORM_DIR}$)
                                lag_div_q = lag_div_q - du_face*real(merge(q_cons_vf(q_idx)%sf(${SF(' - 1')}$), &
                                                                     & q_cons_vf(q_idx)%sf(j, k, l), u_f >= 0._wp), &
                                                                     & wp)/d${XYZ}$(${SV}$)
                                lag_div_u = lag_div_u - du_face/d${XYZ}$(${SV}$)
                            end if
                        #:endfor
                        if (lag_var > num_fluids .and. lag_var <= num_fluids + n_alpha) lag_div_q = lag_div_q &
                            & - real(q_cons_vf(q_idx)%sf(j, k, l), wp)*lag_div_u
                        p_rate(j, k, l) = lag_div_q
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()

            $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]')
            do l = 0, p
                do k = 0, n
                    do j = 0, m
                        q_cons_vf(q_idx)%sf(j, k, l) = real(real(q_cons_vf(q_idx)%sf(j, k, l), wp) - tau*p_rate(j, k, l), stp)
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
        end do

    end subroutine s_mass_lag

    !> Face conductances of the pressure operator, with the operator's own face density (f_cond). A boundary face carries one only
    !! where it couples to something: a rank or periodic seam, or a pressure outlet's ghost at pres_out; elsewhere it is a wall
    subroutine s_projection_conductances()

        integer  :: j, k, l
        real(wp) :: area
        logical  :: coupled

        #:for NORM_DIR, XYZ, STENCIL_VAR, COORDS, BC_COORDS, LAST in &
                [(1, 'x', 'j', '{STENCIL_IDX}, k, l', 'k, l', 'm'), &
                 (2, 'y', 'k', 'j, {STENCIL_IDX}, l', 'j, l', 'n'), &
                 (3, 'z', 'l', 'j, k, {STENCIL_IDX}', 'j, k', 'p')]
            #:set SV = STENCIL_VAR
            #:set SF = lambda offs: COORDS.format(STENCIL_IDX = SV + offs)
            if (num_dims >= ${NORM_DIR}$) then
                $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, area, coupled]')
                do l = face_bounds(3, ${NORM_DIR}$)%beg, face_bounds(3, ${NORM_DIR}$)%end
                    do k = face_bounds(2, ${NORM_DIR}$)%beg, face_bounds(2, ${NORM_DIR}$)%end
                        do j = face_bounds(1, ${NORM_DIR}$)%beg, face_bounds(1, ${NORM_DIR}$)%end
                            coupled = .true.
                            if (${SV}$ == -1) coupled = seam_lo(${NORM_DIR}$) .or. (has_pres_out(${NORM_DIR}$) &
                                & .and. bc_face_${XYZ}$(${BC_COORDS}$, 1) == BC_GHOST_EXTRAP)
                            if (${SV}$ == ${LAST}$) coupled = seam_hi(${NORM_DIR}$) .or. (has_pres_out(${NORM_DIR}$) &
                                & .and. bc_face_${XYZ}$(${BC_COORDS}$, 2) == BC_GHOST_EXTRAP)
                            ! Faces of body cells are closed
                            if (body_cell(j, k, l) /= 0 .or. body_cell(${SF(' + 1')}$) /= 0) coupled = .false.
                            ! The face between this cell and the next is the next cell's low face
                            mg_lev(1)%cond_${XYZ}$(${SF(' + 1')}$) = 0._wp
                            if (coupled) then
                                #:if NORM_DIR == 1
                                    area = 1._wp
                                    if (num_dims > 1) area = dy(k)
                                    if (num_dims > 2) area = area*dz(l)
                                #:elif NORM_DIR == 2
                                    area = dx(j)
                                    if (num_dims > 2) area = area*dz(l)
                                #:else
                                    area = dx(j)*dy(k)
                                #:endif
                                mg_lev(1)%cond_${XYZ}$(${SF(' + 1')}$) = f_cond(rhostar(j, k, l), rhostar(${SF(' + 1')}$), area, &
                                       & 0.5_wp*(d${XYZ}$(${SV}$) + d${XYZ}$(${SV}$ + 1)))
                            end if
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if
        #:endfor

    end subroutine s_projection_conductances

    !> Solve the pressure system for p_solved, with filled ghosts, from the initial guess in p_guess
    impure subroutine s_pressure_solve(bc_type)

        type(integer_field), dimension(1:num_dims,1:2), intent(in) :: bc_type
        real(wp)                                                   :: res
        integer                                                    :: iters, j, k, l

        call nvtxStartRange("PROJ-MG-BUILD")
        call s_projection_conductances()
        call s_mg_set_operator()
        call nvtxEndRange
        if (any(has_pres_out)) call s_pout_rhs()
        call s_mg_solve(p_sys_rhs, p_guess, iters, res)
        proj_pcg_iters = proj_pcg_iters + iters
        proj_pcg_res = max(proj_pcg_res, res)

        $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]')
        do l = 0, p
            do k = 0, n
                do j = 0, m
                    p_solved(j, k, l) = real(p_guess(j, k, l), stp)
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()
        call s_populate_scalar_buffers(bc_type, p_solved_sf)
        if (any(has_pres_out)) call s_pout_ghosts()

    end subroutine s_pressure_solve

    !> A pressure outlet's fixed ghost enters the right-hand side as its face's conductance times pres_out
    subroutine s_pout_rhs()

        integer :: j, k, l

        #:for NORM_DIR, XYZ, STENCIL_VAR, COORDS, BC_COORDS in &
                [(1, 'x', 'j', '{STENCIL_IDX}, k, l', 'k, l'), &
                 (2, 'y', 'k', 'j, {STENCIL_IDX}, l', 'j, l'), &
                 (3, 'z', 'l', 'j, k, {STENCIL_IDX}', 'j, k')]
            #:set SV = STENCIL_VAR
            #:set SF = lambda offs: COORDS.format(STENCIL_IDX = SV + offs)
            if (has_pres_out(${NORM_DIR}$)) then
                #:for S, IP, FACE in [(1, 'proj_plane_first', ''), (2, 'proj_plane_last', ' + 1')]
                    $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]')
                    do l = plane_bounds(3, ${NORM_DIR}$, ${IP}$)%beg, plane_bounds(3, ${NORM_DIR}$, ${IP}$)%end
                        do k = plane_bounds(2, ${NORM_DIR}$, ${IP}$)%beg, plane_bounds(2, ${NORM_DIR}$, ${IP}$)%end
                            do j = plane_bounds(1, ${NORM_DIR}$, ${IP}$)%beg, plane_bounds(1, ${NORM_DIR}$, ${IP}$)%end
                                if (bc_face_${XYZ}$(${BC_COORDS}$, ${S}$) == BC_GHOST_EXTRAP) then
                                    p_sys_rhs(j, k, l) = p_sys_rhs(j, k, &
                                              & l) + mg_lev(1)%cond_${XYZ}$(${SF(FACE)}$)*pres_out(${NORM_DIR}$)
                                end if
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()
                #:endfor
            end if
        #:endfor

    end subroutine s_pout_rhs

    !> A pressure outlet's ghost holds pres_out, so the face correction pushes flow out against it
    subroutine s_pout_ghosts()

        integer :: j, k, l

        #:for NORM_DIR, XYZ, BC_COORDS in [(1, 'x', 'k, l'), (2, 'y', 'j, l'), (3, 'z', 'j, k')]
            if (has_pres_out(${NORM_DIR}$)) then
                #:for S, IP in [(1, 'proj_plane_ghost_lo'), (2, 'proj_plane_ghost_hi')]
                    $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]')
                    do l = plane_bounds(3, ${NORM_DIR}$, ${IP}$)%beg, plane_bounds(3, ${NORM_DIR}$, ${IP}$)%end
                        do k = plane_bounds(2, ${NORM_DIR}$, ${IP}$)%beg, plane_bounds(2, ${NORM_DIR}$, ${IP}$)%end
                            do j = plane_bounds(1, ${NORM_DIR}$, ${IP}$)%beg, plane_bounds(1, ${NORM_DIR}$, ${IP}$)%end
                                if (bc_face_${XYZ}$(${BC_COORDS}$, ${S}$) == BC_GHOST_EXTRAP) p_solved(j, k, &
                                    & l) = real(pres_out(${NORM_DIR}$), stp)
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()
                #:endfor
            end if
        #:endfor

    end subroutine s_pout_ghosts

    !> Deallocates the projection's arrays and the multigrid
    impure subroutine s_finalize_projection_module()

        $:GPU_EXIT_DATA(detach='[p_solved_sf(1)%sf]')
        @:DEALLOCATE(u_face, u0_face, divu_face, p_rate, p_stage, p_step0, face_flux, rhostar, p_sys_rhs, p_guess)
        @:DEALLOCATE(p_solved, curv, grad_alpha, bc_face_x, bc_face_y, bc_face_z, body_cell)
        call s_finalize_multigrid_module()

    end subroutine s_finalize_projection_module

end module m_projection
