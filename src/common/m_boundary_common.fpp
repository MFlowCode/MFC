!>
!! @file
!! @brief Contains module m_boundary_common

!> @brief Noncharacteristic and processor boundary condition application for ghost cells and buffer regions
#:include 'case.fpp'
#:include 'macros.fpp'

module m_boundary_common

    use m_derived_types
    use m_global_parameters
    use m_mpi_proxy
    use m_mpi_common
    use m_constants
    use m_boundary_primitives
    use m_boundary_io

    implicit none

    private; public :: s_initialize_boundary_common_module, s_populate_variables_buffers, s_populate_capillary_buffers, &
        & s_populate_scalar_buffers, s_populate_grid_variables_buffers, s_finalize_boundary_common_module, s_populate_beta_buffers

    public :: bc_buffers

#ifdef MFC_MPI
    public :: mpi_bc_type_dtype, mpi_bc_buffer_dtype
#endif

    !> Lagrangian-bubble beta (void-fraction) buffer bounds (#1290)
    type(int_bounds_info), dimension(3) :: beta_bc_bounds
    $:GPU_DECLARE(create='[beta_bc_bounds]')

contains

    !> Allocate and set up boundary condition buffer arrays for all coordinate directions.
    impure subroutine s_initialize_boundary_common_module(use_dirichlet_buffers, nvar_io, primitive_ghosts)

        integer                       :: i, j, sys_size_alloc
        logical, intent(in), optional :: use_dirichlet_buffers
        integer, intent(in), optional :: nvar_io           !< variables per BC-file record (default sys_size)
        logical, intent(in), optional :: primitive_ghosts  !< the ghost fill acts on primitive variables

        dirichlet_from_buffers = .false.
        if (present(use_dirichlet_buffers)) dirichlet_from_buffers = use_dirichlet_buffers
        bc_wall_swirl_p = .false.
        if (present(primitive_ghosts)) bc_wall_swirl_p = primitive_ghosts .and. grid_geometry == 3
        $:GPU_UPDATE(device='[dirichlet_from_buffers, bc_wall_swirl_p]')

        @:ALLOCATE(bc_buffers(1:3, 1:2))

        if (bc_io) then
            sys_size_alloc = sys_size
            if (present(nvar_io)) sys_size_alloc = nvar_io
            if (chemistry .or. heat_conduction) sys_size_alloc = sys_size_alloc + 1

            @:ALLOCATE(bc_buffers(1, 1)%sf(1:sys_size_alloc, 0:n, 0:p))
            @:ALLOCATE(bc_buffers(1, 2)%sf(1:sys_size_alloc, 0:n, 0:p))
            #:if not MFC_CASE_OPTIMIZATION or num_dims > 1
                if (n > 0) then
                    @:ALLOCATE(bc_buffers(2,1)%sf(-buff_size:m+buff_size,1:sys_size_alloc,0:p))
                    @:ALLOCATE(bc_buffers(2,2)%sf(-buff_size:m+buff_size,1:sys_size_alloc,0:p))
                    #:if not MFC_CASE_OPTIMIZATION or num_dims > 2
                        if (p > 0) then
                            @:ALLOCATE(bc_buffers(3,1)%sf(-buff_size:m+buff_size,-buff_size:n+buff_size,1:sys_size_alloc))
                            @:ALLOCATE(bc_buffers(3,2)%sf(-buff_size:m+buff_size,-buff_size:n+buff_size,1:sys_size_alloc))
                        end if
                    #:endif
                end if
            #:endif
            do i = 1, num_dims
                do j = 1, 2
                    @:ACC_SETUP_SFs(bc_buffers(i,j))
                end do
            end do
        end if

        if (euler_lagrange) then
            beta_bc_bounds(1)%beg = -mapcells - 1
            beta_bc_bounds(1)%end = m + mapcells + 1
            ! n > 0 always for Lagrangian bubbles/particles
            beta_bc_bounds(2)%beg = -mapcells - 1
            beta_bc_bounds(2)%end = n + mapcells + 1
            if (p == 0) then
                beta_bc_bounds(3)%beg = 0
                beta_bc_bounds(3)%end = 0
            else
                beta_bc_bounds(3)%beg = -mapcells - 1
                beta_bc_bounds(3)%end = p + mapcells + 1
            end if
        end if
        $:GPU_UPDATE(device='[beta_bc_bounds]')

    end subroutine s_initialize_boundary_common_module

    !> Populate the buffers of the primitive variables based on the selected boundary conditions.
    impure subroutine s_populate_variables_buffers(bc_type, q_prim_vf, pb_in, mv_in, q_T_sf, skip_mpi)

        type(scalar_field), dimension(sys_size), intent(inout) :: q_prim_vf
        logical, optional, intent(in) :: skip_mpi  !< MPI faces already filled
        logical :: skip
        real(stp), optional, dimension(idwbuff(1)%beg:,idwbuff(2)%beg:,idwbuff(3)%beg:,1:,1:), intent(inout) :: pb_in, mv_in
        type(integer_field), dimension(1:num_dims,1:2), intent(in) :: bc_type
        type(scalar_field), optional, intent(inout) :: q_T_sf
        type(int_bounds_info) :: bc_per            !< an AMR fine frame's whole-azimuth theta faces
        type(int_bounds_info) :: bc_fr             !< an AMR fine frame's faces resting on a domain face

        ! AMR fine block: ghosts pre-filled from the coarse level, except at the faces the block shares with the domain: a
        ! reflective or extrapolation face (amr_frame_bc) and the axis of an axisymmetric block resting on it (its frame reads
        ! bc_y%beg as the axis code) take the solver's own fill from the block's cells, as on a uniform grid, in the solver's
        ! direction order; in 3D cylindrical coordinates the theta ghosts follow: every block spans the whole azimuth, so they
        ! are its own periodic images (after the axis rows, so the corners below the axis wrap too)

        if (amr_in_fine_advance) then
            bc_fr%beg = amr_frame_bc(1, 1); bc_fr%end = amr_frame_bc(1, 2)
            if (bc_fr%beg /= 0) call s_populate_bc_direction(1, -1, bc_fr, bc_type(1, 1), q_prim_vf, pb_in, mv_in, q_T_sf, &
                & bc_fr%beg)
            if (bc_fr%end /= 0) call s_populate_bc_direction(1, 1, bc_fr, bc_type(1, 2), q_prim_vf, pb_in, mv_in, q_T_sf, bc_fr%end)
            #:if not MFC_CASE_OPTIMIZATION or num_dims > 1
                if (n > 0) then
                    bc_fr%beg = amr_frame_bc(2, 1); bc_fr%end = amr_frame_bc(2, 2)
                    if (bc_fr%beg /= 0) call s_populate_bc_direction(2, -1, bc_fr, bc_type(2, 1), q_prim_vf, pb_in, mv_in, &
                        & q_T_sf, bc_fr%beg)
                    if (bc_fr%end /= 0) call s_populate_bc_direction(2, 1, bc_fr, bc_type(2, 2), q_prim_vf, pb_in, mv_in, q_T_sf, &
                        & bc_fr%end)
                end if
                if (cyl_coord .and. n > 0 .and. (bc_y%beg == BC_REFLECTIVE .or. bc_y%beg == BC_AXIS)) then
                    call s_populate_bc_direction(2, -1, bc_y, bc_type(2, 1), q_prim_vf, pb_in, mv_in, q_T_sf, bc_y%beg)
                end if
            #:endif
            #:if not MFC_CASE_OPTIMIZATION or num_dims > 2
                if (p > 0) then
                    bc_fr%beg = amr_frame_bc(3, 1); bc_fr%end = amr_frame_bc(3, 2)
                    if (bc_fr%beg /= 0) call s_populate_bc_direction(3, -1, bc_fr, bc_type(3, 1), q_prim_vf, pb_in, mv_in, &
                        & q_T_sf, bc_fr%beg)
                    if (bc_fr%end /= 0) call s_populate_bc_direction(3, 1, bc_fr, bc_type(3, 2), q_prim_vf, pb_in, mv_in, q_T_sf, &
                        & bc_fr%end)
                end if
                if (cyl_coord .and. p > 0) then
                    bc_per%beg = BC_PERIODIC; bc_per%end = BC_PERIODIC
                    call s_populate_bc_direction(3, -1, bc_per, bc_type(3, 1), q_prim_vf, pb_in, mv_in, q_T_sf, BC_PERIODIC)
                    call s_populate_bc_direction(3, 1, bc_per, bc_type(3, 2), q_prim_vf, pb_in, mv_in, q_T_sf, BC_PERIODIC)
                end if
            #:endif
            return
        end if

        skip = .false.; if (present(skip_mpi)) skip = skip_mpi
        call s_populate_bc_direction(1, -1, bc_x, bc_type(1, 1), q_prim_vf, pb_in, mv_in, q_T_sf)
        if (.not. skip .and. max(bc_x%beg, bc_x%end) >= 0) call s_mpi_sendrecv_variables_buffers(q_prim_vf, 1, 0, sys_size, &
            & pb_in, mv_in, q_T_sf)
        call s_populate_bc_direction(1, 1, bc_x, bc_type(1, 2), q_prim_vf, pb_in, mv_in, q_T_sf)

        if (n == 0) return

        #:if not MFC_CASE_OPTIMIZATION or num_dims > 1
            call s_populate_bc_direction(2, -1, bc_y, bc_type(2, 1), q_prim_vf, pb_in, mv_in, q_T_sf)
            if (.not. skip .and. max(bc_y%beg, bc_y%end) >= 0) call s_mpi_sendrecv_variables_buffers(q_prim_vf, 2, 0, sys_size, &
                & pb_in, mv_in, q_T_sf)
            call s_populate_bc_direction(2, 1, bc_y, bc_type(2, 2), q_prim_vf, pb_in, mv_in, q_T_sf)
        #:endif

        if (p == 0) return

        #:if not MFC_CASE_OPTIMIZATION or num_dims > 2
            call s_populate_bc_direction(3, -1, bc_z, bc_type(3, 1), q_prim_vf, pb_in, mv_in, q_T_sf)
            if (.not. skip .and. max(bc_z%beg, bc_z%end) >= 0) call s_mpi_sendrecv_variables_buffers(q_prim_vf, 3, 0, sys_size, &
                & pb_in, mv_in, q_T_sf)
            call s_populate_bc_direction(3, 1, bc_z, bc_type(3, 2), q_prim_vf, pb_in, mv_in, q_T_sf)
        #:endif

    end subroutine s_populate_variables_buffers

    !> Populate the variable buffers along one direction and location by dispatching the per-cell BC routines over a physical
    !! boundary face; processor boundaries are left to the MPI exchange in s_populate_variables_buffers.
    impure subroutine s_populate_bc_direction(bc_dir, bc_loc, bc_bounds, bc_type_edge, q_prim_vf, pb_in, mv_in, q_T_sf, bc_whole)

        integer, intent(in) :: bc_dir, bc_loc
        integer, optional, intent(in) :: bc_whole  !< one code for the whole face (an AMR frame wider than bc_type_edge)
        type(int_bounds_info), intent(in) :: bc_bounds
        type(integer_field), intent(in) :: bc_type_edge
        type(scalar_field), dimension(sys_size), intent(inout) :: q_prim_vf
        real(stp), optional, dimension(idwbuff(1)%beg:,idwbuff(2)%beg:,idwbuff(3)%beg:,1:,1:), intent(inout) :: pb_in, mv_in
        type(scalar_field), optional, intent(inout) :: q_T_sf
        integer :: bc_edge, k_beg, k_end, l_beg, l_end
        integer :: bc_code, k, l, bc_fix

        if (bc_loc == -1) then
            bc_edge = bc_bounds%beg
        else
            bc_edge = bc_bounds%end
        end if

        ! BC type codes defined in m_constants.fpp; non-negative values are MPI boundaries
        if (bc_edge >= 0) return

        if (bc_dir == 1) then
            k_beg = 0; k_end = n; l_beg = 0; l_end = p
        else if (bc_dir == 2) then
            k_beg = -buff_size; k_end = m + buff_size; l_beg = 0; l_end = p
        else
            k_beg = -buff_size; k_end = m + buff_size; l_beg = -buff_size; l_end = n + buff_size
        end if

        bc_fix = 0
        if (present(bc_whole)) bc_fix = bc_whole

        $:GPU_PARALLEL_LOOP(private='[l, k, bc_code]', collapse=2, copyin='[bc_fix]')
        do l = l_beg, l_end
            do k = k_beg, k_end
                if (bc_fix /= 0) then
                    bc_code = bc_fix
                else if (bc_dir == 1) then
                    bc_code = int(bc_type_edge%sf(0, k, l))
                else if (bc_dir == 2) then
                    bc_code = int(bc_type_edge%sf(k, 0, l))
                else
                    bc_code = int(bc_type_edge%sf(k, l, 0))
                end if

                select case (bc_code)
                case (BC_CHAR_SUP_OUTFLOW:BC_GHOST_EXTRAP)
                    call s_ghost_cell_extrapolation(q_prim_vf, bc_dir, bc_loc, k, l, q_T_sf)
                case (BC_AXIS)
                    if (bc_dir == 2 .and. bc_loc == -1) call s_axis(q_prim_vf, pb_in, mv_in, k, l, q_T_sf)
                case (BC_REFLECTIVE)
                    call s_symmetry(q_prim_vf, bc_dir, bc_loc, k, l, pb_in, mv_in, q_T_sf)
                case (BC_PERIODIC)
                    call s_periodic(q_prim_vf, bc_dir, bc_loc, k, l, pb_in, mv_in, q_T_sf)
                case (BC_SLIP_WALL)
                    call s_slip_wall(q_prim_vf, bc_dir, bc_loc, k, l, q_T_sf)
                case (BC_NO_SLIP_WALL)
                    call s_no_slip_wall(q_prim_vf, bc_dir, bc_loc, k, l, q_T_sf)
                case (BC_DIRICHLET)
                    call s_dirichlet(q_prim_vf, bc_dir, bc_loc, k, l, q_T_sf)
                end select

                if (surface_tension .and. (bc_code == BC_NO_SLIP_WALL .or. bc_code == BC_SLIP_WALL)) then
                    call s_mirror_into_ghost_cells(q_prim_vf(eqn_idx%c), bc_dir, bc_loc, k, l, sgn=1._wp, off=1)
                else if (surface_tension .and. bc_code == BC_CHAR_SLIP_WALL) then
                    call s_mirror_into_ghost_cells(q_prim_vf(eqn_idx%c), bc_dir, bc_loc, k, l, sgn=1._wp, off=0)
                end if

                if (qbmm .and. (.not. polytropic) .and. present(pb_in) .and. present(mv_in) .and. (bc_code <= BC_GHOST_EXTRAP) &
                    & .and. .not. (bc_dir == 2 .and. bc_loc == -1 .and. bc_code == BC_AXIS)) then
                    call s_qbmm_extrapolation(bc_dir, bc_loc, k, l, pb_in, mv_in)
                end if
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_populate_bc_direction

    !> Populate ghost cell buffers for the color function and its divergence used in capillary surface tension.
    impure subroutine s_populate_capillary_buffers(c_divs, bc_type, bc)

        type(scalar_field), dimension(num_dims + 1), intent(inout) :: c_divs
        type(integer_field), dimension(1:num_dims,1:2), intent(in) :: bc_type
        type(bc_xyz_info), intent(in)                              :: bc

        call s_populate_capillary_bc_direction(1, -1, bc%x, bc_type(1, 1), c_divs)
        call s_populate_capillary_bc_direction(1, 1, bc%x, bc_type(1, 2), c_divs)

        if (n == 0) return

        #:if not MFC_CASE_OPTIMIZATION or num_dims > 1
            call s_populate_capillary_bc_direction(2, -1, bc%y, bc_type(2, 1), c_divs)
            call s_populate_capillary_bc_direction(2, 1, bc%y, bc_type(2, 2), c_divs)
        #:endif

        if (p == 0) return

        #:if not MFC_CASE_OPTIMIZATION or num_dims > 2
            call s_populate_capillary_bc_direction(3, -1, bc%z, bc_type(3, 1), c_divs)
            call s_populate_capillary_bc_direction(3, 1, bc%z, bc_type(3, 2), c_divs)
        #:endif

    end subroutine s_populate_capillary_buffers

    !> Populate ghost cell buffers for one capillary BC direction and location, via MPI exchange for processor boundaries or by
    !! dispatching the per-cell capillary BC routines over the boundary face.
    impure subroutine s_populate_capillary_bc_direction(bc_dir, bc_loc, bc_bounds, bc_type_edge, c_divs)

        integer, intent(in)                                        :: bc_dir, bc_loc
        type(int_bounds_info), intent(in)                          :: bc_bounds
        type(scalar_field), dimension(num_dims + 1), intent(inout) :: c_divs
        type(integer_field), intent(in)                            :: bc_type_edge
        integer                                                    :: bc_edge, k_beg, k_end, l_beg, l_end, k, l, bc_code

        if (bc_loc == -1) then
            bc_edge = bc_bounds%beg
        else
            bc_edge = bc_bounds%end
        end if

        if (bc_edge >= 0) then
            call s_mpi_sendrecv_variables_buffers(c_divs, bc_dir, bc_loc, num_dims + 1)
            return
        end if

        if (bc_dir == 1) then
            k_beg = 0; k_end = n; l_beg = 0; l_end = p
        else if (bc_dir == 2) then
            k_beg = -buff_size; k_end = m + buff_size; l_beg = 0; l_end = p
        else
            k_beg = -buff_size; k_end = m + buff_size; l_beg = -buff_size; l_end = n + buff_size
        end if

        $:GPU_PARALLEL_LOOP(private='[l, k, bc_code]', collapse=2)
        do l = l_beg, l_end
            do k = k_beg, k_end
                if (bc_dir == 1) then
                    bc_code = int(bc_type_edge%sf(0, k, l))
                else if (bc_dir == 2) then
                    bc_code = int(bc_type_edge%sf(k, 0, l))
                else
                    bc_code = int(bc_type_edge%sf(k, l, 0))
                end if

                select case (bc_code)
                case (BC_PERIODIC)
                    call s_color_function_periodic(c_divs, bc_dir, bc_loc, k, l)
                case (BC_REFLECTIVE, BC_SLIP_WALL, BC_NO_SLIP_WALL)
                    call s_color_function_reflective(c_divs, bc_dir, bc_loc, k, l, 1)
                case (BC_CHAR_SLIP_WALL)
                    call s_color_function_reflective(c_divs, bc_dir, bc_loc, k, l, 0)
                case (BC_AXIS)
                    if (bc_dir == 2 .and. bc_loc == -1) call s_color_function_axis(c_divs, k, l)
                case default
                    call s_color_function_ghost_cell_extrapolation(c_divs, bc_dir, bc_loc, k, l)
                end select
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_populate_capillary_bc_direction

    !> Populate ghost cell buffers of a single scalar field (physical boundaries and MPI halos).
    impure subroutine s_populate_scalar_buffers(bc_type, scalar_sf)

        type(integer_field), dimension(1:num_dims,1:2), intent(in) :: bc_type
        type(scalar_field), dimension(1:), intent(inout)           :: scalar_sf

        call s_populate_scalar_bc_direction(1, -1, bc_x, bc_type(1, 1), scalar_sf)
        call s_populate_scalar_bc_direction(1, 1, bc_x, bc_type(1, 2), scalar_sf)

        if (n == 0) return

        #:if not MFC_CASE_OPTIMIZATION or num_dims > 1
            call s_populate_scalar_bc_direction(2, -1, bc_y, bc_type(2, 1), scalar_sf)
            call s_populate_scalar_bc_direction(2, 1, bc_y, bc_type(2, 2), scalar_sf)
        #:endif

        if (p == 0) return

        #:if not MFC_CASE_OPTIMIZATION or num_dims > 2
            call s_populate_scalar_bc_direction(3, -1, bc_z, bc_type(3, 1), scalar_sf)
            call s_populate_scalar_bc_direction(3, 1, bc_z, bc_type(3, 2), scalar_sf)
        #:endif

    end subroutine s_populate_scalar_buffers

    !> Populate ghost cell buffers of a scalar field for one BC direction and location, via MPI exchange for processor boundaries or
    !! by dispatching the per-cell scalar BC routines over the boundary face.
    impure subroutine s_populate_scalar_bc_direction(bc_dir, bc_loc, bc_bounds, bc_type_edge, scalar_sf)

        integer, intent(in)                              :: bc_dir, bc_loc
        type(int_bounds_info), intent(in)                :: bc_bounds
        type(integer_field), intent(in)                  :: bc_type_edge
        type(scalar_field), dimension(1:), intent(inout) :: scalar_sf
        integer                                          :: bc_edge, k_beg, k_end, l_beg, l_end, k, l, j, bc_code

        if (bc_loc == -1) then
            bc_edge = bc_bounds%beg
        else
            bc_edge = bc_bounds%end
        end if

        if (bc_edge >= 0) then
            call s_mpi_sendrecv_variables_buffers(scalar_sf, bc_dir, bc_loc, 1)
            return
        end if

        if (bc_dir == 1) then
            k_beg = 0; k_end = n; l_beg = 0; l_end = p
        else if (bc_dir == 2) then
            k_beg = idwbuff(1)%beg; k_end = idwbuff(1)%end; l_beg = 0; l_end = p
        else
            k_beg = idwbuff(1)%beg; k_end = idwbuff(1)%end; l_beg = idwbuff(2)%beg; l_end = idwbuff(2)%end
        end if

        $:GPU_PARALLEL_LOOP(private='[l, k, bc_code]', collapse=2)
        do l = l_beg, l_end
            do k = k_beg, k_end
                if (bc_dir == 1) then
                    bc_code = int(bc_type_edge%sf(0, k, l))
                else if (bc_dir == 2) then
                    bc_code = int(bc_type_edge%sf(k, 0, l))
                else
                    bc_code = int(bc_type_edge%sf(k, l, 0))
                end if

                select case (bc_code)
                case (BC_PERIODIC)
                    call s_scalar_periodic(scalar_sf, bc_dir, bc_loc, k, l)
                case (BC_REFLECTIVE)
                    call s_scalar_reflective(scalar_sf, bc_dir, bc_loc, k, l)
                case default
                    call s_scalar_ghost_cell_extrapolation(scalar_sf, bc_dir, bc_loc, k, l)
                end select
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_populate_scalar_bc_direction

    !> Populate the buffers of the grid variables, which are constituted of the cell-boundary locations and cell-width
    !! distributions, based on the boundary conditions.
    subroutine s_populate_grid_variables_buffers(x_cb_in, x_cc_in, dx_in, x_offset, y_offset, z_offset, y_cb_in, y_cc_in, dy_in, &
        & z_cb_in, z_cc_in, dz_in, global_bounds)

        type(int_bounds_info), intent(in)                        :: x_offset, y_offset, z_offset
        real(wp), contiguous, intent(inout)                      :: x_cb_in(-1 - x_offset%beg:)
        real(wp), contiguous, intent(inout)                      :: x_cc_in(-buff_size:), dx_in(-buff_size:)
        real(wp), optional, contiguous, intent(inout)            :: y_cb_in(-1 - y_offset%beg:), z_cb_in(-1 - z_offset%beg:)
        real(wp), optional, contiguous, intent(inout)            :: y_cc_in(-buff_size:), dy_in(-buff_size:)
        real(wp), optional, contiguous, intent(inout)            :: z_cc_in(-buff_size:), dz_in(-buff_size:)
        type(bounds_info), optional, dimension(3), intent(inout) :: global_bounds

        if (present(global_bounds)) then
#ifdef MFC_MPI
            call s_mpi_allreduce_min(x_cb_in(-1), global_bounds(1)%beg)
            call s_mpi_allreduce_max(x_cb_in(m), global_bounds(1)%end)
            if (n > 0) then
                call s_mpi_allreduce_min(y_cb_in(-1), global_bounds(2)%beg)
                call s_mpi_allreduce_max(y_cb_in(n), global_bounds(2)%end)
                if (p > 0) then
                    call s_mpi_allreduce_min(z_cb_in(-1), global_bounds(3)%beg)
                    call s_mpi_allreduce_max(z_cb_in(p), global_bounds(3)%end)
                end if
            end if
#else
            global_bounds(1)%beg = x_cb_in(-1); global_bounds(1)%end = x_cb_in(m)
            if (n > 0) then
                global_bounds(2)%beg = y_cb_in(-1); global_bounds(2)%end = y_cb_in(n)
                if (p > 0) then
                    global_bounds(3)%beg = z_cb_in(-1); global_bounds(3)%end = z_cb_in(p)
                end if
            end if
#endif
        end if

        call s_populate_grid_bc_direction(x_cb_in, x_cc_in, dx_in, m, 1, -1, bc_x, x_offset)
        call s_populate_grid_bc_direction(x_cb_in, x_cc_in, dx_in, m, 1, 1, bc_x, x_offset)

        if (n == 0) return

        #:if not MFC_CASE_OPTIMIZATION or num_dims > 1
            call s_populate_grid_bc_direction(y_cb_in, y_cc_in, dy_in, n, 2, -1, bc_y, y_offset)
            call s_populate_grid_bc_direction(y_cb_in, y_cc_in, dy_in, n, 2, 1, bc_y, y_offset)
        #:endif

        if (p == 0) return

        #:if not MFC_CASE_OPTIMIZATION or num_dims > 2
            call s_populate_grid_bc_direction(z_cb_in, z_cc_in, dz_in, p, 3, -1, bc_z, z_offset)
            call s_populate_grid_bc_direction(z_cb_in, z_cc_in, dz_in, p, 3, 1, bc_z, z_offset)
        #:endif

    end subroutine s_populate_grid_variables_buffers

    !> Populate cell-boundary, cell-center, and cell-width buffers for one coordinate direction.
    subroutine s_populate_grid_bc_direction(cell_boundaries, cell_centers, cell_widths, num_cells, bc_dir, bc_loc, bc_bounds, &
                                            & offset)

        integer, intent(in)                 :: num_cells, bc_dir, bc_loc
        type(int_bounds_info), intent(in)   :: bc_bounds, offset
        real(wp), contiguous, intent(inout) :: cell_boundaries(-1 - offset%beg:)
        real(wp), contiguous, intent(inout) :: cell_centers(-buff_size:), cell_widths(-buff_size:)
        integer                             :: bc_edge, i, source_index

        if (bc_loc == -1) then
            bc_edge = bc_bounds%beg
        else
            bc_edge = bc_bounds%end
        end if

        if (bc_edge >= 0) then
            call s_mpi_sendrecv_grid_variable_buffer(cell_boundaries, cell_centers, cell_widths, num_cells, bc_bounds, bc_loc, &
                & offset)
            return
        end if

        if (bc_edge == BC_AXIS .and. (bc_dir /= 2 .or. bc_loc == 1)) return

        do i = 1, buff_size
            if (bc_loc == -1) then
                select case (bc_edge)
                case (BC_PERIODIC)
                    source_index = num_cells - i + 1
                case (BC_REFLECTIVE, BC_AXIS)
                    source_index = i - 1
                case default
                    source_index = 0
                end select
                cell_widths(-i) = cell_widths(source_index)
            else
                select case (bc_edge)
                case (BC_PERIODIC)
                    source_index = i - 1
                case (BC_REFLECTIVE)
                    source_index = num_cells - i + 1
                case default
                    source_index = num_cells
                end select
                cell_widths(num_cells + i) = cell_widths(source_index)
            end if
        end do

        if (bc_loc == -1) then
            do i = 1, offset%beg
                cell_boundaries(-1 - i) = cell_boundaries(-i) - cell_widths(-i)
            end do
            do i = 1, buff_size
                cell_centers(-i) = cell_centers(1 - i) - (cell_widths(1 - i) + cell_widths(-i))/2._wp
            end do
        else
            do i = 1, offset%end
                cell_boundaries(num_cells + i) = cell_boundaries(num_cells + i - 1) + cell_widths(num_cells + i)
            end do
            do i = 1, buff_size
                cell_centers(num_cells + i) = cell_centers(num_cells + i - 1) + (cell_widths(num_cells + i - 1) &
                             & + cell_widths(num_cells + i))/2._wp
            end do
        end if

    end subroutine s_populate_grid_bc_direction

    !> Deallocate boundary condition buffer arrays allocated during module initialization.
    subroutine s_finalize_boundary_common_module()

        if (bc_io) then
            @:DEALLOCATE(bc_buffers(1, 1)%sf)
            @:DEALLOCATE(bc_buffers(1, 2)%sf)
            #:if not MFC_CASE_OPTIMIZATION or num_dims > 1
                if (n > 0) then
                    @:DEALLOCATE(bc_buffers(2, 1)%sf)
                    @:DEALLOCATE(bc_buffers(2, 2)%sf)
                    #:if not MFC_CASE_OPTIMIZATION or num_dims > 2
                        if (p > 0) then
                            @:DEALLOCATE(bc_buffers(3, 1)%sf)
                            @:DEALLOCATE(bc_buffers(3, 2)%sf)
                        end if
                    #:endif
                end if
            #:endif
        end if
        @:DEALLOCATE(bc_buffers)

    end subroutine s_finalize_boundary_common_module

    !> Populate ghost cell buffers of the Lagrangian beta (smeared bubble/particle) variables based on the boundary conditions.
    !! @param vars q_beta indices to exchange
    impure subroutine s_populate_beta_buffers(q_beta, kahan_comp, bc_type, nvar, vars)

        type(scalar_field), dimension(:), intent(inout)            :: q_beta
        type(scalar_field), dimension(:), intent(inout)            :: kahan_comp
        type(integer_field), dimension(1:num_dims,1:2), intent(in) :: bc_type
        integer, intent(in)                                        :: nvar
        integer, dimension(:), intent(in)                          :: vars

        if (nvar > num_beta_vars) call s_mpi_abort('s_populate_beta_buffers: more fields than the beta halo was sized for')
        beta_vars(1:nvar) = vars(1:nvar)
        $:GPU_UPDATE(device='[beta_vars]')

        call s_populate_beta_bc_direction(1, -1, bc%x, bc_type(1, 1), q_beta, kahan_comp, nvar)
        call s_populate_beta_bc_direction(1, 1, bc%x, bc_type(1, 2), q_beta, kahan_comp, nvar)

        ! n > 0 always for bubbles_lagrange
        #:if not MFC_CASE_OPTIMIZATION or num_dims > 1
            call s_populate_beta_bc_direction(2, -1, bc%y, bc_type(2, 1), q_beta, kahan_comp, nvar)
            call s_populate_beta_bc_direction(2, 1, bc%y, bc_type(2, 2), q_beta, kahan_comp, nvar)
        #:endif

        if (p == 0) return

        #:if not MFC_CASE_OPTIMIZATION or num_dims > 2
            call s_populate_beta_bc_direction(3, -1, bc%z, bc_type(3, 1), q_beta, kahan_comp, nvar)
            call s_populate_beta_bc_direction(3, 1, bc%z, bc_type(3, 2), q_beta, kahan_comp, nvar)
        #:endif

    end subroutine s_populate_beta_buffers

    !> Populate beta variable buffers for one direction and location, by dispatching the per-cell beta BC routines over the boundary
    !! face and performing the paired MPI reduction for processor boundaries.
    impure subroutine s_populate_beta_bc_direction(bc_dir, bc_loc, bc_bounds, bc_type_edge, q_beta, kahan_comp, nvar)

        integer, intent(in)               :: bc_dir, bc_loc
        type(int_bounds_info), intent(in) :: bc_bounds
        type(integer_field), intent(in)   :: bc_type_edge
        !> contiguous: the device routines below take these assumed-size, which would copy them in per thread otherwise
        type(scalar_field), dimension(:), contiguous, intent(inout) :: q_beta
        type(scalar_field), dimension(:), contiguous, intent(inout) :: kahan_comp
        integer, intent(in)                                         :: nvar
        integer                                                     :: bc_edge, k_beg, k_end, l_beg, l_end, k, l, bc_code

        if (bc_loc == -1) then
            bc_edge = bc_bounds%beg
        else
            bc_edge = bc_bounds%end
        end if

        if (bc_edge < 0) then
            if (bc_dir == 1) then
                k_beg = beta_bc_bounds(2)%beg; k_end = beta_bc_bounds(2)%end
                l_beg = beta_bc_bounds(3)%beg; l_end = beta_bc_bounds(3)%end
            else if (bc_dir == 2) then
                k_beg = beta_bc_bounds(1)%beg; k_end = beta_bc_bounds(1)%end
                l_beg = beta_bc_bounds(3)%beg; l_end = beta_bc_bounds(3)%end
            else
                k_beg = beta_bc_bounds(1)%beg; k_end = beta_bc_bounds(1)%end
                l_beg = beta_bc_bounds(2)%beg; l_end = beta_bc_bounds(2)%end
            end if

            $:GPU_PARALLEL_LOOP(private='[l, k, bc_code]', collapse=2)
            do l = l_beg, l_end
                do k = k_beg, k_end
                    ! bc_type is not allocated over the beta ghost extents in x and y, so those directions dispatch on the
                    ! domain-edge BC; in z it is allocated with buff_size (>= mapcells + 1) ghost layers and dispatches per cell.
                    if (bc_dir == 3) then
                        bc_code = int(bc_type_edge%sf(k, l, 0))
                    else
                        bc_code = bc_edge
                    end if

                    select case (bc_code)
                    case (BC_PERIODIC)
                        call s_beta_periodic(q_beta, kahan_comp, bc_dir, bc_loc, k, l, nvar)
                    case (BC_REFLECTIVE)
                        call s_beta_reflective(q_beta, kahan_comp, bc_dir, bc_loc, k, l, nvar)
                    case (BC_CHAR_SLIP_WALL, BC_SLIP_WALL, BC_NO_SLIP_WALL)
                        ! Fold the particle kernel's wall ghost-cell share back into the domain
                        if (particles_lagrange) call s_beta_reflective(q_beta, kahan_comp, bc_dir, bc_loc, k, l, nvar)
                    end select
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
        end if

        ! The beta reduction is a paired exchange (rightward accumulate at bc_loc = -1, leftward distribute at bc_loc = 1), so it
        ! must run at both locations whenever either edge of the direction is a processor boundary.
        if (bc_bounds%beg >= 0 .or. bc_bounds%end >= 0) then
            call s_mpi_reduce_beta_variables_buffers(q_beta, kahan_comp, bc_dir, bc_loc, nvar)
        end if

    end subroutine s_populate_beta_bc_direction

end module m_boundary_common
