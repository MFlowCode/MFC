!>
!! @file
!! @brief Contains module m_euler_lagrange

#:include 'macros.fpp'

!> @brief Utilities shared by the Euler-Lagrange bubble and solid-particle solvers: cell location, domain and cell-volume helpers,
!! boundary handling, RK stages and Fornberg gradients. Their file I/O is in m_data_output (writes) and m_start_up (reads).
module m_euler_lagrange

    use m_derived_types
    use m_global_parameters
    use m_mpi_proxy
    use m_mpi_common
    use m_compile_specific
    use m_helper, only: s_locate_cell

    implicit none

    private

    public :: s_get_cell, f_lag_entity_in_physical_domain, s_get_char_vol, s_get_lag_restart_point, s_set_lag_comm_coords, &
        & s_count_lag_entities_glb, s_apply_lag_entity_domain_bc, s_reflect_lag_entity_at_wall, s_wrap_lag_entities_periodic, &
        & f_lag_rk_stage, f_lag_entity_in_wall, s_initialize_lag_gradient, s_finalize_lag_gradient, s_lag_gradient_dir, &
        & lag_amr_on, lag_frame, lag_own, n_lag_guest, lag_fp_n, lag_fp_of, lag_fp_blk, lag_fp_fold, lag_fp_inj, lag_fp_off, &
        & lag_fp_lo, lag_fp_hi, lag_smear_hook, s_lag_own_alloc, s_lag_set_frame, f_lag_frame_on, s_lag_set_owners, &
        & s_lag_fp_fold, s_lag_fp_inject, s_lag_fp_add, s_lag_fp_fill, s_lag_fp_reduce, s_lag_fp_zero, lag_coef_frame, &
        & s_lag_rhs_frame, s_lag_mark_frame, lag_guest_src, lag_guest_home, s_lag_guest_sends, s_lag_guest_keep, s_lag_fp_add_fine

    !> Fornberg first-derivative weights at each cell center along x, y and z, one field per stencil point
    type(scalar_field), dimension(:), allocatable :: weights_x_grad, weights_y_grad, weights_z_grad
    integer                                       :: nWeights_grad  !< Number of stencil points
    $:GPU_DECLARE(create='[weights_x_grad, weights_y_grad, weights_z_grad, nWeights_grad]')
    !> Lagrangian volume fraction above which a cell counts in the cloud statistics
    real(wp), parameter :: void_stat_min = 5.e-11_wp

    !> AMR: entities live under level-1 blocks (else the cloud is kept clear of every block)
    logical :: lag_amr_on = .false.
    !> Frame the kernels run on (0: level 0, else the block slot), and the frame each entity is owned by
    integer                            :: lag_frame = 0
    integer, allocatable, dimension(:) :: lag_own
    $:GPU_DECLARE(create='[lag_frame, lag_own]')
    integer                             :: lag_coef_frame = 0  !< frame the grid weights were computed on (-1: recompute)
    type(int_bounds_info), dimension(3) :: lag_idwint_keep     !< a block frame's RHS bounds, narrowed for the hooks
    !> Entities this rank advances for a block it owns while another rank holds them, stored after its own: the rank holding each
    !! and its index there
    integer                            :: n_lag_guest = 0
    integer, allocatable, dimension(:) :: lag_guest_src, lag_guest_home
    !> Footprints: per block that carries kernels, its level-0 box (the block grown by its frame's ghost shell), with the fold (fine
    !! frame to level 0) and injection (level 0 to fine frame) buffers, (cell, projected field)
    integer                               :: lag_fp_n = 0, lag_fp_ncell = 0
    integer, allocatable, dimension(:)    :: lag_fp_of, lag_fp_blk, lag_fp_off
    integer, allocatable, dimension(:,:)  :: lag_fp_lo, lag_fp_hi
    real(wp), allocatable, dimension(:,:) :: lag_fp_fold, lag_fp_inj
    $:GPU_DECLARE(create='[lag_fp_fold, lag_fp_inj]')
    abstract interface
        impure subroutine s_lag_hook()

        end subroutine s_lag_hook
    end interface

    !> AMR: the fine frames' fold pass, run at the top of each level-0 projection
    procedure(s_lag_hook), pointer :: lag_smear_hook => null()

contains

    !> Save index and time the run starts from: zero on a fresh start, the restart point otherwise.
    subroutine s_get_lag_restart_point(save_count, qtime)

        integer, intent(out)  :: save_count
        real(wp), intent(out) :: qtime

        if (cfl_dt) then
            save_count = n_start
            qtime = n_start*t_save
        else
            save_count = t_step_start
            qtime = t_step_start*dt
        end if

    end subroutine s_get_lag_restart_point

    !> Physical coordinates for triggering MPI communication of a Lagrangian entity.
    impure subroutine s_set_lag_comm_coords()

        pcomm_coords(1)%beg = x_cb(-1)
        pcomm_coords(1)%end = x_cb(m)
        $:GPU_UPDATE(device='[pcomm_coords(1)]')
        if (n > 0) then
            pcomm_coords(2)%beg = y_cb(-1)
            pcomm_coords(2)%end = y_cb(n)
            $:GPU_UPDATE(device='[pcomm_coords(2)]')
            if (num_dims == 3) then
                pcomm_coords(3)%beg = z_cb(-1)
                pcomm_coords(3)%end = z_cb(p)
                $:GPU_UPDATE(device='[pcomm_coords(3)]')
            end if
        end if

    end subroutine s_set_lag_comm_coords

    !> Sum the local count n_loc over the ranks into n_glb and abort if no entity lies in the domain.
    impure subroutine s_count_lag_entities_glb(n_loc, n_glb, path)

        integer, intent(in)          :: n_loc
        integer, intent(out)         :: n_glb
        character(len=*), intent(in) :: path

        if (num_procs > 1) then
            call s_mpi_reduce_int_sum(n_loc, n_glb)
        else
            n_glb = n_loc
        end if
        if (proc_rank == 0 .and. n_glb == 0) call s_mpi_abort('No Lagrangian entities in the domain. Check ' // trim(path))

    end subroutine s_count_lag_entities_glb

    !> Convert computational (real) cell coordinates to integer cell indices
    subroutine s_get_cell(s_cell, get_cell)

        $:GPU_ROUTINE(function_name='s_get_cell',parallelism='[seq]', cray_inline=True)

        real(wp), dimension(3), intent(in) :: s_cell
        integer, dimension(3), intent(out) :: get_cell
        integer                            :: i

        get_cell(:) = int(s_cell(:))
        do i = 1, num_dims
            if (s_cell(i) < 0._wp) get_cell(i) = get_cell(i) - 1
        end do

    end subroutine s_get_cell

    !> True if pos lies in this rank's physical domain (ghost cells excluded).
    logical function f_lag_entity_in_physical_domain(pos_part) result(in_domain)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), dimension(3), intent(in) :: pos_part

        in_domain = pos_part(1) < x_cb(m) .and. pos_part(1) >= x_cb(-1) .and. pos_part(2) < y_cb(n) .and. pos_part(2) >= y_cb(-1)

        if (num_dims == 3) then
            in_domain = in_domain .and. pos_part(3) < z_cb(p) .and. pos_part(3) >= z_cb(-1)
        end if

    end function f_lag_entity_in_physical_domain

    !> True if cell is a ghost cell beyond one of this rank's wall or symmetry boundaries.
    logical function f_lag_entity_in_wall(cell) result(in_wall)

        integer, dimension(3), intent(in) :: cell

        in_wall = (f_is_lag_entity_wall(bc_x%beg) .and. cell(1) < 0) .or. (f_is_lag_entity_wall(bc_x%end) .and. cell(1) > m) &
                   & .or. (f_is_lag_entity_wall(bc_y%beg) .and. cell(2) < 0) .or. (f_is_lag_entity_wall(bc_y%end) .and. cell(2) > n)
        if (num_dims == 3) in_wall = in_wall .or. (f_is_lag_entity_wall(bc_z%beg) .and. cell(3) < 0) &
            & .or. (f_is_lag_entity_wall(bc_z%end) .and. cell(3) > p)

    end function f_lag_entity_in_wall

    !> Allocate the Fornberg first-derivative weights for an n_weights-point stencil and compute them on this rank's grid.
    impure subroutine s_initialize_lag_gradient(n_weights)

        integer, intent(in) :: n_weights
        integer             :: i

        nWeights_grad = n_weights
        $:GPU_UPDATE(device='[nWeights_grad]')
        @:ALLOCATE(weights_x_grad(1:nWeights_grad), weights_y_grad(1:nWeights_grad), weights_z_grad(1:nWeights_grad))
        do i = 1, nWeights_grad
            ! the allocation bounds hold a fine block's frame too
            @:ALLOCATE(weights_x_grad(i)%sf(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end,1:1,1:1))
            @:ALLOCATE(weights_y_grad(i)%sf(idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end,1:1,1:1))
            @:ALLOCATE(weights_z_grad(i)%sf(idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end,1:1,1:1))
            @:ACC_SETUP_SFs(weights_x_grad(i), weights_y_grad(i), weights_z_grad(i))
        end do

        call s_compute_fornberg_fd_weights((nWeights_grad - 1)/2)

    end subroutine s_initialize_lag_gradient

    !> Deallocate the Fornberg first-derivative weights.
    impure subroutine s_finalize_lag_gradient()

        integer :: i

        do i = 1, nWeights_grad
            @:DEALLOCATE(weights_x_grad(i)%sf, weights_y_grad(i)%sf, weights_z_grad(i)%sf)
        end do
        @:DEALLOCATE(weights_x_grad, weights_y_grad, weights_z_grad)

    end subroutine s_finalize_lag_gradient

    !> Derivative of a cell-centered field along dir with the precomputed Fornberg finite-difference weights.
    subroutine s_lag_gradient_dir(q, dq, dir)

        real(stp), dimension(idwbuff(1)%beg:,idwbuff(2)%beg:,idwbuff(3)%beg:), intent(in)  :: q
        real(stp), dimension(idwbuff(1)%beg:,idwbuff(2)%beg:,idwbuff(3)%beg:), intent(out) :: dq
        integer, intent(in)                                                                :: dir
        integer                                                                            :: i, j, k, a, npts, s_idx
        integer, dimension(3)                                                              :: lo, hi

        npts = (nWeights_grad - 1)/2
        ! The stencil needs npts cells on each side along dir only
        lo = [idwbuff(1)%beg, idwbuff(2)%beg, idwbuff(3)%beg]
        hi = [idwbuff(1)%end, idwbuff(2)%end, idwbuff(3)%end]
        lo(dir) = lo(dir) + npts
        hi(dir) = hi(dir) - npts

        #:for DIR, X, IDX, SHIFT in [(1, 'x', 'i', 'i + a, j, k'), (2, 'y', 'j', 'i, j + a, k'), (3, 'z', 'k', 'i, j, k + a')]
            if (dir == ${DIR}$) then
                $:GPU_PARALLEL_LOOP(private='[i, j, k, s_idx, a]', collapse=3, copyin='[npts, lo, hi]')
                do k = lo(3), hi(3)
                    do j = lo(2), hi(2)
                        do i = lo(1), hi(1)
                            dq(i, j, k) = 0._wp
                            do a = -npts, npts
                                s_idx = a + npts + 1
                                dq(i, j, k) = dq(i, j, k) + weights_${X}$_grad(s_idx)%sf(${IDX}$, 1, 1)*q(${SHIFT}$)
                            end do
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if
        #:endfor

    end subroutine s_lag_gradient_dir

    !> Fornberg first-derivative weights at every cell center in each direction, computed once on the host and copied to the device.
    impure subroutine s_compute_fornberg_fd_weights(npts)

        integer, intent(in) :: npts
        integer             :: i, j, k, a, m_order
        integer             :: s_idx
        real(wp)            :: x0, y0, z0
        real(wp)            :: x_stencil(nWeights_grad)
        real(wp)            :: c(nWeights_grad,0:1)

        m_order = 1  ! first derivative

        ! Computed once on the host: the run-time-sized stencil arrays must not be GPU-private
        do i = idwbuff(1)%beg + npts, idwbuff(1)%end - npts
            do a = -npts, npts
                s_idx = a + npts + 1
                x_stencil(s_idx) = x_cc(i + a)
            end do
            x0 = x_cc(i)

            call s_fornberg_weights(x0, x_stencil, nWeights_grad, m_order, c)

            do a = -npts, npts
                s_idx = a + npts + 1
                weights_x_grad(s_idx)%sf(i, 1, 1) = c(s_idx, 1)
            end do
        end do

        do j = idwbuff(2)%beg + npts, idwbuff(2)%end - npts
            do a = -npts, npts
                s_idx = a + npts + 1
                x_stencil(s_idx) = y_cc(j + a)
            end do
            y0 = y_cc(j)

            call s_fornberg_weights(y0, x_stencil, nWeights_grad, m_order, c)

            do a = -npts, npts
                s_idx = a + npts + 1
                weights_y_grad(s_idx)%sf(j, 1, 1) = c(s_idx, 1)
            end do
        end do

        if (num_dims == 3) then
            do k = idwbuff(3)%beg + npts, idwbuff(3)%end - npts
                do a = -npts, npts
                    s_idx = a + npts + 1
                    x_stencil(s_idx) = z_cc(k + a)
                end do
                z0 = z_cc(k)

                call s_fornberg_weights(z0, x_stencil, nWeights_grad, m_order, c)

                do a = -npts, npts
                    s_idx = a + npts + 1
                    weights_z_grad(s_idx)%sf(k, 1, 1) = c(s_idx, 1)
                end do
            end do
        end if

        do i = 1, nWeights_grad
            $:GPU_UPDATE(device='[weights_x_grad(i)%sf, weights_y_grad(i)%sf, weights_z_grad(i)%sf]')
        end do

    end subroutine s_compute_fornberg_fd_weights

    !> Fornberg (1988) finite-difference weights at x0 on the given stencil, for derivatives up to m_order.
    subroutine s_fornberg_weights(x0, stencil, npts, m_order, coeffs)

        $:GPU_ROUTINE(parallelism='[seq]')

        integer, intent(in)   :: npts  ! number of stencil points
        integer, intent(in)   :: m_order  ! highest derivative order
        real(wp), intent(in)  :: x0  ! evaluation point
        real(wp), intent(in)  :: stencil(npts)  ! stencil coordinates
        real(wp), intent(out) :: coeffs(npts,0:m_order)
        integer               :: i, j, k, mn
        real(wp)              :: c(5)  ! Running products and stencil offsets of the recurrence

        coeffs = 0.0_wp
        c(1) = 1.0_wp
        c(4) = stencil(1) - x0
        coeffs(1, 0) = 1.0_wp

        do i = 2, npts
            mn = min(i - 1, m_order)
            c(2) = 1.0_wp
            c(5) = c(4)
            c(4) = stencil(i) - x0

            do j = 1, i - 1
                c(3) = stencil(i) - stencil(j)
                c(2) = c(2)*c(3)

                if (j == i - 1) then
                    do k = mn, 1, -1
                        coeffs(i, k) = c(1)*(k*coeffs(i - 1, k - 1) - c(5)*coeffs(i - 1, k))/c(2)
                    end do
                    coeffs(i, 0) = -c(1)*c(5)*coeffs(i - 1, 0)/c(2)
                end if

                do k = mn, 1, -1
                    coeffs(j, k) = (c(4)*coeffs(j, k) - k*coeffs(j, k - 1))/c(3)
                end do
                coeffs(j, 0) = c(4)*coeffs(j, 0)/c(3)
            end do

            c(1) = c(2)
        end do

    end subroutine s_fornberg_weights

    !> One TVD RK stage in the Shu-Osher form of m_time_steppers, from stage value u_cur, step start u_n and stage RHS rhs.
    function f_lag_rk_stage(u_cur, u_n, rhs, coef) result(u_new)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), intent(in)               :: u_cur, u_n, rhs
        real(wp), dimension(4), intent(in) :: coef
        real(wp)                           :: u_new

        u_new = (coef(1)*u_cur + coef(2)*u_n + coef(3)*dt*rhs)/coef(4)

    end function f_lag_rk_stage

    !> Apply this rank's domain boundary in direction dir to one Lagrangian entity at stage position pos (pos_prev before the
    !! stage): clamp it offset inside a wall, flag a periodic crossing in wrap_loc (-1 beg, 1 end, else 0), or clear keep once it
    !! leaves the domain.
    subroutine s_apply_lag_entity_domain_bc(dir, pos, pos_prev, offset, keep, wrap_loc)

        $:GPU_ROUTINE(function_name='s_apply_lag_entity_domain_bc',parallelism='[seq]', cray_inline=True)

        integer, intent(in)     :: dir
        real(wp), intent(inout) :: pos
        real(wp), intent(in)    :: pos_prev, offset
        integer, intent(inout)  :: keep
        integer, intent(out)    :: wrap_loc
        integer                 :: bc_beg, bc_end
        real(wp)                :: lo, hi, inside_hi  !< inside_hi: just below hi, which is itself outside the domain

        if (dir == 1) then
            bc_beg = bc_x%beg; bc_end = bc_x%end
        else if (dir == 2) then
            bc_beg = bc_y%beg; bc_end = bc_y%end
        else
            bc_beg = bc_z%beg; bc_end = bc_z%end
        end if
        lo = pcomm_coords(dir)%beg
        hi = pcomm_coords(dir)%end
        inside_hi = hi - epsilon(hi)*max(abs(lo), abs(hi))

        wrap_loc = 0
        if (f_is_lag_entity_wall(bc_beg) .and. pos < lo + offset) then
            pos = lo + offset
        else if (f_is_lag_entity_wall(bc_end) .and. pos >= hi - offset) then
            pos = min(hi - offset, inside_hi)
        else if (bc_beg == BC_PERIODIC .and. pos < lo .and. pos_prev >= lo) then
            wrap_loc = -1
        else if (bc_end == BC_PERIODIC .and. pos >= hi .and. pos_prev <= hi) then
            wrap_loc = 1
        else if (pos == hi .and. pos_prev >= hi) then
            ! received from just below the lower periodic face: the shift by the domain length rounded up to hi
            pos = inside_hi
        else if (.not. (pos >= lo .and. pos < hi)) then
            keep = 0
        end if

    end subroutine s_apply_lag_entity_domain_bc

    !> Mirror an entity whose center crossed a wall back inside along dir and point its velocity away from the wall.
    subroutine s_reflect_lag_entity_at_wall(dir, pos, vel)

        $:GPU_ROUTINE(function_name='s_reflect_lag_entity_at_wall',parallelism='[seq]', cray_inline=True)

        integer, intent(in)     :: dir
        real(wp), intent(inout) :: pos, vel
        integer                 :: bc_beg, bc_end

        if (dir == 1) then
            bc_beg = bc_x%beg; bc_end = bc_x%end
        else if (dir == 2) then
            bc_beg = bc_y%beg; bc_end = bc_y%end
        else
            bc_beg = bc_z%beg; bc_end = bc_z%end
        end if

        if (f_is_lag_entity_wall(bc_beg) .and. pos < pcomm_coords(dir)%beg) then
            pos = 2._wp*pcomm_coords(dir)%beg - pos
            vel = abs(vel)
        else if (f_is_lag_entity_wall(bc_end) .and. pos > pcomm_coords(dir)%end) then
            pos = 2._wp*pcomm_coords(dir)%end - pos
            vel = -abs(vel)
        end if

    end subroutine s_reflect_lag_entity_at_wall

    !> True for the boundary types a Lagrangian entity cannot cross.
    logical function f_is_lag_entity_wall(bc) result(is_wall)

        $:GPU_ROUTINE(parallelism='[seq]')

        integer, intent(in) :: bc

        is_wall = bc == BC_REFLECTIVE .or. bc == BC_CHAR_SLIP_WALL .or. bc == BC_SLIP_WALL .or. bc == BC_NO_SLIP_WALL

    end function f_is_lag_entity_wall

    !> Shift the entities flagged by s_apply_lag_entity_domain_bc across the periodic domain, both time levels (host data).
    impure subroutine s_wrap_lag_entities_periodic(n_loc, wrap_loc, pos, pos_prev)

        integer, intent(in)                       :: n_loc
        integer, dimension(:,:), intent(in)       :: wrap_loc
        real(wp), dimension(:,:,:), intent(inout) :: pos, pos_prev
        real(wp)                                  :: offset
        integer                                   :: k, i

        do k = 1, n_loc
            do i = 1, num_dims
                if (wrap_loc(k, i) /= 0) then
                    offset = real(wrap_loc(k, i), wp)*(glb_bounds(i)%end - glb_bounds(i)%beg)
                    pos(k, i,1:2) = pos(k, i,1:2) - offset
                    pos_prev(k, i,1:2) = pos_prev(k, i,1:2) - offset
                end if
            end do
        end do

    end subroutine s_wrap_lag_entities_periodic

    !> Volume of cell (cellx, celly, cellz); in planar 2D the cell has depth charwidth.
    subroutine s_get_char_vol(cellx, celly, cellz, charwidth, Charvol)

        $:GPU_ROUTINE(function_name='s_get_char_vol',parallelism='[seq]', cray_inline=True)

        integer, intent(in)   :: cellx, celly, cellz
        real(wp), intent(in)  :: charwidth
        real(wp), intent(out) :: Charvol

        if (num_dims == 3) then
            Charvol = dx(cellx)*dy(celly)*dz(cellz)
        else
            if (cyl_coord) then
                Charvol = dx(cellx)*dy(celly)*y_cc(celly)*2._wp*pi
            else
                Charvol = dx(cellx)*dy(celly)*charwidth
            end if
        end if

    end subroutine s_get_char_vol

    !> Size the owning-frame list for cap entities, keeping the current owners; new entries are on level 0.
    impure subroutine s_lag_own_alloc(cap)

        integer, intent(in)  :: cap
        integer, allocatable :: keep(:)

        if (allocated(lag_own)) then
            if (size(lag_own) >= cap) return
            $:GPU_UPDATE(host='[lag_own]')
            keep = lag_own
            @:DEALLOCATE(lag_own)
        end if
        @:ALLOCATE(lag_own(1:max(cap, 1)))
        lag_own = 0
        if (allocated(keep)) lag_own(1:size(keep)) = keep
        $:GPU_UPDATE(device='[lag_own, lag_frame]')

    end subroutine s_lag_own_alloc

    !> Run the kernels on frame fr (0: level 0, else the installed block slot); changed when the grid weights were recomputed for it
    !! (the caller then refreshes its own).
    impure subroutine s_lag_set_frame(fr, changed)

        integer, intent(in)  :: fr
        logical, intent(out) :: changed

        lag_frame = fr
        $:GPU_UPDATE(device='[lag_frame]')
        changed = fr /= lag_coef_frame
        if (.not. changed) return
        lag_coef_frame = fr
        call s_compute_fornberg_fd_weights((nWeights_grad - 1)/2)

    end subroutine s_lag_set_frame

    !> Mark fr as the frame the kernels run on, without refreshing the grid weights (projection passes do not read them).
    impure subroutine s_lag_mark_frame(fr)

        integer, intent(in) :: fr

        lag_frame = fr
        $:GPU_UPDATE(device='[lag_frame]')

    end subroutine s_lag_mark_frame

    !> Around the RHS hooks: begin runs them on the current frame (the block slot during the fine advance), with a block frame's
    !! sources over the block interior only (the fine RHS widens idwint to the ghost shell); end restores the bounds and level 0.
    !! changed: the grid weights were recomputed for the frame.
    impure subroutine s_lag_rhs_frame(begin, changed)

        logical, intent(in)  :: begin
        logical, intent(out) :: changed

        changed = .false.
        if (begin) then
            call s_lag_set_frame(merge(amr_cur, 0, amr_in_fine_advance), changed)
            if (lag_frame == 0) return
            lag_idwint_keep = idwint
            idwint(1:3)%beg = 0; idwint(1)%end = m; idwint(2)%end = n; idwint(3)%end = p
        else
            if (lag_frame == 0) return
            idwint = lag_idwint_keep
            call s_lag_mark_frame(0)
        end if
        $:GPU_UPDATE(device='[idwint]')

    end subroutine s_lag_rhs_frame

    !> Whether the Lagrangian hooks run on the current frame: level 0, or a block that carries kernels.
    logical function f_lag_frame_on() result(on)

        on = .not. amr_in_fine_advance
        if (on .or. .not. lag_amr_on) return
        on = lag_fp_of(amr_cur) > 0

    end function f_lag_frame_on

    !> Global level-0 cell and computational coordinates of pos (installed level-0 frame, host).
    impure subroutine s_lag_glb_cell(pos, gc, sc)

        real(wp), dimension(3), intent(in)  :: pos
        integer, dimension(3), intent(out)  :: gc
        real(wp), dimension(3), intent(out) :: sc

        call s_locate_cell(pos, gc, sc)
        gc = merge(gc + amr_sidx, 0, amr_dim)
        sc = merge(sc + real(amr_sidx, wp), 0._wp, amr_dim)

    end subroutine s_lag_glb_cell

    !> AMR: own each of the n local entities by the level-1 block whose interior holds its step-start position pos(:,:,1) (0: level
    !! 0), then rebuild the footprints (nq projected fields): the blocks that own an entity or that a level-0 kernel of half-width
    !! hw reaches from the stage position pos(:,:,2) (or that a block's kernel reaches). A block's kernel must stay in its frame.
    impure subroutine s_lag_set_owners(n, pos, hw, nq)

        integer, intent(in)                    :: n, hw, nq
        real(wp), dimension(:,:,:), intent(in) :: pos
        integer(kind=8), allocatable           :: flag(:), flag_glb(:)
        integer, dimension(3)                  :: gc, r, g, lo, hi, w, jf
        real(wp), dimension(3)                 :: sc
        integer                                :: k, b, c, nb

        nb = amr_num_blocks
        allocate (flag(nb), flag_glb(nb)); flag = 0
        r = merge(amr_ref_ratio, 1, amr_dim)
        g = merge((buff_size + amr_ref_ratio - 1)/amr_ref_ratio, 0, amr_dim)
        w = merge(hw + 1, 0, amr_dim)
        do k = 1, n
            lag_own(k) = 0
            call s_lag_glb_cell(pos(k,:,1), gc, sc)
            do b = 1, nb
                if (amr_block_level(b) == 1 .and. all(gc >= amr_region_lo_all(:,b) .and. gc <= amr_region_hi_all(:,b))) then
                    lag_own(k) = b
                end if
            end do
            call s_lag_glb_cell(pos(k,:,2), gc, sc)
            b = lag_own(k)
            if (b == 0) then
                do c = 1, nb
                    if (amr_block_level(c) /= 1) cycle
                    if (f_lag_boxes_meet(gc - w, gc + w, amr_region_lo_all(:,c) - g, amr_region_hi_all(:,c) + g)) flag(c) = 1
                end do
                cycle
            end if
            flag(b) = 1
            ! the stencil, one cell of drift wider, in the block's fine cells
            jf = floor((sc - real(amr_region_lo_all(:,b), wp))*real(r, wp))
            lo = jf - w; hi = jf + w
            if (any(lo < -merge(buff_size, 0, amr_dim)) .or. any(hi > r*(amr_region_hi_all(:,b) - amr_region_lo_all(:, &
                & b) + 1) - 1 + merge(buff_size, 0, amr_dim))) then
                call s_mpi_abort('amr: a Lagrangian kernel left its block''s ghost shell within a step; reduce dt')
            end if
            ! a neighbour block under this kernel takes its share through level 0's injection
            lo = lo + r*amr_region_lo_all(:,b); hi = hi + r*amr_region_lo_all(:,b)
            do c = 1, nb
                if (c == b .or. amr_block_level(c) /= 1) cycle
                if (f_lag_boxes_meet(lo, hi, r*amr_region_lo_all(:,c), r*(amr_region_hi_all(:,c) + 1) - 1)) flag(c) = 1
            end do
        end do
        $:GPU_UPDATE(device='[lag_own]')
        call s_mpi_allreduce_integer_sum_vec(flag, flag_glb)

        lag_fp_n = 0; lag_fp_ncell = 0; lag_fp_of = 0
        do b = 1, nb
            if (flag_glb(b) == 0) cycle
            lag_fp_n = lag_fp_n + 1
            lag_fp_blk(lag_fp_n) = b; lag_fp_of(b) = lag_fp_n
            lag_fp_lo(:,lag_fp_n) = amr_region_lo_all(:,b) - g
            lag_fp_hi(:,lag_fp_n) = amr_region_hi_all(:,b) + g
            lag_fp_off(lag_fp_n) = lag_fp_ncell
            lag_fp_ncell = lag_fp_ncell + product(lag_fp_hi(:,lag_fp_n) - lag_fp_lo(:,lag_fp_n) + 1)
        end do
        ! sized exactly, so a field range of a buffer is contiguous for the rank sum
        if (allocated(lag_fp_fold)) then
            if (size(lag_fp_fold, 1) /= max(lag_fp_ncell, 1) .or. size(lag_fp_fold, 2) /= nq) then
                @:DEALLOCATE(lag_fp_fold, lag_fp_inj)
            end if
        end if
        if (.not. allocated(lag_fp_fold)) then
            @:ALLOCATE(lag_fp_fold(1:max(lag_fp_ncell, 1), 1:nq), lag_fp_inj(1:max(lag_fp_ncell, 1), 1:nq))
        end if

    end subroutine s_lag_set_owners

    !> The local entities 1..n owned by blocks other ranks own, ordered by that rank: their indices, ranks and tags (index, block).
    impure subroutine s_lag_guest_sends(n, ns, idx, dest, tag)

        integer, intent(in)                               :: n
        integer, intent(out)                              :: ns
        integer, allocatable, dimension(:), intent(out)   :: idx, dest
        integer, allocatable, dimension(:,:), intent(out) :: tag
        integer                                           :: k, r, b

        ns = count(lag_own(1:n) > 0)
        allocate (idx(max(ns, 1)), dest(max(ns, 1)), tag(2, max(ns, 1)))
        ns = 0
        do r = 0, num_procs - 1
            if (r == proc_rank) cycle
            do k = 1, n
                b = lag_own(k)
                if (b == 0) cycle
                if (amr_block_owner(b) /= r) cycle
                ns = ns + 1; idx(ns) = k; dest(ns) = r; tag(:,ns) = [k, b]
            end do
        end do

    end subroutine s_lag_guest_sends

    !> Keep the nr entities just received after the n own ones as guests: their blocks, and the ranks and indices they came from.
    impure subroutine s_lag_guest_keep(n, nr, src, tin)

        integer, intent(in)                 :: n, nr
        integer, dimension(:), intent(in)   :: src
        integer, dimension(:,:), intent(in) :: tin

        n_lag_guest = nr
        lag_guest_src = src(1:nr); lag_guest_home = tin(1,1:nr)
        lag_own(n + 1:n + nr) = tin(2,1:nr)
        $:GPU_UPDATE(device='[lag_own]')

    end subroutine s_lag_guest_keep

    pure logical function f_lag_boxes_meet(alo, ahi, blo, bhi) result(meet)

        integer, dimension(3), intent(in) :: alo, ahi, blo, bhi

        meet = all(alo <= bhi .and. ahi >= blo)

    end function f_lag_boxes_meet

    !> Footprint i's level-0 box (lo, extents e), buffer offset, ratios r and the frame index of its first cell's first child o.
    impure subroutine s_lag_fp_geom(i, lo, e, off, r, o)

        integer, intent(in)                :: i
        integer, dimension(3), intent(out) :: lo, e, r, o
        integer, intent(out)               :: off

        lo = lag_fp_lo(:,i); e = lag_fp_hi(:,i) - lo + 1; off = lag_fp_off(i)
        r = merge(amr_ref_ratio, 1, amr_dim)
        o = (lo - amr_region_lo_all(:,lag_fp_blk(i)))*r

    end subroutine s_lag_fp_geom

    !> Fine frame of footprint i: each footprint cell's buffer value of fields f1..f2 = the mean over its rr**d children of the
    !! frame values (divided by field ialf when ialf > 0), children in the block interior skipped when ring.
    impure subroutine s_lag_fp_fold(q, f1, f2, i, ring, ialf)

        type(scalar_field), dimension(:), intent(in) :: q
        integer, intent(in)                          :: f1, f2, i, ialf
        logical, intent(in)                          :: ring
        integer, dimension(3)                        :: lo, e, r, o
        integer                                      :: off, f, ic, jc, kc, a, b, c, j, k, l
        integer                                      :: e1, e2, e3, r1, r2, r3, o1, o2, o3, b1, b2, b3, t1, t2, t3, m1, m2, m3
        real(wp)                                     :: s, wt, v

        call s_lag_fp_geom(i, lo, e, off, r, o)
        e1 = e(1); e2 = e(2); e3 = e(3); r1 = r(1); r2 = r(2); r3 = r(3); o1 = o(1); o2 = o(2); o3 = o(3)
        b1 = idwbuff(1)%beg; b2 = idwbuff(2)%beg; b3 = idwbuff(3)%beg
        t1 = idwbuff(1)%end; t2 = idwbuff(2)%end; t3 = idwbuff(3)%end
        m1 = m; m2 = n; m3 = p
        wt = 1._wp/real(r1*r2*r3, wp)
        $:GPU_PARALLEL_LOOP(collapse=4, private='[f, ic, jc, kc, a, b, c, j, k, l, s, v]', copyin='[f1, f2, ialf, ring, off, e1, &
                            & e2, e3, r1, r2, r3, o1, o2, o3, b1, b2, b3, t1, t2, t3, m1, m2, m3, wt]')
        do f = f1, f2
            do kc = 0, e3 - 1
                do jc = 0, e2 - 1
                    do ic = 0, e1 - 1
                        s = 0._wp
                        do c = 0, r3 - 1
                            do b = 0, r2 - 1
                                do a = 0, r1 - 1
                                    j = ic*r1 + a + o1; k = jc*r2 + b + o2; l = kc*r3 + c + o3
                                    if (j < b1 .or. j > t1 .or. k < b2 .or. k > t2 .or. l < b3 .or. l > t3) cycle
                                    if (ring .and. j >= 0 .and. j <= m1 .and. k >= 0 .and. k <= m2 .and. l >= 0 .and. l <= m3) cycle
                                    v = real(q(f)%sf(j, k, l), wp)
                                    if (ialf > 0) v = v/real(q(ialf)%sf(j, k, l), wp)
                                    s = s + v
                                end do
                            end do
                        end do
                        lag_fp_fold(off + 1 + ic + e1*(jc + e2*kc), f) = s*wt
                    end do
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_lag_fp_fold

    !> Fine frame of footprint i: add each cell's parent injection value to fields f1..f2, ghost shell included.
    impure subroutine s_lag_fp_inject(q, f1, f2, i)

        type(scalar_field), dimension(:), intent(inout) :: q
        integer, intent(in)                             :: f1, f2, i
        integer, dimension(3)                           :: lo, e, r, o
        integer                                         :: off, f, j, k, l, e1, e2, r1, r2, r3, o1, o2, o3

        call s_lag_fp_geom(i, lo, e, off, r, o)
        e1 = e(1); e2 = e(2); r1 = r(1); r2 = r(2); r3 = r(3); o1 = o(1); o2 = o(2); o3 = o(3)
        $:GPU_PARALLEL_LOOP(collapse=4, private='[f, j, k, l]', copyin='[f1, f2, off, e1, e2, r1, r2, r3, o1, o2, o3]')
        do f = f1, f2
            do l = idwbuff(3)%beg, idwbuff(3)%end
                do k = idwbuff(2)%beg, idwbuff(2)%end
                    do j = idwbuff(1)%beg, idwbuff(1)%end
                        q(f)%sf(j, k, l) = q(f)%sf(j, k, &
                          & l) + real(lag_fp_inj(off + 1 + (j - o1)/r1 + e1*((k - o2)/r2 + e2*((l - o3)/r3)), f), stp)
                    end do
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_lag_fp_inject

    !> Level 0: add every footprint's fold values of fields f1..f2 into dst(f + doff) on the cells this rank owns.
    impure subroutine s_lag_fp_add(dst, f1, f2, doff)

        type(scalar_field), dimension(:), intent(inout) :: dst
        integer, intent(in)                             :: f1, f2, doff
        integer, dimension(3)                           :: lo, e, r, o
        integer                                         :: i, off, f, ic, jc, kc, j, k, l, e1, e2, e3, s1, s2, s3

        do i = 1, lag_fp_n
            call s_lag_fp_geom(i, lo, e, off, r, o)
            e1 = e(1); e2 = e(2); e3 = e(3)
            s1 = lo(1) - amr_sidx(1); s2 = lo(2) - amr_sidx(2); s3 = lo(3) - amr_sidx(3)
            $:GPU_PARALLEL_LOOP(collapse=4, private='[f, ic, jc, kc, j, k, l]', &
                                & copyin='[f1, f2, doff, off, e1, e2, e3, s1, s2, s3]')
            do f = f1, f2
                do kc = 0, e3 - 1
                    do jc = 0, e2 - 1
                        do ic = 0, e1 - 1
                            j = ic + s1; k = jc + s2; l = kc + s3
                            if (j >= 0 .and. j <= m .and. k >= 0 .and. k <= n .and. l >= 0 .and. l <= p) then
                                dst(f + doff)%sf(j, k, l) = dst(f + doff)%sf(j, k, &
                                    & l) + real(lag_fp_fold(off + 1 + ic + e1*(jc + e2*kc), f), stp)
                            end if
                        end do
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
        end do

    end subroutine s_lag_fp_add

    !> Fine frame of block blk: add fac times footprint i's fold values of fields f1..f2 into dst(f + doff) on the interior cells
    !! whose parent lies in that footprint (another block's kernel folded onto this block's cells).
    impure subroutine s_lag_fp_add_fine(dst, f1, f2, doff, i, blk, fac)

        type(scalar_field), dimension(:), intent(inout) :: dst
        integer, intent(in)                             :: f1, f2, doff, i, blk
        real(wp), intent(in)                            :: fac
        integer, dimension(3)                           :: lo, e, r, o, s
        integer                                         :: off, f, j, k, l, ic, jc, kc, e1, e2, e3, r1, r2, r3, s1, s2, s3

        call s_lag_fp_geom(i, lo, e, off, r, o)
        e1 = e(1); e2 = e(2); e3 = e(3); r1 = r(1); r2 = r(2); r3 = r(3)
        s = amr_region_lo_all(:,blk) - lo
        s1 = s(1); s2 = s(2); s3 = s(3)
        $:GPU_PARALLEL_LOOP(collapse=4, private='[f, j, k, l, ic, jc, kc]', copyin='[f1, f2, doff, off, fac, e1, e2, e3, r1, r2, &
                            & r3, s1, s2, s3]')
        do f = f1, f2
            do l = 0, p
                do k = 0, n
                    do j = 0, m
                        ic = s1 + j/r1; jc = s2 + k/r2; kc = s3 + l/r3
                        if (ic >= 0 .and. ic < e1 .and. jc >= 0 .and. jc < e2 .and. kc >= 0 .and. kc < e3) then
                            dst(f + doff)%sf(j, k, l) = dst(f + doff)%sf(j, k, &
                                & l) + real(fac*lag_fp_fold(off + 1 + ic + e1*(jc + e2*kc), f), stp)
                        end if
                    end do
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_lag_fp_add_fine

    !> Level 0: every footprint's injection values of fields f1..f2 from the cells this rank owns (0 elsewhere), less the
    !! footprint's own fold when sub_fold, then summed over the ranks.
    impure subroutine s_lag_fp_fill(q, f1, f2, sub_fold)

        type(scalar_field), dimension(:), intent(in) :: q
        integer, intent(in)                          :: f1, f2
        logical, intent(in)                          :: sub_fold
        integer, dimension(3)                        :: lo, e, r, o
        integer                                      :: i, off, f, ic, jc, kc, j, k, l, e1, e2, e3, s1, s2, s3, cl

        do i = 1, lag_fp_n
            call s_lag_fp_geom(i, lo, e, off, r, o)
            e1 = e(1); e2 = e(2); e3 = e(3)
            s1 = lo(1) - amr_sidx(1); s2 = lo(2) - amr_sidx(2); s3 = lo(3) - amr_sidx(3)
            $:GPU_PARALLEL_LOOP(collapse=4, private='[f, ic, jc, kc, j, k, l, cl]', copyin='[f1, f2, sub_fold, off, e1, e2, e3, &
                                & s1, s2, s3]')
            do f = f1, f2
                do kc = 0, e3 - 1
                    do jc = 0, e2 - 1
                        do ic = 0, e1 - 1
                            j = ic + s1; k = jc + s2; l = kc + s3
                            cl = off + 1 + ic + e1*(jc + e2*kc)
                            if (j >= 0 .and. j <= m .and. k >= 0 .and. k <= n .and. l >= 0 .and. l <= p) then
                                lag_fp_inj(cl, f) = real(q(f)%sf(j, k, l), wp)
                                ! the fold is read only when it was set (the sources' columns are set later)
                                if (sub_fold) lag_fp_inj(cl, f) = lag_fp_inj(cl, f) - lag_fp_fold(cl, f)
                            else
                                lag_fp_inj(cl, f) = 0._wp
                            end if
                        end do
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
        end do
        call s_lag_fp_reduce(lag_fp_inj, f1, f2)

    end subroutine s_lag_fp_fill

    !> Sum fields f1..f2 of a footprint buffer over the ranks.
    impure subroutine s_lag_fp_reduce(buf, f1, f2)

        real(wp), dimension(:,:), intent(inout) :: buf
        integer, intent(in)                     :: f1, f2

        if (num_procs == 1 .or. lag_fp_ncell == 0) return
        $:GPU_UPDATE(host='[buf]')
        call s_mpi_allreduce_vectors_sum(buf(:,f1:f2), buf(:,f1:f2), lag_fp_ncell, f2 - f1 + 1)
        $:GPU_UPDATE(device='[buf]')

    end subroutine s_lag_fp_reduce

    !> Zero fields f1..f2 of the fold buffer.
    impure subroutine s_lag_fp_zero(f1, f2)

        integer, intent(in) :: f1, f2
        integer             :: f, c, nc

        nc = lag_fp_ncell
        $:GPU_PARALLEL_LOOP(collapse=2, private='[f, c]', copyin='[f1, f2, nc]')
        do f = f1, f2
            do c = 1, nc
                lag_fp_fold(c, f) = 0._wp
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_lag_fp_zero

end module m_euler_lagrange
