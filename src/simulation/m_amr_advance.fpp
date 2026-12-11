!>
!!@file
!!@brief Contains module m_amr_advance

#! AMD OpenMP lane: assert allocatables present on every kernel here (see OMP_DEFAULT_STR). A kernel naming an unallocated
#! module array aborts, so conditionally allocated ones (sw_jac/jac: igr) are named only under their allocation condition.
#:set MFC_OMP_PRESENT_ALLOCATABLE = True
#:include 'macros.fpp'

!> @brief Fine-block stage advance and the immersed-boundary/Lagrange fine services.
module m_amr_advance

    use m_derived_types  ! scalar_field, t_box, int_bounds_info
    use m_global_parameters
    use m_mpi_proxy, only: s_mpi_abort
    use m_rhs, only: s_compute_rhs
    use m_phase_timing
    use m_stage_hooks, only: s_stage_hooks_pre_ib, s_stage_hooks_post_ib, f_stage_hooks_pre_ib_on_block, f_stage_hooks_post_ib
    use m_amr_registers, only: f_amr_is_child, s_amr_parent_foot
    use m_euler_lagrange, only: lag_amr_on, lag_fp_of
    use m_ibm, only: s_ibm_setup_fine, s_ibm_swap_to_fine, s_ibm_restore_from_fine, s_ibm_correct_state, s_ibm_load_fine_markers, &
        & s_update_mib, s_ibm_reset_fine_park, moving_immersed_boundary_flag, num_gps, f_ibm_fine_gps, s_ibm_pack_fine_tcond, &
        & s_ibm_fine_tcond_from_box, s_write_tcond_records, f_tcond_open, s_read_tcond_box, s_prescribed_kinematics, &
        & s_update_ib_rotation_matrices, s_fill_uncovered_cells, s_add_swept_cells, f_ib_swept_weight, s_ib_shell_mass, &
        & s_conserve_ib_mass, ib_exchange, ib_dt_frac, ib_poses_kept, s_ib_check_poses_kept, ib_markers, ib_wall_col, &
        & s_ibm_wall_columns, s_wc_records, s_wc_from_box, f_wall_column_dt, s_ib_flux_wall_slab, s_wc_book_cut, &
        & f_ib_stage_weight, f_ib_cov_mode
    use m_ib_wall_column, only: wc_nrec, f_wc_count
    use m_variables_conversion, only: s_convert_conservative_to_primitive_variables
    use m_amr_state
    use m_amr_rk_update, only: s_amr_fine_rk_update_batch
    use m_amr_distribution
    use m_amr_store
    use m_amr_exchange
    use m_amr_frame
    use m_amr_transfer

    implicit none

    private
    public :: s_amr_fine_stage_advance_batched, s_amr_setup_ib, s_amr_fine_stage_ib, s_amr_ib_tcond_restart, s_amr_ib_pose_begin, &
        & s_amr_ib_pose, s_amr_ib_mass, f_amr_wall_column_dt

    !> Subcycling with prescribed motion: the bodies' step-end pose (host), and the coarse step's t_step and dt
    type(ib_patch_parameters), allocatable :: ib_end(:)
    integer                                :: ib_t_step
    real(wp)                               :: ib_dt0

contains

    !> Compute the fine-grid IB state (markers/ghost points/levelset) for every active block from the body geometry (static-body
    !! AMR), once after the coarse IB setup: swap grid and IB globals to each owned block, run the fine IB pipeline, restore.
    impure subroutine s_amr_setup_ib()

        integer :: islot, save_cur

        if (.not. amr .or. .not. ib) return
        save_cur = amr_cur
        call s_ibm_reset_fine_park()
        do islot = 1, amr_num_blocks
            call s_amr_select_slot(islot)
            if (.not. amr_rank_owns_block) cycle
            call s_amr_swap_to_fine()
            call s_ibm_swap_to_fine(islot, gps_on_device=.false.)
            call s_ibm_setup_fine()
            call s_ibm_restore_from_fine(islot)
            call s_amr_restore_coarse()
        end do
        call s_amr_select_slot(save_cur)
        ! the fine setups left the last block's markers on the host; the swaps restored the coarse ones on the device only
        $:GPU_UPDATE(host='[ib_markers%sf]')

    end subroutine s_amr_setup_ib

    !> Write (wrt) or restore the T_cond of the fine blocks' ghosts: one ib_tcond file per level, keyed by the level's global cell
    !! index like the coarse file (s_write_ib_conduction_temperature), and so their wall columns (ib_wcol). Collective; the restore
    !! follows s_amr_setup_ib.
    impure subroutine s_amr_ib_tcond_restart(t_step, wrt)

        integer, intent(in)                   :: t_step
        logical, intent(in)                   :: wrt
        real(wp), allocatable, dimension(:,:) :: rec
        integer(kind=8)                       :: head(4)
        integer(kind=8), allocatable          :: tab(:,:)
        integer                               :: lev, islot, k, file_unit, save_cur, nr
        logical                               :: wc

        save_cur = amr_cur
        do lev = 1, amr_max_level
            do nr = 4, merge(wc_nrec, 4, ib_wall_col), wc_nrec - 4
                wc = nr /= 4
                if (wrt) then
                    allocate (rec(nr, max(sum([(merge(f_wc_count(islot), f_ibm_fine_gps(islot), wc), islot=1, amr_num_blocks)]), &
                              & 1)))
                    k = 0
                else if (.not. f_tcond_open(t_step, lev, file_unit, head, tab, nr)) then
                    cycle
                end if
                call s_amr_ib_tcond_level(lev, wrt, wc, rec, k, file_unit, head, tab)
                if (wrt) then
                    call s_write_tcond_records(t_step, lev, rec, k)
                    deallocate (rec)
                else
                    close (file_unit)
                end if
            end do
        end do
        call s_amr_select_slot(save_cur)

    end subroutine s_amr_ib_tcond_restart

    !> Level lev's part of s_amr_ib_tcond_restart: its owned blocks' T_cond, or wall columns (wc), appended to rec(:, 1:k) (wrt) or
    !! restored from the open file
    impure subroutine s_amr_ib_tcond_level(lev, wrt, wc, rec, k, file_unit, head, tab)

        integer, intent(in)                                  :: lev, file_unit
        logical, intent(in)                                  :: wrt, wc
        real(wp), allocatable, dimension(:,:), intent(inout) :: rec  !< unallocated unless wrt
        integer, intent(inout)                               :: k
        integer(kind=8), intent(in)                          :: head(4), tab(:,:)
        real(wp), allocatable, dimension(:,:)                :: keep
        real(wp), allocatable, dimension(:,:,:)              :: tc
        integer                                              :: islot, n_f, s(3), e(3)

        do islot = 1, amr_num_blocks
            call s_amr_select_slot(islot)
            n_f = f_ibm_fine_gps(islot)
            if (.not. amr_rank_owns_block .or. amr_block_level(islot) /= lev .or. n_f == 0) cycle
            ! the block's first and last cells in the level's global indices
            s = 0
            #:for D, X in [(1, 'x'), (2, 'y'), (3, 'z')]
                if (amr_dim(${D}$)) s(${D}$) = nint((amr_slots(islot)%${X}$_cc(0) - glb_bounds(${D}$)%beg) &
                    & /amr_slots(islot)%d${X}$(0) - 0.5_wp)
            #:endfor
            e = s + [amr_slots(islot)%m, amr_slots(islot)%n, amr_slots(islot)%p]
            if (wc) then
                ! the ghosts' cells in gp_tc_rec, which the columns are keyed by
                call s_ibm_pack_fine_tcond(islot, s)
                if (wrt) then
                    call s_wc_records(islot, rec(:,k + 1:))
                    k = k + f_wc_count(islot)
                else
                    call s_read_tcond_box(file_unit, head, tab, s, e, tc, keep)
                    call s_wc_from_box(islot, s, tc, keep)
                end if
            else if (wrt) then
                call s_ibm_pack_fine_tcond(islot, s, rec(:,k + 1:k + n_f))
                k = k + n_f
            else
                call s_read_tcond_box(file_unit, head, tab, s, e, tc)
                call s_ibm_fine_tcond_from_box(islot, s, tc)
            end if
        end do

    end subroutine s_amr_ib_tcond_level

    !> The wall-column time-step limit of the owned fine blocks' columns, each from f_wall_column_dt in its block's frame on its
    !! state at the step start; as a coarse step, so times amr_ref_ratio**level when subcycled
    impure function f_amr_wall_column_dt() result(dt_lim)

        real(wp) :: dt_lim
        integer  :: kk, blk, save_cur

        dt_lim = huge(1._wp)
        save_cur = amr_cur
        call s_amr_refresh_my_blocks()
        do kk = 1, amr_n_my
            blk = amr_my_blk(kk)
            if (f_wc_count(blk) == 0) cycle
            call s_amr_select_slot(blk)
            call s_amr_fine_enter()
            call s_ibm_swap_to_fine(blk, gps_on_device=.true.)
            call s_convert_conservative_to_primitive_variables(amr_cons_br, amr_T_blk, amr_scr_prim_blk, idwint)
            dt_lim = min(dt_lim, f_wall_column_dt(amr_scr_prim_blk, amr_T_blk)*merge(real(amr_ref_ratio, &
                         & wp)**amr_block_level(blk), 1._wp, amr_subcycle))
            call s_ibm_restore_from_fine(blk)
            call s_amr_restore_coarse()
        end do
        call s_amr_select_slot(save_cur)

    end function f_amr_wall_column_dt

    !> Apply the IB state correction on the current fine block after its RK update, mirroring the coarse s_ibm_correct_state.
    !! amr_cur is set by the caller.
    impure subroutine s_amr_ib_correct_fine(q_prim_b, pb_in, mv_in, s)

        !> the q_prim the block's RHS pass filled (pooled scratch)
        type(scalar_field), dimension(1:sys_size), intent(inout) :: q_prim_b
        real(stp), dimension(:,:,:,:,:), intent(inout)           :: pb_in, mv_in  !< unread: amr excludes ib with bubbles
        integer, intent(in)                                      :: s  !< RK stage
        integer                                                  :: loc_cur  !< plain scalars for device routines (NVHPC -Minline)
        integer                                                  :: lead

        if (.not. ib) return
        if (.not. amr_rank_owns_block) return
        ! the swap moves the whole marker field through the host, and a block with no ghost point needs no correction
        if (f_ibm_fine_gps(amr_cur) == 0) return
        ! the surface records skip the ghost points under the block's children
        if (ib_surface_wrt .or. ib_exchange) then
            lead = amr_bat_blk(1)
            call s_amr_block_cov_tables()
            amr_bat_blk(1) = lead
        end if
        call s_amr_swap_to_fine()
        call s_ibm_swap_to_fine(amr_cur, gps_on_device=.true.)
        loc_cur = amr_loc_of(amr_cur)
        call s_amr_br_load(loc_cur)
        call s_ibm_correct_state(amr_cons_br, q_prim_b, pb_in, mv_in, amr_block_level(amr_cur))
        ! the guard cut this stage's (batched) RHS used, booked before the columns refresh it (s_accumulate_ib_face_fluxes)
        if (ib_wall_col .and. ib_exchange .and. (ib_heat_wrt .or. ib_mass_relax > 0)) then
            call s_wc_book_cut(f_ib_stage_weight(s)*ib_dt_frac, f_ib_cov_mode(.true.), amr_cov_n)
        end if
        ! the block's temperatures from this stage's RHS (s_amr_batch_post_rk_hooks)
        call s_ibm_wall_columns(amr_cons_br, q_prim_b, amr_T_blk, s)
        loc_cur = amr_loc_of(amr_cur)
        call s_amr_br_store(loc_cur)
        call s_ibm_restore_from_fine(amr_cur)
        call s_amr_restore_coarse()

    end subroutine s_amr_ib_correct_fine

    !> The clamps after the IB correction on the current fine block; the species cleanup's report reads the block's own markers.
    impure subroutine s_amr_fine_hooks_post_ib()

        call s_amr_fine_enter()
        if (chemistry .and. ib) call s_ibm_load_fine_markers(1, [amr_cur], reshape([m, n, p], [3, 1]), 1, 0)
        call s_stage_hooks_post_ib(amr_cons_br, amr_block_level(amr_cur))
        call s_amr_fine_leave()

    end subroutine s_amr_fine_hooks_post_ib

    !> Rebuild the current fine block's IB state from the moving body's position (prescribed motion, moving_ibm==1) by reusing the
    !! coarse s_update_mib on the swapped-in slot, then, as level 0 does, fill (ib_uncover_fill) and book (ib_exchange) the cells
    !! this placement at stage s uncovered or covered, from amr_scr_prim_blk (the block's stage-start primitives). Must precede
    !! s_amr_ib_correct_fine.
    impure subroutine s_amr_update_mib_fine(s, coefs)

        integer, intent(in)  :: s
        real(wp), intent(in) :: coefs(:,:)
        integer              :: i, blo(3), bhi(3), loc_cur
        logical              :: inside, moving_here

        if (.not. ib) return
        if (.not. amr_rank_owns_block .or. ib_poses_kept) return
        moving_here = .false.
        ! A moving body must stay inside its block (an edge overlap would silently clip the forcing). Under dynamic regrid the
        ! expansion left margin max(amr_buf,4) and body + image-point stencil reach (2 coarse cells) must stay contained between
        ! regrids; on a static block only the body bbox must stay inside. Consecutive contained positions keep every sub-time
        ! interpolate contained (boxes are convex in the linearly-moving corners).
        if (any(patch_ib(1:num_ibs)%moving_ibm /= 0)) then
            do i = 1, num_ibs
                if (patch_ib(i)%moving_ibm == 0) cycle
                call s_amr_body_bbox(i, merge(2, 0, amr_regrid_int > 0), blo, bhi)
                if (.not. f_amr_boxes_overlap(blo, bhi, amr_slots(amr_cur)%region%lo, amr_slots(amr_cur)%region%hi)) cycle
                inside = all((blo >= amr_slots(amr_cur)%region%lo .and. bhi <= amr_slots(amr_cur)%region%hi) .or. .not. amr_dim)
                if (.not. inside) then
                    write (0, '(A,I0,A,3ES11.3,A,3ES11.3,A,6I6,A,6I6)') ' [amr] body ', i, ' at ', patch_ib(i)%x_centroid, &
                           & patch_ib(i)%y_centroid, patch_ib(i)%z_centroid, ' vel ', patch_ib(i)%vel(1:3), ' bbox(lo,hi) ', blo, &
                           & bhi, ' block(lo,hi) ', amr_slots(amr_cur)%region%lo, amr_slots(amr_cur)%region%hi
                    call s_mpi_abort('amr with moving ib: the body reached the fine-block boundary; ' &
                                     & // 'under dynamic regrid reduce amr_regrid_int or increase amr_buf, ' &
                                     & // 'for a static block enlarge it to contain the trajectory')
                end if
                moving_here = .true.
            end do
        end if
        ! the recompute rebuilds the whole slot for every body, so skip blocks with no moving body over them
        if (.not. moving_here) return
        call s_amr_swap_to_fine()
        call s_ibm_swap_to_fine(amr_cur, gps_on_device=.true.)
        call s_update_mib(num_ibs)
        if (ib_uncover_fill .or. ib_exchange) then
            call s_amr_block_cov_tables()
            loc_cur = amr_loc_of(amr_cur)
            call s_amr_br_load(loc_cur)
            call s_amr_br_stor(loc_cur, .true.)
            if (ib_uncover_fill) call s_fill_uncovered_cells(amr_cons_br, amr_stor_br, amr_scr_prim_blk, .false.)
            ! a subcycled substep books at the coarse step's rate, as its faces do
            if (ib_exchange) call s_add_swept_cells(amr_cons_br, amr_stor_br, f_ib_swept_weight(s, coefs), dt/ib_dt_frac, .true.)
            call s_amr_br_store(loc_cur)
            call s_amr_br_stor(loc_cur, .false.)
        end if
        call s_ibm_restore_from_fine(amr_cur)
        call s_amr_restore_coarse()

    end subroutine s_amr_update_mib_fine

    !> The cover boxes of the current block alone, in its own frame (amr_bat_n = 1), for the cell kernels of m_ibm
    impure subroutine s_amr_block_cov_tables()

        amr_bat_blk(1) = amr_cur
        call s_amr_bat_ib_tables()

    end subroutine s_amr_block_cov_tables

    !> ib_mass_relax on the owned blocks holding a body, as level 0 does after the step's fold: add each block's shell mass (release
    !! = F, before s_update_ib_temperatures) or take its share of the release (release = T, after s_conserve_ib_mass), then restrict
    !! so the covered cells hold the scaled fine data.
    impure subroutine s_amr_ib_mass(release, q_cons)

        logical, intent(in)                                   :: release
        type(scalar_field), dimension(amr_nst), intent(inout) :: q_cons
        integer                                               :: kk, nb, blk

        call s_amr_refresh_my_blocks()
        nb = amr_bat_n; amr_bat_n = 1
        do kk = 1, amr_n_my
            blk = amr_my_blk(kk)
            if (f_ibm_fine_gps(blk) == 0) cycle
            call s_amr_select_slot(blk)
            call s_amr_block_cov_tables()
            call s_amr_fine_enter()
            call s_ibm_swap_to_fine(blk, gps_on_device=.true.)
            if (release) then
                call s_conserve_ib_mass(amr_cons_br, .true.)
            else
                call s_ib_shell_mass(amr_cons_br, .true.)
            end if
            call s_ibm_restore_from_fine(blk)
            call s_amr_fine_leave()
        end do
        amr_bat_n = nb
        if (release) call s_amr_restrict_fold(q_cons)

    end subroutine s_amr_ib_mass

    !> Batched fine advance: owned fine blocks are advanced in batches of up to amr_bat_lim blocks of the same level and (padded)
    !! extent, stacked two ghost shells apart along the last active dimension, so one s_compute_rhs call and one RK kernel cover a
    !! batch. Blocks are independent, so grouping order is free. Members read the leader's coordinate arrays in the non-stacked
    !! dimensions (see s_amr_init_report).
    impure subroutine s_amr_fine_stage_advance_batched(s, coefs, bc_type, q_T_sf, pb_in, rhs_pb, mv_in, rhs_mv, t_step)

        integer, intent(in) :: s, t_step
        real(wp), intent(in) :: coefs(4)
        type(integer_field), dimension(1:num_dims,1:2), intent(in) :: bc_type
        type(scalar_field), intent(inout) :: q_T_sf
        real(stp), dimension(:,:,:,:,:), intent(inout) :: pb_in, mv_in
        real(wp), dimension(:,:,:,:,:), intent(inout) :: rhs_pb, rhs_mv
        integer :: i, g, ibm
        integer, allocatable :: my(:)
        logical, allocatable :: done(:)
        logical :: last_batch
        integer :: h_bat_blk_ibm  !< plain scalars for device routines (NVHPC -Minline)
        real(wp) :: h_coefs_1, h_coefs_2, h_coefs_3, h_coefs_4, h_merge_1_wp_dt_igr

        call s_amr_refresh_my_blocks()
        allocate (done(amr_n_my)); done = .false.
        my = amr_my_blk(1:amr_n_my)
        call s_amr_ibp_reserve(my)
        do i = 1, amr_n_my
            if (done(i)) cycle
            done(i) = .true.
            g = my(i)
            if (amr_adv_level > 0 .and. amr_block_level(g) /= amr_adv_level) cycle  ! subcycling: one level at a time
            call s_amr_form_batch(i, my, done)
            ! no fine block left undone: this batch's restore must push the coarse grid state (the coarse stage reads it)
            last_batch = .not. any(.not. done .and. (amr_adv_level == 0 .or. amr_block_level(my) == amr_adv_level))
            ! leader selected (swap, capture and RK read amr_cur / its extents); members' store columns
            call s_amr_select_slot(g)
            amr_bat_ext = [amr_slots(g)%m, amr_slots(g)%n, amr_slots(g)%p]
            call s_amr_bat_layout()
            do ibm = 1, amr_bat_n
                amr_bat_loc(ibm) = amr_loc_of(amr_bat_blk(ibm))
                amr_bat_mext(:,ibm) = [amr_slots(amr_bat_blk(ibm))%m, amr_slots(amr_bat_blk(ibm))%n, amr_slots(amr_bat_blk(ibm))%p]
            end do
            $:GPU_UPDATE(device='[amr_bat_loc, amr_bat_mext, amr_bat_off]')
            ! step-entry backup for the SSP-RK combination, per member
            if (s == 1) then
                do ibm = 1, amr_bat_n
                    h_bat_blk_ibm = amr_bat_blk(ibm)
                    call s_amr_copy_fine_fields(h_bat_blk_ibm)
                end do
            end if
            amr_in_fine_advance = .true.
            call s_phase_tic(PH_SWAP)
            call s_amr_swap_to_fine(widen=.true.)  ! the leader's grid, extended into the slab (amr_bat_n > 1)
            call s_phase_toc(PH_SWAP)
            call s_phase_tic(PH_RHS)
            call s_amr_br_load_batch(amr_bat_n)
            ! each member's fine markers at its slab offset, for the RHS body-cell zeroing and the IB face forces
            if (ib) then
                call s_ibm_load_fine_markers(amr_bat_n, amr_bat_blk(1:amr_bat_n), amr_bat_mext(:,1:amr_bat_n), amr_bat_sd, &
                                             & amr_bat_w)
                call s_amr_bat_ib_tables()
                call s_ib_flux_wall_slab(.true.)
            end if
            call s_compute_rhs(amr_cons_br, q_T_sf, amr_scr_prim, bc_type, amr_scr_rhs, amr_pb_br, amr_rhs_pb, amr_mv_br, &
                               & amr_rhs_mv, t_step, s)
            if (ib) call s_ib_flux_wall_slab(.false.)
            call s_phase_toc(PH_RHS)
            call s_phase_tic(PH_SWAP)
            call s_amr_restore_coarse(sync_device=last_batch)
            call s_phase_toc(PH_SWAP)
            amr_in_fine_advance = .false.
            call s_phase_tic(PH_RK)
            ! IGR folds dt into its RHS, so the update multiplies by 1 there
            h_coefs_1 = coefs(1)
            h_coefs_2 = coefs(2)
            h_coefs_3 = coefs(3)
            h_coefs_4 = coefs(4)
            h_merge_1_wp_dt_igr = merge(1._wp, dt, igr)
            call s_amr_fine_rk_update_batch(amr_bat_n, amr_scr_rhs, h_coefs_1, h_coefs_2, h_coefs_3, h_coefs_4, h_merge_1_wp_dt_igr)
            if (ib .or. f_stage_hooks_pre_ib_on_block() .or. f_stage_hooks_post_ib()) then
                call s_amr_batch_post_rk_hooks(s, coefs, pb_in, mv_in, q_T_sf)
            end if
            call s_phase_toc(PH_RK)
        end do
        amr_bat_n = 0
        deallocate (done)

    end subroutine s_amr_fine_stage_advance_batched

    !> Start a batch at leader my(i): add later same-level blocks that fit the leader's extent, wasting <= amr_bat_pad of the
    !! member's cells; marks members done.
    impure subroutine s_amr_form_batch(i, my, done)

        integer, intent(in)    :: i, my(:)
        logical, intent(inout) :: done(:)
        integer                :: j, g, h

        g = my(i)
        amr_bat_n = 1; amr_bat_blk(1) = g
        if (f_lag_fp(g)) return  ! a block carrying Lagrangian kernels advances alone (its frame locates them)
        ! a block resting on a domain face advances alone: the solver fills that face's ghosts at the frame's edge, not a member's
        if (f_amr_on_open_face(g)) return
        do j = i + 1, amr_n_my
            if (amr_bat_n == amr_bat_lim) exit
            h = my(j)
            if (done(j) .or. amr_block_level(h) /= amr_block_level(g) .or. f_lag_fp(h) .or. f_amr_on_open_face(h)) cycle
            ! padded membership: no larger than the leader in any dim, wasting <= amr_bat_pad of the member's cells
            if (amr_slots(h)%m > amr_slots(g)%m .or. amr_slots(h)%n > amr_slots(g)%n .or. amr_slots(h)%p > amr_slots(g)%p) cycle
            if (real((amr_slots(g)%m + 1)*(amr_slots(g)%n + 1)*(amr_slots(g)%p + 1) - (amr_slots(h)%m + 1)*(amr_slots(h)%n + 1) &
                & *(amr_slots(h)%p + 1), wp) > amr_bat_pad*real((amr_slots(h)%m + 1)*(amr_slots(h)%n + 1)*(amr_slots(h)%p + 1), &
                & wp)) cycle
            amr_bat_n = amr_bat_n + 1; amr_bat_blk(amr_bat_n) = h; done(j) = .true.
        end do

    end subroutine s_amr_form_batch

    logical function f_lag_fp(blk)

        integer, intent(in) :: blk

        f_lag_fp = .false.
        if (lag_amr_on) f_lag_fp = lag_fp_of(blk) > 0

    end function f_lag_fp

    !> For the IB face forces on this batch (s_accumulate_ib_face_fluxes): each member's origin relative to the leader's, and the
    !! boxes its level+1 children cover, in slab indices.
    impure subroutine s_amr_bat_ib_tables()

        integer :: ibm, kc, d, lead, blk, plo(3), phi(3)

        lead = amr_bat_blk(1)
        amr_cov_n = 0
        do ibm = 1, amr_bat_n
            blk = amr_bat_blk(ibm)
            amr_bat_xsh(:,ibm) = 0._wp
            amr_bat_xsh(1, ibm) = amr_slots(blk)%x_cb(-1) - amr_slots(lead)%x_cb(-1)
            if (n_glb > 0) amr_bat_xsh(2, ibm) = amr_slots(blk)%y_cb(-1) - amr_slots(lead)%y_cb(-1)
            if (p_glb > 0) amr_bat_xsh(3, ibm) = amr_slots(blk)%z_cb(-1) - amr_slots(lead)%z_cb(-1)
            if (amr_block_level(blk) >= amr_max_level) cycle
            do kc = 1, amr_num_blocks
                if (.not. f_amr_is_child(kc, blk)) cycle
                call s_amr_parent_foot(kc, blk, plo, phi)
                amr_cov_n = amr_cov_n + 1
                do d = 1, 3
                    amr_cov_box(d, amr_cov_n) = plo(d) + amr_bat_off(d, ibm)
                    amr_cov_box(d + 3, amr_cov_n) = phi(d) + amr_bat_off(d, ibm)
                end do
            end do
        end do
        $:GPU_UPDATE(device='[amr_bat_xsh, amr_cov_box]')

    end subroutine s_amr_bat_ib_tables

    !> Per-member post-RK hooks of the coarse stage (q_cons_ts(1), m_time_steppers).
    impure subroutine s_amr_batch_post_rk_hooks(s, coefs, pb_in, mv_in, q_T_sf)

        integer, intent(in)                            :: s
        real(wp), intent(in)                           :: coefs(4)
        real(stp), dimension(:,:,:,:,:), intent(inout) :: pb_in, mv_in
        type(scalar_field), intent(in)                 :: q_T_sf  !< the slab's temperatures from this stage's RHS
        integer                                        :: ibm, nb
        logical                                        :: pre, post, mtw

        ! the coarse stage's post-RK hooks (m_time_steppers) run here per member in its own frame, from the same lists
        ! (m_stage_hooks) around the same IB correction. Each reads only the member's cells, so member order is free.
        ! amr_bat_n = 1 while visiting members: s_amr_swap_to_fine would otherwise extend the grid into the slab, and the hooks
        ! need the member's extents.

        pre = f_stage_hooks_pre_ib_on_block(); post = f_stage_hooks_post_ib()
        mtw = bodyForces .and. mean_temp_wall > 0._wp
        nb = amr_bat_n; amr_bat_n = 1
        do ibm = 1, nb
            call s_amr_select_slot(amr_bat_blk(ibm))
            if (pre .and. amr_rank_owns_block) then
                ! same ldt as the coarse stage; the synthetic turbulence forcing reads the member's own primitive state, the
                ! mean_temp_wall source its temperatures
                if (mtw) then
                    call s_amr_bat_member_prim(ibm, amr_scr_prim, amr_scr_prim_blk, q_T_sf, amr_T_blk)
                else if (synthetic_turbulence) then
                    call s_amr_bat_member_prim(ibm, amr_scr_prim, amr_scr_prim_blk)
                end if
                call s_amr_fine_enter()
                ! the body forces zero the mean sources in the block's own solid cells
                if (ib .and. bodyForces) call s_ibm_load_fine_markers(1, [amr_cur], reshape([m, n, p], [3, 1]), 1, 0)
                if (mtw) then
                    call s_stage_hooks_pre_ib(amr_cons_br, amr_scr_prim_blk, amr_scr_rhs, coefs(3)*dt/coefs(4), .true., amr_T_blk)
                else if (synthetic_turbulence) then
                    call s_stage_hooks_pre_ib(amr_cons_br, amr_scr_prim_blk, amr_scr_rhs, coefs(3)*dt/coefs(4), .true.)
                else
                    call s_stage_hooks_pre_ib(amr_cons_br, amr_scr_prim, amr_scr_rhs, coefs(3)*dt/coefs(4), .true.)
                end if
                call s_amr_fine_leave()
            end if
            if (ib) then
                ! a moving body's block: the correction and the clamps after it follow the bodies' move (s_amr_fine_stage_ib)
                if (f_amr_ib_waits(amr_bat_blk(ibm))) then
                    call s_amr_ibp_save(ibm)
                    cycle
                end if
                if (ib_wall_col) then
                    call s_amr_bat_member_prim(ibm, amr_scr_prim, amr_scr_prim_blk, q_T_sf, amr_T_blk)
                else
                    call s_amr_bat_member_prim(ibm, amr_scr_prim, amr_scr_prim_blk)
                end if
                call s_amr_ib_correct_fine(amr_scr_prim_blk, pb_in, mv_in, s)
            end if
            if (post .and. amr_rank_owns_block) call s_amr_fine_hooks_post_ib()
        end do
        amr_bat_n = nb

    end subroutine s_amr_batch_post_rk_hooks

    !> Whether block blk's IB correction waits for the bodies to move: it holds ghost points, or a moving body (one coarse cell
    !! beyond the margin s_amr_update_mib_fine keeps it inside, for this stage's displacement) overlaps it.
    impure logical function f_amr_ib_waits(blk) result(waits)

        integer, intent(in) :: blk
        integer             :: i, blo(3), bhi(3)

        waits = .false.
        if (.not. (ib .and. moving_immersed_boundary_flag)) return
        if (amr_block_owner(blk) /= proc_rank) return
        waits = f_ibm_fine_gps(blk) > 0
        do i = 1, num_ibs
            if (waits) return
            if (patch_ib(i)%moving_ibm == 0) cycle
            call s_amr_body_bbox(i, merge(2, 0, amr_regrid_int > 0) + 1, blo, bhi)
            waits = f_amr_boxes_overlap(blo, bhi, amr_slots(blk)%region%lo, amr_slots(blk)%region%hi)
        end do

    end function f_amr_ib_waits

    !> Size amr_ibp for the owned blocks my(:) that wait (their columns need not survive a stage) and start the stage's list.
    impure subroutine s_amr_ibp_reserve(my)

        integer, intent(in) :: my(:)
        integer             :: i, nw

        amr_ibp_n = 0
        if (.not. (ib .and. moving_immersed_boundary_flag)) return
        nw = 0
        do i = 1, size(my)
            if (f_amr_ib_waits(my(i))) nw = nw + 1
        end do
        if (allocated(amr_ibp)) then
            if (size(amr_ibp, 5) >= nw) return
            @:DEALLOCATE(amr_ibp)
            deallocate (amr_ibp_blk)
        end if
        if (nw == 0) return
        @:ALLOCATE(amr_ibp(mbuf_lo(1):mbuf_hi(1), mbuf_lo(2):mbuf_hi(2), mbuf_lo(3):mbuf_hi(3), 1:sys_size, 1:nw))
        allocate (amr_ibp_blk(nw))

    end subroutine s_amr_ibp_reserve

    !> Keep batch member ibm's primitive state from the RHS pass (amr_scr_prim, at its slab offset) in the next amr_ibp column.
    impure subroutine s_amr_ibp_save(ibm)

        integer, intent(in) :: ibm
        integer             :: i, j, k, l, h, q, o1, o2, o3, b1l, b1h, b2l, b2h, b3l, b3h

        h = amr_bat_blk(ibm)
        amr_ibp_n = amr_ibp_n + 1; q = amr_ibp_n
        amr_ibp_blk(q) = h
        o1 = amr_bat_off(1, ibm); o2 = amr_bat_off(2, ibm); o3 = amr_bat_off(3, ibm)
        b1l = amr_slots(h)%idwbuff(1)%beg; b1h = amr_slots(h)%idwbuff(1)%end
        b2l = amr_slots(h)%idwbuff(2)%beg; b2h = amr_slots(h)%idwbuff(2)%end
        b3l = amr_slots(h)%idwbuff(3)%beg; b3h = amr_slots(h)%idwbuff(3)%end
        $:GPU_PARALLEL_LOOP(collapse=4, copyin='[q, o1, o2, o3, b1l, b1h, b2l, b2h, b3l, b3h]')
        do i = 1, sys_size
            do l = b3l, b3h
                do k = b2l, b2h
                    do j = b1l, b1h
                        amr_ibp(j, k, l, i, q) = amr_scr_prim(i)%sf(j + o1, k + o2, l + o3)
                    end do
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_amr_ibp_save

    !> After the bodies have moved on the stage's complete force: the IB rebuild, the correction and the clamps after it, on each
    !! block s_amr_batch_post_rk_hooks left waiting, from its saved primitive state.
    impure subroutine s_amr_fine_stage_ib(s, coefs, pb_in, mv_in)

        integer, intent(in)                            :: s
        real(wp), intent(in)                           :: coefs(:,:)  !< the rk_coef table
        real(stp), dimension(:,:,:,:,:), intent(inout) :: pb_in, mv_in
        integer                                        :: i, j, k, l, h, q, b1l, b1h, b2l, b2h, b3l, b3h
        logical                                        :: post

        if (amr_ibp_n == 0) return
        post = f_stage_hooks_post_ib()
        amr_bat_n = 1  ! as s_amr_batch_post_rk_hooks: each block in its own frame
        do q = 1, amr_ibp_n
            h = amr_ibp_blk(q)
            call s_amr_select_slot(h)
            b1l = amr_slots(h)%idwbuff(1)%beg; b1h = amr_slots(h)%idwbuff(1)%end
            b2l = amr_slots(h)%idwbuff(2)%beg; b2h = amr_slots(h)%idwbuff(2)%end
            b3l = amr_slots(h)%idwbuff(3)%beg; b3h = amr_slots(h)%idwbuff(3)%end
            $:GPU_PARALLEL_LOOP(collapse=4, copyin='[q, b1l, b1h, b2l, b2h, b3l, b3h]')
            do i = 1, sys_size
                do l = b3l, b3h
                    do k = b2l, b2h
                        do j = b1l, b1h
                            amr_scr_prim_blk(i)%sf(j, k, l) = amr_ibp(j, k, l, i, q)
                        end do
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
            call s_amr_update_mib_fine(s, coefs)
            call s_amr_ib_correct_fine(amr_scr_prim_blk, pb_in, mv_in, s)
            if (post) call s_amr_fine_hooks_post_ib()
        end do
        amr_bat_n = 0
        amr_ibp_n = 0
        call s_amr_select_slot(1)  ! the next stage's coarse RHS captures creg into slot 1

    end subroutine s_amr_fine_stage_ib

    !> Subcycling: keep the bodies' step-end pose (the coarse step has moved them) for s_amr_ib_pose.
    impure subroutine s_amr_ib_pose_begin(t_step)

        integer, intent(in) :: t_step

        if (.not. (ib .and. moving_immersed_boundary_flag)) return
        ib_end = patch_ib(1:num_ibs)
        ib_t_step = t_step; ib_dt0 = dt
        call s_ib_check_poses_kept(.false.)

    end subroutine s_amr_ib_pose_begin

    !> Subcycling: set each moving body to its pose at the fraction th of the coarse step: its kinematics at that time, else the
    !! linear blend of the step-start (step_*) and step-end poses; th = 1 is the end pose.
    impure subroutine s_amr_ib_pose(th)

        real(wp), intent(in) :: th
        integer              :: i

        if (.not. (ib .and. moving_immersed_boundary_flag)) return
        do i = 1, num_ibs
            if (patch_ib(i)%moving_ibm == 0) cycle
            if (th >= 1._wp) then
                patch_ib(i) = ib_end(i)
            else if (patch_ib(i)%kin_model > 0) then
                call s_prescribed_kinematics(i, f_step_time(th, ib_t_step, ib_dt0))
            else
                patch_ib(i)%x_centroid = (1._wp - th)*patch_ib(i)%step_x_centroid + th*ib_end(i)%x_centroid
                patch_ib(i)%y_centroid = (1._wp - th)*patch_ib(i)%step_y_centroid + th*ib_end(i)%y_centroid
                patch_ib(i)%z_centroid = (1._wp - th)*patch_ib(i)%step_z_centroid + th*ib_end(i)%z_centroid
                patch_ib(i)%angles = (1._wp - th)*patch_ib(i)%step_angles + th*ib_end(i)%angles
                patch_ib(i)%vel = (1._wp - th)*patch_ib(i)%step_vel + th*ib_end(i)%vel
                patch_ib(i)%angular_vel = (1._wp - th)*patch_ib(i)%step_angular_vel + th*ib_end(i)%angular_vel
            end if
        end do
        $:GPU_UPDATE(device='[patch_ib(1:num_ibs)]')
        call s_update_ib_rotation_matrices(num_ibs)
        $:GPU_UPDATE(host='[patch_ib(1:num_ibs)]')

    end subroutine s_amr_ib_pose

    !> The batch's slab layout: members stacked along the last active dim, stride amr_bat_w.
    impure subroutine s_amr_bat_layout()

        integer :: ibm

        amr_bat_sd = num_dims
        amr_bat_w = amr_bat_ext(amr_bat_sd) + 2*buff_size + 1
        do ibm = 1, amr_bat_n
            amr_bat_off(:,ibm) = 0
            amr_bat_off(amr_bat_sd, ibm) = (ibm - 1)*amr_bat_w
        end do

    end subroutine s_amr_bat_layout

end module m_amr_advance
