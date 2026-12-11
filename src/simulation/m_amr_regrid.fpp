!>
!!@file
!!@brief Contains module m_amr_regrid

#:include 'macros.fpp'

!> @brief Dynamic regrid for the AMR level set: density-gradient tagging, clustering (m_amr_cluster), box shaping, hierarchical
!! child nesting (m_amr_nest), and slot rebuild with cross-rank fine-state migration.
module m_amr_regrid

#ifdef MFC_MPI
    use mpi
#endif

    use m_derived_types
    use m_global_parameters
    use m_amr_cyl, only: amr_axis_bc, amr_cyl3
    use m_constants, only: mapCells
    use m_mpi_proxy, only: s_mpi_abort
    use m_mpi_common, only: s_mpi_allreduce_min, s_mpi_allreduce_max
    use m_amr_wave
    use m_amr_state, only: amr_band_migrate, s_amr_lag_bbox_local, lag_amr_on, amr_mig_sq, amr_mig_rq, s_amr_size_int, &
        & f_amr_level_pad, amr_dom_bc
    use m_phase_timing
    use m_amr_cluster, only: s_amr_cluster
    use m_amr_nest, only: s_amr_regrid_nest_children, f_amr_boxes_compatible, f_amr_nested, s_amr_tag_base
    use m_amr, only: amr_slots, amr_cons_st, amr_stor_st, amr_loc_of, amr_slot_live, amr_my_blk, amr_n_my, &
        & s_amr_refresh_my_blocks, amr_maxc_fit, amr_seam_pairs_dirty, amr_mesh_epoch, amr_cpat_mar, s_amr_alloc_slot, &
        & s_amr_free_slot, s_amr_reduce_xchg_flag, s_amr_reconcile_slots, s_amr_assign_block_owners, &
        & s_amr_exchange_coarse_cons_halo, s_amr_phys_to_cells, s_amr_body_bbox, s_amr_expand_box_over_bodies, s_amr_tile_box, &
        & f_amr_rank_tile, f_amr_seam_dim, f_amr_boxes_overlap, s_set_amr_fine_geometry, s_interpolate_coarse_to_fine, &
        & s_amr_setup_ib, s_amr_l1_fill_exchange, s_amr_l1_fill_consume, s_amr_parent_fill_exchange, s_amr_parent_fill_consume, &
        & s_amr_fill_wave_done, amr_fw_dev, amr_nest_seam, s_amr_refresh_lists
    use m_amr_stage, only: s_amr_fill_levels, s_amr_acoustic_rows

    implicit none

    private
    public :: s_amr_regrid, s_amr_check_seam_topology

    !> Padded global coarse-index bbox of the Lagrangian bubble cloud; blocks and regrid boxes stay clear of it
    integer :: lag_supp_lo(3), lag_supp_hi(3)
    logical :: lag_supp_on = .false.
    !> amr_mig_win(:,old block) = payload start in amr_mig_rq, fine window lo(3), hi(3) (start 0 = none)
    integer, allocatable :: amr_mig_win(:,:)

contains

    !> Abort on same-level seam topologies no halo reconciles: partial-transverse face adjacency or box intersection (both arise
    !! only from IB body-bbox expansion). Each rank tests its own blocks against all blocks.
    impure subroutine s_amr_check_seam_topology()

        integer :: ix, xb, yb, d, t
        logical :: adj, tover

        call s_amr_refresh_my_blocks()
        do ix = 1, amr_n_my
            xb = amr_my_blk(ix)
            do yb = 1, amr_num_blocks
                if (xb == yb) cycle
                if (amr_block_level(xb) /= amr_block_level(yb)) cycle
                if (f_amr_boxes_overlap(amr_region_lo_all(:,xb), amr_region_hi_all(:,xb), amr_region_lo_all(:,yb), &
                    & amr_region_hi_all(:,yb))) then
                    write (0, '(A,6I6,A,6I6)') ' [amr] intersecting blocks (lo,hi): ', amr_region_lo_all(:,xb), &
                           & amr_region_hi_all(:,xb), ' |', amr_region_lo_all(:,yb), amr_region_hi_all(:,yb)
                    call s_mpi_abort("AMR: two same-level blocks INTERSECT (the child IB body-bbox expansion route can " &
                                     & // "produce this - it has no overlap-merge pass): the overlapping cells would be " &
                                     & // "restricted and refluxed twice, silently breaking conservation. Adjust the body/" &
                                     & // "regrid inputs so body-expanded child boxes merge or separate.")
                end if
                do d = 1, num_dims
                    adj = amr_region_lo_all(d, yb) == amr_region_hi_all(d, xb) + 1
                    if (.not. adj) cycle
                    tover = .true.
                    do t = 1, num_dims
                        if (t /= d) tover = tover .and. amr_region_lo_all(t, xb) <= amr_region_hi_all(t, &
                            & yb) .and. amr_region_lo_all(t, yb) <= amr_region_hi_all(t, xb)
                    end do
                    if (tover .and. f_amr_seam_dim(xb, yb) == 0) then
                        write (0, '(A,6I6,A,6I6)') ' [amr] touching blocks (lo,hi): ', amr_region_lo_all(:,xb), &
                               & amr_region_hi_all(:,xb), ' |', amr_region_lo_all(:,yb), amr_region_hi_all(:,yb)
                        call s_mpi_abort("AMR: two same-level blocks touch with PARTIAL transverse overlap (IB body-bbox " &
                                         & // "expansion can produce this): the fine-fine seam halo only reconciles exact-match " &
                                         & // "faces, so the shared-face flux would silently leak. Adjust amr_block/regrid inputs " // "so body-expanded boxes merge or separate.")
                    end if
                end do
            end do
        end do

    end subroutine s_amr_check_seam_topology

    !> Abort if a box exceeds its level's slot cap, amr_maxc_fit/amr_ref_ratio**(lev-1) coarse cells (it would overrun the fine
    !! coord arrays); floor of 1 as in s_amr_tile_box.
    impure subroutine s_amr_check_box_caps(boxes, nboxes, box_level)

        type(t_box), intent(in) :: boxes(:)
        integer, intent(in)     :: nboxes, box_level(:)
        integer                 :: k, d, lev, cap, span

        do k = 1, nboxes
            lev = box_level(k)
            do d = 1, num_dims
                cap = max(amr_maxc_fit(d)/amr_ref_ratio**(lev - 1), 1)
                span = boxes(k)%hi(d) - boxes(k)%lo(d) + 1
                if (span > cap) then
                    if (proc_rank == 0) print '(A,I0,A,I0,A,I0,A,I0)', ' [amr] box cap violated: level ', lev, ' dim ', d, &
                        & ' span ', span, ' > cap ', cap
                    call s_mpi_abort("AMR regrid: a fine box exceeds the slot cap for its level (span and cap printed above). " &
                                     & // "The fine coord arrays are sized to amr_ref_ratio*amr_maxc_fit, so this would write " &
                                     & // "past x_cb and corrupt the heap. A box emitter did not route through s_amr_tile_box.")
                end if
            end do
        end do

    end subroutine s_amr_check_box_caps

    !> Abort if two same-level boxes overlap (the overlap carry-forward and exchange plans assume disjointness). All levels share
    !! the coarse index space.
    impure subroutine s_amr_check_box_disjoint(boxes, nboxes, box_level)

        type(t_box), intent(in) :: boxes(:)
        integer, intent(in)     :: nboxes, box_level(:)
        integer, allocatable    :: lo(:,:), hi(:,:), pa(:), pb(:)
        integer                 :: k, q, npr

        allocate (lo(3, nboxes), hi(3, nboxes))
        do k = 1, nboxes
            lo(:,k) = boxes(k)%lo; hi(:,k) = boxes(k)%hi
        end do
        call s_amr_near_pairs(lo, hi, lo, hi, 0, .true., pa, pb, npr)
        do q = 1, npr
            if (box_level(pa(q)) < 1 .or. box_level(pa(q)) /= box_level(pb(q))) cycle
            if (proc_rank == 0) print '(A,I0,A,I0,A,I0)', ' [amr] same-level box overlap: level ', box_level(pa(q)), ' boxes ', &
                & pb(q), ' and ', pa(q)
            call s_mpi_abort("AMR regrid: two same-level boxes overlap (indices printed above). The overlap " &
                             & // "carry-forward and the exchange plans both assume same-level disjointness.")
        end do

    end subroutine s_amr_check_box_disjoint

    !> Pairs (pa(q) in set a, pb(q) in set b) whose boxes come within g cells in every active dimension (max lo - min hi <= g; g = 0
    !! is overlap), found by binning b by lo on a grid at least as wide as the largest extent + g: O(boxes) for any layout. same: a
    !! and b are one set, each unordered pair once with pb < pa.
    impure subroutine s_amr_near_pairs(alo, ahi, blo, bhi, g, same, pa, pb, npr)

        integer, intent(in)               :: alo(:,:), ahi(:,:), blo(:,:), bhi(:,:), g
        logical, intent(in)               :: same
        integer, allocatable, intent(out) :: pa(:), pb(:)
        integer, intent(out)              :: npr
        integer, allocatable              :: head(:), nxt(:)
        integer                           :: na, nb, k, kk, w, nbin(3), b(3), lo3(3), hi3(3), bx, by, bz

        na = size(alo, 2); nb = size(blo, 2); npr = 0
        allocate (pa(max(na, 1)), pb(max(na, 1)))
        if (na == 0 .or. nb == 0) return
        w = 1; lo3 = huge(0); hi3 = -huge(0)
        do k = 1, na
            w = max(w, maxval(ahi(:,k) - alo(:,k) + 1)); lo3 = min(lo3, alo(:,k)); hi3 = max(hi3, alo(:,k))
        end do
        do k = 1, nb
            w = max(w, maxval(bhi(:,k) - blo(:,k) + 1)); lo3 = min(lo3, blo(:,k)); hi3 = max(hi3, blo(:,k))
        end do
        w = w + max(g, 0)
        nbin = merge((hi3 - lo3)/w + 1, 1, amr_dim)
        do while (product(int(nbin, 8)) > 8_8*(na + nb) + 64)  ! sparse sets: coarser bins keep the table O(boxes)
            w = 2*w; nbin = merge((hi3 - lo3)/w + 1, 1, amr_dim)
        end do
        allocate (head(product(nbin)), nxt(nb)); head = 0
        if (.not. same) then
            do k = 1, nb
                call s_bin_insert(k)
            end do
        end if
        do k = 1, na
            b = merge((alo(:,k) - lo3)/w, 0, amr_dim)
            do bz = max(b(3) - 1, 0), min(b(3) + 1, nbin(3) - 1)
                do by = max(b(2) - 1, 0), min(b(2) + 1, nbin(2) - 1)
                    do bx = max(b(1) - 1, 0), min(b(1) + 1, nbin(1) - 1)
                        kk = head(1 + bx + nbin(1)*(by + nbin(2)*bz))
                        do while (kk /= 0)
                            if (all(.not. amr_dim .or. max(alo(:,k), blo(:,kk)) - min(ahi(:,k), bhi(:,kk)) <= g)) then
                                npr = npr + 1
                                call s_amr_size_int(pa, npr); call s_amr_size_int(pb, npr)
                                pa(npr) = k; pb(npr) = kk
                            end if
                            kk = nxt(kk)
                        end do
                    end do
                end do
            end do
            if (same) call s_bin_insert(k)
        end do

    contains

        subroutine s_bin_insert(kb)

            integer, intent(in) :: kb
            integer             :: c(3), ib

            c = merge((blo(:,kb) - lo3)/w, 0, amr_dim); ib = 1 + c(1) + nbin(1)*(c(2) + nbin(2)*c(3))
            nxt(kb) = head(ib); head(ib) = kb

        end subroutine s_bin_insert

    end subroutine s_amr_near_pairs

    !> Collectively recompute the global bubble- or particle-cloud exclusion bbox, padded by pad_cells; lag_supp_on = false when no
    !! rank holds one.
    impure subroutine s_amr_compute_lag_supp(pad_cells)

        integer, intent(in)    :: pad_cells
        real(wp), dimension(3) :: pmin_loc, pmax_loc, pmin_glb, pmax_glb
        integer                :: d

        call s_amr_lag_bbox_local(pmin_loc, pmax_loc)
        do d = 1, 3
            call s_mpi_allreduce_min(pmin_loc(d), pmin_glb(d))
            call s_mpi_allreduce_max(pmax_loc(d), pmax_glb(d))
        end do
        lag_supp_on = pmin_glb(1) <= pmax_glb(1)
        if (.not. lag_supp_on) return
        call s_amr_phys_to_cells(pmin_glb, pmax_glb, pad_cells, lag_supp_lo, lag_supp_hi)

    end subroutine s_amr_compute_lag_supp

    !> True iff global level-0 cell (gi, gj, gk) lies inside the Lagrangian-cloud exclusion bbox.
    pure logical function f_in_lag_support(gi, gj, gk) result(insup)

        integer, intent(in) :: gi, gj, gk

        insup = .false.
        if (.not. lag_supp_on) return
        insup = gi >= lag_supp_lo(1) .and. gi <= lag_supp_hi(1) .and. (n_glb == 0 .or. (gj >= lag_supp_lo(2) &
                                  & .and. gj <= lag_supp_hi(2))) .and. (p_glb == 0 .or. (gk >= lag_supp_lo(3) &
                                  & .and. gk <= lag_supp_hi(3)))

    end function f_in_lag_support

    !> Clip a box (global indices) clear of one support bbox along the axis/side keeping the most extent (ties: lower axis, begin
    !! side); may empty it.
    pure subroutine s_amr_clip_box_from_supp(lo, hi, slo, shi)

        integer, intent(inout) :: lo(3), hi(3)
        integer, intent(in)    :: slo(3), shi(3)
        integer                :: d, best_d, best_side, best_ext, ext_l, ext_r

        if (hi(1) < lo(1) .or. hi(2) < lo(2) .or. hi(3) < lo(3)) return
        if (.not. f_amr_boxes_overlap(lo, hi, slo, shi)) return
        best_d = 1; best_side = 1; best_ext = -1
        do d = 1, num_dims
            ext_l = slo(d) - lo(d)
            ext_r = hi(d) - shi(d)
            if (ext_l > best_ext) then; best_ext = ext_l; best_d = d; best_side = 1; end if
            if (ext_r > best_ext) then; best_ext = ext_r; best_d = d; best_side = 2; end if
        end do
        if (best_side == 1) then
            hi(best_d) = slo(best_d) - 1
        else
            lo(best_d) = shi(best_d) + 1
        end if

    end subroutine s_amr_clip_box_from_supp

    !> Clip a box clear of the bubble-cloud support.
    impure subroutine s_amr_clip_box_clear(lo, hi)

        integer, intent(inout) :: lo(3), hi(3)

        if (euler_lagrange .and. lag_supp_on) call s_amr_clip_box_from_supp(lo, hi, lag_supp_lo, lag_supp_hi)

    end subroutine s_amr_clip_box_clear

    !> This rank's tagged cells as global level-0 coordinates; rank interiors are disjoint, so a SUM reduction counts each cell
    !! once.
    impure subroutine s_amr_local_tags(tag_grid, sidx, tags, ntag)

        logical, intent(in)               :: tag_grid(0:,0:,0:)
        integer, intent(in)               :: sidx(3)
        integer, allocatable, intent(out) :: tags(:,:)
        integer, intent(out)              :: ntag
        integer                           :: ci, cj, ck

        ntag = 0
        do ck = 0, p; do cj = 0, n; do ci = 0, m
            if (tag_grid(ci, cj, ck)) ntag = ntag + 1
        end do; end do; end do
        allocate (tags(3, max(ntag, 1)))
        ntag = 0
        do ck = 0, p; do cj = 0, n; do ci = 0, m
            if (tag_grid(ci, cj, ck)) then
                ntag = ntag + 1
                tags(1, ntag) = ci + sidx(1)
                tags(2, ntag) = 0
                tags(3, ntag) = 0
                if (n_glb > 0) tags(2, ntag) = cj + sidx(2)
                if (p_glb > 0) tags(3, ntag) = ck + sidx(3)
            end if
        end do; end do; end do

    end subroutine s_amr_local_tags

    !> Regrid: tag by density gradient, cluster, shape, nest and rebuild the slots, carrying old data into the overlaps. Called
    !! between steps; no-op if nothing is tagged or the box set is unchanged.
    impure subroutine s_amr_regrid(q_cons_base)

        type(scalar_field), dimension(amr_nst), intent(inout) :: q_cons_base
        logical, allocatable                                  :: tag_grid(:,:,:)
        type(t_box), allocatable                              :: boxes(:)
        integer                                               :: sidx(3), nboxes
        integer                                               :: old_np
        ! heap: O(global boxes) arrays overflow the default stack
        integer, allocatable :: box_level(:)
        integer, allocatable :: old_ilo(:,:), old_ext(:,:)
        integer, allocatable :: old_level(:)
        logical, allocatable :: old_owns(:)
        logical              :: same

        allocate (box_level(amr_max_blocks), old_ilo(3, amr_max_blocks), old_ext(3, amr_max_blocks), old_level(amr_max_blocks), &
                  & old_owns(amr_max_blocks))

        ! valid coarse ghosts at rank boundaries: the tag sweep and rebuild prolongation read across them

        call s_phase_tic(PH_RG_HALO)
        call s_amr_exchange_coarse_cons_halo(q_cons_base)
        call s_phase_toc(PH_RG_HALO)

        ! cloud pad: smearing (mapCells) + stencil (2) + drift (amr_buf); a cloud under blocks (lag_amr_on) needs no exclusion
        if (euler_lagrange .and. .not. lag_amr_on) call s_amr_compute_lag_supp(mapCells + 2 + amr_buf)

        call s_phase_tic(PH_RG_TAG)
        call s_amr_regrid_tag_cells(q_cons_base, tag_grid, sidx)
        call s_phase_toc(PH_RG_TAG)
        call s_phase_tic(PH_RG_CLUS)
        call s_amr_regrid_cluster_tags(tag_grid, sidx, boxes, nboxes)
        call s_phase_toc(PH_RG_CLUS)
        if (nboxes == 0) call s_amr_regrid_dormant_seed(boxes, nboxes)  ! nothing tagged: retract to one small block
        call s_phase_tic(PH_RG_SHP)
        call s_amr_regrid_shape_boxes(boxes, nboxes)
        call s_phase_toc(PH_RG_SHP)
        if (nboxes == 0) return  ! every box was confined to the domain margin; keep the current blocks
        call s_phase_tic(PH_RG_CHK)
        call s_amr_regrid_nest_children(boxes, nboxes, box_level)
        if (amr_snap > 0) call s_amr_regrid_snap_boxes(boxes, nboxes, box_level)
        call s_amr_check_box_caps(boxes, nboxes, box_level)  ! invariant: no box may exceed its level's slot cap
        call s_amr_check_box_disjoint(boxes, nboxes, box_level)  ! invariant: same-level boxes are pairwise disjoint
        call s_amr_report_coverage(boxes, nboxes, box_level)
        call s_amr_regrid_boxes_unchanged(boxes, nboxes, box_level, same)
        call s_phase_toc(PH_RG_CHK)
        if (same) return  ! identical box set and levels: keep the live slots
        call s_amr_regrid_stash_migrate(boxes, nboxes, box_level, old_np, old_ilo, old_ext, old_level, old_owns)
        call s_amr_regrid_rebuild_slots(q_cons_base, boxes, nboxes, old_np, old_ilo, old_ext, old_level)
        if (acoustic_source) call s_amr_acoustic_rows()

    end subroutine s_amr_regrid

    !> Print the share of the base domain covered by each level's boxes (rank 0, rank_time_wrt).
    impure subroutine s_amr_report_coverage(boxes, nboxes, box_level)

        type(t_box), intent(in) :: boxes(:)
        integer, intent(in)     :: nboxes, box_level(:)
        real(wp)                :: cover(1:max(amr_max_level, 1)), base
        integer                 :: k

        if (.not. rank_time_wrt .or. proc_rank /= 0) return
        cover = 0._wp
        do k = 1, nboxes
            cover(box_level(k)) = cover(box_level(k)) + real(product(merge(boxes(k)%hi - boxes(k)%lo + 1, 1, amr_dim)), wp)
        end do
        base = real(m_glb + 1, wp)*real(n_glb + 1, wp)*real(max(p_glb + 1, 1), wp)
        print '(A,I0,A,*(F8.4))', ' [amr-cov] boxes ', nboxes, '  level coverage (share of domain) ', cover/base

    end subroutine s_amr_report_coverage

    !> Regrid phase 1: density-gradient tag field, skipping the global boundary cells; tags over the bubble-cloud support are
    !! suppressed. sidx = this rank's global start offsets.
    impure subroutine s_amr_regrid_tag_cells(q_cons_base, tag_grid, sidx)

        type(scalar_field), dimension(sys_size), intent(in) :: q_cons_base
        logical, allocatable, intent(inout)                 :: tag_grid(:,:,:)
        integer, intent(out)                                :: sidx(3)
        integer                                             :: tg_lo(3), tg_hi(3), ci, cj, ck

        sidx = amr_sidx
        tg_lo = merge(merge(1, 0, sidx == 0), 0, amr_dim)
        tg_hi = merge(merge(amr_ext - 1, amr_ext, sidx + amr_ext == [m_glb, n_glb, p_glb]), 0, amr_dim)
        call s_amr_tag_base(q_cons_base, tg_lo, tg_hi, tag_grid)
        ! 3D cylindrical: blocks span the whole azimuth, so a column tagged at any theta is tagged, once (at theta row 0);
        ! s_amr_regrid_shape_boxes widens the boxes to the azimuth
        if (amr_cyl3) then
            do cj = tg_lo(2), tg_hi(2)
                do ci = tg_lo(1), tg_hi(1)
                    tag_grid(ci, cj, 0) = any(tag_grid(ci, cj,tg_lo(3):tg_hi(3)))
                    tag_grid(ci, cj,1:) = .false.
                end do
            end do
        end if
        ! a cloud kept off the blocks (not lag_amr_on) stays coarse: lag_supp_on is set only then
        if (.not. euler_lagrange) return
        do ck = tg_lo(3), tg_hi(3)
            do cj = tg_lo(2), tg_hi(2)
                do ci = tg_lo(1), tg_hi(1)
                    if (.not. tag_grid(ci, cj, ck)) cycle
                    if (f_in_lag_support(ci + sidx(1), cj + sidx(2), ck + sidx(3))) tag_grid(ci, cj, ck) = .false.
                end do
            end do
        end do

    end subroutine s_amr_regrid_tag_cells

    !> Regrid phase 2: cluster this rank's tags (rank-invariant, via signature reductions) into separated boxes; nboxes = 0 if
    !! nothing is tagged.
    impure subroutine s_amr_regrid_cluster_tags(tag_grid, sidx, boxes, nboxes)

        logical, allocatable, intent(inout)   :: tag_grid(:,:,:)
        integer, intent(in)                   :: sidx(3)
        type(t_box), allocatable, intent(out) :: boxes(:)
        integer, intent(out)                  :: nboxes
        integer, allocatable                  :: tags(:,:)
        integer                               :: ntag

        call s_amr_local_tags(tag_grid, sidx, tags, ntag)
        deallocate (tag_grid)
        call s_amr_cluster(tags, ntag, boxes, nboxes, .true., f_amr_level_pad(1))
        deallocate (tags)

    end subroutine s_amr_regrid_cluster_tags

    !> One coarse cell at the domain center, which shaping pads into the dormant block that replaces the hierarchy.
    impure subroutine s_amr_regrid_dormant_seed(boxes, nboxes)

        type(t_box), allocatable, intent(inout) :: boxes(:)
        integer, intent(out)                    :: nboxes

        if (allocated(boxes)) deallocate (boxes)
        allocate (boxes(1))
        boxes(1)%lo = merge([m_glb, n_glb, p_glb]/2, 0, amr_dim)
        boxes(1)%hi = boxes(1)%lo
        nboxes = 1

    end subroutine s_amr_regrid_dormant_seed

    !> Hysteresis (amr_snap > 0): a box within amr_snap cells per face of a live same-level block takes that block's box (the lowest
    !! such block). All-or-none: the snapped set must stay disjoint, compatible and properly nested (f_amr_nested), else the fresh
    !! boxes stand. Candidates come from s_amr_near_pairs, so the cost is O(boxes), not boxes times blocks.
    impure subroutine s_amr_regrid_snap_boxes(boxes, nboxes, box_level)

        type(t_box), intent(inout) :: boxes(:)
        integer, intent(in)        :: nboxes, box_level(:)
        type(t_box), allocatable   :: snapped(:)
        integer, allocatable       :: lo(:,:), hi(:,:), pick(:), pa(:), pb(:)
        integer                    :: k, ks, q, npr, nsnap
        logical                    :: ok

        allocate (lo(3, nboxes), hi(3, nboxes), pick(nboxes))
        do k = 1, nboxes
            lo(:,k) = boxes(k)%lo; hi(:,k) = boxes(k)%hi
        end do
        pick = huge(0)
        call s_amr_near_pairs(lo, hi, amr_region_lo_all(:,1:amr_num_blocks), amr_region_hi_all(:,1:amr_num_blocks), amr_snap, &
                              & .false., pa, pb, npr)
        do q = 1, npr
            k = pa(q); ks = pb(q)
            if (ks >= pick(k) .or. amr_block_level(ks) /= box_level(k)) cycle
            if (any(abs(amr_region_lo_all(:,ks) - lo(:,k)) > amr_snap) .or. any(abs(amr_region_hi_all(:,ks) - hi(:, &
                & k)) > amr_snap)) cycle
            ! with IB the old block must contain the fresh box (a lagging body margin would be lost)
            if (ib .and. .not. (all(amr_region_lo_all(:,ks) <= lo(:,k)) .and. all(amr_region_hi_all(:,ks) >= hi(:,k)))) cycle
            pick(k) = ks
        end do
        nsnap = 0
        do k = 1, nboxes
            if (pick(k) == huge(0)) cycle
            if (any(amr_region_lo_all(:,pick(k)) /= lo(:,k)) .or. any(amr_region_hi_all(:,pick(k)) /= hi(:,k))) nsnap = nsnap + 1
            lo(:,k) = amr_region_lo_all(:,pick(k)); hi(:,k) = amr_region_hi_all(:,pick(k))
        end do
        ok = nsnap > 0
        if (ok) then  ! incompatible pairs (overlap, or a 0/1-cell gap with overlapping faces) lie within 2 cells
            call s_amr_near_pairs(lo, hi, lo, hi, 2, .true., pa, pb, npr)
            do q = 1, npr
                if (box_level(pa(q)) /= box_level(pb(q))) cycle
                if (.not. f_amr_boxes_compatible(lo(:,pa(q)), hi(:,pa(q)), lo(:,pb(q)), hi(:,pb(q)))) then
                    ok = .false.; exit
                end if
            end do
        end if
        if (.not. ok) return
        allocate (snapped(nboxes)); snapped = boxes(1:nboxes)
        do k = 1, nboxes
            snapped(k)%lo = lo(:,k); snapped(k)%hi = hi(:,k)
        end do
        do k = 1, nboxes
            if (box_level(k) >= 2) ok = ok .and. f_amr_nested(snapped, nboxes, box_level, k)
        end do
        if (ok) boxes(1:nboxes) = snapped

    end subroutine s_amr_regrid_snap_boxes

    !> Append to out(n+1:) the pieces of `box` that stay `gap` empty cells clear of [glo:ghi] and of each other, cutting dim by dim;
    !! the part inside the block's span is dropped. The caller guarantees `box` overlaps the gap-grown block.
    pure subroutine s_amr_box_carve(box, glo, ghi, gap, out, n)

        type(t_box), intent(in)    :: box
        integer, intent(in)        :: glo(3), ghi(3), gap
        type(t_box), intent(inout) :: out(:)
        integer, intent(inout)     :: n
        type(t_box)                :: rem
        integer                    :: d

        rem = box
        do d = 1, 3
            if (.not. amr_dim(d)) cycle
            if (rem%lo(d) < glo(d) - gap) then
                n = n + 1; out(n) = rem; out(n)%hi(d) = glo(d) - gap - 1
            end if
            if (rem%hi(d) > ghi(d) + gap) then
                n = n + 1; out(n) = rem; out(n)%lo(d) = ghi(d) + gap + 1
            end if
            rem%lo(d) = max(rem%lo(d), glo(d)); rem%hi(d) = min(rem%hi(d), ghi(d))
            if (rem%lo(d) > rem%hi(d)) return
        end do

    end subroutine s_amr_box_carve

    !> Abort if ranks hold different box lists (each rank sees only nearby IB bodies; a mismatch hangs the ownership collectives).
    impure subroutine s_amr_check_boxes_agree(boxes, nboxes)

        type(t_box), intent(in) :: boxes(:)
        integer, intent(in)     :: nboxes
        real(wp)                :: chk, cmin, cmax
        integer                 :: k

        chk = real(nboxes, wp)
        do k = 1, nboxes
            chk = chk + real(modulo(k*7919, 1009), wp)*real(sum(boxes(k)%lo*(/1, 131, 17161/)) + 3*sum(boxes(k)%hi*(/1, 131, &
                             & 17161/)), wp)
        end do
        call s_mpi_allreduce_min(chk, cmin)
        call s_mpi_allreduce_max(chk, cmax)
        if (cmin /= cmax) then
            call s_mpi_abort('amr regrid with ib: the ranks built different block lists, because they hold different sets of ' &
                             & // 'immersed bodies; raise ib_neighborhood_radius until every rank sees every body')
        end if

    end subroutine s_amr_check_boxes_agree

    !> Fold body group j into group i (bbox and body-extent unions) and move the last group into slot j.
    pure subroutine s_amr_merge_body_groups(glo, ghi, clo, chi, ng, i, j)

        integer, intent(inout) :: glo(:,:), ghi(:,:), clo(:,:), chi(:,:), ng
        integer, intent(in)    :: i, j

        glo(:,i) = min(glo(:,i), glo(:,j)); ghi(:,i) = max(ghi(:,i), ghi(:,j))
        clo(:,i) = min(clo(:,i), clo(:,j)); chi(:,i) = max(chi(:,i), chi(:,j))
        glo(:,j) = glo(:,ng); ghi(:,j) = ghi(:,ng); clo(:,j) = clo(:,ng); chi(:,j) = chi(:,ng); ng = ng - 1

    end subroutine s_amr_merge_body_groups

    !> One margin-padded box (glo:ghi) and body extent (clo:chi) per immersed body, identical on every rank.
    impure subroutine s_amr_gather_body_groups(glo, ghi, clo, chi, ng, mrg, nbody)

        integer, intent(inout) :: glo(:,:), ghi(:,:), clo(:,:), chi(:,:)
        integer, intent(out)   :: ng
        integer, intent(in)    :: mrg, nbody
        integer, parameter     :: BOX_UNSET = -1000000000
        integer, allocatable   :: gbx(:,:)
        integer                :: i, gid, ierr, blo(3), bhi(3), cl(3), ch(3)

        ! Every rank must build identical boxes though it sees only nearby bodies whose positions differ in the last digits: each
        ! rank fills the boxes of its bodies by global id and one MAX reduction shares them.

        allocate (gbx(12, nbody)); gbx = BOX_UNSET
        do i = 1, num_ibs
            gid = patch_ib(i)%gbl_patch_id
            if (gid < 1 .or. gid > nbody) gid = i
            call s_amr_body_bbox(i, mrg, blo, bhi); call s_amr_body_bbox(i, 0, cl, ch)
            gbx(1:3,gid) = blo; gbx(4:6,gid) = bhi; gbx(7:9,gid) = cl; gbx(10:12,gid) = ch
        end do
#ifdef MFC_MPI
        call MPI_ALLREDUCE(MPI_IN_PLACE, gbx, size(gbx), MPI_INTEGER, MPI_MAX, MPI_COMM_WORLD, ierr)
#endif
        ng = 0
        do gid = 1, nbody
            if (gbx(1, gid) <= BOX_UNSET) cycle
            blo = gbx(1:3,gid); bhi = gbx(4:6,gid)
            ! blocks stay buff_size inside the domain
            if (any(amr_dim .and. (blo < buff_size .or. bhi > [m_glb, n_glb, p_glb] - buff_size))) then
                call s_mpi_abort('amr dynamic regrid with ib: the immersed body plus its containment ' &
                                 & // 'margin does not fit inside the refinable domain interior (blocks stay buff_size off the edges)')
            end if
            ng = ng + 1; glo(:,ng) = blo; ghi(:,ng) = bhi; clo(:,ng) = gbx(7:9,gid); chi(:,ng) = gbx(10:12,gid)
        end do
        deallocate (gbx)

    end subroutine s_amr_gather_body_groups

    !> Separate body groups that face each other across < gap empty cells or overlap, reject groups over the block cap, and order
    !! them canonically.
    impure subroutine s_amr_resolve_body_groups(glo, ghi, clo, chi, ng, gap)

        integer, intent(inout) :: glo(:,:), ghi(:,:), clo(:,:), chi(:,:), ng
        integer, intent(in)    :: gap
        integer                :: e(3), d, dsep, nsep, lowb, upb, need, avail_l, avail_u, tl, tu, blo(3), bhi(3)
        integer                :: i, j, g
        logical                :: merged

        ! trim the margins apart (floored at 3 cells beyond the body: image-point stencil and moving-body guard), else merge

        merged = .true.
        do while (merged)
            merged = .false.
            outer: do i = 1, ng - 1
                do j = i + 1, ng
                    e = 0
                    do d = 1, 3
                        if (amr_dim(d)) e(d) = max(glo(d, j) - ghi(d, i), glo(d, i) - ghi(d, j)) - 1
                    end do
                    nsep = count(amr_dim .and. e >= 0)  ! dimensions in which the two boxes are apart
                    if (nsep == 0) then
                        call s_amr_merge_body_groups(glo, ghi, clo, chi, ng, i, j)
                        merged = .true.; exit outer
                    else if (nsep == 1) then
                        dsep = 0
                        do d = 1, 3
                            if (amr_dim(d) .and. e(d) >= 0) dsep = d
                        end do
                        if (e(dsep) < gap) then
                            need = gap - e(dsep)
                            lowb = merge(i, j, ghi(dsep, i) < ghi(dsep, j)); upb = merge(j, i, lowb == i)
                            avail_l = max(0, ghi(dsep, lowb) - (chi(dsep, lowb) + 3))
                            avail_u = max(0, (clo(dsep, upb) - 3) - glo(dsep, upb))
                            if (avail_l + avail_u >= need) then
                                tl = min(need, avail_l); tu = need - tl
                                ghi(dsep, lowb) = ghi(dsep, lowb) - tl; glo(dsep, upb) = glo(dsep, upb) + tu
                            else
                                call s_amr_merge_body_groups(glo, ghi, clo, chi, ng, i, j)
                                merged = .true.; exit outer
                            end if
                        end if
                    end if
                end do
            end do outer
        end do
        do g = 1, ng
            if (any(amr_dim .and. ghi(:,g) - glo(:,g) + 1 > amr_maxc_fit)) then
                write (0, '(A,I0,A,I0,A,3I6,A,3I6,A,3I6,A,I0)') ' [amr] body group ', g, ' of ', ng, ' lo ', glo(:,g), ' hi ', &
                       & ghi(:,g), ' cap ', amr_maxc_fit, ' num_ibs ', num_ibs
                call s_mpi_abort('amr dynamic regrid with ib: a body (or bodies closer than the block gap) plus ' &
                                 & // 'margin exceeds the per-rank block size cap; use fewer ranks or a larger amr_maxc_fit')
            end if
        end do

        ! canonical order by low corner: patch_ib order differs per rank and the carve depends on it
        do i = 2, ng
            blo = glo(:,i); bhi = ghi(:,i); j = i - 1
            do while (j >= 1)
                if (.not. (glo(3, j) > blo(3) .or. (glo(3, j) == blo(3) .and. (glo(2, j) > blo(2) .or. (glo(2, &
                    & j) == blo(2) .and. glo(1, j) > blo(1)))))) exit
                glo(:,j + 1) = glo(:,j); ghi(:,j + 1) = ghi(:,j); j = j - 1
            end do
            glo(:,j + 1) = blo; ghi(:,j + 1) = bhi
        end do

    end subroutine s_amr_resolve_body_groups

    !> Regrid phase 3a (IB): tile the boxes around the immersed bodies. Each body (bbox + margin; close bodies share one) owns a
    !! block; boxes give up that block plus a gap ring, the remainder tiles to <= amr_maxc_fit, and body blocks are appended last.
    !! The ring keeps body blocks off other blocks, since the seam halo and reflux need exact-match transverse faces.
    impure subroutine s_amr_carve_tile_around_bodies(boxes, nboxes, out, nt, capt)

        type(t_box), intent(in)    :: boxes(:)
        integer, intent(in)        :: nboxes
        type(t_box), intent(inout) :: out(:)
        integer, intent(inout)     :: nt, capt
        ! empty coarse cells between blocks off a shared grid (one cell gives both the same reflux outside cell)
        integer, parameter       :: gap = 2
        type(t_box), allocatable :: pieces(:), rest(:)
        integer, allocatable     :: glo(:,:), ghi(:,:), clo(:,:), chi(:,:)
        integer                  :: nbody, ng, mrg, g, k, p, npc, nn
        logical, allocatable     :: hit(:)

        ! margin as in s_amr_expand_box_over_bodies: image-point stencil plus nested-level insets

        mrg = max(amr_buf, 4) + max(0, amr_max_level - 1)*amr_cpat_mar
        nbody = max(num_gbl_ibs, num_ibs, 1)
        allocate (glo(3, nbody), ghi(3, nbody), clo(3, nbody), chi(3, nbody), hit(nbody))
        call s_amr_gather_body_groups(glo, ghi, clo, chi, ng, mrg, nbody)
        call s_amr_resolve_body_groups(glo, ghi, clo, chi, ng, gap)

        allocate (pieces(amr_max_blocks), rest(amr_max_blocks))
        hit = .false.
        do k = 1, nboxes
            npc = 1; pieces(1) = boxes(k)
            do g = 1, ng
                nn = 0
                do p = 1, npc
                    if (f_amr_boxes_overlap(pieces(p)%lo, pieces(p)%hi, glo(:,g) - gap, ghi(:,g) + gap)) then
                        if (f_amr_boxes_overlap(pieces(p)%lo, pieces(p)%hi, glo(:,g), ghi(:,g))) hit(g) = .true.
                        if (nn + 2*num_dims > amr_max_blocks) call s_mpi_abort('amr regrid: too many pieces around a body')
                        call s_amr_box_carve(pieces(p), glo(:,g), ghi(:,g), gap, rest, nn)
                    else
                        nn = nn + 1; rest(nn) = pieces(p)
                    end if
                end do
                pieces(1:nn) = rest(1:nn); npc = nn
            end do
            do p = 1, npc
                call s_amr_tile_box(pieces(p)%lo, pieces(p)%hi, out, nt, amr_max_blocks, capt)
            end do
        end do

        do g = 1, ng
            if (.not. hit(g)) cycle
            if (nt >= amr_max_blocks) then
                capt = 1
            else
                nt = nt + 1; out(nt)%lo = glo(:,g); out(nt)%hi = ghi(:,g)
            end if
        end do

    end subroutine s_amr_carve_tile_around_bodies

    !> Regrid phase 3: pad and clamp each box, clip it clear of the bubble support, then tile oversized boxes (IB: after carving out
    !! the body blocks).
    impure subroutine s_amr_regrid_shape_boxes(boxes, nboxes)

        type(t_box), allocatable, intent(inout) :: boxes(:)
        integer, intent(inout)                  :: nboxes
        type(t_box), allocatable                :: tiled(:)
        integer                                 :: lo(3), hi(3), k, kk, ntl, capt, pad, tc(3), d, nglb(3)

        pad = f_amr_level_pad(1)
        nglb = [m_glb, n_glb, p_glb]
        k = 0
        do kk = 1, nboxes
            lo = merge(max(boxes(kk)%lo - pad, buff_size), 0, amr_dim)
            hi = merge(min(boxes(kk)%hi + pad, [m_glb, n_glb, p_glb] - buff_size), 0, amr_dim)
            ! axisymmetric: a box reaching the axis margin rests on the axis (its ghosts there mirror the block)
            if (amr_axis_bc /= 0 .and. boxes(kk)%lo(2) - pad < buff_size) lo(2) = 0
            ! likewise a box reaching the margin of a domain face it may touch (amr_dom_bc) rests on it
            do d = 1, num_dims
                if (amr_dom_bc(d, 1) /= 0 .and. boxes(kk)%lo(d) - pad < buff_size) lo(d) = 0
                if (amr_dom_bc(d, 2) /= 0 .and. boxes(kk)%hi(d) + pad > nglb(d) - buff_size) hi(d) = nglb(d)
            end do
            ! 3D cylindrical: the whole azimuth
            if (amr_cyl3) then
                lo(3) = 0; hi(3) = p_glb
            end if
            ! the cloud is coarse-grid only; clipping only shrinks, so boxes stay disjoint
            call s_amr_clip_box_clear(lo, hi)
            if (any(hi < lo)) cycle  ! confined to the domain margin
            k = k + 1; boxes(k)%lo = lo; boxes(k)%hi = hi
        end do
        nboxes = k
        if (nboxes == 0) return

        ! tile boxes larger than amr_maxc_fit, or smaller until every rank has work (IB: after carving out body blocks, so a body
        ! is never split)
        allocate (tiled(amr_max_blocks))
        ntl = 0; capt = 0
        if (ib) then
            call s_amr_carve_tile_around_bodies(boxes, nboxes, tiled, ntl, capt)
        else
            tc = f_amr_rank_tile(boxes, nboxes)
            do kk = 1, nboxes
                call s_amr_tile_box(boxes(kk)%lo, boxes(kk)%hi, tiled, ntl, amr_max_blocks, capt, tc)
            end do
        end if
        if (capt == 1 .and. proc_rank == 0) print '(A,I0)', ' [amr] WARNING: tiling capped at amr_max_blocks = ', amr_max_blocks
        deallocate (boxes); call move_alloc(tiled, boxes)
        nboxes = ntl
        if (ib) call s_amr_check_boxes_agree(boxes, nboxes)

        ! a body block cannot both contain the body and exclude the cloud: fail closed
        if (ib .and. euler_lagrange .and. lag_supp_on) then
            do k = 1, nboxes
                lo = boxes(k)%lo; hi = boxes(k)%hi
                call s_amr_clip_box_clear(lo, hi)
                if (any(lo /= boxes(k)%lo) .or. any(hi /= boxes(k)%hi)) then
                    call s_mpi_abort('amr regrid: a block must contain an immersed body AND stay ' &
                                     & // 'clear of a Lagrangian bubble cloud - the constraints conflict; move the body or ' &
                                     & // 'the cloud apart')
                end if
            end do
        end if

    end subroutine s_amr_regrid_shape_boxes

    !> True iff the box set and levels equal the live slots (a rebuild would reproduce them).
    impure subroutine s_amr_regrid_boxes_unchanged(boxes, nboxes, box_level, same)

        type(t_box), intent(in) :: boxes(:)
        integer, intent(in)     :: nboxes, box_level(:)
        logical, intent(out)    :: same
        integer                 :: k, ks

        same = .false.
        if (nboxes == amr_num_blocks) then
            same = .true.
            do k = 1, nboxes
                if (any(boxes(k)%lo /= amr_slots(k)%region%lo) .or. any(boxes(k)%hi /= amr_slots(k)%region%hi) .or. box_level(k) &
                    & /= amr_block_level(k)) same = .false.
            end do
        end if

    end subroutine s_amr_regrid_boxes_unchanged

    !> Pack fine window [l, h] of an owned old block's stash (device store) into its wire slice buf; gi fastest, then gj, gk, ii.
    impure subroutine s_amr_mig_pack_device(loc, l1, l2, l3, h1, h2, h3, buf)

        integer, intent(in)                 :: loc, l1, l2, l3, h1, h2, h3
        real(wp), intent(inout), contiguous :: buf(:)
        integer                             :: ii, gk, gj, gi, n1, n2, n3

        n1 = h1 - l1 + 1; n2 = h2 - l2 + 1; n3 = h3 - l3 + 1
        $:GPU_PARALLEL_LOOP(collapse=4, copyout='[buf]')
        do ii = 1, amr_nst
            do gk = l3, h3
                do gj = l2, h2
                    do gi = l1, h1
                        buf(1 + gi - l1 + n1*(gj - l2 + n2*(gk - l3 + n3*(ii - 1)))) = real(amr_stor_st(gi, gj, gk, ii, loc), wp)
                    end do
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_amr_mig_pack_device

    !> Fine-index window [flo, fhi] in level-1 old block ilo's stash of the coarse box [wlo, whi] (0:0 in collapsed dims).
    pure subroutine s_amr_mig_window(wlo, whi, ilo, lev, flo, fhi)

        integer, intent(in)  :: wlo(3), whi(3), ilo(3), lev
        integer, intent(out) :: flo(3), fhi(3)

        flo = merge(amr_ref_ratio**lev*(wlo - ilo), 0, amr_dim)
        fhi = merge(amr_ref_ratio**lev*(whi - ilo + 1) - 1, 0, amr_dim)

    end subroutine s_amr_mig_window

    !> Device cons->stor stash copy of one owned old block's fine interior (the store is device-authoritative; no host staging).
    impure subroutine s_amr_stash_copy_device(loc, e1, e2, e3)

        integer, intent(in) :: loc, e1, e2, e3
        integer             :: ii, gk, gj, gi

        $:GPU_PARALLEL_LOOP(collapse=4)
        do ii = 1, amr_nst
            do gk = 0, e3
                do gj = 0, e2
                    do gi = 0, e1
                        amr_stor_st(gi, gj, gk, ii, loc) = amr_cons_st(gi, gj, gk, ii, loc)
                    end do
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_amr_stash_copy_device

    !> Overwrite the new block's prolonged cons with the covering old block's stashed detail (old fine index = new + sh) over the
    !! old window [l, h], from store column vold or the received wire slice buf.
    #:for SRC in ['st', 'wire']
        impure subroutine s_amr_overlap_copy_${SRC}$(vloc, vm, vn, vp, sh, l1, l2, l3, h1, h2, h3, &
            & #{if SRC == 'st'}#vold#{else}#buf#{endif}#)

            integer, intent(in) :: vloc, vm, vn, vp, sh(3), l1, l2, l3, h1, h2, h3

            #:if SRC == 'st'
                integer, intent(in) :: vold
            #:else
                real(wp), intent(in), contiguous :: buf(:)
            #:endif
            integer :: i, fi, fj, fk, ofi, ofj, ofk, sh1, sh2, sh3, n1, n2, n3
            logical :: vd2, vd3

            sh1 = sh(1); sh2 = sh(2); sh3 = sh(3)
            n1 = h1 - l1 + 1; n2 = h2 - l2 + 1; n3 = h3 - l3 + 1
            vd2 = n_glb > 0; vd3 = p_glb > 0
            #:if SRC == 'st'
                $:GPU_PARALLEL_LOOP(collapse=4, private='[ofi, ofj, ofk]')
            #:else
                $:GPU_PARALLEL_LOOP(collapse=4, private='[ofi, ofj, ofk]', copyin='[buf]')
            #:endif
            do i = 1, amr_nst
                do fk = 0, vp
                    do fj = 0, vn
                        do fi = 0, vm
                            ofk = fk + sh3; ofj = fj + sh2; ofi = fi + sh1
                            if (vd3 .and. (ofk < l3 .or. ofk > h3)) cycle
                            if (vd2 .and. (ofj < l2 .or. ofj > h2)) cycle
                            if (ofi < l1 .or. ofi > h1) cycle
                            #:if SRC == 'st'
                                amr_cons_st(fi, fj, fk, i, vloc) = amr_stor_st(ofi, ofj, ofk, i, vold)
                            #:else
                                amr_cons_st(fi, fj, fk, i, &
                                            & vloc) = real(buf(1 + ofi - l1 + n1*(ofj - l2 + n2*(ofk - l3 + n3*(i - 1)))), stp)
                            #:endif
                        end do
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()

        end subroutine s_amr_overlap_copy_${SRC}$
    #:endfor

    !> Record the live slots' fine interiors on the device and the old block set (old_*; old_chi = replicated coarse hi corner).
    impure subroutine s_amr_stash_old_blocks(old_np, old_ilo, old_chi, old_ext, old_owner, old_level, old_owns)

        integer, intent(out) :: old_np, old_ilo(:,:), old_chi(:,:), old_ext(:,:), old_owner(:), old_level(:)
        logical, intent(out) :: old_owns(:)
        integer              :: k, loc_ks, old_ext1_k, old_ext2_k, old_ext3_k  !< plain scalars for device routines (NVHPC -Minline)

        old_np = amr_num_blocks
        do k = 1, old_np
            ! replicated global origin/extent (valid on every rank, unlike the owner-only isect)
            old_ilo(:,k) = amr_region_lo_all(:,k)
            old_chi(:,k) = amr_region_hi_all(:,k)
            ! fine extent = amr_ref_ratio**level*footprint - 1 (a level-2 block is 4x its footprint)
            old_ext(:,k) = merge(amr_ref_ratio**amr_block_level(k)*(old_chi(:,k) - old_ilo(:,k) + 1) - 1, 0, amr_dim)
            old_owner(k) = amr_block_owner(k)
            ! the overlap copy must match levels
            old_level(k) = amr_block_level(k)
            old_owns(k) = amr_owns_all(k)
            if (old_owns(k)) then
                ! device stash: the store is device-authoritative; s_amr_st_reserve preserves it across a mid-rebuild grow.
                ! amdflang: the kernel is its own routine because target regions nested in BLOCK drop from the device image (HSA
                ! invalid symbol)
                loc_ks = amr_loc_of(k)
                old_ext1_k = old_ext(1, k)
                old_ext2_k = old_ext(2, k)
                old_ext3_k = old_ext(3, k)
                call s_amr_stash_copy_device(loc_ks, old_ext1_k, old_ext2_k, old_ext3_k)
            end if
        end do

    end subroutine s_amr_stash_old_blocks

    !> Commit the new regions, levels and owners, after checking proper nesting.
    impure subroutine s_amr_commit_boxes(boxes, nboxes, box_level)

        type(t_box), intent(in) :: boxes(:)
        integer, intent(in)     :: nboxes, box_level(:)
        integer                 :: k

        ! regions and owners first: the migration needs the new owners and s_set_amr_fine_geometry reads amr_block_owner

        amr_num_blocks = nboxes
        do k = 1, nboxes
            amr_region_lo_all(:,k) = boxes(k)%lo; amr_region_hi_all(:,k) = boxes(k)%hi
            amr_block_level(k) = box_level(k)
        end do
        ! dirty the seam-pair and overlap-rank caches before the rebuild's gathers consume them
        amr_seam_pairs_dirty = .true.
        amr_mesh_epoch = amr_mesh_epoch + 1
        do k = 1, nboxes
            if (box_level(k) < 2) cycle
            if (f_amr_nested(boxes, nboxes, box_level, k)) cycle
            if (proc_rank == 0) call s_amr_print_nest_failure(boxes, nboxes, box_level, k)
            call s_mpi_abort('amr multi-level: a level>=2 block is not ' &
                             & // 'properly nested: it must lie in one parent-level block, inside its nesting window or on its edge against ' // 'a matching same-level block (gather/reflux couple to a single parent)')
        end do
        amr_num_levels = maxval(box_level(1:nboxes))
        call s_amr_assign_block_owners()

    end subroutine s_amr_commit_boxes

    !> Name the improperly nested box and the parent-level boxes it overlaps.
    impure subroutine s_amr_print_nest_failure(boxes, nboxes, box_level, k)

        type(t_box), intent(in) :: boxes(:)
        integer, intent(in)     :: nboxes, box_level(:), k
        integer                 :: kk

        print '(A,I0,A,I0,A,3I6,A,3I6)', ' [amr] not nested: box ', k, ' level ', box_level(k), ' lo', boxes(k)%lo, ' hi', &
            & boxes(k)%hi
        do kk = 1, nboxes
            if (box_level(kk) /= box_level(k) - 1) cycle
            if (.not. f_amr_boxes_overlap(boxes(k)%lo, boxes(k)%hi, boxes(kk)%lo, boxes(kk)%hi)) cycle
            print '(A,I0,A,3I6,A,3I6)', '       overlaps parent-level box ', kk, ' lo', boxes(kk)%lo, ' hi', boxes(kk)%hi
        end do

    end subroutine s_amr_print_nest_failure

    !> Cross-rank migration as one wave: each old owner ships the bounding box of its overlaps to every other rank owning an
    !! overlapping new block of the same level. Both sides enumerate old blocks ascending, so the transfers line up; received
    !! windows stay in amr_mig_rq. An owner scans all new blocks, every other rank only its own: O(global blocks) per rank, not
    !! their square. No-op at np=1.
    impure subroutine s_amr_migrate_old_blocks(boxes, nboxes, box_level, old_np, old_ilo, old_chi, old_owner, old_level, old_owns)

        type(t_box), intent(in) :: boxes(:)
        integer, intent(in)     :: nboxes, box_level(:), old_np, old_ilo(:,:), old_chi(:,:), old_owner(:), old_level(:)
        logical, intent(in)     :: old_owns(:)
        integer                 :: h_loc               !< plain scalar for device routines (NVHPC -Minline)
        integer                 :: k2, kk, rr, cnt, ix, lo, hi, flo(3), fhi(3), nm, nh, j
        integer, allocatable    :: wlo(:,:), whi(:,:)  !< per-rank overlap window of the current old block
        integer, allocatable    :: mine(:), hit(:)     !< my new blocks; ranks the current old block reaches

        allocate (amr_mig_win(7, old_np)); amr_mig_win = 0
        if (num_procs > 1) then
            allocate (wlo(3,0:num_procs - 1), whi(3,0:num_procs - 1), mine(max(nboxes, 1)), hit(num_procs))
            wlo = huge(0); whi = -huge(0)
            nm = 0
            do k2 = 1, nboxes
                if (amr_block_owner(k2) == proc_rank) then; nm = nm + 1; mine(nm) = k2; end if
            end do
            call s_amr_wave_open(amr_wave, amr_band_migrate)
            call s_amr_wave_reset(amr_wsend); call s_amr_wave_reset(amr_wrecv)
            do kk = 1, old_np
                nh = 0
                if (old_owns(kk)) then
                    do k2 = 1, nboxes
                        call s_grow(k2)
                    end do
                else
                    do j = 1, nm
                        call s_grow(mine(j))
                    end do
                end if
                do j = 1, nh
                    rr = hit(j)
                    call s_amr_mig_window(wlo(:,rr), whi(:,rr), old_ilo(:,kk), old_level(kk), flo, fhi)
                    cnt = amr_nst*product(fhi - flo + 1)
                    if (rr == proc_rank) then
                        call s_amr_wave_add(amr_wrecv, old_owner(kk), kk, wlo(:,rr), whi(:,rr), cnt)
                    else if (old_owns(kk)) then
                        call s_amr_wave_add(amr_wsend, rr, kk, wlo(:,rr), whi(:,rr), cnt)
                    end if
                    wlo(:,rr) = huge(0); whi(:,rr) = -huge(0)
                end do
            end do
            deallocate (wlo, whi, mine, hit)
            call s_amr_wave_close(amr_wsend, amr_mig_sq, amr_fw_dev)
            call s_amr_wave_close(amr_wrecv, amr_mig_rq, amr_fw_dev)
            call s_amr_wave_post(amr_wave, amr_wrecv, amr_mig_rq, amr_fw_dev)
            do ix = 1, amr_wsend%nx
                kk = amr_wsend%blk(ix)
                call s_amr_wave_slice(amr_wsend, ix, lo, hi)
                call s_amr_mig_window(amr_wsend%bl(:,ix), amr_wsend%bh(:,ix), old_ilo(:,kk), old_level(kk), flo, fhi)
                h_loc = amr_loc_of(kk)
                call s_amr_mig_pack_device(h_loc, flo(1), flo(2), flo(3), fhi(1), fhi(2), fhi(3), amr_mig_sq(lo:hi))
            end do
            call s_amr_wave_send(amr_wave, amr_wsend, amr_mig_sq, amr_fw_dev)
            call s_amr_wave_wait(amr_wave)
            do ix = 1, amr_wrecv%nx
                kk = amr_wrecv%blk(ix)
                call s_amr_wave_slice(amr_wrecv, ix, lo, hi)
                call s_amr_mig_window(amr_wrecv%bl(:,ix), amr_wrecv%bh(:,ix), old_ilo(:,kk), old_level(kk), flo, fhi)
                amr_mig_win(:,kk) = [lo, flo, fhi]
            end do
        end if

    contains

        !> Widen the window of new block k2's owner by its overlap with old block kk (same level, other rank).
        subroutine s_grow(k2)

            integer, intent(in) :: k2
            integer             :: r

            r = amr_block_owner(k2)
            if (box_level(k2) /= old_level(kk) .or. r == old_owner(kk)) return
            if (.not. f_amr_boxes_overlap(boxes(k2)%lo, boxes(k2)%hi, old_ilo(:,kk), old_chi(:,kk))) return
            if (whi(1, r) < wlo(1, r)) then; nh = nh + 1; hit(nh) = r; end if
            wlo(:,r) = min(wlo(:,r), max(boxes(k2)%lo, old_ilo(:,kk)))
            whi(:,r) = max(whi(:,r), min(boxes(k2)%hi, old_chi(:,kk)))

        end subroutine s_grow

    end subroutine s_amr_migrate_old_blocks

    !> Regrid phase 5: stash the old block set, commit the new one, and migrate stashed old blocks point-to-point to the ranks
    !! owning overlapping new blocks.
    impure subroutine s_amr_regrid_stash_migrate(boxes, nboxes, box_level, old_np, old_ilo, old_ext, old_level, old_owns)

        type(t_box), intent(in) :: boxes(:)
        integer, intent(in)     :: nboxes, box_level(:)
        integer, intent(out)    :: old_np, old_ilo(:,:), old_ext(:,:), old_level(:)
        logical, intent(out)    :: old_owns(:)
        integer                 :: old_chi(3, amr_max_blocks), old_owner(amr_max_blocks)

        call s_phase_tic(PH_RG_OWN)
        call s_amr_stash_old_blocks(old_np, old_ilo, old_chi, old_ext, old_owner, old_level, old_owns)
        call s_amr_commit_boxes(boxes, nboxes, box_level)
        call s_phase_toc(PH_RG_OWN)
        call s_phase_tic(PH_RG_MIG)
        call s_amr_migrate_old_blocks(boxes, nboxes, box_level, old_np, old_ilo, old_chi, old_owner, old_level, old_owns)
        call s_phase_toc(PH_RG_MIG)

    end subroutine s_amr_regrid_stash_migrate

    !> Visit order of the owned new boxes (level-major, vpos) and, per held old slot, the last visit that reads it (last_use).
    impure subroutine s_amr_plan_rebuild_visits(boxes, nboxes, old_np, old_ilo, old_ext, old_level, vpos, last_use, held, nh)

        type(t_box), intent(in)           :: boxes(:)
        integer, intent(in)               :: nboxes, old_np, old_ilo(:,:), old_ext(:,:), old_level(:)
        integer, allocatable, intent(out) :: vpos(:), last_use(:), held(:)
        integer, intent(out)              :: nh
        integer                           :: i, k, kk, lev, pos, ohi(3)

        call s_amr_refresh_my_blocks()
        allocate (vpos(nboxes)); vpos = 0; pos = 0
        do lev = 1, maxval(amr_block_level(1:amr_num_blocks))
            do i = 1, amr_n_my
                k = amr_my_blk(i)
                if (amr_block_level(k) /= lev) cycle
                pos = pos + 1; vpos(k) = pos
            end do
        end do
        allocate (last_use(old_np), held(old_np)); last_use = 0
        nh = 0
        do kk = 1, old_np
            if (.not. amr_slot_live(kk)) cycle
            nh = nh + 1; held(nh) = kk
            ohi = old_ilo(:,kk) + merge((old_ext(:,kk) + 1)/amr_ref_ratio**old_level(kk) - 1, 0, amr_dim)
            do i = 1, amr_n_my
                k = amr_my_blk(i)
                if (f_amr_boxes_overlap(boxes(k)%lo, boxes(k)%hi, old_ilo(:,kk), ohi)) last_use(kk) = max(last_use(kk), vpos(k))
            end do
        end do

    end subroutine s_amr_plan_rebuild_visits

    !> Overwrite the freshly prolonged slot ks with the overlapping old blocks of its level: from the migration pool when another
    !! rank owned them, else from the local stash.
    impure subroutine s_amr_carry_old_into_slot(ks, boxes, old_np, old_ilo, old_ext, old_level)

        integer, intent(in)     :: ks, old_np, old_ilo(:,:), old_ext(:,:), old_level(:)
        type(t_box), intent(in) :: boxes(:)
        integer                 :: sh(3), kk, ohi(3), rl
        ! NVHPC -Minline: plain scalars for device routines
        integer :: loc_kks, loc_ks, m_ks, n_ks, old_ext1_kk, old_ext2_kk, old_ext3_kk, p_ks, w1, w2, w3, w4, w5, w6, lo, hi

        loc_ks = amr_loc_of(ks)
        m_ks = amr_slots(ks)%m
        n_ks = amr_slots(ks)%n
        p_ks = amr_slots(ks)%p
        do kk = 1, old_np
            if (old_level(kk) /= amr_block_level(ks)) cycle
            rl = amr_ref_ratio**old_level(kk)
            ohi = old_ilo(:,kk) + merge((old_ext(:,kk) + 1)/rl - 1, 0, amr_dim)
            if (.not. f_amr_boxes_overlap(boxes(ks)%lo, boxes(ks)%hi, old_ilo(:,kk), ohi)) cycle
            ! a level-l slot's local fine index 0 is L0 cell lo at rl = ratio**l (for l >= 2 amr_isect_lo is in the parent's frame)
            sh = merge(rl*(boxes(ks)%lo - old_ilo(:,kk)), 0, amr_dim)  ! old local fine index = new local fine index + sh
            if (amr_mig_win(1, kk) > 0) then
                ! owned elsewhere: window in the migration receive pool
                lo = amr_mig_win(1, kk); hi = lo + amr_nst*product(amr_mig_win(5:7,kk) - amr_mig_win(2:4,kk) + 1) - 1
                w1 = amr_mig_win(2, kk); w2 = amr_mig_win(3, kk); w3 = amr_mig_win(4, kk)
                w4 = amr_mig_win(5, kk); w5 = amr_mig_win(6, kk); w6 = amr_mig_win(7, kk)
                call s_amr_overlap_copy_wire(loc_ks, m_ks, n_ks, p_ks, sh, w1, w2, w3, w4, w5, w6, amr_mig_rq(lo:hi))
            else if (amr_slot_live(kk)) then
                loc_kks = amr_loc_of(kk)
                old_ext1_kk = old_ext(1, kk)
                old_ext2_kk = old_ext(2, kk)
                old_ext3_kk = old_ext(3, kk)
                call s_amr_overlap_copy_st(loc_ks, m_ks, n_ks, p_ks, sh, 0, 0, 0, old_ext1_kk, old_ext2_kk, old_ext3_kk, loc_kks)
            end if
        end do

    end subroutine s_amr_carry_old_into_slot

    !> Regrid phase 6: build each new slot level by level (prolong from the coarse/parent patch, overwrite the overlap from covering
    !! stashed old blocks), then reconcile the slot pool, rebuild the fine IB state and re-check the seam topology. Old-only slots
    !! are freed after their last reader so device memory does not peak.
    impure subroutine s_amr_regrid_rebuild_slots(q_cons_base, boxes, nboxes, old_np, old_ilo, old_ext, old_level)

        type(scalar_field), dimension(amr_nst), intent(inout) :: q_cons_base
        type(t_box), intent(in)                               :: boxes(:)
        integer, intent(in)                                   :: nboxes, old_np, old_ilo(:,:), old_ext(:,:), old_level(:)
        integer                                               :: k, kk, i, hh, ks, kks, lev, nh, nlev
        integer, allocatable                                  :: last_use(:), held(:), vpos(:)

        call s_phase_tic(PH_RG_BUILD)
        do k = 1, nboxes
            ks = k
            if (amr_block_owner(ks) == proc_rank) cycle
            amr_cur = ks
            call s_set_amr_fine_geometry(boxes(k)%lo, boxes(k)%hi)
        end do

        ! nlev is replicated so every rank enters every wave
        call s_amr_plan_rebuild_visits(boxes, nboxes, old_np, old_ilo, old_ext, old_level, vpos, last_use, held, nh)
        nlev = maxval(amr_block_level(1:amr_num_blocks))

        do lev = 1, nlev
            if (lev == 1) then
                call s_amr_l1_fill_exchange(q_cons_base, .true.)
            else
                ! a block on its parent's edge prolongs from the parent's ghosts
                call s_amr_refresh_lists()
                if (amr_nest_seam) call s_amr_fill_levels(q_cons_base, lev - 1, lev - 1)
                call s_amr_parent_fill_exchange(lev, .true.)
            end if
            do i = 1, amr_n_my
                ks = amr_my_blk(i)
                k = ks
                if (amr_block_level(ks) /= lev) cycle
                amr_cur = ks
                ! free old-only slots no later box reads (no-op if dead; slots serving new owned boxes live on)
                do hh = 1, nh
                    kk = held(hh)
                    if (last_use(kk) >= vpos(k)) cycle
                    kks = kk
                    if (kks <= amr_num_blocks) then
                        if (amr_block_owner(kks) == proc_rank) cycle
                    end if
                    call s_amr_free_slot(kks)
                end do
                call s_amr_alloc_slot(ks)
                call s_set_amr_fine_geometry(boxes(k)%lo, boxes(k)%hi)
                call s_amr_select_slot(ks)
                if (lev == 1) then
                    call s_amr_l1_fill_consume(q_cons_base, ks, .true.)
                else
                    call s_amr_parent_fill_consume(ks, .true.)
                end if
                ! prolong from the freshly built coarse/parent patch, then overwrite the overlap with old blocks of this level
                call s_interpolate_coarse_to_fine()
                call s_amr_carry_old_into_slot(ks, boxes, old_np, old_ilo, old_ext, old_level)
            end do
            call s_amr_fill_wave_done()
        end do
        deallocate (last_use, held, vpos, amr_mig_win)
        call s_phase_toc(PH_RG_BUILD)
        call s_phase_tic(PH_RG_REC)

        ! sets amr_xchg_coarse_ghosts if any block needs it
        call s_amr_reduce_xchg_flag()
        ! free the transient slots of old blocks this rank does not now own
        call s_amr_reconcile_slots()
        ! rebuild fine IB state for the new geometry
        if (ib) call s_amr_setup_ib()
        call s_amr_select_slot(1)
        call s_amr_check_seam_topology()
        call s_phase_toc(PH_RG_REC)

    end subroutine s_amr_regrid_rebuild_slots

end module m_amr_regrid
