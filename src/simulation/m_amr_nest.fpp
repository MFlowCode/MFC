!>
!!@file
!!@brief Contains module m_amr_nest

#:include 'macros.fpp'

!> @brief Hierarchical child nesting for AMR regrid: each level's children are tagged by the density-gradient sensor on the old
!! parent-level fine solution, clustered, and replayed in rank-invariant order. Also holds the shared tag sensor.
module m_amr_nest

#ifdef MFC_MPI
    use mpi
#endif

    use m_derived_types
    use m_global_parameters
    use m_amr_cyl, only: amr_axis_bc
    use m_amr_cluster, only: s_amr_cluster
    use m_variables_conversion, only: s_convert_species_to_mixture_variables_kernel, s_compute_pressure, f_elastic_energy
    use m_thermochem, only: num_species
    use m_amr, only: amr_slots, amr_cons_st, amr_loc_of, amr_my_blk, amr_n_my, s_amr_refresh_my_blocks, amr_maxc_fit, &
        & amr_cpat_mar, s_amr_body_bbox, s_amr_expand_box_over_bodies, s_amr_tile_box, f_amr_boxes_overlap

    implicit none

    private
    public :: s_amr_regrid_nest_children, f_amr_boxes_compatible, f_amr_nested, s_amr_tag_base

    !> Nested children were dropped for lack of block capacity (warn once per regrid)
    logical :: amr_child_dropped = .false.

contains

    !> Grow the pack buffers sidx/skb geometrically to hold nloc+extra entries, preserving the first nloc.
    impure subroutine s_amr_grow_pack(sidx, skb, nloc, extra)

        integer(8), allocatable, intent(inout) :: sidx(:)
        integer, allocatable, intent(inout)    :: skb(:)
        integer, intent(in)                    :: nloc, extra
        integer                                :: cap, newcap
        integer(8), allocatable                :: t8(:)
        integer, allocatable                   :: ti(:)

        cap = 0
        if (allocated(sidx)) cap = size(sidx)
        if (nloc + extra <= cap) return
        newcap = max(2*cap, max(nloc + extra, 1024))
        allocate (t8(newcap), ti(newcap))
        if (nloc > 0) then
            t8(1:nloc) = sidx(1:nloc)
            ti(1:nloc) = skb(1:nloc)
        end if
        call move_alloc(t8, sidx)
        call move_alloc(ti, skb)

    end subroutine s_amr_grow_pack

    !> Append this rank's tagged cells of child window [mlo:mhi] as (int8 linear index, parent kb) pairs; the encode matches the
    !! s_amr_nest_window_tags decode. gwin is not modified.
    impure subroutine s_amr_pack_gwin_pairs(gwin, mlo, mhi, mg, ng, kb, sidx, skb, nloc)

        integer, intent(in)                    :: mlo(3), mhi(3), mg, ng, kb
        logical, intent(in)                    :: gwin(mlo(1):,mlo(2):,mlo(3):)
        integer(8), allocatable, intent(inout) :: sidx(:)
        integer, allocatable, intent(inout)    :: skb(:)
        integer, intent(inout)                 :: nloc
        integer                                :: gi, gj, gk

        do gk = mlo(3), mhi(3)
            do gj = mlo(2), mhi(2)
                do gi = mlo(1), mhi(1)
                    if (.not. gwin(gi, gj, gk)) cycle
                    call s_amr_grow_pack(sidx, skb, nloc, 1)
                    nloc = nloc + 1
                    sidx(nloc) = int(gi, 8) + int(mg + 1, 8)*(int(gj, 8) + int(ng + 1, 8)*int(gk, 8))
                    skb(nloc) = kb
                end do
            end do
        end do

    end subroutine s_amr_pack_gwin_pairs

    !> Regrid phase 3b: nest child boxes inside each level-(l-1) box for l = 2..amr_max_level (parents first) and set box_level. A
    !! child's extent is the density-gradient sensor on the old parent-level fine solution, coarsened and clustered; a new region
    !! with no fine data gets a centred inset.
    !!
    !! Per level: pass 1 tags each parent's window from owned old blocks and packs (index, kb) pairs; an alltoall routes them to the
    !! parent's round-robin owner; pass 2 rebuilds the window and clusters it into children; an allgatherv plus a stable sort by kb
    !! replays the children in serial order, so the list and its truncation are rank-invariant; s_amr_nest_close_seams then joins
    !! children across parent seams. IB nesting is np=1 only.
    impure subroutine s_amr_regrid_nest_children(boxes, nboxes, box_level)

        type(t_box), allocatable, intent(inout) :: boxes(:)
        integer, intent(inout)                  :: nboxes, box_level(:)
        type(t_box), allocatable                :: grown(:)
        integer                                 :: lev, plo, phi, newlo, kb, jch, nloc_send, ntot_g, nmych, ntot_ch, nct
        integer                                 :: mlo(3), mhi(3)
        integer, allocatable                    :: mlo_all(:,:), mhi_all(:,:), powner(:), mych(:,:), gch(:,:), chord(:)
        integer, allocatable                    :: skb(:), gkb(:), ctags(:,:), par(:)
        integer(8), allocatable                 :: sidx(:), gidx(:)
        logical, allocatable                    :: mine(:), covered(:), gwin(:,:,:)

        box_level(1:nboxes) = 1
        if (amr_max_level < 2) return
        amr_child_dropped = .false.

        ! grow to amr_max_blocks for the appends (the IB path leaves boxes at the cluster count)
        if (size(boxes) < amr_max_blocks) then
            allocate (grown(amr_max_blocks)); grown(1:nboxes) = boxes(1:nboxes); call move_alloc(grown, boxes)
        end if
        call s_amr_refresh_my_blocks()
        allocate (par(amr_max_blocks))

        plo = 1; phi = nboxes  ! parents
        do lev = 2, amr_max_level
            if (phi < plo) exit
            newlo = nboxes + 1
            allocate (covered(plo:phi), mine(plo:phi), mlo_all(3,plo:phi), mhi_all(3,plo:phi), powner(plo:phi), mych(7, &
                      & amr_max_blocks))
            call s_amr_nest_mark_parents(boxes, plo, phi, lev, mine, covered)
            do kb = plo, phi
                powner(kb) = mod(kb - plo, max(num_procs, 1))
                call s_amr_nest_window(boxes(kb), mlo_all(:,kb), mhi_all(:,kb))
            end do

            ! pass 1: build a window only where this rank holds an overlapping old block (IB: the owner also builds one for the
            ! body)
            nloc_send = 0
            do kb = plo, phi
                mlo = mlo_all(:,kb); mhi = mhi_all(:,kb)
                if (f_amr_nest_window_empty(mlo, mhi)) cycle
                if (.not. (mine(kb) .or. (ib .and. powner(kb) == proc_rank))) cycle
                allocate (gwin(mlo(1):mhi(1),mlo(2):mhi(2),mlo(3):mhi(3)))
                call s_amr_nest_tag_parent(boxes(kb), lev, mlo, mhi, gwin, covered(kb))
                call s_amr_pack_gwin_pairs(gwin, mlo, mhi, m_glb, n_glb, kb, sidx, skb, nloc_send)
                deallocate (gwin)
            end do
            call s_amr_nest_route_pairs(powner, plo, sidx, skb, nloc_send, gidx, gkb, ntot_g)

            ! pass 2: own parents only
            nmych = 0
            do kb = plo, phi
                if (powner(kb) /= proc_rank) cycle
                if (nmych + 1 > amr_max_blocks) exit
                mlo = mlo_all(:,kb); mhi = mhi_all(:,kb)
                if (f_amr_nest_window_empty(mlo, mhi)) cycle
                call s_amr_nest_window_tags(kb, mlo, mhi, gidx, gkb, ntot_g, ctags, nct)
                if (.not. covered(kb)) then
                    call s_amr_nest_inset_child(boxes(kb), lev, kb, mych, nmych)
                else if (nct > 0) then
                    call s_amr_nest_cluster_children(ctags, nct, mlo, mhi, lev, kb, mych, nmych)
                end if
                deallocate (ctags)
            end do

            call s_amr_nest_gather_children(mych, nmych, plo, phi, gch, chord, ntot_ch)
            do jch = 1, ntot_ch
                if (nboxes + 1 > amr_max_blocks) exit  ! canonical order gives the same truncation
                nboxes = nboxes + 1
                boxes(nboxes)%lo = gch(1:3,chord(jch)); boxes(nboxes)%hi = gch(4:6,chord(jch)); box_level(nboxes) = lev
                par(nboxes) = gch(7, chord(jch))
            end do
            call s_amr_nest_close_seams(boxes, par, box_level, newlo, nboxes, lev)
            deallocate (gch, chord, powner, mych, gidx, gkb, covered, mine, mlo_all, mhi_all)
            plo = newlo; phi = nboxes
        end do
        if (nboxes >= amr_max_blocks .and. proc_rank == 0) print '(A)', &
            & ' [amr] NOTE: block pool full during multi-level nesting; some boxes were not refined further'

    end subroutine s_amr_regrid_nest_children

    !> mine(kb): this rank holds a level-(lev-1) block overlapping parent kb; covered(kb): any rank does (one LOR; every block has
    !! one owner).
    impure subroutine s_amr_nest_mark_parents(boxes, plo, phi, lev, mine, covered)

        type(t_box), intent(in) :: boxes(:)
        integer, intent(in)     :: plo, phi, lev
        logical, intent(out)    :: mine(plo:), covered(plo:)
        integer                 :: obi, ob, kb

#ifdef MFC_MPI
        integer :: ierr
#endif

        mine = .false.
        do obi = 1, amr_n_my
            ob = amr_my_blk(obi)
            if (amr_block_level(ob) /= lev - 1) cycle
            do kb = plo, phi
                if (f_amr_boxes_overlap(boxes(kb)%lo, boxes(kb)%hi, amr_region_lo_all(:,ob), amr_region_hi_all(:, &
                    & ob))) mine(kb) = .true.
            end do
        end do
        covered = mine
#ifdef MFC_MPI
        if (num_procs > 1) call MPI_ALLREDUCE(MPI_IN_PLACE, covered, phi - plo + 1, MPI_LOGICAL, MPI_LOR, MPI_COMM_WORLD, ierr)
#endif

    end subroutine s_amr_nest_mark_parents

    !> Join children across parent seams. Where parent pb sits on parent pa's high face in dim d, and a child of each ends at its
    !! nesting window there with the same transverse extents (s_amr_nest_match_seams widens them to match), both are brought to the
    !! shared parent face (s_amr_nest_reach): the boxes on it become a fine-fine seam pair and the strip between the children is
    !! refined. The parent patch of such a box reaches amr_cpat_mar cells into the parent's ghosts, which the parents' own seam
    !! exchange fills. A closure that leaves a neighbour with a partly shared face is undone (a tile joins only if the tiles beside
    !! it do), as is one the block pool has no room for. One dim at a time, so a later dim sees the new extents and can close the
    !! corner where four parents meet. Replicated inputs: rank-invariant. Not with IB.
    impure subroutine s_amr_nest_close_seams(boxes, par, box_level, clo, nboxes, lev)

        type(t_box), intent(inout) :: boxes(:)
        integer, intent(inout)     :: par(:), box_level(:), nboxes
        integer, intent(in)        :: clo, lev
        integer                    :: a, b, d, i, k, nc, n0, cap
        integer, allocatable       :: cj(:,:)  !< per closure: the two boxes on the shared parent face (0: undone)
        logical                    :: changed, tr(3)

        if (ib .or. amr_cpat_mar > buff_size .or. nboxes <= clo) return
        allocate (cj(2, amr_max_blocks))
        do d = 1, num_dims
            cap = max(amr_maxc_fit(d)/amr_ref_ratio**(lev - 1), 1) - amr_cpat_mar  ! widest box that may still be extended
            if (cap < 0) cycle  ! a strip itself would break the level cap
            tr = [1, 2, 3] /= d
            call s_amr_nest_match_seams(boxes, par, clo, nboxes, d, lev)
            nc = 0; n0 = nboxes
            do a = clo, n0
                if (boxes(a)%hi(d) /= boxes(par(a))%hi(d) - amr_cpat_mar) cycle
                do b = clo, n0
                    if (boxes(par(b))%lo(d) /= boxes(par(a))%hi(d) + 1 .or. boxes(b)%lo(d) /= boxes(par(b))%lo(d) + amr_cpat_mar) &
                        & cycle
                    if (any(tr .and. (boxes(b)%lo /= boxes(a)%lo .or. boxes(b)%hi /= boxes(a)%hi))) cycle
                    if (nboxes + count([boxes(a)%hi(d) - boxes(a)%lo(d), &
                        & boxes(b)%hi(d) - boxes(b)%lo(d)] + 1 > cap) > amr_max_blocks) exit
                    nc = nc + 1
                    call s_amr_nest_reach(boxes, par, box_level, nboxes, a, d, 1, cap, cj(1, nc))
                    call s_amr_nest_reach(boxes, par, box_level, nboxes, b, d, -1, cap, cj(2, nc))
                    exit
                end do
            end do
            ! undo this dim's closures until every box on a parent face is compatible with its level
            changed = nc > 0
            do while (changed)
                changed = .false.
                do i = 1, nc
                    if (cj(1, i) == 0) cycle
                    if (f_amr_nest_fits(boxes, clo, nboxes, cj(1, i), d) .and. f_amr_nest_fits(boxes, clo, nboxes, cj(2, i), &
                        & d)) cycle
                    call s_amr_nest_retract(boxes, par, n0, cj(1, i), d, 1)
                    call s_amr_nest_retract(boxes, par, n0, cj(2, i), d, -1)
                    cj(1, i) = 0; changed = .true.
                end do
            end do
            ! drop the undone strips
            k = n0
            do i = n0 + 1, nboxes
                if (boxes(i)%hi(d) < boxes(i)%lo(d)) cycle
                k = k + 1; boxes(k) = boxes(i); par(k) = par(i); box_level(k) = box_level(i)
            end do
            nboxes = k
        end do

    end subroutine s_amr_nest_close_seams

    !> Before closing dim d: two children that end at their windows facing each other across a parent seam, overlapping but
    !! differing transversally, both widen to their transverse union (inside both windows and the level's slot cap) so the pair can
    !! close, unless that breaks compatibility with another box. Repeats so a chain of tiles ends with one extent. Refines more,
    !! never less: tags in the strip between the windows would otherwise stay on the parent level, a C/F face through the tagged
    !! feature.
    pure subroutine s_amr_nest_match_seams(boxes, par, clo, nboxes, d, lev)

        type(t_box), intent(inout) :: boxes(:)
        integer, intent(in)        :: par(:), clo, nboxes, d, lev
        type(t_box)                :: sa, sb
        integer                    :: a, b, alo(3), ahi(3), blo(3), bhi(3)
        logical                    :: changed, tr(3)

        tr = [1, 2, 3] /= d .and. amr_dim
        changed = .true.
        do while (changed)
            changed = .false.
            do a = clo, nboxes
                if (boxes(a)%hi(d) /= boxes(par(a))%hi(d) - amr_cpat_mar) cycle
                do b = clo, nboxes
                    if (boxes(par(b))%lo(d) /= boxes(par(a))%hi(d) + 1 .or. boxes(b)%lo(d) /= boxes(par(b))%lo(d) + amr_cpat_mar) &
                        & cycle
                    if (any(tr .and. (boxes(b)%lo > boxes(a)%hi .or. boxes(a)%lo > boxes(b)%hi))) cycle
                    if (all(.not. tr .or. (boxes(b)%lo == boxes(a)%lo .and. boxes(b)%hi == boxes(a)%hi))) cycle
                    call s_amr_nest_window(boxes(par(a)), alo, ahi); call s_amr_nest_window(boxes(par(b)), blo, bhi)
                    sa = boxes(a); sb = boxes(b)
                    boxes(a)%lo = merge(min(sa%lo, sb%lo), sa%lo, tr); boxes(a)%hi = merge(max(sa%hi, sb%hi), sa%hi, tr)
                    boxes(b)%lo = merge(boxes(a)%lo, sb%lo, tr); boxes(b)%hi = merge(boxes(a)%hi, sb%hi, tr)
                    if (any(tr .and. (boxes(a)%lo < max(alo, blo) .or. boxes(a)%hi > min(ahi, &
                        & bhi) .or. boxes(a)%hi - boxes(a)%lo + 1 > amr_maxc_fit/amr_ref_ratio**(lev - 1))) &
                        & .or. .not. (f_amr_nest_fits(boxes, clo, nboxes, a, d) .and. f_amr_nest_fits(boxes, clo, nboxes, b, &
                        & d))) then
                        boxes(a) = sa; boxes(b) = sb
                    else
                        changed = .true.
                    end if
                end do
            end do
        end do

    end subroutine s_amr_nest_match_seams

    !> Bring box k from its nesting window to its parent's edge in dim d on `side` (+1 high, -1 low): extend it, or, if it is wider
    !! than `cap`, append the strip between as its own tile. j = the box now on the edge.
    pure subroutine s_amr_nest_reach(boxes, par, box_level, nboxes, k, d, side, cap, j)

        type(t_box), intent(inout) :: boxes(:)
        integer, intent(inout)     :: par(:), box_level(:), nboxes
        integer, intent(in)        :: k, d, side, cap
        integer, intent(out)       :: j

        j = k
        if (boxes(k)%hi(d) - boxes(k)%lo(d) + 1 > cap) then
            nboxes = nboxes + 1; j = nboxes
            boxes(j) = boxes(k); par(j) = par(k); box_level(j) = box_level(k)
            boxes(j)%lo(d) = boxes(k)%hi(d) + 1; boxes(j)%hi(d) = boxes(k)%lo(d) - 1  ! the far bound is set below
        end if
        if (side > 0) then
            boxes(j)%hi(d) = boxes(par(k))%hi(d)
        else
            boxes(j)%lo(d) = boxes(par(k))%lo(d)
        end if

    end subroutine s_amr_nest_reach

    !> Undo s_amr_nest_reach for box j: a strip (j > n0) is emptied in dim d, an extended box goes back to its nesting window.
    pure subroutine s_amr_nest_retract(boxes, par, n0, j, d, side)

        type(t_box), intent(inout) :: boxes(:)
        integer, intent(in)        :: par(:), n0, j, d, side

        if (j > n0) then
            boxes(j)%hi(d) = boxes(j)%lo(d) - 1
        else if (side > 0) then
            boxes(j)%hi(d) = boxes(par(j))%hi(d) - amr_cpat_mar
        else
            boxes(j)%lo(d) = boxes(par(j))%lo(d) + amr_cpat_mar
        end if

    end subroutine s_amr_nest_retract

    !> Box j is compatible with every other box of clo..chi (those emptied in dim d aside).
    pure logical function f_amr_nest_fits(boxes, clo, chi, j, d) result(ok)

        type(t_box), intent(in) :: boxes(:)
        integer, intent(in)     :: clo, chi, j, d
        integer                 :: k

        ok = .true.
        do k = clo, chi
            if (k == j .or. boxes(k)%hi(d) < boxes(k)%lo(d)) cycle
            ok = ok .and. f_amr_boxes_compatible(boxes(j)%lo, boxes(j)%hi, boxes(k)%lo, boxes(k)%hi)
        end do

    end function f_amr_nest_fits

    !> Same-level box kk shares box k's whole face in dim d on `side` (+1 high, -1 low).
    pure logical function f_amr_box_seam(boxes, nboxes, box_level, k, d, side) result(seam)

        type(t_box), intent(in) :: boxes(:)
        integer, intent(in)     :: nboxes, box_level(:), k, d, side
        integer                 :: kk

        seam = .false.
        do kk = 1, nboxes
            if (seam) exit
            if (box_level(kk) /= box_level(k)) cycle
            if (merge(boxes(kk)%lo(d) - boxes(k)%hi(d), boxes(k)%lo(d) - boxes(kk)%hi(d), side > 0) /= 1) cycle
            seam = all((boxes(kk)%lo == boxes(k)%lo .and. boxes(kk)%hi == boxes(k)%hi) .or. [1, 2, 3] == d)
        end do

    end function f_amr_box_seam

    !> Proper nesting of level >= 2 box k: it overlaps one parent-level box and each of its faces lies inside that parent's nesting
    !! window, or on the parent's edge as a seam with a same-level box (s_amr_nest_close_seams).
    pure logical function f_amr_nested(boxes, nboxes, box_level, k) result(ok)

        type(t_box), intent(in) :: boxes(:)
        integer, intent(in)     :: nboxes, box_level(:), k
        integer                 :: kk, d, npar, mlo(3), mhi(3)

        ok = .true.; npar = 0
        do kk = 1, nboxes
            if (box_level(kk) /= box_level(k) - 1) cycle
            if (.not. f_amr_boxes_overlap(boxes(k)%lo, boxes(k)%hi, boxes(kk)%lo, boxes(kk)%hi)) cycle
            npar = npar + 1
            call s_amr_nest_window(boxes(kk), mlo, mhi)
            do d = 1, num_dims
                if (boxes(k)%lo(d) < mlo(d)) ok = ok .and. boxes(k)%lo(d) == boxes(kk)%lo(d) .and. f_amr_box_seam(boxes, nboxes, &
                    & box_level, k, d, -1)
                if (boxes(k)%hi(d) > mhi(d)) ok = ok .and. boxes(k)%hi(d) == boxes(kk)%hi(d) .and. f_amr_box_seam(boxes, nboxes, &
                    & box_level, k, d, 1)
            end do
        end do
        ok = ok .and. npar == 1

    end function f_amr_nested

    !> True iff two same-level blocks can coexist: disjoint, and either >= 2 empty coarse cells apart or face-adjacent with an exact
    !! transverse match. Mirrors s_amr_check_seam_topology (m_amr_regrid).
    pure logical function f_amr_boxes_compatible(alo, ahi, blo, bhi) result(ok)

        integer, intent(in) :: alo(3), ahi(3), blo(3), bhi(3)
        integer             :: d, t, gap
        logical             :: tmatch, tover

        ok = .true.
        if (all(alo <= bhi .and. blo <= ahi)) then; ok = .false.; return; end if
        do d = 1, 3
            if (.not. amr_dim(d)) cycle
            gap = max(blo(d) - ahi(d), alo(d) - bhi(d)) - 1  ! empty cells along d (< 0: overlap)
            if (gap >= 2 .or. gap < 0) cycle
            tover = .true.; tmatch = .true.
            do t = 1, 3
                if (t == d .or. .not. amr_dim(t)) cycle
                tover = tover .and. alo(t) <= bhi(t) .and. blo(t) <= ahi(t)
                tmatch = tmatch .and. alo(t) == blo(t) .and. ahi(t) == bhi(t)
            end do
            if (tover .and. .not. (gap == 0 .and. tmatch)) then; ok = .false.; return; end if
        end do

    end function f_amr_boxes_compatible

    !> The nesting window of a parent: its box inset by amr_cpat_mar, so a child's ghost prolongation reads valid parent interior.
    !! Axisymmetric: not at the axis, where the child's patch rows below it mirror the parent's (s_amr_axis_mirror_patch).
    pure subroutine s_amr_nest_window(box, mlo, mhi)

        type(t_box), intent(in) :: box
        integer, intent(out)    :: mlo(3), mhi(3)

        mlo = box%lo + merge(amr_cpat_mar, 0, amr_dim); mhi = box%hi - merge(amr_cpat_mar, 0, amr_dim)
        if (amr_axis_bc /= 0 .and. box%lo(2) == 0) mlo(2) = 0

    end subroutine s_amr_nest_window

    !> Too small to nest a child in some active dimension.
    pure logical function f_amr_nest_window_empty(lo, hi) result(e)

        integer, intent(in) :: lo(3), hi(3)

        e = any(amr_dim .and. hi < lo)

    end function f_amr_nest_window_empty

    !> Pass 1 for one parent: tag its window from owned level-(lev-1) blocks (amr_block_level still holds the old levels). IB: also
    !! mark the body bbox with margin max(amr_buf, 4) + amr_cpat_mar, so the clamp to the window keeps a full image-point stencil.
    impure subroutine s_amr_nest_tag_parent(box, lev, mlo, mhi, gwin, covered)

        type(t_box), intent(in) :: box
        integer, intent(in)     :: lev, mlo(3), mhi(3)
        logical, intent(out)    :: gwin(mlo(1):,mlo(2):,mlo(3):)
        logical, intent(inout)  :: covered
        integer                 :: obi, ob, ib_i, bb_lo(3), bb_hi(3)
        logical                 :: any_tag

        gwin = .false.; any_tag = .false.
        do obi = 1, amr_n_my
            ob = amr_my_blk(obi)
            if (amr_block_level(ob) /= lev - 1) cycle
            if (.not. f_amr_boxes_overlap(box%lo, box%hi, amr_region_lo_all(:,ob), amr_region_hi_all(:,ob))) cycle
            call s_amr_tag_child_from_fine(ob, mlo, mhi, gwin, any_tag)
        end do
        if (.not. ib) return
        do ib_i = 1, num_ibs
            call s_amr_body_bbox(ib_i, max(amr_buf, 4) + amr_cpat_mar, bb_lo, bb_hi)
            bb_lo = max(bb_lo, mlo); bb_hi = min(bb_hi, mhi)
            if (f_amr_nest_window_empty(bb_lo, bb_hi)) cycle
            covered = .true.
            gwin(bb_lo(1):bb_hi(1),bb_lo(2):bb_hi(2),bb_lo(3):bb_hi(3)) = .true.
        end do

    end subroutine s_amr_nest_tag_parent

    !> Route each parent's (index, kb) pairs to its clustering owner with a stable counting sort by owner. Serial: the send list is
    !! the gathered list.
    impure subroutine s_amr_nest_route_pairs(powner, plo, sidx, skb, nloc, gidx, gkb, ntot)

        integer, intent(in)                    :: plo, powner(plo:)
        integer(8), allocatable, intent(inout) :: sidx(:)
        integer, allocatable, intent(inout)    :: skb(:)
        integer, intent(in)                    :: nloc
        integer(8), allocatable, intent(out)   :: gidx(:)
        integer, allocatable, intent(out)      :: gkb(:)
        integer, intent(out)                   :: ntot

#ifdef MFC_MPI
        integer                 :: i, ip, ierr
        integer, allocatable    :: rcnt(:), rdsp(:), scnt(:), sdsp(:), phead(:), pord(:), tkb(:)
        integer(8), allocatable :: tidx(:)
#endif

        if (.not. allocated(sidx)) allocate (sidx(0), skb(0))  ! this rank owned no tags at this level
#ifdef MFC_MPI
        if (num_procs > 1) then
            allocate (rcnt(num_procs), rdsp(num_procs), scnt(num_procs), sdsp(num_procs), phead(num_procs), pord(max(nloc, 1)))
            allocate (tidx(max(nloc, 1)), tkb(max(nloc, 1)))
            phead = 0
            do i = 1, nloc
                ip = powner(skb(i)) + 1; phead(ip) = phead(ip) + 1
            end do
            scnt = phead
            sdsp(1) = 0
            do ip = 2, num_procs
                sdsp(ip) = sdsp(ip - 1) + scnt(ip - 1)
            end do
            phead = sdsp + 1
            do i = 1, nloc
                ip = powner(skb(i)) + 1; pord(phead(ip)) = i; phead(ip) = phead(ip) + 1
            end do
            do i = 1, nloc
                tidx(i) = sidx(pord(i)); tkb(i) = skb(pord(i))
            end do
            call MPI_ALLTOALL(scnt, 1, MPI_INTEGER, rcnt, 1, MPI_INTEGER, MPI_COMM_WORLD, ierr)
            rdsp(1) = 0
            do ip = 2, num_procs
                rdsp(ip) = rdsp(ip - 1) + rcnt(ip - 1)
            end do
            ntot = rdsp(num_procs) + rcnt(num_procs)
            allocate (gidx(max(ntot, 1)), gkb(max(ntot, 1)))
            call MPI_ALLTOALLV(tidx, scnt, sdsp, MPI_INTEGER8, gidx, rcnt, rdsp, MPI_INTEGER8, MPI_COMM_WORLD, ierr)
            call MPI_ALLTOALLV(tkb, scnt, sdsp, MPI_INTEGER, gkb, rcnt, rdsp, MPI_INTEGER, MPI_COMM_WORLD, ierr)
            deallocate (sidx, skb)
            return
        end if
#endif
        call move_alloc(sidx, gidx); call move_alloc(skb, gkb)
        ntot = nloc

    end subroutine s_amr_nest_route_pairs

    !> Pass 2 for one parent: rebuild its dense window from the routed pairs with gkb == kb (dedups replicated tags) and extract the
    !! tags in (k,j,i) order. The int8 decode matches s_amr_pack_gwin_pairs.
    impure subroutine s_amr_nest_window_tags(kb, mlo, mhi, gidx, gkb, ntot, ctags, nct)

        integer, intent(in)               :: kb, mlo(3), mhi(3), ntot, gkb(:)
        integer(8), intent(in)            :: gidx(:)
        integer, allocatable, intent(out) :: ctags(:,:)
        integer, intent(out)              :: nct
        logical, allocatable              :: gwin(:,:,:)
        integer                           :: i, gi, gj, gk
        integer(8)                        :: jrem

        allocate (gwin(mlo(1):mhi(1),mlo(2):mhi(2),mlo(3):mhi(3)))
        gwin = .false.
        do i = 1, ntot
            if (gkb(i) /= kb) cycle
            gk = int(gidx(i)/(int(m_glb + 1, 8)*int(n_glb + 1, 8)))
            jrem = gidx(i) - int(gk, 8)*int(m_glb + 1, 8)*int(n_glb + 1, 8)
            gj = int(jrem/int(m_glb + 1, 8))
            gi = int(jrem - int(gj, 8)*int(m_glb + 1, 8))
            gwin(gi, gj, gk) = .true.
        end do
        nct = count(gwin)
        allocate (ctags(3, max(nct, 1)))
        nct = 0
        do gk = mlo(3), mhi(3); do gj = mlo(2), mhi(2); do gi = mlo(1), mhi(1)
            if (gwin(gi, gj, gk)) then
                nct = nct + 1
                ctags(1, nct) = gi; ctags(2, nct) = gj; ctags(3, nct) = gk
            end if
        end do; end do; end do

    end subroutine s_amr_nest_window_tags

    !> Cluster a parent's tagged cells into children, padded by amr_buf and clamped into the nesting window. IB: expand over bodies
    !! and re-clamp (the window already holds the body plus margin).
    impure subroutine s_amr_nest_cluster_children(ctags, nct, mlo, mhi, lev, kb, mych, nmych)

        integer, intent(inout)   :: ctags(:,:), mych(:,:), nmych
        integer, intent(in)      :: nct, mlo(3), mhi(3), lev, kb
        type(t_box), allocatable :: cboxes(:)
        integer                  :: ncb, kc, clo(3), chi(3)

        call s_amr_cluster(ctags, nct, cboxes, ncb, .false.)
        do kc = 1, ncb
            clo = cboxes(kc)%lo; chi = cboxes(kc)%hi
            call s_amr_nest_clamp(clo, chi, mlo, mhi, amr_buf)
            ! axisymmetric: a child reaching the axis margin of a parent on the axis rests on the axis (as level-1 boxes do)
            if (amr_axis_bc /= 0 .and. mlo(2) == 0 .and. clo(2) < buff_size) clo(2) = 0
            if (ib) then
                call s_amr_expand_box_over_bodies(clo, chi)
                call s_amr_nest_clamp(clo, chi, mlo, mhi, 0)
            end if
            call s_amr_nest_emit(clo, chi, lev, kb, mych, nmych)
        end do
        if (allocated(cboxes)) deallocate (cboxes)

    end subroutine s_amr_nest_cluster_children

    !> Brand-new region (no old fine data yet): a centred inset so the child still appears this regrid.
    impure subroutine s_amr_nest_inset_child(box, lev, kb, mych, nmych)

        type(t_box), intent(in) :: box
        integer, intent(in)     :: lev, kb
        integer, intent(inout)  :: mych(:,:), nmych
        integer                 :: ins(3), clo(3), chi(3)

        ins = merge(max((box%hi - box%lo + 1)/4, amr_cpat_mar), 0, amr_dim)
        clo = box%lo + ins; chi = box%hi - ins
        if (f_amr_nest_window_empty(clo, chi)) return
        call s_amr_nest_emit(clo, chi, lev, kb, mych, nmych)

    end subroutine s_amr_nest_inset_child

    !> Pad a child by `pad` and clamp it into the nesting window; collapsed dims are pinned to 0.
    pure subroutine s_amr_nest_clamp(clo, chi, mlo, mhi, pad)

        integer, intent(inout) :: clo(3), chi(3)
        integer, intent(in)    :: mlo(3), mhi(3), pad

        clo = merge(max(clo - pad, mlo), 0, amr_dim); chi = merge(min(chi + pad, mhi), 0, amr_dim)

    end subroutine s_amr_nest_clamp

    !> Tile a child to the level's slot cap, amr_maxc_fit/amr_ref_ratio**(lev-1) coarse cells, and append the tiles to this rank's
    !! list.
    impure subroutine s_amr_nest_emit(clo, chi, lev, kb, mych, nmych)

        integer, intent(in)    :: clo(3), chi(3), lev, kb
        integer, intent(inout) :: mych(:,:), nmych
        type(t_box)            :: tiles(amr_max_blocks)
        integer                :: nt, capped, it

        nt = 0; capped = 0
        call s_amr_tile_box(clo, chi, tiles, nt, amr_max_blocks, capped, amr_maxc_fit/amr_ref_ratio**(lev - 1))
        do it = 1, nt
            if (nmych + 1 > amr_max_blocks) then
                ! refinement is dropped: warn once
                if (.not. amr_child_dropped) then
                    write (0, '(A,I0,A)') ' [amr] WARNING: nested refinement dropped, box capacity amr_max_blocks = ', &
                           & amr_max_blocks, ' reached; raise amr_max_blocks'
                    amr_child_dropped = .true.
                end if
                exit
            end if
            nmych = nmych + 1
            mych(1:3,nmych) = tiles(it)%lo; mych(4:6,nmych) = tiles(it)%hi; mych(7, nmych) = kb
        end do

    end subroutine s_amr_nest_emit

    !> Assemble every rank's children (7 ints each: lo, hi, parent kb) and order them by parent kb with a stable counting sort:
    !! chord(1:ntot) indexes gch in the canonical (kb ascending, emission) order.
    impure subroutine s_amr_nest_gather_children(mych, nmych, plo, phi, gch, chord, ntot)

        integer, intent(in)               :: mych(:,:), nmych, plo, phi
        integer, allocatable, intent(out) :: gch(:,:), chord(:)
        integer, intent(out)              :: ntot
        integer, allocatable              :: chhead(:)
        integer                           :: ich, jch, kb

#ifdef MFC_MPI
        integer              :: ip, ierr
        integer, allocatable :: rcnt(:), rdsp(:)

        if (num_procs > 1) then
            allocate (rcnt(num_procs), rdsp(num_procs))
            call MPI_ALLGATHER(nmych, 1, MPI_INTEGER, rcnt, 1, MPI_INTEGER, MPI_COMM_WORLD, ierr)
            rdsp(1) = 0
            do ip = 2, num_procs
                rdsp(ip) = rdsp(ip - 1) + rcnt(ip - 1)
            end do
            ntot = rdsp(num_procs) + rcnt(num_procs)
            allocate (gch(7, max(ntot, 1)))
            rcnt = rcnt*7; rdsp = rdsp*7
            call MPI_ALLGATHERV(mych, nmych*7, MPI_INTEGER, gch, rcnt, rdsp, MPI_INTEGER, MPI_COMM_WORLD, ierr)
        else
#endif
            ntot = nmych
            allocate (gch(7, max(ntot, 1))); gch(:,1:ntot) = mych(:,1:ntot)
#ifdef MFC_MPI
        end if
#endif
        allocate (chhead(plo:phi), chord(max(ntot, 1)))
        chhead = 0
        do ich = 1, ntot
            chhead(gch(7, ich)) = chhead(gch(7, ich)) + 1
        end do
        jch = 1
        do kb = plo, phi
            ich = chhead(kb); chhead(kb) = jch; jch = jch + ich
        end do
        do ich = 1, ntot
            kb = gch(7, ich)
            chord(chhead(kb)) = ich; chhead(kb) = chhead(kb) + 1
        end do

    end subroutine s_amr_nest_gather_children

    !> Sensor-on-fine child tagging: OR the tags of an old fine block into an L0 tag grid over a parent window, on the device (the
    !! pressure and temperature sensors evaluate the tagged variable on the host). One-sided differences at the fine edges avoid
    !! stale ghosts.
    impure subroutine s_amr_tag_child_from_fine(ob, win_lo, win_hi, ctag, any_tag)

        integer, intent(in)    :: ob, win_lo(3), win_hi(3)
        logical, intent(inout) :: ctag(win_lo(1):,win_lo(2):,win_lo(3):)
        logical, intent(inout) :: any_tag
        integer                :: rr, ci, cj, ck, fi, fj, fk, d1, d2, d3, fm1, fm2, fm3, olo(3), lo(3), hi(3), loc, r2, r3, tv
        integer                :: c(3), ip(3), im(3)
        real(wp)               :: g, eps
        logical                :: tagged
        logical, allocatable   :: tg(:,:,:)
        real(wp), allocatable  :: rf(:,:,:)  !< the tagged variable on the block, one evaluation per fine cell

        rr = amr_slots(ob)%amr_ref_ratio
        olo = amr_region_lo_all(:,ob)
        fm1 = amr_slots(ob)%m; fm2 = amr_slots(ob)%n; fm3 = amr_slots(ob)%p
        lo = merge(max(win_lo, amr_region_lo_all(:,ob)), 0, amr_dim); hi = merge(min(win_hi, amr_region_hi_all(:,ob)), 0, amr_dim)
        if (any(lo > hi)) return
        loc = amr_loc_of(ob); eps = amr_tag_eps; tv = amr_tag_var
        r2 = merge(rr - 1, 0, n_glb > 0); r3 = merge(rr - 1, 0, p_glb > 0)
        @:ALLOCATE(tg(lo(1):hi(1), lo(2):hi(2), lo(3):hi(3)), rf(0:fm1, 0:fm2, 0:fm3))
        if (tv == 4 .or. tv == 6) then
            $:GPU_UPDATE(host='[amr_cons_st(:, :, :, :, loc)]')
            do fk = 0, fm3
                do fj = 0, fm2
                    do fi = 0, fm1
                        rf(fi, fj, fk) = f_amr_tag_val_st(loc, fi, fj, fk)
                    end do
                end do
            end do
            $:GPU_UPDATE(device='[rf]')
        else if (tv /= 5) then
            $:GPU_PARALLEL_LOOP(collapse=3, copyin='[loc, fm1, fm2, fm3]')
            do fk = 0, fm3
                do fj = 0, fm2
                    do fi = 0, fm1
                        rf(fi, fj, fk) = f_amr_tag_cons_st(loc, fi, fj, fk)
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
        end if
        $:GPU_PARALLEL_LOOP(collapse=3, private='[tagged, fi, fj, fk, g, d1, d2, d3, c, ip, im]', copyin='[olo, lo, hi, rr, r2, &
                            & r3, loc, eps, fm1, fm2, fm3, tv]')
        do ck = lo(3), hi(3)
            do cj = lo(2), hi(2)
                do ci = lo(1), hi(1)
                    tagged = .false.
                    do d3 = 0, r3
                        fk = (ck - olo(3))*rr + d3
                        do d2 = 0, r2
                            fj = (cj - olo(2))*rr + d2
                            do d1 = 0, rr - 1
                                fi = (ci - olo(1))*rr + d1
                                c(1) = fi; c(2) = fj; c(3) = fk
                                ip(1) = min(fi + 1, fm1); ip(2) = min(fj + 1, fm2); ip(3) = min(fk + 1, fm3)
                                im = max(c - 1, 0)
                                if (tv == 5) then
                                    g = f_amr_tag_vort_st(loc, c, im, ip)
                                else
                                    g = f_amr_tag_ind(rf(ip(1), fj, fk), rf(fi, fj, fk), rf(im(1), fj, fk))
                                    if (n > 0) g = max(g, f_amr_tag_ind(rf(fi, ip(2), fk), rf(fi, fj, fk), rf(fi, im(2), fk)))
                                    if (p > 0) g = max(g, f_amr_tag_ind(rf(fi, fj, ip(3)), rf(fi, fj, fk), rf(fi, fj, im(3))))
                                end if
                                if (g > eps) tagged = .true.
                            end do
                        end do
                    end do
                    tg(ci, cj, ck) = tagged
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()
        $:GPU_UPDATE(host='[tg]')
        ctag(lo(1):hi(1),lo(2):hi(2),lo(3):hi(3)) = ctag(lo(1):hi(1),lo(2):hi(2),lo(3):hi(3)) .or. tg
        any_tag = any_tag .or. any(tg)
        @:DEALLOCATE(tg, rf)

    end subroutine s_amr_tag_child_from_fine

    !> Level-0 tags over the window [lo, hi] (the tagged variable's jump, or vorticity): tag_grid(0:m, 0:n, 0:p) on the host. Kept
    !! beside the tag functions: NVHPC 26.9 -mp at -march=sapphirerapids crashes (fort2 signal 11) compiling m_amr_regrid's later
    !! kernels when these calls are inlined there.
    impure subroutine s_amr_tag_base(q_cons_base, lo, hi, tag_grid)

        type(scalar_field), dimension(sys_size), intent(in) :: q_cons_base
        integer, intent(in)                                 :: lo(3), hi(3)
        logical, allocatable, intent(inout)                 :: tag_grid(:,:,:)
        integer                                             :: ci, cj, ck, h(3), c(3), im(3), ip(3)
        integer                                             :: l1, l2, l3, u1, u2, u3, tv, i
        real(wp)                                            :: g, eps
        real(wp), allocatable                               :: r(:,:,:)  !< the tagged variable, one evaluation per cell
        logical, allocatable                                :: tg(:,:,:)

        l1 = lo(1); l2 = lo(2); l3 = lo(3); u1 = hi(1); u2 = hi(2); u3 = hi(3)
        h = merge(1, 0, amr_dim)
        tv = amr_tag_var; eps = amr_tag_eps
        @:ALLOCATE(tg(0:m, 0:n, 0:p), r(l1 - h(1):u1 + h(1), l2 - h(2):u2 + h(2), l3 - h(3):u3 + h(3)))
        if (tv == 4 .or. tv == 6) then
            ! pressure and temperature: the mixture rule runs on the host
            do i = 1, sys_size
                $:GPU_UPDATE(host='[q_cons_base(i)%sf]')
            end do
            do ck = l3 - h(3), u3 + h(3)
                do cj = l2 - h(2), u2 + h(2)
                    do ci = l1 - h(1), u1 + h(1)
                        r(ci, cj, ck) = f_amr_tag_val_sf(q_cons_base, ci, cj, ck)
                    end do
                end do
            end do
            $:GPU_UPDATE(device='[r]')
        else if (tv /= 5) then
            $:GPU_PARALLEL_LOOP(collapse=3, copyin='[h]')
            do ck = l3 - h(3), u3 + h(3)
                do cj = l2 - h(2), u2 + h(2)
                    do ci = l1 - h(1), u1 + h(1)
                        r(ci, cj, ck) = f_amr_tag_cons_sf(q_cons_base, ci, cj, ck)
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
        end if
        $:GPU_PARALLEL_LOOP(collapse=3, private='[g, c, im, ip]', copyin='[h, tv, eps, l1, l2, l3, u1, u2, u3]')
        do ck = 0, p
            do cj = 0, n
                do ci = 0, m
                    g = 0._wp
                    if (ci >= l1 .and. ci <= u1 .and. cj >= l2 .and. cj <= u2 .and. ck >= l3 .and. ck <= u3) then
                        if (tv == 5) then
                            c(1) = ci; c(2) = cj; c(3) = ck; im = c - h; ip = c + h
                            g = f_amr_tag_vort_sf(q_cons_base, c, im, ip)
                        else
                            ! jump of the tagged variable, max over the active dimensions
                            g = f_amr_tag_ind(r(ci + 1, cj, ck), r(ci, cj, ck), r(ci - 1, cj, ck))
                            if (n > 0) g = max(g, f_amr_tag_ind(r(ci, cj + 1, ck), r(ci, cj, ck), r(ci, cj - 1, ck)))
                            if (p > 0) g = max(g, f_amr_tag_ind(r(ci, cj, ck + 1), r(ci, cj, ck), r(ci, cj, ck - 1)))
                        end if
                    end if
                    tg(ci, cj, ck) = g > eps
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()
        $:GPU_UPDATE(host='[tg]')
        allocate (tag_grid(0:m,0:n,0:p)); tag_grid = tg
        @:DEALLOCATE(tg, r)

    end subroutine s_amr_tag_base

    !> The tagged variable at one cell (amr_tag_var): 1 total density (sum of the continuity variables), 2 volume fraction of fluid
    !! 1, 3 velocity magnitude, 4 pressure and 6 temperature (both from s_compute_pressure, as the solver's primitives), 7 mass
    !! fraction of species amr_tag_species. `_st` reads the flat store, `_sf` the level-0 field. f_amr_tag_cons (device) covers the
    !! variables read off the conserved state; f_amr_tag_val (host) adds 4 and 6, whose mixture rule is not callable from a device
    !! routine on Cray OpenACC. The vorticity (5) has its own stencil, f_amr_tag_vort.
    #:for RSFX, RSRC in [('st', 'amr_cons_st'), ('sf', '')]
        #:set RARG = 'loc' if RSRC else 'q'
        #:set QPRE = 'real(amr_cons_st(ci, cj, ck, ' if RSRC else 'real(q('
        #:set QPOST = ', loc), wp)' if RSRC else ')%sf(ci, cj, ck), wp)'
        function f_amr_tag_cons_${RSFX}$(${RARG}$, ci, cj, ck) result(r)

            $:GPU_ROUTINE(function_name='f_amr_tag_cons_' + RSFX, parallelism='[seq]', cray_inline=True)
            #:if RSRC
                integer, intent(in) :: loc  !< flat-store slot
            #:else
                type(scalar_field), dimension(sys_size), intent(in) :: q
            #:endif
            integer, intent(in) :: ci, cj, ck
            real(wp)            :: r, u2
            integer             :: f

            r = 0._wp
            if (amr_tag_var == 2) then
                r = ${QPRE}$eqn_idx%adv%beg${QPOST}$
                return
            end if
            do f = eqn_idx%cont%beg, eqn_idx%cont%end
                r = r + ${QPRE}$f${QPOST}$
            end do
            if (amr_tag_var == 7) then
                r = ${QPRE}$eqn_idx%species%beg + amr_tag_species - 1${QPOST}$/max(r, 1.e-30_wp)
            else if (amr_tag_var == 3) then
                u2 = 0._wp
                do f = eqn_idx%mom%beg, eqn_idx%mom%end
                    u2 = u2 + ${QPRE}$f${QPOST}$**2
                end do
                r = sqrt(u2)/max(r, 1.e-30_wp)
            end if

        end function f_amr_tag_cons_${RSFX}$

        function f_amr_tag_val_${RSFX}$(${RARG}$, ci, cj, ck) result(r)

            #:if RSRC
                integer, intent(in) :: loc  !< flat-store slot
            #:else
                type(scalar_field), dimension(sys_size), intent(in) :: q
            #:endif
            integer, intent(in) :: ci, cj, ck
            real(wp)            :: r, u2, gam, pinf, qv, T, gk, ee, pm, p, alf
            real(wp)            :: Ys(num_species)
            integer             :: f
            #:if not MFC_CASE_OPTIMIZATION and USING_AMD
                real(wp), dimension(amd_num_fluids_max) :: ar, al, gs
            #:else
                real(wp), dimension(num_fluids) :: ar, al, gs
            #:endif

            r = f_amr_tag_cons_${RSFX}$(${RARG}$, ci, cj, ck)
            if (amr_tag_var /= 4 .and. amr_tag_var /= 6) return
            u2 = 0._wp
            do f = eqn_idx%mom%beg, eqn_idx%mom%end
                u2 = u2 + ${QPRE}$f${QPOST}$**2
            end do
            ar = 0._wp; al = 0._wp; gs = 0._wp
            do f = 1, num_fluids
                ar(f) = ${QPRE}$eqn_idx%cont%beg + f - 1${QPOST}$
                al(f) = ${QPRE}$eqn_idx%adv%beg + f - 1${QPOST}$
                gs(f) = fluid_pp(f)%G
            end do
            call s_convert_species_to_mixture_variables_kernel(r, gam, pinf, qv, al, ar, G_K=gk, G=gs)
            ee = 0._wp
            if (hypoelasticity) then
                do f = eqn_idx%stress%beg, eqn_idx%stress%end
                    ee = ee + f_elastic_energy(${QPRE}$f${QPOST}$/r, gk, ${IS_SHEAR('f')}$)
                end do
            end if
            pm = 0._wp
            if (mhd) then
                do f = eqn_idx%B%beg, eqn_idx%B%end
                    pm = pm + ${QPRE}$f${QPOST}$**2
                end do
                pm = 0.5_wp*(pm + merge(Bx0**2, 0._wp, n_glb == 0))
            end if
            Ys = 0._wp
            if (chemistry) then
                do f = 1, num_species
                    Ys(f) = ${QPRE}$eqn_idx%species%beg + f - 1${QPOST}$
                end do
            end if
            alf = 0._wp; if (bubbles_euler) alf = ${QPRE}$eqn_idx%alf${QPOST}$
            T = dflt_T_guess
            call s_compute_pressure(real(${QPRE}$eqn_idx%E${QPOST}$, stp), real(alf, stp), 0.5_wp*u2/max(r, 1.e-30_wp), pinf, &
                                    & gam, r, qv, Ys, p, T, ee, pm)
            r = merge(T, p, amr_tag_var == 6)

        end function f_amr_tag_val_${RSFX}$

        !> Cell-scaled vorticity magnitude |curl u|*dx at cell c (amr_tag_var = 5), from the velocity differences between its
        !! neighbours im and ip along each direction (im = ip - 1 at a clamped block edge: a one-sided difference).
        function f_amr_tag_vort_${RSFX}$(${RARG}$, c, im, ip) result(w)

            $:GPU_ROUTINE(function_name='f_amr_tag_vort_' + RSFX, parallelism='[seq]', cray_inline=True)
            #:if RSRC
                integer, intent(in) :: loc  !< flat-store slot
            #:else
                type(scalar_field), dimension(sys_size), intent(in) :: q
            #:endif
            integer, intent(in) :: c(3), im(3), ip(3)
            real(wp)            :: w, rho, wt, hr(3)
            real(wp)            :: du(3, 3)  !< du(a, d) = dx*d(u_a)/d(x_d)
            integer             :: a, d, s, f, ci, cj, ck, e(3)

            hr = 1._wp
            if (n > 0) hr(2) = dx(0)/dy(0)
            if (p > 0) hr(3) = dx(0)/dz(0)
            du = 0._wp
            do d = 1, num_dims
                do s = -1, 1, 2
                    e = c; e(d) = merge(ip(d), im(d), s > 0)
                    ci = e(1); cj = e(2); ck = e(3)
                    rho = 0._wp
                    do f = eqn_idx%cont%beg, eqn_idx%cont%end
                        rho = rho + ${QPRE}$f${QPOST}$
                    end do
                    wt = real(s, wp)*hr(d)/(real(ip(d) - im(d), wp)*max(rho, 1.e-30_wp))
                    do a = 1, min(3, eqn_idx%mom%end - eqn_idx%mom%beg + 1)
                        du(a, d) = du(a, d) + wt*${QPRE}$eqn_idx%mom%beg + a - 1${QPOST}$
                    end do
                end do
            end do
            w = sqrt((du(3, 2) - du(2, 3))**2 + (du(1, 3) - du(3, 1))**2 + (du(2, 1) - du(1, 2))**2)

        end function f_amr_tag_vort_${RSFX}$
    #:endfor

    !> Tag indicator from the tagged variable at i+1, i, i-1: central difference over 2*r_i, or with amr_tag_abs the larger absolute
    !! face jump.
    pure real(wp) function f_amr_tag_ind(rp, r0, rm) result(v)
        $:GPU_ROUTINE(function_name='f_amr_tag_ind', parallelism='[seq]', cray_inline=True)
        real(wp), intent(in) :: rp, r0, rm

        if (amr_tag_abs) then
            v = max(abs(rp - r0), abs(r0 - rm))
        else
            v = abs(rp - rm)/(2._wp*max(abs(r0), 1.e-30_wp))
        end if

    end function f_amr_tag_ind

end module m_amr_nest
