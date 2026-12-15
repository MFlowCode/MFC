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
    use m_amr_distribution, only: s_amr_sort_by_key
    use m_variables_conversion, only: s_convert_species_to_mixture_variables_kernel, s_compute_pressure, f_elastic_energy
    use m_thermochem, only: num_species
    use m_amr, only: amr_slots, amr_cons_st, amr_loc_of, amr_my_blk, amr_n_my, s_amr_refresh_my_blocks, amr_maxc_fit, &
        & amr_cpat_mar, amr_dom_bc, s_amr_body_bbox, s_amr_expand_box_over_bodies, s_amr_tile_box, f_amr_boxes_overlap, &
        & f_amr_level_pad

    implicit none

    private
    public :: s_amr_regrid_nest_children, f_amr_boxes_compatible, f_amr_nested, s_amr_tag_base

    !> Nested children were dropped for lack of block capacity (warn once per regrid)
    logical :: amr_child_dropped = .false.

contains

    !> Regrid phase 3b: nest level-l children for l = 2..amr_max_level (parents first) and set box_level. Each level is clustered
    !! against the union of its parent-level boxes: a child's extent is the density-gradient sensor on the old parent-level fine
    !! solution (a new region with no fine data gets a centred inset), restricted to the window of cells whose amr_cpat_mar cube
    !! lies in that union. Each child is then cut at every parent face crossing it, so the pieces have one parent each and meet on
    !! exact seams. Every rank clusters the same gathered, sorted tags, so the list and its truncation are rank-invariant.
    impure subroutine s_amr_regrid_nest_children(boxes, nboxes, box_level)

        type(t_box), allocatable, intent(inout) :: boxes(:)
        integer, intent(inout)                  :: nboxes, box_level(:)
        type(t_box), allocatable                :: grown(:), cboxes(:)
        integer                                 :: lev, plo, phi, newlo, nct, ncb, kc, clo(3), chi(3), d, nglb(3)
        integer, allocatable                    :: ctags(:,:)
        logical, allocatable                    :: mine(:), covered(:)
        logical                                 :: ok

        nglb = [m_glb, n_glb, p_glb]
        box_level(1:nboxes) = 1
        if (amr_max_level < 2) return
        amr_child_dropped = .false.

        ! grow to amr_max_blocks for the appends (the IB path leaves boxes at the cluster count)
        if (size(boxes) < amr_max_blocks) then
            allocate (grown(amr_max_blocks)); grown(1:nboxes) = boxes(1:nboxes); call move_alloc(grown, boxes)
        end if
        call s_amr_refresh_my_blocks()

        plo = 1; phi = nboxes  ! parents
        do lev = 2, amr_max_level
            if (phi < plo) exit
            newlo = nboxes + 1
            allocate (covered(plo:phi), mine(plo:phi))
            call s_amr_nest_mark_parents(boxes, plo, phi, lev, mine, covered)
            call s_amr_nest_union_tags(boxes, plo, phi, lev, covered, ctags, nct)
            call s_amr_nest_share_tags(ctags, nct)
            call s_amr_cluster(ctags, nct, cboxes, ncb, .false., f_amr_level_pad(lev))
            do kc = 1, ncb
                clo = merge(max(cboxes(kc)%lo - f_amr_level_pad(lev), 0), 0, amr_dim)
                chi = merge(min(cboxes(kc)%hi + f_amr_level_pad(lev), [m_glb, n_glb, p_glb]), 0, amr_dim)
                ! axisymmetric: a child within buff_size of the axis rests on it; the fit undoes it if uncovered
                if (amr_axis_bc /= 0 .and. clo(2) < buff_size) clo(2) = 0
                ! and likewise on a domain face it may touch (amr_dom_bc)
                do d = 1, num_dims
                    if (amr_dom_bc(d, 1) /= 0 .and. clo(d) < buff_size) clo(d) = 0
                    if (amr_dom_bc(d, 2) /= 0 .and. chi(d) > nglb(d) - buff_size) chi(d) = nglb(d)
                end do
                if (ib) call s_amr_expand_box_over_bodies(clo, chi)
                call s_amr_nest_fit(boxes, plo, phi, clo, chi, ok)
                if (ok) call s_amr_nest_cut(boxes, plo, phi, clo, chi, lev, nboxes, box_level)
            end do
            deallocate (ctags, covered, mine)
            if (allocated(cboxes)) deallocate (cboxes)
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

    !> This rank's level-lev tags inside the window: the sensor on its old level-(lev-1) blocks; rank 0 adds a centred inset of each
    !! parent with no old fine data and, for IB, each body bbox with margin max(amr_buf, 4) + amr_cpat_mar.
    impure subroutine s_amr_nest_union_tags(boxes, plo, phi, lev, covered, ctags, nct)

        type(t_box), intent(in)           :: boxes(:)
        integer, intent(in)               :: plo, phi, lev
        logical, intent(in)               :: covered(plo:)
        integer, allocatable, intent(out) :: ctags(:,:)
        integer, intent(out)              :: nct
        integer                           :: obi, ob, kb, ib_i, lo(3), hi(3)
        logical, allocatable              :: tg(:,:,:)
        logical                           :: any_tag

        allocate (ctags(3, 1024)); nct = 0
        do obi = 1, amr_n_my
            ob = amr_my_blk(obi)
            if (amr_block_level(ob) /= lev - 1) cycle
            lo = amr_region_lo_all(:,ob); hi = amr_region_hi_all(:,ob)
            allocate (tg(lo(1):hi(1),lo(2):hi(2),lo(3):hi(3)))
            tg = .false.; any_tag = .false.
            call s_amr_tag_child_from_fine(ob, lo, hi, tg, any_tag)
            if (any_tag) call s_amr_nest_push_window(boxes, plo, phi, lo, hi, ctags, nct, tg)
            deallocate (tg)
        end do
        if (proc_rank /= 0) return
        do kb = plo, phi
            if (covered(kb)) cycle
            lo = boxes(kb)%lo + merge(max((boxes(kb)%hi - boxes(kb)%lo + 1)/4, amr_cpat_mar), 0, amr_dim)
            hi = boxes(kb)%hi - (lo - boxes(kb)%lo)
            if (.not. f_amr_nest_window_empty(lo, hi)) call s_amr_nest_push_window(boxes, plo, phi, lo, hi, ctags, nct)
        end do
        if (.not. ib) return
        do ib_i = 1, num_ibs
            call s_amr_body_bbox(ib_i, max(amr_buf, 4) + amr_cpat_mar, lo, hi)
            lo = merge(max(lo, 0), 0, amr_dim); hi = merge(min(hi, [m_glb, n_glb, p_glb]), 0, amr_dim)
            if (.not. f_amr_nest_window_empty(lo, hi)) call s_amr_nest_push_window(boxes, plo, phi, lo, hi, ctags, nct)
        end do

    end subroutine s_amr_nest_union_tags

    !> Replace each rank's tags by every rank's, sorted (i fastest): old blocks lie outside their owner's subdomain, so the
    !! subdomain-reduced clustering does not apply.
    impure subroutine s_amr_nest_share_tags(ctags, nct)

        integer, allocatable, intent(inout) :: ctags(:,:)
        integer, intent(inout)              :: nct
        integer, allocatable                :: gat(:,:), ord(:)
        integer(8), allocatable             :: key(:)
        integer                             :: i

#ifdef MFC_MPI
        integer              :: ip, ierr
        integer, allocatable :: rcnt(:), rdsp(:)

        if (num_procs > 1) then
            allocate (rcnt(num_procs), rdsp(num_procs))
            call MPI_ALLGATHER(3*nct, 1, MPI_INTEGER, rcnt, 1, MPI_INTEGER, MPI_COMM_WORLD, ierr)
            rdsp(1) = 0
            do ip = 2, num_procs
                rdsp(ip) = rdsp(ip - 1) + rcnt(ip - 1)
            end do
            nct = (rdsp(num_procs) + rcnt(num_procs))/3
            allocate (gat(3, max(nct, 1)))
            call MPI_ALLGATHERV(ctags, rcnt(proc_rank + 1), MPI_INTEGER, gat, rcnt, rdsp, MPI_INTEGER, MPI_COMM_WORLD, ierr)
            call move_alloc(gat, ctags)
        end if
#endif
        allocate (key(max(nct, 1)), ord(max(nct, 1)), gat(3, max(nct, 1)))
        do i = 1, nct
            key(i) = int(ctags(1, i), 8) + int(m_glb + 1, 8)*(int(ctags(2, i), 8) + int(n_glb + 1, 8)*int(ctags(3, i), 8))
        end do
        call s_amr_sort_by_key(key, nct, ord)
        do i = 1, nct
            gat(:,i) = ctags(:,ord(i))
        end do
        call move_alloc(gat, ctags)

    end subroutine s_amr_nest_share_tags

    !> Append the cells of [lo:hi] (those set in tg, if given) that lie in the window of parents plo..phi.
    impure subroutine s_amr_nest_push_window(boxes, plo, phi, lo, hi, ctags, nct, tg)

        type(t_box), intent(in)             :: boxes(:)
        integer, intent(in)                 :: plo, phi, lo(3), hi(3)
        integer, allocatable, intent(inout) :: ctags(:,:)
        integer, intent(inout)              :: nct
        logical, intent(in), optional       :: tg(lo(1):,lo(2):,lo(3):)
        integer, allocatable                :: pl(:), t(:,:)
        integer                             :: np, i, j, k

        call s_amr_nest_near(boxes, plo, phi, lo, hi, pl, np)
        do k = lo(3), hi(3); do j = lo(2), hi(2); do i = lo(1), hi(1)
            if (present(tg)) then
                if (.not. tg(i, j, k)) cycle
            end if
            if (f_amr_nest_uncov(boxes, pl, np, [i, j, k], [i, j, k]) > 0) cycle
            if (nct == size(ctags, 2)) then
                allocate (t(3, 2*nct)); t(:,1:nct) = ctags(:,1:nct); call move_alloc(t, ctags)
            end if
            nct = nct + 1; ctags(:,nct) = [i, j, k]
        end do; end do; end do

    end subroutine s_amr_nest_push_window

    !> pl(1:np): the parents plo..phi within amr_cpat_mar of [lo:hi].
    pure subroutine s_amr_nest_near(boxes, plo, phi, lo, hi, pl, np)

        type(t_box), intent(in)           :: boxes(:)
        integer, intent(in)               :: plo, phi, lo(3), hi(3)
        integer, allocatable, intent(out) :: pl(:)
        integer, intent(out)              :: np
        integer                           :: kb, m(3)

        m = merge(amr_cpat_mar, 0, amr_dim)
        allocate (pl(phi - plo + 1)); np = 0
        do kb = plo, phi
            if (.not. f_amr_boxes_overlap(lo - m, hi + m, boxes(kb)%lo, boxes(kb)%hi)) cycle
            np = np + 1; pl(np) = kb
        end do

    end subroutine s_amr_nest_near

    !> Cells of [lo:hi] grown by amr_cpat_mar that the disjoint boxes pl(1:np) do not cover (cells outside the domain count).
    !! Axisymmetric: rows below the axis mirror rows 0 and up (s_amr_axis_mirror_patch), so they are not counted; nor are those past
    !! a domain face a block may touch (s_amr_domain_mirror_patch).
    pure integer(8) function f_amr_nest_uncov(boxes, pl, np, lo, hi) result(v)
        type(t_box), intent(in) :: boxes(:)
        integer, intent(in)     :: pl(:), np, lo(3), hi(3)
        integer                 :: i, m(3), glo(3), ghi(3), e(3)

        m = merge(amr_cpat_mar, 0, amr_dim)
        glo = lo - m; ghi = hi + m
        if (amr_axis_bc /= 0) glo(2) = max(glo(2), 0)
        ! likewise past a domain face a block may touch (s_amr_domain_mirror_patch)
        glo = merge(max(glo, 0), glo, amr_dom_bc(:,1) /= 0)
        ghi = merge(min(ghi, [m_glb, n_glb, p_glb]), ghi, amr_dom_bc(:,2) /= 0)
        v = product(int(ghi - glo + 1, 8))
        do i = 1, np
            e = min(ghi, boxes(pl(i))%hi) - max(glo, boxes(pl(i))%lo) + 1
            if (all(e > 0)) v = v - product(int(e, 8))
        end do

    end function f_amr_nest_uncov

    !> Shrink [clo:chi] into the window one face at a time, the face with the most cells outside it first; ok is false if it
    !! empties.
    impure subroutine s_amr_nest_fit(boxes, plo, phi, clo, chi, ok)

        type(t_box), intent(in) :: boxes(:)
        integer, intent(in)     :: plo, phi
        integer, intent(inout)  :: clo(3), chi(3)
        logical, intent(out)    :: ok
        integer, allocatable    :: pl(:)
        integer                 :: np, d, side, bd, bs, flo(3), fhi(3), i, j, k
        integer(8)              :: nb, best

        call s_amr_nest_near(boxes, plo, phi, clo, chi, pl, np)
        do
            ok = .not. any(amr_dim .and. chi < clo)
            if (.not. ok) return
            best = -1; bd = 1; bs = 0
            if (f_amr_nest_uncov(boxes, pl, np, clo, chi) == 0) then
                ! a face on an internal parent face would have no seam partner: pull it back one cell
                call s_amr_nest_on_parent_face(boxes, pl, np, clo, chi, bd, bs)
                if (bd == 0) return
                best = 0
            end if
            do d = 1, 3
                if (best == 0 .or. .not. amr_dim(d)) cycle
                do side = 0, 1
                    flo = clo; fhi = chi
                    if (side == 0) then
                        fhi(d) = clo(d)
                    else
                        flo(d) = chi(d)
                    end if
                    nb = 0
                    do k = flo(3), fhi(3); do j = flo(2), fhi(2); do i = flo(1), fhi(1)
                        if (f_amr_nest_uncov(boxes, pl, np, [i, j, k], [i, j, k]) > 0) nb = nb + 1
                    end do; end do; end do
                    if (nb > best) then
                        best = nb; bd = d; bs = side
                    end if
                end do
            end do
            if (bs == 0) then
                clo(bd) = clo(bd) + 1
            else
                chi(bd) = chi(bd) - 1
            end if
        end do

    end subroutine s_amr_nest_fit

    !> First face (d, side) of [clo:chi] lying on a face of a parent in pl that it overlaps; d = 0 if none.
    pure subroutine s_amr_nest_on_parent_face(boxes, pl, np, clo, chi, d, side)

        type(t_box), intent(in) :: boxes(:)
        integer, intent(in)     :: pl(:), np, clo(3), chi(3)
        integer, intent(out)    :: d, side
        integer                 :: i, dd

        do dd = 1, 3
            if (.not. amr_dim(dd)) cycle
            do i = 1, np
                if (.not. f_amr_boxes_overlap(clo, chi, boxes(pl(i))%lo, boxes(pl(i))%hi)) cycle
                d = dd
                side = 0; if (clo(dd) == boxes(pl(i))%lo(dd)) return
                side = 1; if (chi(dd) == boxes(pl(i))%hi(dd)) return
            end do
        end do
        d = 0; side = 0

    end subroutine s_amr_nest_on_parent_face

    !> Cut a fitted child at every parent face crossing it (each piece then lies in one parent and neighbours share whole faces),
    !! tile each piece to the level's slot cap, amr_maxc_fit/amr_ref_ratio**(lev-1), and append the tiles as level lev.
    impure subroutine s_amr_nest_cut(boxes, plo, phi, clo, chi, lev, nboxes, box_level)

        type(t_box), intent(inout) :: boxes(:)
        integer, intent(in)        :: plo, phi, clo(3), chi(3), lev
        integer, intent(inout)     :: nboxes, box_level(:)
        type(t_box)                :: tiles(amr_max_blocks)
        integer, allocatable       :: cut(:,:)
        integer                    :: nc(3), d, kb, i1, i2, i3, nt, capped, lo(3), hi(3)

        allocate (cut(2*(phi - plo + 1) + 2, 3))
        do d = 1, 3
            nc(d) = 1; cut(1, d) = clo(d)
            do kb = plo, phi
                if (.not. f_amr_boxes_overlap(clo, chi, boxes(kb)%lo, boxes(kb)%hi)) cycle
                call s_amr_nest_add_cut(cut(:,d), nc(d), boxes(kb)%lo(d), clo(d), chi(d))
                call s_amr_nest_add_cut(cut(:,d), nc(d), boxes(kb)%hi(d) + 1, clo(d), chi(d))
            end do
            nc(d) = nc(d) + 1; cut(nc(d), d) = chi(d) + 1
        end do
        nt = 0; capped = 0
        do i3 = 1, nc(3) - 1; do i2 = 1, nc(2) - 1; do i1 = 1, nc(1) - 1
            lo = [cut(i1, 1), cut(i2, 2), cut(i3, 3)]; hi = [cut(i1 + 1, 1), cut(i2 + 1, 2), cut(i3 + 1, 3)] - 1
            call s_amr_tile_box(lo, hi, tiles, nt, amr_max_blocks, capped, amr_maxc_fit/amr_ref_ratio**(lev - 1))
        end do; end do; end do
        ! all or nothing: a partial cluster would leave pieces on internal parent faces without their seam partners
        if (capped /= 0 .or. nboxes + nt > amr_max_blocks) then
            if (.not. amr_child_dropped .and. proc_rank == 0) write (0, &
                & '(A,I0,A)') ' [amr] WARNING: nested refinement dropped, box capacity amr_max_blocks = ', amr_max_blocks, &
                & ' reached; raise amr_max_blocks'
            amr_child_dropped = .true.
            return
        end if
        boxes(nboxes + 1:nboxes + nt) = tiles(1:nt); box_level(nboxes + 1:nboxes + nt) = lev
        nboxes = nboxes + nt

    end subroutine s_amr_nest_cut

    !> Insert plane p into the sorted cut list c(1:n) if it falls strictly inside (lo, hi + 1).
    pure subroutine s_amr_nest_add_cut(c, n, p, lo, hi)

        integer, intent(inout) :: c(:), n
        integer, intent(in)    :: p, lo, hi
        integer                :: i

        if (p <= lo .or. p > hi .or. any(c(1:n) == p)) return
        i = n
        do while (c(i) > p)
            c(i + 1) = c(i); i = i - 1
        end do
        c(i + 1) = p; n = n + 1

    end subroutine s_amr_nest_add_cut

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

    !> Proper nesting of level >= 2 box k: it lies in one parent-level box, its amr_cpat_mar-grown extent lies in the union of the
    !! parent level (its patch reads parent interior or seam-filled parent ghosts), and each face on its parent's face is a seam
    !! with a same-level box (no coarse-fine face there, so reflux stays in one parent).
    pure logical function f_amr_nested(boxes, nboxes, box_level, k) result(ok)

        type(t_box), intent(in) :: boxes(:)
        integer, intent(in)     :: nboxes, box_level(:), k
        integer                 :: kk, d, npar, par, np, pl(nboxes)

        ok = .false.; npar = 0; par = 0; np = 0
        do kk = 1, nboxes
            if (box_level(kk) /= box_level(k) - 1) cycle
            np = np + 1; pl(np) = kk
            if (.not. f_amr_boxes_overlap(boxes(k)%lo, boxes(k)%hi, boxes(kk)%lo, boxes(kk)%hi)) cycle
            npar = npar + 1; par = kk
        end do
        if (npar /= 1) return
        if (any(boxes(k)%lo < boxes(par)%lo .or. boxes(k)%hi > boxes(par)%hi)) return
        if (f_amr_nest_uncov(boxes, pl, np, boxes(k)%lo, boxes(k)%hi) /= 0) return
        ok = .true.
        do d = 1, num_dims
            if (boxes(k)%lo(d) == boxes(par)%lo(d)) ok = ok .and. f_amr_box_seam(boxes, nboxes, box_level, k, d, -1)
            if (boxes(k)%hi(d) == boxes(par)%hi(d)) ok = ok .and. f_amr_box_seam(boxes, nboxes, box_level, k, d, 1)
        end do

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

    !> Too small to nest a child in some active dimension.
    pure logical function f_amr_nest_window_empty(lo, hi) result(e)

        integer, intent(in) :: lo(3), hi(3)

        e = any(amr_dim .and. hi < lo)

    end function f_amr_nest_window_empty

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

        rr = amr_slots(ob)%amr_ref_ratio**amr_block_level(ob)  ! fine cells per L0 cell on this block's level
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
            #:if not MFC_CASE_OPTIMIZATION and FIXED_BOUNDS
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
