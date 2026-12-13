!>
!!@file
!!@brief Contains module m_amr_state

#! AMD OpenMP lane: assert allocatables present on every kernel here (see OMP_DEFAULT_STR). A kernel naming an unallocated
#! module array aborts, so conditionally allocated ones (sw_jac/jac: igr) are named only under their allocation condition.
#:set MFC_OMP_PRESENT_ALLOCATABLE = True
#:include 'macros.fpp'

!> @brief Module-scope AMR state (block pool, flat field store, wave buffers) and the leaf helpers every AMR module needs.
module m_amr_state

    use m_derived_types  ! scalar_field, t_box, int_bounds_info
    use m_global_parameters
    use m_amr_restart_io, only: s_amr_subdivide_cb
    use m_constants, only: mapCells, eos_mie_gruneisen, dflt_T_guess
    use m_mpi_proxy, only: s_mpi_abort
    use m_mpi_common, only: s_mpi_allreduce_array_max
    use m_amr_registers, only: s_amr_parent_foot, f_amr_cyl_g, f_amr_cyl_child_xi
    use m_bubbles_EL, only: s_lag_cloud_bbox_local
    use m_particles_EL, only: s_lag_particle_bbox_local
    use m_euler_lagrange, only: lag_amr_on

    implicit none

    !> One refined level: its own grid and metadata (host-only). Fields live in the flat stores amr_cons_st/amr_stor_st, indexed by
    !! amr_loc_of.
    type t_level
        integer               :: amr_ref_ratio
        type(t_box)           :: region   !< block extent in parent (level-0) cell indices
        integer               :: m, n, p  !< this level's interior extents
        integer               :: buff_size
        type(int_bounds_info) :: idwbuff(3)
        real(wp), allocatable :: x_cb(:), x_cc(:), dx(:)
        real(wp), allocatable :: y_cb(:), y_cc(:), dy(:)
        real(wp), allocatable :: z_cb(:), z_cc(:), dz(:)
    end type t_level

    !> Fixed pool of refined-block slots; the working slot amr_cur selects which one per-block routines operate on.
    type(t_level), allocatable :: amr_slots(:)

    !> Dense local index for live slots: amr_slots is sparse over 1:amr_max_blocks, the field store is dense. Freed indices are
    !! recycled through amr_loc_free.
    integer, allocatable :: amr_loc_of(:)      !< global slot -> dense local index, 0 if not live
    integer, allocatable :: amr_loc_free(:)    !< stack of recycled local indices
    integer              :: amr_loc_n = 0      !< high-water mark of local indices handed out
    integer              :: amr_loc_nfree = 0  !< depth of the recycle stack

    !> Flat per-block field store (x, y, z, var, local slot) so one kernel can run over every live block; all slots share the mbuf
    !! extents. Sized by s_amr_st_reserve.
    real(stp), allocatable, dimension(:,:,:,:,:) :: amr_cons_st, amr_stor_st
    $:GPU_DECLARE(create='[amr_cons_st, amr_stor_st]')
    !> Moving bodies: the primitive state of the RHS pass of each block whose IB correction waits for the bodies to move
    !! (s_amr_fine_stage_ib), one column per such block, in the store's (x, y, z, var) layout.
    real(stp), allocatable, dimension(:,:,:,:,:) :: amr_ibp
    $:GPU_DECLARE(create='[amr_ibp]')
    integer, allocatable :: amr_ibp_blk(:)  !< the block of each amr_ibp column
    integer              :: amr_ibp_n = 0   !< columns in use this stage
    !> local slots the store is sized for; grows only (s_amr_compact_store keeps the index space dense)
    integer :: amr_st_cap = 0

    !> Copy bridge to the shared solver, whose routines take type(scalar_field) and serve the monolithic path too (a pointer view
    !! into the flat store is not attachable on OpenMP offload): load from the store, call, store back, in both directions since the
    !! dummies are intent(inout). Not GPU_DECLARE'd: a declare binds the present-table entry to the descriptor that move_alloc then
    !! swaps out (CCE find_in_present_table failed); allocate via move_alloc + GPU_ENTER_DATA instead (CCE lib-4425 otherwise).
    type(scalar_field), allocatable :: amr_cons_br(:)
    !> One block's step-start state (amr_stor_st) as a bridge, for the moving-body placement (ib_uncover_fill, ib_mass_relax)
    type(scalar_field), allocatable :: amr_stor_br(:)
    !> Batched advance: the bridge spans amr_br_batch blocks along the last active dimension, member i at offset (i-1)*amr_bat_w
    !! with its own ghost shell, so no block's stencil reaches another's interior. amr_bat_loc = members' flat-store columns
    !! (device-resident).
    integer :: amr_bat_loc(amr_bat_max) = 0
    $:GPU_DECLARE(create='[amr_bat_loc]')
    !> Pooled advance scratch shared by every fine block (the fused advance leaves no cross-block lifetime); same pattern as amr_cg.
    type(scalar_field), allocatable :: amr_scr_prim(:), amr_scr_rhs(:)
    !> block-frame prim scratch for the batched per-member IB correction (ib only); the slab prim stacks members along amr_bat_sd
    type(scalar_field), allocatable :: amr_scr_prim_blk(:)
    !> block-frame temperature scratch for the per-member mean_temp_wall source (the slab's are in q_T_sf)
    type(scalar_field) :: amr_T_blk
    $:GPU_DECLARE(create='[amr_T_blk]')
    !> Blocks per batched s_compute_rhs call (amr_bat_max once initialized); bounded to avoid exhausting device memory.
    integer :: amr_br_batch = 1
    integer :: amr_maxc(3)  !< max coarse block cells per dim: (m_glb+1)/2 etc.; 1 for collapsed dims

    !> Per-slot sizing: max fine cells per dim and the buffered array bounds. amr_slot_live(k): slot k's field arrays are allocated
    !! (lazy, owned-only).
    integer              :: max_f(3), mbuf_lo(3), mbuf_hi(3)
    logical, allocatable :: amr_slot_live(:)
    !> cached same-level seam list (xb, yb, seam-dim) so s_amr_fine_fine_post iterates O(#seams); rebuilt when amr_seam_pairs_dirty
    !! is set or the block count changes
    integer, allocatable :: amr_seam_pairs(:,:)
    integer              :: amr_num_seam_pairs, amr_seam_pairs_nblk
    logical              :: amr_seam_pairs_dirty
    ! amr_mesh_epoch lives in m_global_parameters (m_amr_registers keys on it and cannot use m_amr)
    !> Tag base of the clusterer's narrow-node reductions (+ epoch mod 50). Fixed, above MFC's halo and IB tags (checked at init).
    integer, parameter :: amr_tag_narrow = 16384
    !> Keyed wave tags: amr_tag_base + band*amr_tag_ngen*4096 + gen*4096 + seq. gen (mod amr_tag_ngen) bumps per wave entry on every
    !! rank; seq is the message's index in the pair's canonically ordered transfer list (block id, dim, lo before hi), so matching
    !! is independent of posting order.
    integer, parameter :: amr_band_reflux = 0, amr_band_freg = 1, amr_band_parent_fill = 2, amr_band_stage_fill = 3, &
        & amr_band_migrate = 4, amr_band_seam = 5, amr_band_restrict_l1 = 6, amr_band_restrict_parent = 7
    integer, parameter :: amr_n_bands = 8
    integer, parameter :: amr_tag_base = 65536
    integer            :: amr_tag_gen(0:amr_n_bands - 1) = 0
    !> Generations per band: 16, or fewer when MPI_TAG_UB is smaller (2**18 - 1 on Aurora's MPICH); MPI's non-overtaking order
    !! already separates successive waves, so the generation is only a guard
    integer              :: amr_tag_ngen = 16
    integer, allocatable :: amr_tsq(:,:)      !< (0:np-1, dir) in-wave per-peer seq counters; touched-reset
    integer, allocatable :: amr_tsq_tch(:,:)  !< touched peers per dir, so the reset is O(active peers), not O(P)
    integer              :: amr_n_tsq(2) = 0
    !> cached per-block P2P overlap-rank lists, rebuilt with the seam list: amr_ovl_gather(:,k) = ranks whose owned coarse range
    !! meets block k's padded patch box; amr_ovl_scatter(:,k) = ranks whose coarse interior meets k's region box. Rank-ascending and
    !! not owner-excluded, so iterating gives the same MPI order as a 0..num_procs-1 scan.
    !> (max-overlap, amr_max_blocks); sized in s_amr_build_seam_pairs
    integer, allocatable :: amr_ovl_gather(:,:), amr_ovl_scatter(:,:)
    !> Block indices this rank owns, ascending (the paired MPI_SENDRECVs depend on the order); built in s_amr_assign_block_owners.
    integer, allocatable :: amr_my_blk(:)
    integer              :: amr_n_my = 0
    !> Level-1 blocks this rank receives restriction for (not its own, overlapping its interior), rebuilt once per mesh epoch. Keyed
    !! on amr_mesh_epoch, not amr_myblk_dirty (owner writes only). Ownership here is amr_block_owner(k) == proc_rank, not the
    !! multi-owner amr_rank_owns_block.
    integer, allocatable :: amr_l1r_blk(:)
    integer, allocatable :: amr_l1p_blk(:)  !< padded variant (region +/- amr_cpat_mar vs my coarse range): stage-fill gather
    integer              :: amr_n_l1p = 0
    integer              :: amr_n_l1r = 0
    integer, allocatable :: amr_fch_blk(:)  !< foreign children of my owned parents (level >= 2, powner == me, cowner /= me)
    integer              :: amr_n_fch = 0
    integer, allocatable :: amr_own_blk(:)  !< blocks this rank owns (all levels)
    integer              :: amr_n_own = 0
    !> cached f_amr_parent_block (0 for level <= 1), avoiding an O(global blocks) scan per block per stage
    integer, allocatable :: amr_parent_blk(:)
    !> a level >= 2 block lies within amr_cpat_mar coarse cells of its parent's edge, so its parent patch reads the parent's ghosts
    logical              :: amr_nest_seam = .false.
    integer, allocatable :: amr_child_ptr(:)   !< children of p = amr_child_idx(amr_child_ptr(p-1)+1 : amr_child_ptr(p)), ascending
    integer, allocatable :: amr_child_idx(:)   !< (amr_child_ptr(0) = 0)
    integer(8)           :: amr_l1r_epoch = -1_8
    integer              :: amr_l1r_nblk = -1  !< second key half, matching s_amr_reg_prepare's (epoch, num_blocks) pair
    !> Set wherever amr_block_owner is written (assigner, inheritance, restart/migration), so lists built from it never go stale.
    logical              :: amr_myblk_dirty = .true.
    integer, allocatable :: amr_ovl_gather_n(:), amr_ovl_scatter_n(:)  !< per-block list lengths
    !> Wire pools of the pooled waves (m_amr_wave lays them out; contents never survive a wave). The fill and restrict waves share
    !! amr_fw_sq/rq; the seam wave is posted before the fills and drained after, so it has its own pair. The zero-copy reflux waves
    !! list their blocks in amr_fw_rblk.
    real(wp), allocatable :: amr_fw_sq(:), amr_fw_rq(:), amr_sw_sq(:), amr_sw_rq(:)
    real(wp), allocatable :: amr_rf_sq(:), amr_rf_rq(:)  !< device-resident pools of the packed reflux-faces wave
    !> Regrid migration send/receive pools, kept across regrids like the pools above
    real(wp), allocatable :: amr_mig_sq(:), amr_mig_rq(:)
    !> Device pools replaced on growth. Cray MPICH caches GPU IPC handles of buffers it has sent by device address, so a pool freed
    !! during the run can leave a stale handle and a later transfer faults; they are freed at finalize.
    type t_amr_retired
        real(wp), allocatable :: a(:)
    end type t_amr_retired
    type(t_amr_retired)  :: amr_retired(64)
    integer              :: amr_n_retired = 0
    integer, allocatable :: amr_fw_rblk(:)
    !> Device-resident wire pools: with rdma_mpi MPI sends/receives them by device address, and the step-path kernels find them
    !! present, so slices do not cross PCIe per wave.
    logical :: amr_fw_dev = .false.
    !> seam pairs both of whose blocks this rank owns: exchanged by one batched kernel at drain, no wire
    integer              :: amr_sw_nsame = 0
    integer              :: amr_sw_lev = 0, amr_sw_gw = 0  !< the open seam round's level (0: all) and corner width
    integer, allocatable :: amr_sw_plx(:), amr_sw_ply(:), amr_sw_pd(:), amr_sw_pxhi(:), amr_sw_pfm(:,:)
    !> Fused exchange packs (amr_device_pack): one row per wave transfer (slab corner (1:3), extents (4:6), payload offset in the
    !! wire pool (7); the child pack also has source store slot (8) and the child's patch frame (9:11)) plus the exclusive element
    !! prefix, so one kernel walks a family's transfers. Rebuilt per wave.
    integer, allocatable :: amr_fx_pl(:,:), amr_fx_pre(:)
    !> (0:num_procs-1, 1:amr_max_level) SFC Morton-key upper bound per rank, one independent cost-weighted cut per level (owner =
    !! cut search, f_amr_owner); O(P) storage. Per level because same-level boxes have distinct Morton keys, which the binary search
    !! needs.
    integer(kind=8), allocatable :: amr_fine_cut(:,:)

    !> Regrid box size cap per dim (fixed for the run, identical on all ranks; 1 in collapsed dims): a box of at most min-over-ranks
    !! of (local extent + 1)/2 cells intersects every rank in at most (its extent + 1)/2 cells, so the per-rank scratch constraint
    !! 2*(isect cells) - 1 <= local extent holds by construction. Equals amr_maxc at np=1.
    integer :: amr_maxc_fit(3) = 1

    !> Swap contract (s_amr_swap_to_fine / s_amr_restore_coarse): the fine advance swaps these coarse globals to the block's values
    !! and restores after: m/n/p, idwint/idwbuff, the nine coordinate arrays (sw_x_cb..sw_dz) and the six face codes bc_x..bc_z;
    !! WENO/hypoelastic/IGR spacing coefficients are recomputed instead. Any new module-level state derived from
    !! m/n/p/idwint/idwbuff/coords that a kernel reads on the fine grid must be swapped here or refreshed per fine call, including
    !! its device copy (a stale device copy reads out of range under CCE OpenACC; cv_int is refreshed by a per-call GPU_UPDATE in
    !! s_compute_rhs). amr_swap_depth makes the swap re-entrant and guards an unpaired restore.
    !> Saved coarse-level global state for swap/restore
    integer               :: sw_m, sw_n, sw_p
    type(int_bounds_info) :: sw_idwint(3), sw_idwbuff(3)
    integer               :: sw_bc(3, 2)  !< the rank's face codes: a fine frame installs its block's own (s_amr_domain_frame)

    !> IGR sigma-state bounce: the fine solve reuses jac/jac_old at fine indices, so the coarse contents (jac_old is the Jacobi warm
    !! start) are saved here across the fine advance.
    real(wp), allocatable :: sw_jac(:,:,:), sw_jac_old(:,:,:)
    $:GPU_DECLARE(create='[sw_jac, sw_jac_old]')

    !> Swap nesting depth: only the outermost swap saves the coarse state and only its restore puts it back; inner swaps re-install,
    !! inner restores are no-ops.
    integer :: amr_swap_depth = 0
    !> Global coarse cell-boundary arrays (-1:X_glb), assembled once at init; the fine-distribution owner rebuilds whole-block fine
    !! coordinates from them.
    real(wp), allocatable :: amr_gxcb(:), amr_gycb(:), amr_gzcb(:)
    real(wp), allocatable :: sw_x_cb(:), sw_x_cc(:), sw_dx(:)
    real(wp), allocatable :: sw_y_cb(:), sw_y_cc(:), sw_dy(:)
    real(wp), allocatable :: sw_z_cb(:), sw_z_cc(:), sw_dz(:)

    !> True (identically on all ranks) iff some rank's fine ghost fill reads its coarse ghost cells: the solver populates only prim
    !! ghosts, so the cons ghosts must be halo-exchanged first. Never true at np=1.
    logical :: amr_xchg_coarse_ghosts = .false.
    !> local accumulator behind amr_xchg_coarse_ghosts; s_amr_reduce_xchg_flag does one allreduce per scan
    integer :: amr_xchg_bad = 0

    !> Per-block gathered coarse patch: the owner may not hold the coarse cells its block refines, so before each prolongation/ghost
    !! fill the patch region_lo-amr_cpat_mar : region_hi+amr_cpat_mar is gathered point-to-point into amr_cg (stp scalar_fields,
    !! block-local frame: cell 0 = global coarse cell amr_cpat_off(d)). Messages carry wp cast to stp, so at np=1 the patch equals
    !! the local coarse read bitwise. Sized to the largest block. amr_slab_tab: device-resident slab table for the shell/ghost
    !! kernels, rows lo(1:3),hi(1:3),soff,scnt over <= 6 slabs, refreshed by one GPU_UPDATE per launch.
    integer, allocatable            :: amr_slab_tab(:,:)
    integer                         :: amr_slab_n = 0    !< rows queued in amr_slab_tab (s_amr_slab_add)
    integer                         :: amr_cg_np = 1     !< patches amr_cg holds, stacked along dim 3 (s_amr_cg_reserve)
    integer                         :: amr_cg_nuse = 0   !< patches the level-1 pool gather filled (s_amr_l1_pool_gather)
    integer, allocatable            :: amr_cg_pz(:)      !< dim-3 offset of each owned level-1 box's patch in the pool
    type(scalar_field), allocatable :: amr_cg(:)
    integer                         :: amr_cpat_mar = 0  !< coarse-cell stencil reach (f_amr_cpat_mar)
    !> Domain faces a block may rest on: (d, 1) low, (d, 2) high hold the face's BC code (reflective or ghost extrapolation), 0
    !! where a block must stay buff_size inside (s_amr_init_domain_faces)
    integer :: amr_dom_bc(3, 2) = 0
    !> A Dirichlet (bc = -17) face's coarse conserved ghost data over the whole face, (variable, transverse indices, side): the
    !! conserved state of its boundary data at rest, with the velocity (not the momentum) in the momentum slots, so the ghost fill
    !! applies the face's velocity ramp (AMR_BC_GHOST). Built by s_amr_init_dirichlet.
    real(wp), allocatable, dimension(:,:,:,:) :: amr_dcx, amr_dcy, amr_dcz
    $:GPU_DECLARE(create='[amr_dcx, amr_dcy, amr_dcz]')
    !> This rank's own face codes (bc_x..bc_z at init), read where the coarse grid's faces matter whatever frame is installed
    integer :: amr_rank_bc(3, 2) = 0
    integer :: amr_cpat_hi(3) = 0   !< amr_cg upper local bounds per dim (0 in collapsed dims)
    integer :: amr_cpat_off(3) = 0  !< global coarse index of amr_cg local cell 0 (region_lo - amr_cpat_mar)
    integer :: amr_wcur = 1         !< consume cursor into the open fill wave's receive transfers (box-major)

    !> Subcycling patch cache: the pooled level-1 patches (amr_cg, amr_cg_nuse patches) at the step start (time level 0) then the
    !! step end (1), each flat with g1 fastest, then g2, g3, variable.
    real(stp), allocatable :: amr_pc(:)

    !> Level 0 as amr_nst fields: q_cons_ts(1) and the step-start state, each with views of pb_ts/mv_ts appended
    type(scalar_field), allocatable :: amr_q0(:), amr_q0s(:)
    !> Slab-sized pb/mv (viewed by amr_cons_br's columns past sys_size) and their RHS for the batched fine advance; one-cell dummies
    !! without non-polytropic QBMM
    real(stp), allocatable, target, dimension(:,:,:,:,:) :: amr_pb_br, amr_mv_br
    real(wp), allocatable, dimension(:,:,:,:,:)          :: amr_rhs_pb, amr_rhs_mv
    $:GPU_DECLARE(create='[amr_pb_br, amr_mv_br, amr_rhs_pb, amr_rhs_mv]')

contains

    !> Fill fcb/fcc/fdx by subdividing parent cells (s_amr_subdivide_cb); pcb_lb is lbound(pcb, 1). Only 0..nfine is filled.
    subroutine s_build_level_coords(pcb, pcb_lb, lo, nfine, fcb, fcc, fdx)

        real(wp), intent(in)                 :: pcb(:)
        integer, intent(in)                  :: pcb_lb, lo, nfine
        real(wp), allocatable, intent(inout) :: fcb(:), fcc(:), fdx(:)
        integer                              :: fi

        call s_amr_subdivide_cb(pcb, pcb_lb, lo, nfine, amr_slots(amr_cur)%amr_ref_ratio, fcb)
        do fi = 0, nfine
            fdx(fi) = fcb(fi) - fcb(fi - 1)
            fcc(fi) = 0.5_wp*(fcb(fi - 1) + fcb(fi))
        end do

    end subroutine s_build_level_coords

    !> Block k's region box in global coarse cells; collapsed dimensions read 0:0.
    pure subroutine s_amr_region_box(k, rlo, rhi)

        integer, intent(in)  :: k
        integer, intent(out) :: rlo(3), rhi(3)

        rlo = merge(amr_region_lo_all(:,k), 0, amr_dim); rhi = merge(amr_region_hi_all(:,k), 0, amr_dim)

    end subroutine s_amr_region_box

    !> Block k's padded coarse patch box [plo, phi] (region +/- amr_cpat_mar; collapsed dims 0:0).
    pure subroutine s_amr_patch_box(k, plo, phi)

        integer, intent(in)  :: k
        integer, intent(out) :: plo(3), phi(3)

        plo = merge(amr_region_lo_all(:,k) - amr_cpat_mar, 0, amr_dim); phi = merge(amr_region_hi_all(:,k) + amr_cpat_mar, 0, &
                    & amr_dim)

    end subroutine s_amr_patch_box

    !> A domain face of this code may hold a block resting on it (s_amr_init_domain_faces): the fine advance fills the block's
    !! ghosts there with the solver's own fill, and AMR_BC_GHOST the coarse conserved ghosts past it.
    pure logical function f_amr_open_code(code)

        integer, intent(in) :: code

        ! reflective, ghost extrapolation, Riemann extrapolation, slip and no-slip walls, Dirichlet, and the characteristic codes

        f_amr_open_code = any(code == [BC_REFLECTIVE, BC_GHOST_EXTRAP, BC_RIEMANN_EXTRAP, BC_SLIP_WALL, BC_NO_SLIP_WALL, &
                              & BC_DIRICHLET]) .or. (code <= BC_CHAR_SLIP_WALL .and. code >= BC_CHAR_SUP_OUTFLOW)

    end function f_amr_open_code

    !> Block k rests on a domain face it may touch (amr_dom_bc): its ghosts there are filled from its own cells.
    pure logical function f_amr_on_open_face(k) result(on)

        integer, intent(in) :: k

        on = any(amr_dom_bc(:,1) /= 0 .and. amr_region_lo_all(:,k) == 0) .or. any(amr_dom_bc(:,2) /= 0 .and. amr_region_hi_all(:, &
                 & k) == [m_glb, n_glb, p_glb])

    end function f_amr_on_open_face

    !> How many parent cells inside a child's footprint the ghost prolongation reads: 1 for limited linear, 2 for the quartic.
    pure integer function f_amr_prolong_reach()

        f_amr_prolong_reach = merge(2, 1, amr_prolong == 2)

    end function f_amr_prolong_reach

    !> Coarse-patch margin amr_cpat_mar: the coarse cells a buff_size fine ghost layer spans plus the prolongation reach.
    pure integer function f_amr_cpat_mar()

        f_amr_cpat_mar = (buff_size + amr_ref_ratio - 1)/amr_ref_ratio + f_amr_prolong_reach()

    end function f_amr_cpat_mar

    !> Tag padding of a level-lev block: amr_buf plus one nesting margin per finer level, so each descendant's clamp into its
    !! parent's window still leaves it a full amr_buf around its tags.
    pure integer function f_amr_level_pad(lev)

        integer, intent(in) :: lev

        f_amr_level_pad = amr_buf + max(0, amr_max_level - lev)*amr_cpat_mar

    end function f_amr_level_pad

    !> Core [clo, chi] of the patch box that the ghost fill never reads, so the fill waves ship only the shell around it.
    pure subroutine s_amr_patch_core(k, clo, chi)

        integer, intent(in)  :: k
        integer, intent(out) :: clo(3), chi(3)

        clo = merge(amr_region_lo_all(:,k) + f_amr_prolong_reach(), 0, amr_dim)
        chi = merge(amr_region_hi_all(:,k) - f_amr_prolong_reach(), 0, amr_dim)

    end subroutine s_amr_patch_core

    !> Fine cell coordinates of block k in dimension d, rebuilt from the global coarse boundaries gcb by replaying k's ancestor
    !! chain from replicated metadata, so any rank can reproduce them. Do not bisect amr_slots(parent)%x_cb instead: the parent's
    !! slot exists only on its owner, which a level>=2 block's owner need not be. With pad, every level is widened by pad parent
    !! cells per side, so the result holds k's boundaries over -1-pad*rr : nf+pad*rr, stored from fcb(-1).
    impure subroutine s_amr_build_block_coords(k, gcb, glb, fcb, fcc, fdx, d, pad)

        integer, intent(in)                  :: k, d
        real(wp), intent(in)                 :: gcb(:)  !< global L0 cell boundaries
        integer, intent(in)                  :: glb     !< index of gcb's first element (-1, or -1 - buff_size for a padded build)
        real(wp), allocatable, intent(inout) :: fcb(:), fcc(:), fdx(:)
        integer, intent(in), optional        :: pad
        integer                              :: chain(0:amr_max_level), lev, j, a, lo, nf, span, rr, plo(3), phi(3), clb, q
        real(wp), allocatable                :: cur(:), scb(:), scc(:), sdx(:)

        rr = amr_ref_ratio
        q = 0
        if (present(pad)) q = pad
        lev = amr_block_level(k)
        a = k
        do j = lev, 1, -1  ! chain(j) = k's ancestor at level j; chain(lev) = k
            chain(j) = a
            if (j > 1) a = f_amr_parent_block(a)
        end do

        ! level 0: the allocatable assignment takes the dummy's lbound (1), so cur's true first index travels in clb; levels below
        ! are built into (-1:nf) arrays
        cur = gcb; clb = glb
        do j = 1, lev
            a = chain(j)
            span = amr_region_hi_all(d, a) - amr_region_lo_all(d, a) + 1  ! L0 cells the box covers
            nf = rr**j*span - 1 + 2*q*rr  ! its fine extent at level j, padded
            if (j == 1) then
                lo = amr_region_lo_all(d, a)  ! global L0 index of the box's low corner
            else
                call s_amr_parent_foot(a, chain(j - 1), plo, phi)  ! low corner in the parent's fine frame
                lo = plo(d)
            end if
            if (j == lev) then
                call s_build_level_coords(cur, clb, lo - q, nf, fcb, fcc, fdx)
            else
                if (allocated(scb)) deallocate (scb, scc, sdx)
                allocate (scb(-1:nf), scc(0:nf), sdx(0:nf))
                call s_build_level_coords(cur, clb, lo - q, nf, scb, scc, sdx)
                cur = scb; clb = -1 - q*rr
            end if
        end do
        if (allocated(scb)) deallocate (scb, scc, sdx)

    end subroutine s_amr_build_block_coords

    !> Assemble the global coarse cell-boundary arrays over (-1-pad : G+pad): each rank writes its own cells' boundaries into a
    !! sentinel-filled array and an elementwise MAX allreduce recovers the global one. A larger-pad rebuild gives a consistent
    !! superset.
    impure subroutine s_amr_build_global_cb(pad)

        integer, intent(in) :: pad
        integer             :: j
        real(wp), parameter :: sentinel = -huge(1._wp)

        #:for D, X, E in [(1, 'x', 'm'), (2, 'y', 'n'), (3, 'z', 'p')]
            if (amr_dim(${D}$)) then
                if (allocated(amr_g${X}$cb)) deallocate (amr_g${X}$cb)
                allocate (amr_g${X}$cb(-1 - pad:${E}$_glb + pad)); amr_g${X}$cb = sentinel
                do j = -1 - pad, ${E}$ + pad
                    amr_g${X}$cb(start_idx(${D}$) + j) = ${X}$_cb(j)
                end do
                call s_mpi_allreduce_array_max(amr_g${X}$cb, ${E}$_glb + 2 + 2*pad)
            end if
        #:endfor

    end subroutine s_amr_build_global_cb

    !> Do two coarse-index boxes [alo:ahi] and [blo:bhi] overlap? Collapsed dims never disqualify.
    pure logical function f_amr_boxes_overlap(alo, ahi, blo, bhi) result(ov)

        integer, intent(in) :: alo(3), ahi(3), blo(3), bhi(3)

        ov = all((alo <= bhi .and. ahi >= blo) .or. .not. amr_dim)

    end function f_amr_boxes_overlap

    !> Index of the level-(level(k)-1) block that block k refines, or 0 for level 1 (parent is the L0 grid). Regions are in L0 cell
    !! indices at every level; proper nesting guarantees one overlapping parent.
    pure integer function f_amr_parent_block(k) result(p)

        integer, intent(in) :: k
        integer             :: j

        p = 0
        if (amr_block_level(k) <= 1) return
        do j = 1, amr_num_blocks
            if (amr_block_level(j) == amr_block_level(k) - 1 .and. f_amr_boxes_overlap(amr_region_lo_all(:,k), &
                & amr_region_hi_all(:,k), amr_region_lo_all(:,j), amr_region_hi_all(:,j))) then
                p = j
                return
            end if
        end do

    end function f_amr_parent_block

    !> Pack (dir=+1) / unpack (dir=-1) the fine cells of slot's q_cons over [dlo:dhi] in dim d (interior transverse, widened by gw)
    !! in a fixed order, so a packer and unpacker with matching extents align cell-for-cell. On GPU only this near-seam slab moves
    !! device<->host.
    impure subroutine s_amr_fine_slice(slot, d, dlo, dhi, buf, dir, gw)

        integer, intent(in)                 :: slot, d, dlo, dhi, dir
        real(wp), intent(inout), contiguous :: buf(:)
        integer, intent(in), optional       :: gw  !< also the transverse ghost strips, gw wide (active dims)
        integer                             :: i, a, b, c, fm(3), na, nb, nc, loc, ga, gb

        fm(1) = amr_slots(slot)%m; fm(2) = amr_slots(slot)%n; fm(3) = amr_slots(slot)%p
        loc = amr_loc_of(slot)
        nc = dhi - dlo + 1
        ga = 0; gb = 0
        ! Pack on the device into the contiguous buf and move only buf: flang miscomputes a strided section of a block's field in a
        ! target-update map clause (corrupts 2D+ np>1 seam ghosts). buf runs a fastest, then b, c, i; na/nb = transverse sizes.
        #:for D, TA, TB, IDX in [(1, 2, 3, 'c, a, b'), (2, 1, 3, 'a, c, b'), (3, 1, 2, 'a, b, c')]
            if (d == ${D}$) then
                if (present(gw)) then
                    ga = merge(gw, 0, amr_dim(${TA}$)); gb = merge(gw, 0, amr_dim(${TB}$))
                end if
                ! scalars: kernel bounds use na/nb, not host fm(..) (nvfortran/Cray)
                na = fm(${TA}$) + 1 + 2*ga; nb = fm(${TB}$) + 1 + 2*gb
                if (dir == 1) then  ! host <- device: pack on the device, copyout moves the contiguous buffer to host
                    $:GPU_PARALLEL_LOOP(collapse=4, copyout='[buf]')
                    do i = 1, amr_nst
                        do c = dlo, dhi
                            do b = -gb, nb - 1 - gb
                                do a = -ga, na - 1 - ga
                                    buf(1 + a + ga + na*(b + gb + nb*(c - dlo + nc*(i - 1)))) = real(amr_cons_st(${IDX}$, i, &
                                        & loc), wp)
                                end do
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()
                else  ! device <- host: copyin moves the contiguous buffer to device, then unpack on the device
                    $:GPU_PARALLEL_LOOP(collapse=4, copyin='[buf]')
                    do i = 1, amr_nst
                        do c = dlo, dhi
                            do b = -gb, nb - 1 - gb
                                do a = -ga, na - 1 - ga
                                    amr_cons_st(${IDX}$, i, &
                                                & loc) = real(buf(1 + a + ga + na*(b + gb + nb*(c - dlo + nc*(i - 1)))), stp)
                                end do
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()
                end if
            end if
        #:endfor

    end subroutine s_amr_fine_slice

    !> Convert a physical-space bbox to a global coarse-index bbox padded by pad_cells (uniform spacing). The spacing is the global
    !! one, so every rank gets the same box (a rank's own dx can differ in the last bit and flip the floor).
    pure subroutine s_amr_phys_to_cells(pmin, pmax, pad_cells, blo, bhi)

        real(wp), dimension(3), intent(in) :: pmin, pmax
        integer, intent(in)                :: pad_cells
        integer, intent(out)               :: blo(3), bhi(3)
        integer                            :: d, ncell(3)
        real(wp)                           :: h

        blo = 0; bhi = 0
        ncell = [m_glb, n_glb, p_glb] + 1
        do d = 1, 3
            if (.not. amr_dim(d)) cycle
            h = (glb_bounds(d)%end - glb_bounds(d)%beg)/real(ncell(d), wp)
            blo(d) = int((pmin(d) - glb_bounds(d)%beg)/h) - pad_cells
            bhi(d) = int((pmax(d) - glb_bounds(d)%beg)/h) + pad_cells
        end do

    end subroutine s_amr_phys_to_cells

    !> Rank-local bounding box of the Lagrangian bubbles or particles; pmin > pmax when the rank holds none.
    impure subroutine s_amr_lag_bbox_local(pmin, pmax)

        real(wp), dimension(3), intent(out) :: pmin, pmax

        if (bubbles_lagrange) then
            call s_lag_cloud_bbox_local(pmin, pmax)
        else
            call s_lag_particle_bbox_local(pmin, pmax)
        end if

    end subroutine s_amr_lag_bbox_local

    !> Rank-local per-stage guard: the local bubbles' or particles' padded bbox must stay clear of the current block (initial
    !! overlap, or drift beyond the regrid margin). The pad (mapCells + 2) covers the particles' kernel, interpolation and gradient
    !! stencils too.
    impure subroutine s_amr_check_lag_clear()

        real(wp), dimension(3) :: pmin_loc, pmax_loc
        integer                :: blo(3), bhi(3)

        if (.not. euler_lagrange .or. lag_amr_on) return
        call s_amr_lag_bbox_local(pmin_loc, pmax_loc)
        if (pmin_loc(1) > pmax_loc(1)) return  ! none on this rank
        call s_amr_phys_to_cells(pmin_loc, pmax_loc, mapCells + 2, blo, bhi)
        if (f_amr_boxes_overlap(blo, bhi, amr_slots(amr_cur)%region%lo, amr_slots(amr_cur)%region%hi)) then
            call s_mpi_abort('amr with Lagrangian bubbles or particles: the cloud (positions + smearing support) ' &
                             & // 'overlaps an active fine block, where the coupling would be lost. Keep the initial ' &
                             & // 'block clear of the cloud; under dynamic regrid, reduce amr_regrid_int or increase ' &
                             & // 'amr_buf so the exclusion margin covers the cloud drift between regrids')
        end if

    end subroutine s_amr_check_lag_clear

    !> minmod slope limiter: 0 if a,b differ in sign, else the smaller-magnitude argument.
    pure elemental function minmod(a, b) result(m)

        $:GPU_ROUTINE(parallelism='[seq]')
        real(wp), intent(in) :: a, b
        real(wp)             :: m

        if (a*b <= 0._wp) then
            m = 0._wp
        else if (abs(a) < abs(b)) then
            m = a
        else
            m = b
        end if

    end function minmod

    !> Minmod-limited linear value at fine offset (xix, xiy, xiz) in coarse cell u0, from its face neighbours (m, p) per direction;
    !! pass u0 for both neighbours of a direction without a slope.
    pure real(wp) function f_amr_lin(u0, xm, xp, ym, yp, zm, zp, xix, xiy, xiz) result(v)
        $:GPU_ROUTINE(parallelism='[seq]')
        real(wp), intent(in) :: u0, xm, xp, ym, yp, zm, zp, xix, xiy, xiz

        v = u0 + minmod(xp - u0, u0 - xm)*xix + minmod(yp - u0, u0 - ym)*xiy + minmod(zp - u0, u0 - zm)*xiz

    end function f_amr_lin

    !> 3D cylindrical: one component of the (r, theta) momentum pair of a cell at the angle ang from a reference cell, mapped to the
    !! reference cell's basis. second = .false. returns the r component, .true. the theta component. The (r, theta) basis turns with
    !! theta, so the components of one vector differ between a cell and its azimuthal neighbours, and between a parent and its
    !! children. The map is I + tan(ang/2) J, with J a quarter turn: a turn by ang/2 over cos(ang/2), not the turn by ang. With it,
    !! a pair that is the same around the ring (axisymmetric flow) maps to v + tan(ang/2) J v and a uniform vector maps to u -
    !! tan(ang/2) J u: both are a constant plus tan(ang/2) times a constant. The coarse-fine transfers are exact for such data, so
    !! they keep an axisymmetric flow and a uniform flow across the axis, and the children's maps average to the parent.
    pure real(wp) function f_amr_cyl3_turn(vr, vt, ang, second) result(v)
        $:GPU_ROUTINE(parallelism='[seq]')
        real(wp), intent(in) :: vr, vt, ang
        logical, intent(in)  :: second

        if (second) then
            v = vt + tan(0.5_wp*ang)*vr
        else
            v = vr - tan(0.5_wp*ang)*vt
        end if

    end function f_amr_cyl3_turn

    !> Inverse of f_amr_cyl3_turn: a pair given in the reference cell's basis, as the pair of the cell at the angle ang from it.
    pure real(wp) function f_amr_cyl3_unturn(vr, vt, ang, second) result(v)
        $:GPU_ROUTINE(parallelism='[seq]')
        real(wp), intent(in) :: vr, vt, ang
        logical, intent(in)  :: second
        real(wp)             :: t

        t = tan(0.5_wp*ang)
        if (second) then
            v = (vt - t*vr)/(1._wp + t*t)
        else
            v = (vr + t*vt)/(1._wp + t*t)
        end if

    end function f_amr_cyl3_unturn

    !> 3D cylindrical, limited-linear prolongation: what to add to one component of a child's (r, theta) momentum pair after the
    !! pair was interpolated component by component as any other variable. (rm, tm), (r0, t0), (rp, tp) are the pair of the parent's
    !! lower neighbour in theta, of the parent and of its upper neighbour, xiz is the child's offset in theta and dth the parent's
    !! width. The theta slope of the components is taken out and replaced by that of the mapped pair (f_amr_cyl3_turn), mapped to
    !! the child's basis. The mapped pair of an axisymmetric pair and of a uniform vector is linear in tan(k dth/2), not in k, so
    !! its slope is evaluated at tan(xiz dth/2)/tan(dth/2). Both fields then come out exact, the x and r slopes stay as
    !! interpolated, and the corrections of the two children in theta, mapped to the parent's basis, average to zero.
    pure real(wp) function f_amr_cyl3_lin_fix(rm, r0, rp, tm, t0, tp, xiz, dth, second) result(v)
        $:GPU_ROUTINE(parallelism='[seq]')
        real(wp), intent(in) :: rm, r0, rp, tm, t0, tp, xiz, dth
        logical, intent(in)  :: second
        real(wp)             :: xil, cr, ct

        xil = tan(0.5_wp*xiz*dth)/tan(0.5_wp*dth)
        cr = r0 + minmod(f_amr_cyl3_turn(rp, tp, dth, .false.) - r0, r0 - f_amr_cyl3_turn(rm, tm, -dth, .false.))*xil
        ct = t0 + minmod(f_amr_cyl3_turn(rp, tp, dth, .true.) - t0, t0 - f_amr_cyl3_turn(rm, tm, -dth, .true.))*xil
        if (second) then
            v = f_amr_cyl3_unturn(cr, ct, xiz*dth, .true.) - (t0 + minmod(tp - t0, t0 - tm)*xiz)
        else
            v = f_amr_cyl3_unturn(cr, ct, xiz*dth, .false.) - (r0 + minmod(rp - r0, r0 - rm)*xiz)
        end if

    end function f_amr_cyl3_lin_fix

    !> Admissible fine cell: positive density and (except model 4) positive internal energy; a NaN state is inadmissible.
    pure logical function f_amr_cons_ok(fi, fj, fk, loc) result(ok)

        $:GPU_ROUTINE(parallelism='[seq]')
        integer, intent(in) :: fi, fj, fk, loc
        real(wp)            :: rho, ke
        integer             :: v

        rho = 0._wp; ke = 0._wp
        do v = eqn_idx%cont%beg, eqn_idx%cont%end
            rho = rho + real(amr_cons_st(fi, fj, fk, v, loc), wp)
        end do
        ok = rho > 0._wp
        if (ok .and. model_eqns /= 4) then
            do v = eqn_idx%mom%beg, eqn_idx%mom%end
                ke = ke + real(amr_cons_st(fi, fj, fk, v, loc), wp)**2
            end do
            ok = real(amr_cons_st(fi, fj, fk, eqn_idx%E, loc), wp) - 0.5_wp*ke/rho > 0._wp
        end if

    end function f_amr_cons_ok

    !> Average over one child (offset xi: +/-1/4 at ratio 2, +/-1/8 or +/-3/8 at ratio 4) of the middle of five cell averages q: the
    !! conservative quartic, or MC-limited linear where any child leaves the range of the three nearest averages. That range is
    !! widened only where the three second differences share a sign (smooth data): by the smallest of them, c, at a local extremum
    !! of the averages, and where they are monotone by c/4 times the ratio of the smallest to the largest, never across zero. A
    !! smooth extremum in the next cell needs c/8 for halves and 5c/32 for quarters (without it the fill is second order there) and
    !! has a ratio near one; at the foot of a steep front c is as large as q(0) and the ratio is small; at an under- or overshoot
    !! beside a front the differences change sign and the quartic's slope is the front's, not the cell's. All children are tested so
    !! siblings share one reconstruction (their mean stays q(0)). The sign tests see differences within round-off of the stencil's
    !! magnitude as zero: otherwise a plateau's round-off noise picks the branch, and the fill jumps by up to c.
    pure real(wp) function f_amr_quartic_child(q, xi) result(v)
        $:GPU_ROUTINE(parallelism='[seq]')
        real(wp), intent(in) :: q(-2:2), xi
        real(wp)             :: c, a, b, d, dl, dc, dr, lo, hi, o1, o3, e, vlo, vhi, dv, t, sl, sc, sr

        a = q(1) - q(0); b = q(0) - q(-1)
        dl = q(-2) - 2._wp*q(-1) + q(0); dc = a - b; dr = q(0) - 2._wp*q(1) + q(2)
        if (nint(8._wp*abs(xi)) == 2) then
            d = (3._wp*(q(-2) - q(2)) - 22._wp*(q(-1) - q(1)))/128._wp
            vlo = q(0) - abs(d); vhi = q(0) + abs(d); dv = sign(1._wp, xi)*d
        else
            o1 = (90._wp*(q(1) - q(-1)) - 13._wp*(q(2) - q(-2)))/1024._wp
            o3 = (262._wp*(q(1) - q(-1)) - 35._wp*(q(2) - q(-2)))/1024._wp
            e = (7._wp*(dl + dr) - 78._wp*dc)/2048._wp
            vlo = min(q(0) + e - abs(o1), q(0) - e - abs(o3)); vhi = max(q(0) + e + abs(o1), q(0) - e + abs(o3))
            dv = merge(sign(1._wp, xi)*o1 + e, sign(1._wp, xi)*o3 - e, nint(8._wp*abs(xi)) == 1)
        end if
        lo = min(q(-1), q(0), q(1)); hi = max(q(-1), q(0), q(1))
        t = 1.e-12_wp*max(abs(q(-2)), abs(q(-1)), abs(q(0)), abs(q(1)), abs(q(2)))
        sl = merge(0._wp, dl, abs(dl) <= t); sc = merge(0._wp, dc, abs(dc) <= t); sr = merge(0._wp, dr, abs(dr) <= t)
        if (abs(a) <= t) a = 0._wp
        if (abs(b) <= t) b = 0._wp
        c = 0._wp
        if (sl*sc > 0._wp .and. sc*sr > 0._wp) then
            c = min(abs(dl), abs(dc), abs(dr))
            if (a*b > 0._wp) c = min(0.25_wp*c*c/max(abs(dl), abs(dc), abs(dr)), max(lo, 0._wp, -hi))
        end if
        lo = lo - c; hi = hi + c
        if (vlo >= lo .and. vhi <= hi) then
            v = q(0) + dv
        else
            v = q(0)
            if (a*b > 0._wp) v = q(0) + sign(min(0.5_wp*abs(a + b), 2._wp*min(abs(a), abs(b))), a)*xi
        end if

    end function f_amr_quartic_child

    !> Axisymmetric radial pass of the quartic fill: child b of global row j (level ratio rl) from the volume averages q(-2:2) of
    !! rows j-2..j+2. Where those rows are equal-width (above the axis cell's descendants), r*q is quartic-filled as plain averages
    !! and divided by the child's centroid radius, so the children's r dr-weighted mean is q(0) and a uniform state stays exact;
    !! nearer the axis, minmod-limited linear about the parent's volume centroid (f_amr_cyl_child_xi).
    pure real(wp) function f_amr_cyl_quartic_child(q, j, b, rr, rl) result(v)
        $:GPU_ROUTINE(parallelism='[seq]')
        real(wp), intent(in) :: q(-2:2)
        integer, intent(in)  :: j, b, rr, rl
        real(wp)             :: w(-2:2), off
        integer              :: k

        off = real(b, wp) - 0.5_wp*real(rr - 1, wp)
        if (j - 2 >= rl) then
            do k = -2, 2
                w(k) = q(k)*f_amr_cyl_g(j + k, rl)
            end do
            v = real(rr, wp)*f_amr_quartic_child(w, off/real(rr, wp))/(real(rr, wp)*f_amr_cyl_g(j, rl) + off)
        else
            v = q(0) + minmod(q(1) - q(0), q(0) - q(-1))*f_amr_cyl_child_xi(j, b, rr, rl)
        end if

    end function f_amr_cyl_quartic_child

    !> Point fs(i) at column c = i - sys_size of the pb/mv pair (pb(:,:,:,q,b) for c <= nnode*nb, then mv's), lower bounds lo.
    impure subroutine s_amr_view_pbmv(fs, i, pb, mv, lo)

        type(scalar_field), dimension(:), intent(inout)        :: fs
        integer, intent(in)                                    :: i, lo(3)
        real(stp), dimension(:,:,:,:,:), target, intent(inout) :: pb, mv
        integer                                                :: c, q, b

        c = mod(i - sys_size - 1, nnode*nb); q = mod(c, nnode) + 1; b = c/nnode + 1
        if (i - sys_size <= nnode*nb) then
            fs(i)%sf(lo(1):,lo(2):,lo(3):) => pb(:,:,:,q, b)
        else
            fs(i)%sf(lo(1):,lo(2):,lo(3):) => mv(:,:,:,q, b)
        end if
        $:GPU_ENTER_DATA(copyin='[fs(i)%sf]')
        $:GPU_ENTER_DATA(attach='[fs(i)%sf]')

    end subroutine s_amr_view_pbmv

    !> Level 0 as amr_nst fields (amr_q0 from q, amr_q0s from the step-start qs): views of the conserved variables and of
    !! pb_ts/mv_ts, so the AMR fills, folds, regrids and restarts carry pb/mv with the rest.
    impure subroutine s_amr_bind_coarse(q, qs)

        type(scalar_field), dimension(sys_size), intent(in) :: q, qs

        call s_bind(amr_q0, q, 1)
        call s_bind(amr_q0s, qs, 2)

    contains

        impure subroutine s_bind(fs, qv, t)

            type(scalar_field), allocatable, intent(inout)      :: fs(:)
            type(scalar_field), dimension(sys_size), intent(in) :: qv
            integer, intent(in)                                 :: t
            type(scalar_field), allocatable                     :: tmp(:)
            integer                                             :: i

            ! CCE OpenMP-offload: allocate a local, move_alloc (as amr_cg)

            allocate (tmp(1:amr_nst)); call move_alloc(tmp, fs)
            $:GPU_ENTER_DATA(create='[fs]')
            do i = 1, sys_size
                fs(i)%sf => qv(i)%sf
                $:GPU_ENTER_DATA(copyin='[fs(i)%sf]')
                $:GPU_ENTER_DATA(attach='[fs(i)%sf]')
            end do
            do i = sys_size + 1, amr_nst
                call s_amr_view_pbmv(fs, i, pb_ts(t)%sf, mv_ts(t)%sf, idwbuff(:)%beg)
            end do

        end subroutine s_bind

    end subroutine s_amr_bind_coarse

    !> Allocate the pooled q_prim/rhs advance scratch (idempotent). The lockstep driver associates it for every block, so it must
    !! exist on every rank, including one that never allocates a slot. rhs gets the igr widening.
    impure subroutine s_amr_scr_init()

        integer                         :: i, slo(3), shi(3)
        type(scalar_field), allocatable :: tmp_p(:), tmp_r(:)

        if (allocated(amr_scr_prim)) return
        ! blocks are stacked along the last active dimension (see amr_cons_br)
        slo = [mbuf_lo(1), mbuf_lo(2), mbuf_lo(3)]; shi = [mbuf_hi(1), mbuf_hi(2), mbuf_hi(3)]
        shi(num_dims) = slo(num_dims) + amr_br_batch*(shi(num_dims) - slo(num_dims) + 1) - 1
        ! CCE OpenMP-offload: a bare module-scope scalar_field array aborts on allocate (lib-4425); allocate a local, move_alloc.
        allocate (tmp_p(1:sys_size)); call move_alloc(tmp_p, amr_scr_prim)
        allocate (tmp_r(1:sys_size)); call move_alloc(tmp_r, amr_scr_rhs)
        $:GPU_ENTER_DATA(create='[amr_scr_prim, amr_scr_rhs]')
        do i = 1, sys_size
            @:ALLOCATE(amr_scr_prim(i)%sf(mbuf_lo(1):shi(1), mbuf_lo(2):shi(2), mbuf_lo(3):shi(3)))
            if (igr) then
                @:ALLOCATE(amr_scr_rhs(i)%sf(mbuf_lo(1):shi(1), min(mbuf_lo(2), -1):max(shi(2), 1), min(mbuf_lo(3), &
                           & -1):max(shi(3), 1)))
            else
                @:ALLOCATE(amr_scr_rhs(i)%sf(mbuf_lo(1):shi(1), mbuf_lo(2):shi(2), mbuf_lo(3):shi(3)))
            end if
            @:ACC_SETUP_SFs(amr_scr_prim(i))
            @:ACC_SETUP_SFs(amr_scr_rhs(i))
        end do
        ! also the wall columns' (chemistry diffusion with ib), whose time-step limit converts from it as the first guess
        if (mean_temp_wall > 0._wp .or. (ib .and. chemistry .and. chem_params%diffusion)) then
            @:ALLOCATE(amr_T_blk%sf(mbuf_lo(1):mbuf_hi(1), mbuf_lo(2):mbuf_hi(2), mbuf_lo(3):mbuf_hi(3)))
            @:ACC_SETUP_SFs(amr_T_blk)
            amr_T_blk%sf = dflt_T_guess
            $:GPU_UPDATE(device='[amr_T_blk%sf]')
        end if
        if (ib .or. synthetic_turbulence .or. mean_temp_wall > 0._wp) then
            allocate (tmp_p(1:sys_size)); call move_alloc(tmp_p, amr_scr_prim_blk)
            $:GPU_ENTER_DATA(create='[amr_scr_prim_blk]')
            do i = 1, sys_size
                @:ALLOCATE(amr_scr_prim_blk(i)%sf(mbuf_lo(1):mbuf_hi(1), mbuf_lo(2):mbuf_hi(2), mbuf_lo(3):mbuf_hi(3)))
                @:ACC_SETUP_SFs(amr_scr_prim_blk(i))
            end do
        end if

    end subroutine s_amr_scr_init

    !> Grow-on-demand sizing for append-only tables and pools: a grow preserves the entries already appended.
    impure subroutine s_amr_size_int(a, n)

        integer, allocatable, intent(inout) :: a(:)
        integer, intent(in)                 :: n
        integer, allocatable                :: tmp(:)

        if (.not. allocated(a)) then
            allocate (a(max(n, 64)))
            return
        end if
        if (size(a) >= n) return
        call move_alloc(a, tmp)
        allocate (a(max(n, 2*size(tmp))))
        a(1:size(tmp)) = tmp

    end subroutine s_amr_size_int

    impure subroutine s_amr_size_int3(a, n)

        integer, allocatable, intent(inout) :: a(:,:)
        integer, intent(in)                 :: n

        call s_amr_size_rows(a, 3, n)

    end subroutine s_amr_size_int3

    !> s_amr_size_int for a table of n columns of r ints.
    impure subroutine s_amr_size_rows(a, r, n)

        integer, allocatable, intent(inout) :: a(:,:)
        integer, intent(in)                 :: r, n
        integer, allocatable                :: tmp(:,:)

        if (.not. allocated(a)) then
            allocate (a(r, max(n, 64)))
            return
        end if
        if (size(a, 2) >= n) return
        call move_alloc(a, tmp)
        allocate (a(r, max(n, 2*size(tmp, 2))))
        a(:,1:size(tmp, 2)) = tmp

    end subroutine s_amr_size_rows

    !> Wire pools, growing by doubling. dev keeps the pool device-resident: the old one is retired (kept allocated and mapped until
    !! finalize, see amr_retired) and the new one created; contents never survive a wave, so nothing is copied.
    impure subroutine s_amr_size_real(a, n, dev)

        real(wp), allocatable, intent(inout) :: a(:)
        integer, intent(in)                  :: n
        logical, intent(in)                  :: dev
        real(wp), allocatable                :: tmp(:)

        if (.not. allocated(a)) then
            allocate (a(max(n, 64)))
            if (dev) then
                $:GPU_ENTER_DATA(create='[a]')
            end if
            return
        end if
        if (size(a) >= n) return
        if (dev) then
            amr_n_retired = amr_n_retired + 1
            if (amr_n_retired > size(amr_retired)) call s_mpi_abort('amr: more device wire-pool growths than amr_retired holds')
            call move_alloc(a, amr_retired(amr_n_retired)%a)
            allocate (a(max(n, 2*size(amr_retired(amr_n_retired)%a))))
            $:GPU_ENTER_DATA(create='[a]')
            return
        end if
        call move_alloc(a, tmp)
        allocate (a(max(n, 2*size(tmp))))
        a(1:size(tmp)) = tmp

    end subroutine s_amr_size_real

    !> Free the retired device wire pools (finalize only: no transfer can reach them after this).
    impure subroutine s_amr_free_retired()

        integer :: i

        do i = 1, amr_n_retired
            $:GPU_EXIT_DATA(delete='[amr_retired(i)%a]')
            deallocate (amr_retired(i)%a)
        end do
        amr_n_retired = 0

    end subroutine s_amr_free_retired

    !> Bytes of one block's column of the flat store (one field family): the mbuf extents (interior plus ghost layers) x sys_size at
    !! the store's precision.
    pure function f_amr_col_bytes() result(b)

        integer(8) :: b

        b = product(int(mbuf_hi - mbuf_lo + 1, 8))*int(amr_nst, 8)*int(storage_size(0._stp)/8, 8)

    end function f_amr_col_bytes

    !> Largest Mie-Gruneisen compression over this rank's fine blocks, as a fraction of each phase's mu_max. Level 0 holds only the
    !! restricted average, so a fine cell past the limit would otherwise go unreported (m_eos clamps mu silently).
    impure function f_amr_mg_mu_frac_max() result(frac_max)

        real(wp) :: frac_max
        real(wp) :: frac
        integer  :: k, loc, i, j, l, fl, fm, fn, fp

        frac_max = 0._wp
        do k = 1, amr_num_blocks
            if (.not. amr_owns_all(k)) cycle
            loc = amr_loc_of(k); fm = amr_slots(k)%m; fn = amr_slots(k)%n; fp = amr_slots(k)%p
            $:GPU_PARALLEL_LOOP(collapse=3, private='[i, j, l, fl, frac]', reduction='[[frac_max]]', reductionOp='[max]')
            do l = 0, fp
                do j = 0, fn
                    do i = 0, fm
                        $:GPU_LOOP(parallelism='[seq]')
                        do fl = 1, num_fluids
                            if (eoss(fl) == eos_mie_gruneisen) then
                                frac = (real(amr_cons_st(i, j, l, eqn_idx%cont%beg + fl - 1, loc), wp)/max(real(amr_cons_st(i, j, &
                                        & l, eqn_idx%adv%beg + fl - 1, loc), wp), &
                                        & sgm_eps)/eos_coeffs(fl)%rho0 - 1._wp)/eos_coeffs(fl)%mu_max
                                frac_max = max(frac_max, frac)
                            end if
                        end do
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
        end do

    end function f_amr_mg_mu_frac_max

    !> Cells advanced per step on each level (0 = base grid). Block regions are global, so any rank can count them.
    pure subroutine s_get_amr_num_cells(nc)

        integer(8), intent(out) :: nc(0:amr_max_level)
        integer                 :: k, lev

        nc = 0_8
        nc(0) = product(int((/m_glb, n_glb, p_glb/) + 1, 8))
        do k = 1, amr_num_blocks
            lev = amr_block_level(k)
            nc(lev) = nc(lev) + product(merge(int(amr_region_hi_all(:,k) - amr_region_lo_all(:,k) + 1, 8)*int(amr_ref_ratio, &
               & 8)**lev, 1_8, amr_dim))
        end do

    end subroutine s_get_amr_num_cells

end module m_amr_state
