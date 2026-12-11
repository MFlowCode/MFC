!>
!!@file
!!@brief Contains module m_amr

#! AMD OpenMP lane: assert allocatables present on every kernel here (see OMP_DEFAULT_STR). A kernel naming an unallocated
#! module array aborts, so conditionally allocated ones (sw_jac/jac: igr) are named only under their allocation condition.
#:set MFC_OMP_PRESENT_ALLOCATABLE = True
#:include 'macros.fpp'

!> @brief Block-structured AMR: up to amr_max_blocks refined blocks (2:1 or 4:1 per amr_ref_ratio), optionally nested to
!! amr_max_level, advanced with the shared solver via grid-state swap and conservatively coupled to each block's parent level (ghost
!! prolongation, Berger-Colella flux reflux, restriction) and dynamic regrid.
module m_amr

#ifdef MFC_MPI
    use mpi  !< MPI-IO for the parallel_io AMR restart file
#endif

    use m_derived_types  ! scalar_field, t_box, int_bounds_info
    use m_global_parameters
    use m_amr_cyl
    use m_mpi_proxy, only: s_mpi_abort
    use m_mpi_common, only: s_mpi_allreduce_integer_min, s_mpi_allreduce_integer_max, s_mpi_allreduce_vectors_sum
    use m_boundary_common, only: bc_buffers
    use m_boundary_primitives, only: amr_dpx, amr_dpy, amr_dpz, f_vel_ramp, bc_vel_ramp  ! the ramp also for m_amr_stage
    use m_variables_conversion, only: s_convert_primitive_to_conservative_variables
    use m_ibm, only: s_ibm_alloc_fine
    use m_phase_timing, only: s_mem_note, s_mem_note_fields, MEM_STORE, MEM_SCRATCH, MEM_PATCH
    use m_amr_state
    use m_amr_distribution
    use m_amr_wave
    use m_amr_store
    use m_amr_exchange
    use m_amr_seam
    use m_amr_frame
    use m_amr_transfer
    use m_amr_advance

    implicit none

    !> Re-exports every AMR service module.

contains

    !> Build the static refined level-1 block (no-op unless amr); runs after the level-0 grid and time-steppers are set up.
    impure subroutine s_initialize_amr_module()

        amr_dim = [.true., n_glb > 0, p_glb > 0]
        amr_sidx = 0; amr_sidx(1:num_dims) = start_idx
        amr_ext = merge([m, n, p], 0, amr_dim)

        if (.not. amr) return

        amr_cyl = cyl_coord
        amr_cyl3 = cyl_coord .and. p > 0
#ifdef MFC_GPU
        amr_fw_dev = rdma_mpi
#endif
        amr_br_batch = amr_bat_lim
        amr_npb = merge(2*nnode*nb, 0, qbmm .and. .not. polytropic); amr_nst = sys_size + amr_npb
        $:GPU_UPDATE(device='[amr_npb, amr_nst]')

        call s_amr_alloc_pool()
        amr_block_level = 1  ! init default (level-1); regrid re-tags each block's level for nesting
        amr_num_levels = 1
        amr_num_blocks = 1
        amr_cur = 1
        amr_seam_pairs_dirty = .true.; amr_seam_pairs_nblk = -1  ! force a seam-list build on the first fine-fine halo
        amr_mesh_epoch = amr_mesh_epoch + 1

        call s_amr_init_axis()
        call s_amr_init_domain_faces()
        call s_amr_init_extents()
        call s_amr_init_report()
        call s_amr_scr_init()
        call s_amr_init_swap_buffers()
        ! the fine-distribution owner rebuilds whole-block fine coordinates from these; the ghosts of a block on the axis or on a
        ! domain face read the rows past it
        call s_amr_build_global_cb(merge(buff_size, 0, amr_cyl .or. any(amr_dom_bc /= 0)))
        call s_amr_init_cyl_weights()
        call s_amr_init_coarse_patch()
        ! the coarse decomposition is a structured split computed O(1) per rank by s_amr_rank_decomp; validate it against this rank
        call s_amr_validate_decomp()
        ! per-slot fine-grid IB marker fields, sized like q_cons
        if (ib) call s_ibm_alloc_fine(amr_max_blocks, mbuf_lo(1), mbuf_hi(1), mbuf_lo(2), mbuf_hi(2), mbuf_lo(3), mbuf_hi(3))
        call s_amr_init_first_blocks()
        call s_amr_init_tags()

    end subroutine s_initialize_amr_module

    !> 2D axisymmetric AMR: the axis BC code (0 for an annulus or Cartesian) and whether this rank's subdomain holds the axis.
    impure subroutine s_amr_init_axis()

        integer :: code_loc, code_glb

        code_loc = 0
        ! 3D cylindrical: the axis is BC_AXIS (the theta+pi partner); 2D axisymmetric: BC_REFLECTIVE or BC_AXIS
        if (amr_cyl .and. (bc_y%beg == BC_AXIS .or. (p_glb == 0 .and. bc_y%beg == BC_REFLECTIVE))) then
            if (abs(y_cb(-1)) <= epsilon(1._wp)*abs(y_cb(n))) code_loc = -bc_y%beg
        end if
        call s_mpi_allreduce_integer_max(code_loc, code_glb)
        amr_axis_bc = -code_glb
        amr_axis_rank = code_loc /= 0
        $:GPU_UPDATE(device='[amr_cyl]')

    end subroutine s_amr_init_axis

    !> The domain faces a block may rest on (amr_dom_bc): those whose code f_amr_open_code accepts. There the fine advance fills the
    !! block's ghosts from its own cells as the solver does on a uniform grid, and s_amr_domain_ghost_cons fills the coarse
    !! conserved ghosts a patch reaching past the face prolongs from, exactly as the solver's primitive fill. Not the radial or
    !! azimuthal faces of a cylindrical grid (the axis has its own path), nor physics whose ghost fill carries more than the
    !! conserved state (stresses, moments, the colour function, temperatures, bodies, particles) or IGR's sigma.
    impure subroutine s_amr_init_domain_faces()

        integer :: d, k, code_loc(6), code_glb
        logical :: ok

        amr_dom_bc = 0
        ! per-cell boundary patches (num_bc_patches) give a face several codes, which one frame code cannot carry
        ok = .not. (igr .or. surface_tension .or. hypoelasticity .or. qbmm .or. bubbles_lagrange .or. ib .or. chemistry .or. mhd &
                    & .or. relativity .or. num_bc_patches > 0)
        amr_rank_bc = reshape([bc_x%beg, bc_y%beg, bc_z%beg, bc_x%end, bc_y%end, bc_z%end], [3, 2])
        code_loc = 0
        #:for D, X in [(1, 'x'), (2, 'y'), (3, 'z')]
            if (bc_${X}$%beg < 0) code_loc(2*${D}$ - 1) = -bc_${X}$%beg
            if (bc_${X}$%end < 0) code_loc(2*${D}$) = -bc_${X}$%end
        #:endfor
        do k = 1, 6
            call s_mpi_allreduce_integer_max(code_loc(k), code_glb)
            d = (k + 1)/2
            if (.not. ok .or. d > num_dims .or. (amr_cyl .and. d >= 2)) cycle
            if (f_amr_open_code(-code_glb)) amr_dom_bc(d, 2 - mod(k, 2)) = -code_glb
        end do
        if (any(amr_dom_bc == BC_DIRICHLET)) call s_amr_init_dirichlet()
        ! the ghost and Dirichlet kernels name the tables of every direction: one cell where a direction has none
        #:for X in ['x', 'y', 'z']
            if (.not. allocated(amr_dc${X}$)) then
                @:ALLOCATE(amr_dc${X}$(1:amr_nst, 0:0, 0:0, 1:2))
                amr_dc${X}$ = 0._wp
                $:GPU_UPDATE(device='[amr_dc' + X + ']')
            end if
            if (.not. allocated(amr_dp${X}$)) then
                @:ALLOCATE(amr_dp${X}$(1:sys_size + 1, 0:0, 0:0, 1:2))
                amr_dp${X}$ = 0._wp
                $:GPU_UPDATE(device='[amr_dp' + X + ']')
            end if
        #:endfor

    end subroutine s_amr_init_domain_faces

    !> Dirichlet (bc = -17) faces a block may rest on: gather each face's boundary data (bc_buffers, held by the ranks on the face)
    !! over the whole face on every rank (amr_dpx..z, read by a fine frame's s_dirichlet_amr), and its conserved ghost state at rest
    !! with the velocity apart (amr_dcx..z, read by AMR_BC_GHOST on the coarse grid and in a parent's patch). The conversion is the
    !! solver's own, run on a one-row slab of the face.
    impure subroutine s_amr_init_dirichlet()

        integer                                       :: nv, ta, tb, i, s, ka, kb, sm, sn, sp, j0, k0
        real(wp), allocatable                         :: w(:,:), w2(:,:)
        type(scalar_field), allocatable, dimension(:) :: qp, qc

        nv = sys_size + merge(1, 0, chemistry .or. heat_conduction)
        #:for D, X, TA, TB, KA, KB in [(1, 'x', 'n_glb', 'p_glb', 'k', 'l'), (2, 'y', 'm_glb', 'p_glb', 'k', 'l'), &
                                       & (3, 'z', 'm_glb', 'n_glb', 'k', 'l')]
            if (any(amr_dom_bc(${D}$,:) == BC_DIRICHLET)) then
                ta = ${TA}$; tb = ${TB}$
                if (${D}$ == 1) then; j0 = amr_sidx(2); k0 = amr_sidx(3)
            else if (${D}$ == 2) then; j0 = amr_sidx(1); k0 = amr_sidx(3)
                else; j0 = amr_sidx(1); k0 = amr_sidx(2); end if
                @:ALLOCATE(amr_dp${X}$(1:nv, 0:ta, 0:tb, 1:2))
                @:ALLOCATE(amr_dc${X}$(1:amr_nst, 0:ta, 0:tb, 1:2))
                amr_dp${X}$ = 0._wp; amr_dc${X}$ = 0._wp
                do s = 1, 2
                    if (amr_dom_bc(${D}$, s) /= BC_DIRICHLET .or. amr_rank_bc(${D}$, s) /= BC_DIRICHLET) cycle
                    #:if D == 1
                        do kb = 0, p; do ka = 0, n
                            amr_dpx(:,ka + j0, kb + k0, s) = bc_buffers(1, s)%sf(1:nv,ka, kb)
                        end do; end do
                    #:elif D == 2
                        do kb = 0, p; do ka = 0, m
                            amr_dpy(:,ka + j0, kb + k0, s) = bc_buffers(2, s)%sf(ka,1:nv,kb)
                        end do; end do
                    #:else
                        do kb = 0, n; do ka = 0, m
                            amr_dpz(:,ka + j0, kb + k0, s) = bc_buffers(3, s)%sf(ka, kb,1:nv)
                        end do; end do
                    #:endif
                end do
                allocate (w(nv, (ta + 1)*(tb + 1)*2), w2(nv, (ta + 1)*(tb + 1)*2))
                w = reshape(amr_dp${X}$, shape(w))
                call s_mpi_allreduce_vectors_sum(w, w2, nv, size(w, 2))
                amr_dp${X}$ = reshape(w2, shape(amr_dp${X}$))
                deallocate (w, w2)
                ! the conserved state at rest: the solver's conversion over a one-row slab (m, n, p set to the slab's extents)
                allocate (qp(sys_size), qc(sys_size))
                do i = 1, sys_size
                    allocate (qp(i)%sf(0:0,0:ta,0:tb), qc(i)%sf(0:0,0:ta,0:tb))
                end do
                sm = m; sn = n; sp = p
                m = 0; n = ta; p = tb
                do s = 1, 2
                    if (amr_dom_bc(${D}$, s) /= BC_DIRICHLET) cycle
                    do i = 1, sys_size
                        qp(i)%sf(0,:,:) = amr_dp${X}$(i,:,:,s)
                        if (i >= eqn_idx%mom%beg .and. i <= eqn_idx%mom%end) qp(i)%sf = 0._wp
                    end do
                    call s_convert_primitive_to_conservative_variables(qp, qc)
                    do i = 1, amr_nst
                        if (i >= eqn_idx%mom%beg .and. i <= eqn_idx%mom%end) then
                            amr_dc${X}$(i,:,:,s) = amr_dp${X}$(i,:,:,s)
                        else
                            amr_dc${X}$(i,:,:,s) = qc(i)%sf(0,:,:)
                        end if
                    end do
                end do
                m = sm; n = sn; p = sp
                do i = 1, sys_size
                    deallocate (qp(i)%sf, qc(i)%sf)
                end do
                deallocate (qp, qc)
                $:GPU_UPDATE(device='[amr_dp' + X + ', amr_dc' + X + ']')
            end if
        #:endfor

    end subroutine s_amr_init_dirichlet

    !> amr_cyl_g(j) = y_cc/dy and amr_cyl_h(j) = dy of global level-0 row j over the rows a patch reaches: mirrored below the axis,
    !! extended at the uniform spacing past the other edges (only ghost children read those).
    impure subroutine s_amr_init_cyl_weights()

        integer :: j, ng

        if (.not. amr_cyl) return
        ng = buff_size + 2*amr_ref_ratio
        @:ALLOCATE(amr_cyl_g(-ng:n_glb + ng), amr_cyl_h(-ng:n_glb + ng))
        do j = 0, n_glb
            amr_cyl_h(j) = amr_gycb(j) - amr_gycb(j - 1)
            amr_cyl_g(j) = 0.5_wp*(amr_gycb(j - 1) + amr_gycb(j))/amr_cyl_h(j)
        end do
        do j = 1, ng
            amr_cyl_g(n_glb + j) = amr_cyl_g(n_glb) + real(j, wp); amr_cyl_h(n_glb + j) = amr_cyl_h(n_glb)
            if (amr_axis_bc /= 0) then
                amr_cyl_g(-j) = -amr_cyl_g(j - 1); amr_cyl_h(-j) = amr_cyl_h(j - 1)
            else
                amr_cyl_g(-j) = amr_cyl_g(0) - real(j, wp); amr_cyl_h(-j) = amr_cyl_h(0)
            end if
        end do
        $:GPU_UPDATE(device='[amr_cyl_g, amr_cyl_h]')

    end subroutine s_amr_init_cyl_weights

    !> Block caps and preallocation extents. buff_size is unknown at checker time, so the geometric aborts live here.
    impure subroutine s_amr_init_extents()

        integer :: d, bad_loc, bad_glb, fit_d, nglb(3)
        logical :: open_lo

        call s_amr_compute_isect(amr_block_beg, amr_block_end)

        ! the fine ghost shell and reflux outside cells must stay inside the global domain; a block may rest on the axis or on a
        ! reflective or extrapolation face (amr_dom_bc), and a 3D cylindrical block spans the whole (periodic) azimuth
        if (amr_cyl3 .and. (amr_block_beg(3) /= 0 .or. amr_block_end(3) /= p_glb)) then
            call s_mpi_abort('amr with 3D cylindrical coordinates: the block must span the whole azimuth (amr_block_beg(3) = 0, ' &
                             & // 'amr_block_end(3) = p)')
        end if
        nglb = [m_glb, n_glb, p_glb]
        bad_loc = 0
        do d = 1, num_dims
            if (d == 3 .and. amr_cyl3) cycle
            open_lo = amr_dom_bc(d, 1) /= 0 .or. (d == 2 .and. amr_axis_bc /= 0)
            if (amr_block_beg(d) < buff_size .and. .not. (open_lo .and. amr_block_beg(d) == 0)) bad_loc = 1
            if (amr_block_end(d) > nglb(d) - buff_size .and. .not. (amr_dom_bc(d, &
                & 2) /= 0 .and. amr_block_end(d) == nglb(d))) bad_loc = 1
        end do
        if (bad_loc == 1) then
            call s_mpi_abort('amr block must lie at least buff_size cells inside the domain boundaries, or rest on a ' &
                             & // 'boundary a block may touch (block index 0 or m/n/p; not periodic); see ' &
                             & // 'docs/documentation/amr.md for the boundaries and physics this excludes')
        end if
        ! a block resting on a domain face reads the coarse ghost layers past it, which reach buff_size cells
        if (any(amr_dom_bc /= 0) .and. f_amr_cpat_mar() > buff_size) then
            call s_mpi_abort('amr: the coarse patch margin exceeds the ghost layers a block resting on a domain face reads')
        end if

        ! The fine advance reuses solver scratch sized to the local grid, so a static IB block (never tiled) must fit a rank's local
        ! half-extent; other blocks are tiled to <= amr_maxc_fit.
        bad_loc = 0
        if (ib .and. amr_regrid_int == 0) then
            if (amr_ref_ratio*(amr_block_end(1) - amr_block_beg(1) + 1) - 1 > m) bad_loc = 1
            if (n_glb > 0 .and. amr_ref_ratio*(amr_block_end(2) - amr_block_beg(2) + 1) - 1 > n) bad_loc = 1
            if (p_glb > 0 .and. amr_ref_ratio*(amr_block_end(3) - amr_block_beg(3) + 1) - 1 > p) bad_loc = 1
        end if
        call s_mpi_allreduce_integer_max(bad_loc, bad_glb)
        if (bad_glb == 1) then
            call s_mpi_abort('amr fine extent exceeds a rank local grid (solver scratch is local-sized): a static ' &
                             & // 'immersed-body block is owned whole and un-tiled, so it may cover at most about half of any ' &
                             & // 'rank subdomain per dimension; shrink the body region or use fewer ranks')
        end if

        ! max coarse block cells per dim; 1 for collapsed dims
        amr_maxc = merge(([m_glb, n_glb, p_glb] + 1)/amr_ref_ratio, 1, amr_dim)

        ! Regrid box cap: min over ranks of the local half-extent, or the absolute amr_max_grid_size (rank-count-invariant box set,
        ! scratch sized to the cap). Every box is clamped to amr_maxc_fit, which sizes the fine/coord arrays.
        amr_maxc_fit = amr_maxc
        do d = 1, num_dims
            call s_mpi_allreduce_integer_min((amr_ext(d) + 1)/amr_ref_ratio, fit_d)
            if (amr_max_grid_size > 0) then
                amr_maxc_fit(d) = min(amr_maxc(d), amr_max_grid_size)
            else
                amr_maxc_fit(d) = min(amr_maxc(d), fit_d)
            end if
        end do
        ! 3D cylindrical: blocks are never split in theta (one rank holds the whole azimuth: num_procs_z = 1)
        if (amr_cyl3) then
            amr_maxc(3) = p_glb + 1; amr_maxc_fit(3) = p_glb + 1
        end if
        ! a static immersed-body block is never tiled, so the cap holds it (the check above bounds it by every local grid)
        if (ib .and. amr_regrid_int == 0) amr_maxc_fit = max(amr_maxc_fit, merge(amr_block_end - amr_block_beg + 1, 1, amr_dim))

        ! max fine extents and buffered bounds
        max_f = merge(amr_ref_ratio*amr_maxc_fit - 1, 0, amr_dim)
        call s_amr_set_mbuf()

    end subroutine s_amr_init_extents

    !> Rank-0 advisories and the memory demand. Collective (reduces over ranks).
    impure subroutine s_amr_init_report()

        integer  :: nonuni, nonuni_glb
        real(wp) :: slot_gib, cells, nfam

        ! stacked members reuse the batch leader's coordinates, exact only on bitwise-uniform spacing; warn if it differs at
        ! roundoff

        nonuni = 0
        if (any(dx(0:m) /= dx(0))) nonuni = 1
        if (n_glb > 0 .and. .not. amr_cyl) then; if (any(dy(0:n) /= dy(0))) nonuni = 1; end if
        if (p_glb > 0) then; if (any(dz(0:p) /= dz(0))) nonuni = 1; end if
        call s_mpi_allreduce_integer_max(nonuni, nonuni_glb)
        if (proc_rank /= 0) return

        if (nonuni_glb == 1) print '(A)', &
            & ' [amr] NOTE: the grid''s cell spacing is not bitwise uniform: stacked blocks reuse the batch leader''s ' &
            & // 'coordinate arrays, so members after the first see the leader''s spacing'
        ! the SFC map spreads whole blocks, so fewer blocks than ranks leaves some ranks without fine work
        if (num_procs > amr_max_blocks) print '(A,I0,A,I0,A)', ' [amr] WARNING: amr_max_blocks (', amr_max_blocks, &
            & ') < num_procs (', num_procs, &
            & '): the fine level can occupy at most amr_max_blocks ranks - raise amr_max_blocks for better fine-level balance'
        ! amr_regrid_int = 0 is static AMR and never adapts
        if (amr_regrid_int == 0) print '(A)', &
            & ' [amr] NOTE: amr_regrid_int = 0 - the block set is STATIC and never adapts. ' &
            & // 'Set amr_regrid_int > 0 (4-8 is a reasonable start) for adaptive refinement.'
        if (amr_max_grid_size == 0 .and. num_procs > 1) print '(A)', &
            & ' [amr] NOTE: amr_max_grid_size = 0 derives the block cap from the ' &
            & // 'decomposition, so it SHRINKS as ranks are added and the box set depends on rank ' &
            & // 'count. Pin it to make the box set rank-invariant.'
        if (amr_regrid_int > 0 .and. amr_regrid_int < 4) print '(A,I0,A)', ' [amr] NOTE: amr_regrid_int = ', amr_regrid_int, &
            & ' regrids often; the tag sweep is per-CELL and flat in box count. ' &
            & // 'Raise it unless the refined feature moves quickly.'

        ! Memory demand: a block costs 2 field families (q_cons, q_cons_stor; q_prim/rhs are pooled) x sys_size arrays on the mbuf
        ! extents. Exceeding device memory presents as a hang (one rank dies in __tgt_target_data_begin_mapper, the rest block in
        ! MPI).
        cells = real(product(mbuf_hi - mbuf_lo + 1), wp)
        nfam = 2._wp
        slot_gib = nfam*real(f_amr_col_bytes(), wp)/1024._wp**3
        print '(A,I0,A,I0,A,ES10.3,A,F8.3,A)', ' [amr] per-block slot: ', nint(cells), ' cells x sys_size x ', nint(nfam), &
            & ' fields = ', cells*real(sys_size, wp)*nfam, ' words (', slot_gib, ' GiB per owned block)'
        print '(A,F9.2,A,I0,A)', ' [amr]   worst case if one rank owned every block: ', slot_gib*real(amr_max_blocks, wp), &
            & ' GiB (amr_max_blocks = ', amr_max_blocks, '). Typical is amr_max_blocks/num_procs blocks per rank.'

    end subroutine s_amr_init_report

    !> Coarse-patch gather buffer (see amr_cg): the largest block's coarse footprint + 2*amr_cpat_mar halo, device-mapped.
    impure subroutine s_amr_init_coarse_patch()

        type(scalar_field), allocatable :: tmp_cg(:)
        integer                         :: i

        amr_cpat_mar = f_amr_cpat_mar()
        amr_cpat_hi = merge(amr_maxc_fit - 1 + 2*amr_cpat_mar, 0, amr_dim)
        ! CCE OpenMP-offload: allocating a bare module-scope scalar_field array aborts (lib-4425); allocate a local, then
        ! move_alloc.
        allocate (tmp_cg(1:amr_nst))
        @:ALLOCATE(amr_slab_tab(1:17, 1:64))
        @:ALLOCATE(amr_cfl_rf(0:m, 0:n, 0:p))
        @:ALLOCATE(amr_cov_box(1:6, 1:amr_max_blocks))
        call move_alloc(tmp_cg, amr_cg)
        $:GPU_ENTER_DATA(create='[amr_cg]')
        do i = 1, amr_nst
            @:ALLOCATE(amr_cg(i)%sf(0:amr_cpat_hi(1), 0:amr_cpat_hi(2), 0:amr_cpat_hi(3)))
            amr_cg(i)%sf = 0._stp  ! padding beyond a block's patch is never read; keep it finite for the device copy
            @:ACC_SETUP_SFs(amr_cg(i))
        end do

    end subroutine s_amr_init_coarse_patch

    !> Place the initial block(s) and set their geometry. An IB block within amr_maxc_fit (always, when static) stays one block,
    !! under dynamic regrid with the body-containment expansion regrid boxes get; other blocks are tiled to <= amr_maxc_fit (an IB
    !! seed too: the start-up regrid carves the body blocks). Slot arrays are allocated lazily by s_amr_reconcile_slots.
    impure subroutine s_amr_init_first_blocks()

        type(t_box), allocatable :: tiled(:)
        integer                  :: blk_lo(3), blk_hi(3), nt, capt, kk
        logical                  :: whole

        blk_lo = amr_block_beg; blk_hi = amr_block_end
        whole = ib .and. all(blk_hi - blk_lo + 1 <= amr_maxc_fit .or. .not. amr_dim)
        if (whole .and. amr_regrid_int > 0) call s_amr_expand_box_over_bodies(blk_lo, blk_hi)
        allocate (tiled(amr_max_blocks)); nt = 0; capt = 0
        if (whole) then
            nt = 1; tiled(1)%lo = blk_lo; tiled(1)%hi = blk_hi
        else
            call s_amr_tile_box(blk_lo, blk_hi, tiled, nt, amr_max_blocks, capt)
        end if
        amr_num_blocks = nt
        ! set regions first: the owner assignment reads amr_region_*_all and s_set_amr_fine_geometry needs the owners
        do kk = 1, nt
            amr_region_lo_all(:,kk) = tiled(kk)%lo; amr_region_hi_all(:,kk) = tiled(kk)%hi
        end do
        call s_amr_assign_block_owners()
        call s_amr_reconcile_slots()  ! allocate this rank's owned blocks
        do kk = 1, nt
            amr_cur = kk
            call s_set_amr_fine_geometry(tiled(kk)%lo, tiled(kk)%hi)
        end do
        call s_amr_reduce_xchg_flag()
        call s_amr_select_slot(1)  ! refresh the per-block mirrors
        deallocate (tiled)

    end subroutine s_amr_init_first_blocks

    !> Check the AMR tag ranges (clusterer at 16384, bands from 65536) against IB tags; fit band generations to MPI_TAG_UB.
    impure subroutine s_amr_init_tags()

#ifdef MFC_MPI
        integer(kind=MPI_ADDRESS_KIND) :: tag_ub
        logical                        :: tag_ub_set
        integer                        :: ierr
#endif

        ! IB halo tags are 200 + (2R+1)^3 offsets: they must stay below the clusterer's band
        @:ASSERT(.not. ib .or. 200 + (2*ib_neighborhood_radius + 1)**3 <= amr_tag_narrow, &
                 & "ib_neighborhood_radius too large: IB halo tags reach the AMR tag range")
#ifdef MFC_MPI
        call MPI_Comm_get_attr(MPI_COMM_WORLD, MPI_TAG_UB, tag_ub, tag_ub_set, ierr)
        @:ASSERT(tag_ub_set, "MPI_TAG_UB attribute unavailable")
        amr_tag_ngen = int(min(16_MPI_ADDRESS_KIND, (tag_ub + 1 - amr_tag_base)/(amr_n_bands*4096)))
        @:ASSERT(amr_tag_ngen >= 2, "MPI_TAG_UB too small for the AMR keyed-tag bands")
#endif

    end subroutine s_amr_init_tags

    impure subroutine s_finalize_amr_module()

        integer :: i, islot

        if (.not. amr) return
        if (allocated(amr_cons_st)) call s_mem_note(MEM_STORE, storage_size(amr_cons_st, kind=8)/8_8*(size(amr_cons_st, &
            & kind=8) + size(amr_stor_st, kind=8)))
        #:for A in ['amr_scr_prim', 'amr_scr_rhs', 'amr_scr_prim_blk', 'amr_cons_br']
            if (allocated(${A}$)) call s_mem_note_fields(MEM_SCRATCH, ${A}$)
        #:endfor
        if (allocated(amr_cg)) call s_mem_note_fields(MEM_PATCH, amr_cg)
        if (allocated(amr_pc)) call s_mem_note(MEM_PATCH, storage_size(amr_pc, kind=8)/8_8*size(amr_pc, kind=8))
        do islot = 1, amr_max_blocks
            call s_amr_free_slot(islot)
        end do
        call s_amr_free_pool()
        ! gfortran/ifx abort on deallocating an unallocated array: guard each
        if (allocated(amr_fw_rblk)) deallocate (amr_fw_rblk)
        if (allocated(amr_sw_sq)) deallocate (amr_sw_sq, amr_sw_rq)
        #:for A in ['amr_fw_sq', 'amr_fw_rq', 'amr_mig_sq', 'amr_mig_rq']
            if (allocated(${A}$)) then
                if (amr_fw_dev) then
                    $:GPU_EXIT_DATA(delete='[' + A + ']')
                end if
                deallocate (${A}$)
            end if
        #:endfor
        call s_amr_free_retired()
        #:for A in ['amr_my_blk', 'amr_l1r_blk', 'amr_l1p_blk', 'amr_fch_blk', 'amr_own_blk', 'amr_parent_blk', &
            'amr_child_ptr', 'amr_child_idx', 'amr_cg_pz']
            if (allocated(${A}$)) deallocate (${A}$)
        #:endfor
        do i = 1, amr_nst
            @:DEALLOCATE(amr_cg(i)%sf)
        end do
        @:DEALLOCATE(amr_cg)
        @:DEALLOCATE(amr_slab_tab)
        @:DEALLOCATE(amr_cfl_rf)
        @:DEALLOCATE(amr_cov_box)
        if (allocated(amr_cyl_g)) then
            @:DEALLOCATE(amr_cyl_g, amr_cyl_h)
        end if
        if (allocated(amr_pc)) then
            @:DEALLOCATE(amr_pc)
        end if
        call s_amr_free_swap_buffers()

    end subroutine s_finalize_amr_module

end module m_amr
