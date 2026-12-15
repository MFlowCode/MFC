!>
!!@file
!!@brief Contains module m_amr_registers

#! AMD OpenMP lane: kernels here may only name arrays allocated on every path that reaches them.
#:set MFC_OMP_PRESENT_ALLOCATABLE = True
#:include 'macros.fpp'

!> @brief AMR flux registers: per-RK-stage refluxing at the coarse/fine block boundary. Depends only on m_derived_types,
!! m_global_parameters and the flux modules so m_rhs (capture) and m_time_steppers (apply) can use it without cycles. creg is
!! indexed 0-based relative to the rank's block intersection; freg 0-based local fine (children of coarse cell t are 2*t, 2*t+1).
!! The slot dimension grows on demand (s_amr_reg_reserve). The captured flux is the advective flux of flux_rs_vf plus the viscous,
!! capillary, species-diffusion and conduction fluxes of flux_src_rs_vf. With adv_src_mode_vel_iface a last channel (amr_reg_u)
!! holds the interface velocity, so the volume fractions' reflux also corrects their alpha*div(u) source (s_amr_apply_reflux).
module m_amr_registers

    use m_derived_types
    use m_global_parameters
    use m_amr_cyl
    use m_riemann_state, only: flux_rs_vf, flux_src_rs_vf
    use m_surface_tension, only: f_capillary_face_mom
    use m_phase_timing, only: s_mem_note, MEM_REG, s_mem_note_reg_slot
    use m_eos, only: s_compute_mixture_coefficients, f_pressure, s_phase_bulk_modulus

    implicit none

    private; public :: s_initialize_amr_registers, s_amr_capture_boundary_flux, s_amr_apply_reflux, s_finalize_amr_registers, &
        & f_amr_block_near, s_amr_reflux_face_flags, s_amr_reflux_faces, s_amr_reflux_apply_faces, s_amr_parent_foot, &
        & s_amr_reg_prepare, freg, creg, s_amr_cap_spread_faces, f_amr_face_is_seam, f_amr_is_child, s_amr_set_rk_table, &
        & amr_rk_w, amr_rk_c, f_amr_cyl_child_w, f_amr_cyl_child_xi, f_amr_cyl_rdr, s_amr_cyl_parent_frame, f_amr_cyl_g

    !> The SSP-RK scheme's per-stage effective flux weights (the step is q^n + dt*sum_s amr_rk_w(s)*L(q^(s-1))) and stage-entry
    !! times in units of the step; s_amr_set_rk_table derives the weights from the stage coefficients and copies the times from the
    !! stepper's rk_c.
    real(wp), allocatable :: amr_rk_w(:), amr_rk_c(:)

    !> Registers for the two block faces normal to one direction: (1:amr_nreg, transverse-1, transverse-2, slot).
    type t_face_reg
        real(wp), allocatable :: lo(:,:,:,:)
        real(wp), allocatable :: hi(:,:,:,:)
    end type t_face_reg

    type(t_face_reg) :: creg(3)  !< coarse flux at block boundary faces (relative 0-based transverse)
    type(t_face_reg) :: freg(3)  !< fine flux at covering fine faces (0-based fine transverse)
    $:GPU_DECLARE(create='[creg, freg]')

    !> 3D cylindrical: the azimuthal mean of the fine flux on a block's radial faces (equation, axial index, slot, lo/hi face), for
    !! s_amr_capture_batch
    real(wp), allocatable :: freg_ring(:,:,:,:)
    $:GPU_DECLARE(create='[freg_ring]')

    !> Slot capacity the registers are sized for (grows geometrically; amr_max_blocks is only a cap) and the transverse extents.
    integer, parameter :: amr_reg_floor = 64  !< initial slot capacity; growth doubles from here
    integer            :: amr_reg_cap = 0
    !> Register channels: sys_size fluxes, then from amr_reg_u the quantity the volume fractions' source rides on, so their reflux
    !! can correct that source too (two or more fluids): the face-normal interface velocity (adv_src_mode_vel_iface, one channel) or
    !! each fluid's interface alpha (adv_src_mode_alpha_iface, HLL Method 1, num_fluids channels; amr_reg_amode).
    integer :: amr_nreg = 0, amr_reg_u = 0
    !> With surface tension, channels amr_reg_st:amr_reg_st+num_dims-1 hold the capillary momentum flux alone (not the viscous flux
    !! that shares flux_src_rs_vf) and the next one a weight (s_amr_cap_spread_d*).
    integer :: amr_reg_st = 0
    logical :: amr_reg_amode = .false.
    integer :: rc(3), rf(3)  !< coarse / fine transverse extents (creg is 0:rc-1, freg is 0:rf)
    !> Mesh-epoch and block-count keys of the last s_amr_reg_prepare build.
    integer(8) :: amr_reg_epoch_built = -1_8
    integer    :: amr_reg_nblk_built = -1

    !> Per-slot capture tables, host-filled then GPU_UPDATE'd once. Rows: 1:2 normal-face flux indices (jlo, jhi), 3:4 transverse
    !! origins, 5:8 transverse window (t1lo, t1hi, t2lo, t2hi), 9:10 low/high face gates, 11 slot gate. Set 0 is the fine side's
    !! per-call table; sets 1:3 are the coarse per-direction tables (s_amr_coarse_tables). bmax(:, set) holds each set's caps.
    integer, allocatable :: bcap(:,:,:)
    integer              :: bmax(2,0:3) = 0
    integer              :: bcap_hi = 0  !< highest set-0 slot written since its last reset
    $:GPU_DECLARE(create='[bcap]')

    !> Per-slot reflux apply tables, built with the coarse capture tables. aint rows: 1:2 outside coarse-cell index in the face dim
    !! (low, high), 3:4 transverse origins, 5:8 transverse windows, 9:10 per-face applies, 11 slot gate; areal rows 1:2 outside-cell
    !! widths, 3:4 the same scaled by r_cell/r_face on radial faces (axisymmetric; the rows up to energy). a_n/a_m hold each
    !! direction's active count and caps.
    integer, allocatable  :: aint(:,:,:)
    real(wp), allocatable :: areal(:,:,:)
    integer               :: a_n(3) = 0, a_m(2, 3) = 0
    $:GPU_DECLARE(create='[aint, areal]')
    !> Mesh-epoch and block-count keys of the last coarse-table build.
    integer(8) :: amr_ctab_epoch_built = -1_8
    integer    :: amr_ctab_nblk_built = -1

contains

    !> Axisymmetric (amr_cyl): y_cc/dy of global row j of the level rl = amr_ref_ratio**level times finer than level 0. Those rows
    !! split level-0 row j/rl into rl, so this is rl times its amr_cyl_g plus the row's offset from that row's centre (mirrored
    !! below the axis like amr_cyl_g). rl is passed: amr_ref_ratio is not on the device.
    pure real(wp) function f_amr_cyl_g(j, rl) result(g)
        $:GPU_ROUTINE(parallelism='[seq]')
        integer, intent(in) :: j, rl
        integer             :: s

        s = modulo(j, rl)
        g = real(rl, wp)*amr_cyl_g((j - s)/rl) + real(s, wp) - 0.5_wp*real(rl - 1, wp)

    end function f_amr_cyl_g

    !> Axisymmetric: r*dr of global row j of level ratio rl, over (level-0 dy)**2.
    pure real(wp) function f_amr_cyl_rdr(j, rl) result(a)
        $:GPU_ROUTINE(parallelism='[seq]')
        integer, intent(in) :: j, rl

        a = f_amr_cyl_g(j, rl)*(amr_cyl_h((j - modulo(j, rl))/rl)/real(rl, wp))**2

    end function f_amr_cyl_rdr

    !> Axisymmetric: child b of row cj of level ratio rl (rr equal radial children) has volume r*dr proportional to this weight,
    !! whose mean over the children is one.
    pure real(wp) function f_amr_cyl_child_w(cj, b, rr, rl) result(w)
        $:GPU_ROUTINE(parallelism='[seq]')
        integer, intent(in) :: cj, b, rr, rl

        w = 1._wp + (real(b, wp) - 0.5_wp*real(rr - 1, wp))/(real(rr, wp)*f_amr_cyl_g(cj, rl))

    end function f_amr_cyl_child_w

    !> Axisymmetric: child b's radial offset, in parent widths, from the volume centroid of row cj of level ratio rl. A linear
    !! prolongation with these offsets keeps the volume-weighted mean of the children (f_amr_cyl_child_w) at the parent's value.
    pure real(wp) function f_amr_cyl_child_xi(cj, b, rr, rl) result(xi)
        $:GPU_ROUTINE(parallelism='[seq]')
        integer, intent(in) :: cj, b, rr, rl

        xi = (real(b, wp) - 0.5_wp*real(rr - 1, wp))/real(rr, wp) - real(rr*rr - 1, wp)/(12._wp*real(rr*rr, wp)*f_amr_cyl_g(cj, rl))

    end function f_amr_cyl_child_xi

    !> Axisymmetric frame of block k's parent: its level ratio rl = amr_ref_ratio**level and the global row of its parent-frame row
    !! 0 (level-1 blocks use level-0 global rows; deeper blocks the parent-fine frame, s_amr_parent_foot).
    pure subroutine s_amr_cyl_parent_frame(k, pblk, joff, rl)

        integer, intent(in)  :: k, pblk
        integer, intent(out) :: joff, rl

        rl = amr_ref_ratio**(amr_block_level(k) - 1); joff = 0
        if (rl > 1) joff = rl*amr_region_lo_all(2, pblk)

    end subroutine s_amr_cyl_parent_frame

    !> Grow the registers to at least nslot slots (doubling, never shrinking), preserving contents: freg accumulates across RK
    !! stages. Growth stages through a device temporary like the store, so the host mirror is undefined afterwards.
    impure subroutine s_amr_reg_reserve(nslot)

        integer, intent(in) :: nslot
        integer             :: oldcap, newcap
        integer             :: eq, t1, t2, c4, nr
        integer             :: u2, u3  !< transverse upper bounds as plain scalars (rc/rf are not on the device)
        !> slot count above which growth uses the host round trip instead of device staging
        integer, parameter    :: amr_reg_grow_dev_cap = 512
        real(wp), allocatable :: rtmp(:,:,:,:), rtmp_d(:,:,:,:)

        if (nslot <= amr_reg_cap) return
        oldcap = amr_reg_cap
        newcap = min(amr_max_blocks, max(2*oldcap, nslot))
        nr = amr_nreg

        #:for D, A, B in [(1, 2, 3), (2, 1, 3), (3, 1, 2)]
            #:for R, OFF in [('c', ' - 1'), ('f', '')]
                #:for S in ['lo', 'hi']
                    #:set ARR = R + 'reg(' + str(D) + ')%' + S
                    #:set U2 = 'r' + R + '(' + str(A) + ')' + OFF
                    #:set U3 = 'r' + R + '(' + str(B) + ')' + OFF
                    if (allocated(${ARR}$)) then
                        if (oldcap > amr_reg_grow_dev_cap) then
                            ! above the threshold stage through the host: device staging would transiently hold 2*oldcap slots
                            $:GPU_UPDATE(host='[' + ARR + ']')
                            allocate (rtmp(1:amr_nreg,0:${U2}$,0:${U3}$,1:oldcap))
                            rtmp = ${ARR}$(:,:,:,1:oldcap)
                            @:DEALLOCATE(${ARR}$)
                            @:ALLOCATE(${ARR}$(1:amr_nreg, 0:${U2}$, 0:${U3}$, 1:newcap))
                            ${ARR}$ = 0._wp
                            ${ARR}$(:,:,:,1:oldcap) = rtmp
                            deallocate (rtmp)
                            $:GPU_UPDATE(device='[' + ARR + ']')
                        else
                            ! stage the live slots on the device
                            u2 = ${U2}$; u3 = ${U3}$
                            @:ALLOCATE(rtmp_d(1:amr_nreg, 0:u2, 0:u3, 1:oldcap))
                            $:GPU_PARALLEL_LOOP(collapse=4)
                            do c4 = 1, oldcap
                                do t2 = 0, u3
                                    do t1 = 0, u2
                                        do eq = 1, nr
                                            rtmp_d(eq, t1, t2, c4) = ${ARR}$(eq, t1, t2, c4)
                                        end do
                                    end do
                                end do
                            end do
                            $:END_GPU_PARALLEL_LOOP()
                            @:DEALLOCATE(${ARR}$)
                            @:ALLOCATE(${ARR}$(1:amr_nreg, 0:u2, 0:u3, 1:newcap))
                            $:GPU_PARALLEL_LOOP(collapse=4)
                            do c4 = 1, oldcap
                                do t2 = 0, u3
                                    do t1 = 0, u2
                                        do eq = 1, nr
                                            ${ARR}$(eq, t1, t2, c4) = rtmp_d(eq, t1, t2, c4)
                                        end do
                                    end do
                                end do
                            end do
                            $:END_GPU_PARALLEL_LOOP()
                            @:DEALLOCATE(rtmp_d)
                            $:GPU_PARALLEL_LOOP(collapse=4)
                            do c4 = oldcap + 1, newcap
                                do t2 = 0, u3
                                    do t1 = 0, u2
                                        do eq = 1, nr
                                            ${ARR}$(eq, t1, t2, c4) = 0._wp
                                        end do
                                    end do
                                end do
                            end do
                            $:END_GPU_PARALLEL_LOOP()
                        end if
                    end if
                #:endfor
            #:endfor
        #:endfor

        amr_reg_cap = newcap

    end subroutine s_amr_reg_reserve

    !> Build the dense participation-local register index (amr_reg_of/amr_reg_n) and size and zero the registers. Keyed on the mesh
    !! epoch (block-count change is the tripwire). Block g maps iff this rank owns g or g's parent, or reflux-face-participates in g
    !! per s_amr_reflux_faces, so the map covers every capture, receive and apply that indexes g's slot. Dense slots alias across
    !! rebuilds, hence the zeroing; contents are dead at a rebuild because stage 1 overwrites them.
    impure subroutine s_amr_reg_prepare()

        integer :: g, kc, save_cur
        logical :: own_lo(3), own_hi(3), need

        if (.not. amr) return
        if (amr_reg_epoch_built == amr_mesh_epoch .and. amr_reg_nblk_built == amr_num_blocks) return
        save_cur = amr_cur
        amr_reg_of = 0
        amr_reg_n = 0
        do g = 1, amr_num_blocks
            need = amr_owns_all(g)
            if (.not. need .and. amr_block_level(g) <= 1) then
                ! unclipped, so the seam-clipped participants are a subset
                call s_amr_select_slot(g)
                call s_amr_reflux_faces(amr_sidx, amr_ext, .false., own_lo, own_hi)
                need = any(own_lo .or. own_hi)
            end if
            if (need) then
                amr_reg_n = amr_reg_n + 1
                amr_reg_of(g) = amr_reg_n
            end if
        end do
        ! children of owned blocks (the fine-branch capture's test)
        do g = 1, amr_num_blocks
            if (.not. amr_owns_all(g)) cycle
            do kc = 1, amr_num_blocks
                if (amr_reg_of(kc) /= 0 .or. .not. f_amr_is_child(kc, g)) cycle
                amr_reg_n = amr_reg_n + 1
                amr_reg_of(kc) = amr_reg_n
            end do
        end do
        call s_amr_select_slot(save_cur)  ! refreshes amr_reg_cur under the new map
        amr_reg_epoch_built = amr_mesh_epoch
        amr_reg_nblk_built = amr_num_blocks
        call s_amr_reg_reserve(amr_reg_n)
        call s_amr_zero_registers(.true., 1, amr_reg_n)
        call s_amr_zero_registers(.false., 1, amr_reg_n)

    end subroutine s_amr_reg_prepare

    !> Faces of the current block whose outside coarse layer lies in the coarse subdomain [sidx, sidx + ext] with transverse overlap
    !! (the faces that rank refluxes). With clip, fine-fine seam faces are dropped. Every reflux participant test derives from this.
    pure subroutine s_amr_reflux_faces(sidx, ext, clip, s_lo, s_hi)

        integer, intent(in)  :: sidx(3), ext(3)
        logical, intent(in)  :: clip
        logical, intent(out) :: s_lo(3), s_hi(3)
        logical              :: tv(3), tvd
        integer              :: d

        tv = (amr_region_lo <= sidx + ext .and. amr_region_hi >= sidx) .or. .not. amr_dim
        s_lo = .false.; s_hi = .false.
        do d = 1, num_dims
            tvd = all(tv .or. [1, 2, 3] == d)
            s_lo(d) = tvd .and. amr_region_lo(d) - 1 >= sidx(d) .and. amr_region_lo(d) - 1 <= sidx(d) + ext(d)
            s_hi(d) = tvd .and. amr_region_hi(d) + 1 >= sidx(d) .and. amr_region_hi(d) + 1 <= sidx(d) + ext(d)
            ! nested: the O(blocks) seam search runs only for faces that survived the box tests
            if (clip) then
                if (s_lo(d)) then
                    if (f_amr_face_is_seam(d, -1)) s_lo(d) = .false.
                end if
                if (s_hi(d)) then
                    if (f_amr_face_is_seam(d, 1)) s_hi(d) = .false.
                end if
            end if
        end do

    end subroutine s_amr_reflux_faces

    !> False only if block k's region widened by its outside face layer misses the coarse subdomain [sidx, sidx + ext].
    pure logical function f_amr_block_near(k, sidx, ext) result(near)

        integer, intent(in) :: k, sidx(3), ext(3)

        near = all((amr_region_lo_all(:,k) - 1 <= sidx + ext .and. amr_region_hi_all(:,k) + 1 >= sidx) .or. .not. amr_dim)

    end function f_amr_block_near

    !> This rank's seam-clipped reflux faces and the global transverse overlap [tlo, thi], in the block-relative frame of the
    !! owner's freg.
    impure subroutine s_amr_reflux_face_flags(sidx, ext, own_lo, own_hi, tlo, thi)

        integer, intent(out) :: sidx(3), ext(3)
        logical, intent(out) :: own_lo(3), own_hi(3)
        integer, intent(out) :: tlo(3), thi(3)

        sidx = amr_sidx; ext = amr_ext
        tlo = max(amr_region_lo, sidx); thi = min(amr_region_hi, sidx + ext)
        call s_amr_reflux_faces(sidx, ext, .true., own_lo, own_hi)

    end subroutine s_amr_reflux_face_flags

    !> True iff the current block's face on `side` (+1 high / -1 low) in dim d abuts an adjacent block with matching transverse
    !! extents (a fine-fine seam, not a c/f boundary).
    pure logical function f_amr_face_is_seam(d, side) result(seam)

        integer, intent(in) :: d, side
        integer             :: y, t
        logical             :: match

        seam = .false.
        do y = 1, amr_num_blocks
            if (y == amr_cur) cycle
            if (side == 1) then
                if (amr_region_lo_all(d, y) /= amr_region_hi(d) + 1) cycle
            else
                if (amr_region_hi_all(d, y) /= amr_region_lo(d) - 1) cycle
            end if
            match = .true.
            do t = 1, num_dims
                if (t /= d) match = match .and. amr_region_lo_all(t, y) == amr_region_lo(t) .and. amr_region_hi_all(t, &
                    & y) == amr_region_hi(t)
            end do
            if (match) then; seam = .true.; return; end if
        end do

    end function f_amr_face_is_seam

    impure subroutine s_initialize_amr_registers(maxc_fit)

        integer, intent(in) :: maxc_fit(3)  !< amr_maxc_fit from m_amr (largest block a rank can own)

        if (.not. amr) return
        ! All ranks hold registers (regrid moves faces) spanning a whole block, up to amr_maxc_fit; creg is 0:rc-1, freg 0:rf.
        rc = merge(maxc_fit, 1, amr_dim)
        rf = merge(amr_ref_ratio*rc - 1, 0, amr_dim)
        amr_reg_cap = min(amr_max_blocks, amr_reg_floor)
        amr_nreg = sys_size; amr_reg_u = 0; amr_reg_amode = .false.
        ! one fluid: alpha = 1 stays 1, so there is nothing to correct
        if (num_fluids > 1 .and. eqn_idx%adv%beg >= 1) then
            if (adv_src_mode == adv_src_mode_vel_iface) then
                amr_nreg = sys_size + 1; amr_reg_u = sys_size + 1
            else if (adv_src_mode == adv_src_mode_alpha_iface) then
                amr_nreg = sys_size + num_fluids; amr_reg_u = sys_size + 1; amr_reg_amode = .true.
            end if
        end if
        if (surface_tension) then
            amr_reg_st = amr_nreg + 1; amr_nreg = amr_nreg + num_dims + 1
        end if
        #:for D, A, B in [(1, 2, 3), (2, 1, 3), (3, 1, 2)]
            if (amr_dim(${D}$)) then
                @:ALLOCATE(creg(${D}$)%lo(1:amr_nreg, 0:rc(${A}$) - 1, 0:rc(${B}$) - 1, 1:amr_reg_cap))
                @:ALLOCATE(creg(${D}$)%hi(1:amr_nreg, 0:rc(${A}$) - 1, 0:rc(${B}$) - 1, 1:amr_reg_cap))
                @:ALLOCATE(freg(${D}$)%lo(1:amr_nreg, 0:rf(${A}$), 0:rf(${B}$), 1:amr_reg_cap))
                @:ALLOCATE(freg(${D}$)%hi(1:amr_nreg, 0:rf(${A}$), 0:rf(${B}$), 1:amr_reg_cap))
            end if
        #:endfor
        @:ALLOCATE(bcap(1:11, 1:amr_max_blocks, 0:3))
        bcap = 0; bmax = 0
        @:ALLOCATE(aint(1:11, 1:amr_max_blocks, 1:3), areal(1:4, 1:amr_max_blocks, 1:3))
        aint = 0; areal = 1._wp; amr_ctab_epoch_built = -1_8; amr_ctab_nblk_built = -1
        allocate (amr_reg_of(1:amr_max_blocks))
        amr_reg_of = 0; amr_reg_n = 0; amr_reg_cur = 0
        amr_reg_epoch_built = -1_8; amr_reg_nblk_built = -1

    end subroutine s_initialize_amr_registers

    !> Block kc is a level+1 child of block g: one level finer with an overlapping region box.
    pure logical function f_amr_is_child(kc, g) result(c)

        integer, intent(in) :: kc, g

        c = amr_block_level(kc) == amr_block_level(g) + 1 .and. all(amr_region_lo_all(:,kc) <= amr_region_hi_all(:, &
                            & g) .and. amr_region_hi_all(:,kc) >= amr_region_lo_all(:,g))

    end function f_amr_is_child

    !> Parent-fine footprint of block k inside its parent pblk from replicated metadata, so every rank gets the same box (the
    !! block's own amr_isect_lo/hi is empty on non-owners). Lives here because "use m_amr" would cycle.
    pure subroutine s_amr_parent_foot(k, pblk, plo, phi)

        integer, intent(in)  :: k, pblk
        integer, intent(out) :: plo(3), phi(3)
        integer              :: rp

        rp = amr_ref_ratio**amr_block_level(pblk)  ! the parent's fine cells per L0 cell
        plo = merge(rp*(amr_region_lo_all(:,k) - amr_region_lo_all(:,pblk)), 0, amr_dim)
        phi = merge(rp*(amr_region_hi_all(:,k) - amr_region_lo_all(:,pblk) + 1) - 1, 0, amr_dim)

    end subroutine s_amr_parent_foot

    !> Select batch member ibm's slot; returns its offset ko in the batch slab and its extents ext (ko = 0 outside a batch).
    subroutine s_amr_bat_member(ibm, ko, ext)

        integer, intent(in)  :: ibm
        integer, intent(out) :: ko(3), ext(3)

        ko = 0
        if (amr_bat_n > 0) then
            call s_amr_select_slot(amr_bat_blk(ibm))
            ko = amr_bat_off(:,ibm)
            ext = amr_bat_mext(:,ibm)
        else
            ext = [m, n, p]
        end if

    end subroutine s_amr_bat_member

    !> Fill capture table `set`, slot sreg, for one block's face pair along id: blo/bhi is the block box in local flux indices
    !! (faces at blo(id)-1 and bhi(id)), wlo/whi the transverse window, clo/chi the per-face gates. Transverse indices are 0-based
    !! from blo, aligned across the coarse and fine registers.
    subroutine s_amr_capture_slot(set, sreg, id, blo, bhi, wlo, whi, clo, chi)

        integer, intent(in) :: set, sreg, id, blo(3), bhi(3), wlo(3), whi(3)
        logical, intent(in) :: clo, chi
        integer             :: ta, tb

        ta = merge(2, 1, id == 1); tb = merge(2, 3, id == 3)
        bcap(:,sreg, set) = [blo(id) - 1, bhi(id), blo(ta), blo(tb), wlo(ta) - blo(ta), whi(ta) - blo(ta), wlo(tb) - blo(tb), &
             & whi(tb) - blo(tb), merge(1, 0, clo), merge(1, 0, chi), 1]
        bmax(:,set) = max(bmax(:,set), bcap(6:8:2,sreg, set))
        if (set == 0) bcap_hi = max(bcap_hi, sreg)

    end subroutine s_amr_capture_slot

    !> Batched boundary-flux capture: reg(id)%lo/hi(eq + doff, t1, t2, slot) [+=/=] cf * flux(eq) over each slot's window (bcap rows
    !! 5:8) for eq in [eqb:eqe]; reg is freg (fine) or creg. acc selects accumulate vs overwrite; advective selects flux_rs_vf vs
    !! flux_src_rs_vf, except that the capillary channels (amr_reg_st:) take the capillary flux alone (f_capillary_face_mom), not
    !! flux_src_rs_vf's viscous + capillary sum. Inactive slots and out-of-window cells are cycled.
    impure subroutine s_amr_capture_batch(set, nb, id, fine, advective, cf, acc, maxt1, maxt2, eqb, eqe, doff)

        integer, intent(in)  :: set, nb, id, maxt1, maxt2, eqb, eqe, doff
        logical, intent(in)  :: fine, advective, acc
        real(wp), intent(in) :: cf
        integer              :: eq, t1, t2, slot, i1, i2, i3, j1, j2, j3, icap, jy0, rr, rlp
        real(wp)             :: v, wf
        logical              :: wcyl
        integer              :: ivr, ivt, ip, tt  !< 3D cylindrical fine faces (see below)
        real(wp)             :: dl, dthp, scl, vp, vm, cy, cz
        logical              :: rot

        #:def FACE_FLUX(var, IX, EQ)
            if (advective) then
                ${var}$ = flux_rs_vf(${IX}$1, ${IX}$2, ${IX}$3, ${EQ}$)
            else if (icap > 0 .and. ${EQ}$ + doff >= icap .and. ${EQ}$ + doff < icap + num_dims) then
                ${var}$ = f_capillary_face_mom(id, ${IX}$1, ${IX}$2, ${IX}$3, ${EQ}$ - eqn_idx%mom%beg + 1)
            else
                ${var}$ = flux_src_rs_vf(${IX}$1, ${IX}$2, ${IX}$3, ${EQ}$)
            end if
        #:enddef

        icap = amr_reg_st
        ! axisymmetric fine x-faces: each face's flux weighted by its area r*dr over the mean child's, so the apply's plain mean
        ! over the children is the area-weighted one (one block per call: amr_cyl does not batch). The parent rows are global
        ! rows from jy0 at level ratio rlp.
        wcyl = fine .and. amr_cyl .and. id == 1; rr = amr_ref_ratio
        rlp = 1; jy0 = 0
        ! 3D cylindrical fine faces. The rr children in theta of a parent face sit at the angles dl = +-dthp/4 (rr = 2) from it,
        ! and the apply takes their plain mean:
        ! - the (r, theta) momentum pair of each child is a vector. On x faces it is mapped to the parent's basis as restriction
        !   maps the state (f_amr_cyl3_turn). On r faces it is taken in Cartesian components and then in the parent's basis;
        ! - on r faces, the level's flux of a field that varies around the ring as a uniform flow's does is the flux through the
        !   chord of the face (the theta metric is 2 r sin(dtheta/2), s_compute_rhs), and the children's chords are together
        !   longer than the parent's by scl = rr sin(dthp/(2 rr))/sin(dthp/2). The departure of every flux from its mean around
        !   the ring is scaled by scl (for the momentum pair, of its Cartesian components); the mean is kept, so the total
        !   through the block's radial face does not change.
        ! A uniform flow across the axis and an axisymmetric flow then give the parent's own flux.
        rot = fine .and. amr_cyl3 .and. id /= 3
        ivr = eqn_idx%mom%beg + 1; ivt = eqn_idx%mom%end
        if (wcyl .or. rot) then
            rlp = rr**(amr_block_level(amr_cur) - 1); jy0 = rlp*amr_region_lo(2)
        end if
        dthp = 2._wp*pi/real((p_glb + 1)*rlp, wp); scl = 1._wp
        if (rot) scl = real(rr, wp)*sin(0.5_wp*dthp/real(rr, wp))/sin(0.5_wp*dthp)
        ! The capture kernel below names freg_ring in every geometry, and OpenMP offload needs every array a kernel names to be
        ! on the device even where the branch never runs: keep it allocated, at full size only where it is used.
        if (.not. allocated(freg_ring)) then
            @:ALLOCATE(freg_ring(1:1, 0:0, 1:1, 1:2))
        end if
        if (rot .and. id == 2) then
            if (size(freg_ring, 1) < sys_size .or. size(freg_ring, 2) < maxt1 + 1 .or. size(freg_ring, 3) < nb) then
                @:DEALLOCATE(freg_ring)
                @:ALLOCATE(freg_ring(1:sys_size, 0:maxt1, 1:nb, 1:2))
            end if
            $:GPU_PARALLEL_LOOP(collapse=3, private='[i1, i2, i3, j1, j2, j3, tt, v, vm, vp, ip, dl]', firstprivate='[icap, ivr, &
                                & ivt, dthp, rr]')
            do slot = 1, nb
                do t1 = 0, maxt1
                    do eq = eqb, eqe
                        freg_ring(eq, t1, slot, 1) = 0._wp; freg_ring(eq, t1, slot, 2) = 0._wp
                        if (bcap(11, slot, set) == 0) cycle
                        if (t1 < bcap(5, slot, set) .or. t1 > bcap(6, slot, set)) cycle
                        i1 = bcap(3, slot, set) + t1; i2 = bcap(1, slot, set); j1 = i1; j2 = bcap(2, slot, set)
                        #:for SD, GATE, IX in [(1, 9, 'i'), (2, 10, 'j')]
                            if (bcap(${GATE}$, slot, set) == 1) then
                                vm = 0._wp
                                $:GPU_LOOP(parallelism='[seq]')
                                do tt = bcap(7, slot, set), bcap(8, slot, set)
                                    ${IX}$3 = bcap(4, slot, set) + tt
                                    @:FACE_FLUX(v, ${IX}$, eq)
                                    if (eq == ivr .or. eq == ivt) then
                                        ! the pair's Cartesian components: (r, theta) = (a, b) is (a sin + b cos, a cos - b sin)
                                        ip = ivt; if (eq == ivt) ip = ivr
                                        @:FACE_FLUX(vp, ${IX}$, ip)
                                        dl = (real(tt, wp) + 0.5_wp)*dthp/real(rr, wp)
                                        if (eq == ivr) then
                                            v = v*sin(dl) + vp*cos(dl)
                                        else
                                            v = vp*cos(dl) - v*sin(dl)
                                        end if
                                    end if
                                    vm = vm + v
                                end do
                                freg_ring(eq, t1, slot, ${SD}$) = vm/real(bcap(8, slot, set) - bcap(7, slot, set) + 1, wp)
                            end if
                        #:endfor
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
        end if
        $:GPU_PARALLEL_LOOP(collapse=4, private='[i1, i2, i3, j1, j2, j3, v, wf, ip, dl, vp, cy, cz]', firstprivate='[icap, wcyl, &
                            & jy0, rr, rlp, rot, ivr, ivt, dthp, scl]')
        do slot = 1, nb
            do t2 = 0, maxt2
                do t1 = 0, maxt1
                    do eq = eqb, eqe
                        if (bcap(11, slot, set) == 0) cycle
                        if (t1 < bcap(5, slot, set) .or. t1 > bcap(6, slot, set) .or. t2 < bcap(7, slot, set) .or. t2 > bcap(8, &
                            & slot, set)) cycle
                        select case (id)
                        case (1)
                            i1 = bcap(1, slot, set); i2 = bcap(3, slot, set) + t1; i3 = bcap(4, slot, set) + t2
                            j1 = bcap(2, slot, set); j2 = i2; j3 = i3
                        case (2)
                            i1 = bcap(3, slot, set) + t1; i2 = bcap(1, slot, set); i3 = bcap(4, slot, set) + t2
                            j1 = i1; j2 = bcap(2, slot, set); j3 = i3
                        case (3)
                            i1 = bcap(3, slot, set) + t1; i2 = bcap(4, slot, set) + t2; i3 = bcap(1, slot, set)
                            j1 = i1; j2 = i2; j3 = bcap(2, slot, set)
                        end select
                        wf = 1._wp
                        if (wcyl) wf = f_amr_cyl_child_w(jy0 + t1/rr, mod(t1, rr), rr, rlp)
                        ! Reads stay inside the face gates: an unowned face's index can lie a block width outside this rank's
                        ! flux_rs_vf bounds (hidden at np=1, where both faces are owned).
                        #:for SIDE, SD, GATE, IX in [('lo', 1, 9, 'i'), ('hi', 2, 10, 'j')]
                            if (bcap(${GATE}$, slot, set) == 1) then
                                @:FACE_FLUX(v, ${IX}$, eq)
                                if (rot) then
                                    if (eq == ivr .or. eq == ivt) then
                                        ! the child's pair in Cartesian components (cy, cz), then in the parent's basis
                                        ip = ivt; if (eq == ivt) ip = ivr
                                        @:FACE_FLUX(vp, ${IX}$, ip)
                                        dl = (real(t2, wp) + 0.5_wp)*dthp/real(rr, wp)
                                        if (id == 1) then
                                            ! x faces: the child's pair mapped to the parent's basis as restriction does
                                            dl = dl - (real(t2/rr, wp) + 0.5_wp)*dthp
                                            if (eq == ivr) then
                                                v = v - tan(0.5_wp*dl)*vp
                                            else
                                                v = v + tan(0.5_wp*dl)*vp
                                            end if
                                        else
                                            if (eq == ivr) then
                                                cy = v*sin(dl) + vp*cos(dl); cz = v*cos(dl) - vp*sin(dl)
                                            else
                                                cy = vp*sin(dl) + v*cos(dl); cz = vp*cos(dl) - v*sin(dl)
                                            end if
                                            cy = freg_ring(ivr, t1, slot, ${SD}$) + scl*(cy - freg_ring(ivr, t1, slot, ${SD}$))
                                            cz = freg_ring(ivt, t1, slot, ${SD}$) + scl*(cz - freg_ring(ivt, t1, slot, ${SD}$))
                                            dl = (real(t2/rr, wp) + 0.5_wp)*dthp
                                            if (eq == ivr) then
                                                v = cy*sin(dl) + cz*cos(dl)
                                            else
                                                v = cy*cos(dl) - cz*sin(dl)
                                            end if
                                        end if
                                    else if (id == 2) then
                                        v = freg_ring(eq, t1, slot, ${SD}$) + scl*(v - freg_ring(eq, t1, slot, ${SD}$))
                                    end if
                                end if
                                if (fine) then
                                    freg(id)%${SIDE}$(eq + doff, t1, t2, slot) = merge(freg(id)%${SIDE}$(eq + doff, t1, t2, &
                                         & slot), 0._wp, acc) + cf*(wf*v)
                                else
                                    creg(id)%${SIDE}$(eq + doff, t1, t2, slot) = merge(creg(id)%${SIDE}$(eq + doff, t1, t2, &
                                         & slot), 0._wp, acc) + cf*v
                                end if
                            end if
                        #:endfor
                    end do
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_amr_capture_batch

    !> Capture the filled slots (s_amr_capture_slot) into freg (fine) or creg: advective, viscous and capillary (mom..E), chemistry
    !! diffusion (species, plus the energy flux only when the mom..E pass did not already capture it), and the interface velocity
    !! into channel amr_reg_u. Coarse and fine share this routine so the reflux subtracts matching quantities. Set 0 is pushed here
    !! and cleared after.
    impure subroutine s_amr_capture_total(set, nb, id, fine, cf, acc)

        integer, intent(in)  :: set, nb, id
        logical, intent(in)  :: fine, acc
        real(wp), intent(in) :: cf
        integer              :: m1, m2

        if (.not. any(bcap(11,1:nb,set) == 1)) return
        if (set == 0) then
            $:GPU_UPDATE(device='[bcap(:, 1:nb, 0)]')
        end if
        m1 = bmax(1, set); m2 = bmax(2, set)
        if (adv_src_mode == adv_src_mode_vel_iface .and. amr_reg_u == 0 .and. eqn_idx%adv%beg >= 1 &
            & .and. eqn_idx%adv%end >= eqn_idx%adv%beg) then
            ! one fluid: alpha = 1 stays 1 only if its flux (the face velocity) is not refluxed (#2473), so its rows stay zero
            call s_amr_capture_batch(set, nb, id, fine, .true., cf, acc, m1, m2, 1, eqn_idx%adv%beg - 1, 0)
            if (eqn_idx%adv%end < sys_size) call s_amr_capture_batch(set, nb, id, fine, .true., cf, acc, m1, m2, &
                & eqn_idx%adv%end + 1, sys_size, 0)
        else
            call s_amr_capture_batch(set, nb, id, fine, .true., cf, acc, m1, m2, 1, sys_size, 0)
        end if
        ! the volume fractions' source rides on the face velocity (or, HLL Method 1, each fluid's interface alpha); the apply
        ! corrects it with the flux
        if (amr_reg_u > 0) call s_amr_capture_batch(set, nb, id, fine, .false., cf, acc, m1, m2, eqn_idx%adv%beg, &
            & merge(eqn_idx%adv%end, eqn_idx%adv%beg, amr_reg_amode), amr_reg_u - eqn_idx%adv%beg)
        if (viscous .or. surface_tension) call s_amr_capture_batch(set, nb, id, fine, .false., cf, .true., m1, m2, &
            & eqn_idx%mom%beg, eqn_idx%E, 0)
        if (amr_reg_st > 0) call s_amr_capture_batch(set, nb, id, fine, .false., cf, acc, m1, m2, eqn_idx%mom%beg, &
            & eqn_idx%mom%end, amr_reg_st - eqn_idx%mom%beg)
        if (chemistry .and. chem_params%diffusion) then
            call s_amr_capture_batch(set, nb, id, fine, .false., cf, .true., m1, m2, eqn_idx%species%beg, eqn_idx%species%end, 0)
            if (.not. (viscous .or. surface_tension)) call s_amr_capture_batch(set, nb, id, fine, .false., cf, .true., m1, m2, &
                & eqn_idx%E, eqn_idx%E, 0)
        end if
        if (set == 0) then  ! up to the high-water slot: the table spans amr_max_blocks, which grows with the run
            bcap(11,1:bcap_hi,0) = 0; bmax(:,0) = 0; bcap_hi = 0
        end if

    end subroutine s_amr_capture_total

    !> Capture c/f boundary-face fluxes for direction id from the finalized flux array, inside s_compute_rhs. The coarse call fills
    !! creg at block faces; the fine call (amr_in_fine_advance, globals swapped to the fine block) fills freg at the fine faces.
    impure subroutine s_amr_capture_boundary_flux(id, stage)

        integer, intent(in) :: id, stage
        integer             :: save_cur, kc, ibm, ko(3), ext(3), cflo(3), cfhi(3)
        logical             :: accum
        real(wp)            :: coef

        if (.not. amr) return
        call s_amr_reg_prepare()
        if (igr) return  ! IGR coupling is restriction-only: the fused flux kernels expose no face fluxes
        if (amr_in_fine_advance .and. .not. amr_rank_owns_block) return
        save_cur = amr_cur
        if (amr_in_fine_advance) then
            ! fine branch. Batched advance (amr_bat_n > 0): member ibm sits at offset ko in the slab and captures into its own slot.
            ! Level >= 2 and subcycled blocks accumulate the amr_rk_w-weighted (and dt-weighted) step integral for the once-per-step
            ! state reflux; otherwise each stage overwrites.
            if (amr_sub_on) then
                coef = amr_rk_w(stage)*dt; accum = .not. (amr_sub_first .and. stage == 1)
            else if (amr_block_level(amr_cur) >= 2) then
                coef = amr_rk_w(stage); accum = (stage > 1)
            else
                coef = 1._wp; accum = .false.
            end if
            do ibm = 1, max(1, amr_bat_n)
                call s_amr_bat_member(ibm, ko, ext)
                call s_amr_capture_slot(0, amr_reg_cur, id, ko, ko + ext, ko, ko + ext, .true., .true.)
            end do
            call s_amr_capture_total(0, amr_reg_n, id, .true., coef, accum)
            ! This block is the coarse side of its level+1 children: capture each child's creg at the child's footprint faces
            ! (s_amr_parent_foot, since amr_isect_*_all is empty for non-owned children), at the child's dense slot. Both faces are
            ! always owned.
            do ibm = 1, max(1, amr_bat_n)
                if (amr_block_level(save_cur) >= amr_max_level) exit  ! finest level has no children
                call s_amr_bat_member(ibm, ko, ext)
                do kc = 1, amr_num_blocks
                    if (.not. f_amr_is_child(kc, amr_cur)) cycle
                    call s_amr_parent_foot(kc, amr_cur, cflo, cfhi)
                    call s_amr_capture_slot(0, amr_reg_of(kc), id, cflo + ko, cfhi + ko, cflo + ko, cfhi + ko, .true., .true.)
                end do
            end do
            if (amr_bat_n > 0) call s_amr_select_slot(save_cur)
            ! children's coarse side: the parent's step integral
            call s_amr_capture_total(0, amr_reg_n, id, .false., amr_rk_w(stage)*merge(dt, 1._wp, amr_sub_on), stage > 1)
        else
            call s_amr_coarse_tables()
            ! subcycled: the coarse step's dt-weighted flux integral
            if (amr_sub_on) then
                call s_amr_capture_total(id, amr_reg_n, id, .false., amr_rk_w(stage)*dt, stage > 1)
            else
                call s_amr_capture_total(id, amr_reg_n, id, .false., 1._wp, .false.)
            end if
        end if

    end subroutine s_amr_capture_boundary_flux

    !> Build the coarse per-direction capture tables (bcap sets 1:3) and reflux apply tables (aint/areal) once per topology change
    !! and push them to the device. Each face is captured by the rank owning the coarse cells just outside it, over its owned
    !! transverse overlap [tlo:thi] in the block-relative frame. Called only on the coarse grid.
    impure subroutine s_amr_coarse_tables()

        integer :: k, d, save_cur, sreg, ta, tb, sidx(3), ext(3), tlo(3), thi(3)
        logical :: own_lo(3), own_hi(3)

        if (amr_ctab_epoch_built == amr_mesh_epoch .and. amr_ctab_nblk_built == amr_num_blocks) return
        save_cur = amr_cur
        bcap(11,:,1:3) = 0; bmax(:,1:3) = 0; aint(11,:,:) = 0; a_n = 0; a_m = 0
        do k = 1, amr_num_blocks
            ! a level >= 2 block's coarse side is its parent (captured in the fine branch)
            if (amr_block_level(k) >= 2) cycle
            if (.not. f_amr_block_near(k, amr_sidx, amr_ext)) cycle
            call s_amr_select_slot(k)
            call s_amr_reflux_face_flags(sidx, ext, own_lo, own_hi, tlo, thi)
            sreg = amr_reg_of(k)
            do d = 1, num_dims
                if (.not. (own_lo(d) .or. own_hi(d))) cycle
                call s_amr_capture_slot(d, sreg, d, amr_region_lo - sidx, amr_region_hi - sidx, tlo - sidx, thi - sidx, &
                                        & own_lo(d), own_hi(d))
                if (amr_block_level(k) /= 1) cycle
                ta = merge(2, 1, d == 1); tb = merge(2, 3, d == 3)
                aint(:,sreg, d) = [amr_region_lo(d) - 1 - sidx(d), amr_region_hi(d) + 1 - sidx(d), amr_region_lo(ta) - sidx(ta), &
                     & amr_region_lo(tb) - sidx(tb), tlo(ta) - amr_region_lo(ta), thi(ta) - amr_region_lo(ta), &
                     & tlo(tb) - amr_region_lo(tb), thi(tb) - amr_region_lo(tb), merge(1, 0, own_lo(d)), merge(1, 0, own_hi(d)), 1]
                areal(:,sreg, d) = 1._wp
                #:for D, DX in [(1, 'dx'), (2, 'dy'), (3, 'dz')]
                    if (d == ${D}$) then
                        if (own_lo(d)) areal(1, sreg, d) = ${DX}$(aint(1, sreg, d))
                        if (own_hi(d)) areal(2, sreg, d) = ${DX}$(aint(2, sreg, d))
                    end if
                #:endfor
                areal(3:4,sreg, d) = areal(1:2,sreg, d)
                ! axisymmetric radial faces: a face flux F enters the outside cell's (r F) divergence as r_face*F/(r_cell*dr)
                if (amr_cyl .and. d == 2) then
                    if (own_lo(d)) areal(3, sreg, d) = areal(1, sreg, d)*y_cc(aint(1, sreg, d))/y_cb(aint(1, sreg, d))
                    if (own_hi(d)) areal(4, sreg, d) = areal(2, sreg, d)*y_cc(aint(2, sreg, d))/y_cb(aint(2, sreg, d) - 1)
                end if
                a_n(d) = a_n(d) + 1
                a_m(:,d) = max(a_m(:,d), aint(6:8:2,sreg, d) - aint(5:7:2,sreg, d))
            end do
        end do
        call s_amr_select_slot(save_cur)
        $:GPU_UPDATE(device='[bcap, aint, areal]')
        amr_ctab_epoch_built = amr_mesh_epoch
        amr_ctab_nblk_built = amr_num_blocks

    end subroutine s_amr_coarse_tables

    !> Correct the coarse rhs in the first cell outside each block face so the update sees the child-averaged fine flux: the low
    !! face is the outside cell's right face (rhs += (F_coarse - Fbar_fine)/dx), the high face its left face (rhs += (Fbar_fine -
    !! F_coarse)/dx). A volume fraction's rhs also has +alpha*u on its right face and -alpha*u on its left (alpha*div(u)), so with
    !! amr_reg_u it gets alpha*(ubar_fine - u_coarse)/dx on the low face and the negative on the high face, alpha from q_src at the
    !! outside cell: zero for uniform alpha, and material interfaces stay in p/u equilibrium. c1/c2 are relative 0-based coarse
    !! transverse indices. CCE 19.0.0: two or more of the per-direction loop nests in one procedure fail (ftn-7991 on offload, bad
    !! code on CPU), so each lives in its own procedure (s_amr_apply_reflux_d1/d2/d3); keep them separate.
    impure subroutine s_amr_apply_reflux(rhs_vf, q_src)

        type(scalar_field), dimension(sys_size), intent(inout) :: rhs_vf
        type(scalar_field), dimension(sys_size), intent(in)    :: q_src

        if (.not. amr) return
        call s_amr_reg_prepare()
        if (igr) return

        #:for D in [1, 2, 3]
            if (amr_dim(${D}$)) call s_amr_apply_reflux_d${D}$(rhs_vf, q_src)
        #:endfor

    end subroutine s_amr_apply_reflux

    !> s_amr_cap_spread_d* for one slot of the state reflux (s_amr_reflux_apply_faces framing: creg-local range glo:ghi, a zero face
    !! weight gates the face off).
    impure subroutine s_amr_cap_spread_faces(islot, glo, ghi, w_lo, w_hi, jcy, lcy)

        integer, intent(in)  :: islot, glo(3), ghi(3), jcy, lcy  !< amr_cyl: global row of window row 0 at level ratio lcy
        real(wp), intent(in) :: w_lo(3), w_hi(3)

        ! CCE 19: inlining the per-direction routines into one procedure fails (ftn-7991)

        $:CRAY_DIR('NOINLINE s_amr_cap_spread_d1')
        $:CRAY_DIR('NOINLINE s_amr_cap_spread_d2')
        $:CRAY_DIR('NOINLINE s_amr_cap_spread_d3')

        if (amr_reg_st == 0) return
        #:for D, TA, TB in [(1, 2, 3), (2, 1, 3), (3, 1, 2)]
            if (amr_dim(${D}$)) call s_amr_cap_spread_d${D}$(islot, islot, .false., [glo(${TA}$), ghi(${TA}$), glo(${TB}$), &
                & ghi(${TB}$)], [w_lo(${D}$) /= 0._wp, w_hi(${D}$) /= 0._wp], jcy, lcy)
        #:endfor

    end subroutine s_amr_cap_spread_faces

    !> Window (a1l:a1h, a2l:a2h) and gate g_on of slot k's face si (0 low, 1 high) normal to d: from aint with tbl, else the
    !! caller's window and gate gsd.
    subroutine s_amr_cap_win(k, d, si, tbl, gsd, w1l, w1h, w2l, w2h, a1l, a1h, a2l, a2h, g_on)

        $:GPU_ROUTINE(function_name='s_amr_cap_win', parallelism='[seq]', cray_inline=True)

        integer, intent(in)  :: k, d, si, w1l, w1h, w2l, w2h
        logical, intent(in)  :: tbl, gsd
        integer, intent(out) :: a1l, a1h, a2l, a2h
        logical, intent(out) :: g_on

        if (tbl) then
            g_on = aint(11, k, d) /= 0 .and. aint(9 + si, k, d) /= 0
            a1l = aint(5, k, d); a1h = aint(6, k, d); a2l = aint(7, k, d); a2h = aint(8, k, d)
        else
            g_on = gsd; a1l = w1l; a1h = w1h; a2l = w2l; a2h = w2h
        end if

    end subroutine s_amr_cap_win

    #:for D, TA, TB in [(1, 2, 3), (2, 1, 3), (3, 1, 2)]
        !> Balanced capillary reflux. Where a face cuts the interface, the fine and coarse capillary stresses differ cell by cell by
        !! more than the net capillary force, while their sums over the face nearly agree; handing each outside cell its own
        !! difference breaks its pressure/stress balance (#2546). So the face's summed capillary momentum correction (fine average
        !! minus coarse) goes to its outside cells in proportion to their capillary flux magnitude, folded into freg's momentum
        !! channels: the coarse cells keep the coarse stress profile and the sum is unchanged (conservative). The sum is over this
        !! rank's part of the face. Slots kb:ke; with tab the windows and face gates come from aint, else from win (t1lo, t1hi,
        !! t2lo, t2hi) and gate.
        impure subroutine s_amr_cap_spread_d${D}$(kb, ke, tab, win, gate, jy, ly)

            integer, intent(in) :: kb, ke, win(4), jy, ly
            logical, intent(in) :: tab, gate(2)
            integer             :: k, c1w, c2w, c1, c2, f10, f20, f1, f2, dd1, dd2, dd1_hi, dd2_hi, rr, nch, i, icap, iw
            integer             :: gmax1, gmax2, w1l, w1h, w2l, w2h, a1l, a1h, a2l, a2h, side, pass, ks
            logical             :: dta, dtb, tbl, g_on, g0, g1
            real(wp)            :: fb, cv, w, ar
            logical             :: cyl

            rr = amr_ref_ratio; icap = amr_reg_st; iw = amr_reg_st + num_dims; tbl = tab; g0 = gate(1); g1 = gate(2)
            cyl = amr_cyl
            dta = amr_dim(${TA}$); dtb = amr_dim(${TB}$)
            nch = rr**count([dta, dtb])
            dd1_hi = merge(rr - 1, 0, dta); dd2_hi = merge(rr - 1, 0, dtb)
            w1l = win(1); w1h = win(2); w2l = win(3); w2h = win(4)
            gmax1 = w1h - w1l; gmax2 = w2h - w2l
            if (tab) then
                gmax1 = a_m(1, ${D}$); gmax2 = a_m(2, ${D}$)
            end if
            ! One kernel (CCE 19 fails on two in this procedure), run per pass, face and slot. Pass 1, per cell: creg(icap:) <-
            ! correction, creg(iw) <- weight. Pass 2, per face (first cell's thread): the sums, kept in the first fine cell's
            ! capillary channels (read in pass 1, so free). Pass 3, per cell: shift the fine momentum fluxes so their average
            ! carries the cell's share instead of its own correction. One launch per slot: with the slots collapsed into the
            ! kernel, NVHPC 25.5 OpenACC (this routine inlined into its caller) skipped all but the first slot.
            do pass = 1, 3
                do side = 0, 1
                    do ks = kb, ke
                        if (tab) then
                            if (aint(11, ks, ${D}$) == 0 .or. aint(9 + side, ks, ${D}$) == 0) cycle
                        end if
                        $:GPU_PARALLEL_LOOP(collapse=3, private='[c1, c2, f10, f20, f1, f2, dd1, dd2, fb, cv, w, i, a1l, a1h, &
                                            & a2l, a2h, g_on, ar]', firstprivate='[tbl, g0, g1, w1l, w1h, w2l, w2h, pass, side, &
                                            & ks, cyl, jy, ly]')
                        do k = ks, ks
                            do c2w = 0, gmax2
                                do c1w = 0, gmax1
                                    call s_amr_cap_win(k, ${D}$, side, tbl, merge(g0, g1, side == 0), w1l, w1h, w2l, w2h, a1l, &
                                                       & a1h, a2l, a2h, g_on)
                                    c1 = a1l + c1w; c2 = a2l + c2w
                                    if (.not. g_on .or. c1 > a1h .or. c2 > a2h) cycle
                                    if (pass == 2 .and. c1w + c2w > 0) cycle
                                    f10 = 0; if (dta) f10 = rr*c1
                                    f20 = 0; if (dtb) f20 = rr*c2
                                    f1 = 0; if (dta) f1 = rr*a1l
                                    f2 = 0; if (dtb) f2 = rr*a2l
                                    #:for S, SI in [('lo', 0), ('hi', 1)]
                                        if (side == ${SI}$) then
                                            if (pass == 1) then
                                                w = 0._wp
                                                do i = 0, num_dims - 1
                                                    fb = 0._wp
                                                    do dd2 = 0, dd2_hi
                                                        do dd1 = 0, dd1_hi
                                                            fb = fb + freg(${D}$)%${S}$(icap + i, f10 + dd1, f20 + dd2, k)
                                                        end do
                                                    end do
                                                    fb = fb/real(nch, wp)
                                                    cv = creg(${D}$)%${S}$(icap + i, c1, c2, k)
                                                    w = w + abs(fb) + abs(cv)
                                                    creg(${D}$)%${S}$(icap + i, c1, c2, k) = fb - cv
                                                end do
                                                creg(${D}$)%${S}$(iw, c1, c2, k) = w
                                            else if (pass == 2) then
                                                do i = 0, num_dims
                                                    w = 0._wp
                                                    do c2 = a2l, a2h
                                                        do c1 = a1l, a1h
                                                            ! axisymmetric axial face: sums weighted by the outside cells'
                                                            ! face areas r dr (level 0 from the tables, a parent from its
                                                            ! global rows), which keeps the r dr-weighted total
                                                            ar = 1._wp
                                                            #:if D == 1
                                                                if (cyl .and. tbl) ar = y_cc(aint(3, k, 1) + c1)*dy(aint(3, k, &
                                                                    & 1) + c1)
                                                                if (cyl .and. .not. tbl) ar = f_amr_cyl_rdr(jy + c1, ly)
                                                            #:endif
                                                            w = w + ar*creg(${D}$)%${S}$(icap + i, c1, c2, k)
                                                        end do
                                                    end do
                                                    freg(${D}$)%${S}$(icap + i, f1, f2, k) = w
                                                end do
                                            else
                                                ! the face's weight sum is positive wherever a cell's weight is
                                                w = creg(${D}$)%${S}$(iw, c1, c2, k)
                                                if (w > 0._wp) w = w/freg(${D}$)%${S}$(iw, f1, f2, k)
                                                do i = 0, num_dims - 1
                                                    cv = w*freg(${D}$)%${S}$(icap + i, f1, f2, k) - creg(${D}$)%${S}$(icap + i, &
                                                                & c1, c2, k)
                                                    do dd2 = 0, dd2_hi
                                                        do dd1 = 0, dd1_hi
                                                            freg(${D}$)%${S}$(eqn_idx%mom%beg + i, f10 + dd1, f20 + dd2, &
                                                                 & k) = freg(${D}$)%${S}$(eqn_idx%mom%beg + i, f10 + dd1, &
                                                                 & f20 + dd2, k) + cv
                                                        end do
                                                    end do
                                                    ! the cell's capillary momentum correction, for its energy work
                                                    creg(${D}$)%${S}$(icap + i, c1, c2, k) = w*freg(${D}$)%${S}$(icap + i, f1, &
                                                         & f2, k)
                                                end do
                                            end if
                                        end if
                                    #:endfor
                                end do
                            end do
                        end do
                        $:END_GPU_PARALLEL_LOOP()
                    end do
                end do
            end do

        end subroutine s_amr_cap_spread_d${D}$
    #:endfor

    ! Batched over level-1 blocks, one kernel per face direction (tables from s_amr_coarse_tables). Same-side corrections of
    ! distinct blocks are disjoint, so the batched kernel is race-free. Per direction d the transverse dims are (ta, tb).
    #:for D, TA, TB in [(1, 2, 3), (2, 1, 3), (3, 1, 2)]
        !> Reflux correction for the faces normal to direction ${D}$. Called only when amr_dim(${D}$).
        impure subroutine s_amr_apply_reflux_d${D}$(rhs_vf, q_src)

            type(scalar_field), dimension(sys_size), intent(inout) :: rhs_vf
            type(scalar_field), dimension(sys_size), intent(in)    :: q_src
            integer                                                :: eq, c1, c2, c1w, c2w, k, gmax1, gmax2
            integer                                                :: f10, f20, dd1, dd2, nch, rr, dd1_hi, dd2_hi, side
            integer                                                :: i2, i3, iu, ab, ae, ib, ie, ic, f, oo(3), ich, icw, ig, ieg
            logical                                                :: dta, dtb, ext, usrc, altss, amode
            real(wp)                                               :: fb, du, cu, sc, ke, en, rh

            #:if not MFC_CASE_OPTIMIZATION and FIXED_BOUNDS
                real(wp), dimension(amd_num_fluids_max) :: arho, alf
            #:else
                real(wp), dimension(num_fluids) :: arho, alf
            #:endif

            $:CRAY_DIR('NOINLINE s_amr_cap_spread_d${D}$')

            call s_amr_coarse_tables()
            if (a_n(${D}$) == 0) return
            rr = amr_ref_ratio
            dta = amr_dim(${TA}$); dtb = amr_dim(${TB}$)
            nch = rr**count([dta, dtb])
            dd1_hi = merge(rr - 1, 0, dta); dd2_hi = merge(rr - 1, 0, dtb)
            gmax1 = a_m(1, ${D}$); gmax2 = a_m(2, ${D}$)
            if (amr_reg_st > 0) call s_amr_cap_spread_d${D}$(1, amr_reg_n, .true., [0, 0, 0, 0], [.true., .true.], 0, 1)
            call s_amr_usrc_ranges(iu, ab, ae, ib, ie, ic, ext); altss = alt_soundspeed; amode = amr_reg_amode
            icw = amr_reg_st
            ieg = eqn_idx%E  ! the rows whose flux carries the axisymmetric geometric term take areal rows 3:4
            ! separate launches: one block's high outside cell can be another's low outside cell
            do side = 0, 1
                $:GPU_PARALLEL_LOOP(collapse=4, private='[c1, c2, f10, f20, dd1, dd2, fb, du, cu, sc, ke, en, rh, f, oo, usrc, &
                                    & arho, alf, i2, i3, ich, ig]', firstprivate='[iu, ab, ae, ib, ie, ic, ext, altss, amode, &
                                    & icw, ieg]')
                do k = 1, amr_reg_n
                    do c2w = 0, gmax2
                        do c1w = 0, gmax1
                            do eq = 1, sys_size
                                if (aint(11, k, ${D}$) == 0 .or. aint(9 + side, k, ${D}$) == 0) cycle
                                c1 = aint(5, k, ${D}$) + c1w; c2 = aint(7, k, ${D}$) + c2w
                                if (c1 > aint(6, k, ${D}$) .or. c2 > aint(8, k, ${D}$)) cycle
                                i2 = aint(3, k, ${D}$) + c1; i3 = aint(4, k, ${D}$) + c2
                                f10 = 0; if (dta) f10 = rr*c1
                                f20 = 0; if (dtb) f20 = rr*c2
                                usrc = (eq >= ab .and. eq <= ae) .or. (eq >= ib .and. eq <= ie) .or. eq == ic
                                ich = iu; if (amode .and. usrc) ich = iu + eq - ab  ! HLL Method 1: this fluid's interface alpha
                                fb = 0._wp; du = 0._wp
                                do dd2 = 0, dd2_hi
                                    do dd1 = 0, dd1_hi
                                        if (side == 0) then
                                            fb = fb + freg(${D}$)%lo(eq, f10 + dd1, f20 + dd2, k)
                                            if (usrc) du = du + freg(${D}$)%lo(ich, f10 + dd1, f20 + dd2, k)
                                        else
                                            fb = fb + freg(${D}$)%hi(eq, f10 + dd1, f20 + dd2, k)
                                            if (usrc) du = du + freg(${D}$)%hi(ich, f10 + dd1, f20 + dd2, k)
                                        end if
                                    end do
                                end do
                                fb = fb/real(nch, wp)
                                oo(${D}$) = aint(1 + side, k, ${D}$); oo(${TA}$) = i2; oo(${TB}$) = i3
                                if (icw > 0 .and. eq == eqn_idx%E) then
                                    ! capillary work of the momentum correction at the cell velocity (s_compute_capillary_work)
                                    rh = 0._wp
                                    do f = eqn_idx%cont%beg, eqn_idx%cont%end
                                        rh = rh + q_src(f)%sf(oo(1), oo(2), oo(3))
                                    end do
                                    do f = 0, num_dims - 1
                                        fb = fb + q_src(eqn_idx%mom%beg + f)%sf(oo(1), oo(2), oo(3))/max(rh, &
                                                        & sgm_eps)*merge(creg(${D}$)%lo(icw + f, c1, c2, k), &
                                                        & creg(${D}$)%hi(icw + f, c1, c2, k), side == 0)
                                    end do
                                end if
                                if (usrc) then
                                    ! du sums the nch fine face velocities; fb absorbs s*(du/nch - u_coarse), s the coefficient
                                    ! of the face velocity in eq's rhs at the outside cell, so one update carries both
                                    cu = merge(creg(${D}$)%lo(ich, c1, c2, k), creg(${D}$)%hi(ich, c1, c2, k), side == 0)
                                    if (ext .and. eq /= ic) then
                                        rh = 0._wp; ke = 0._wp
                                        do f = 1, num_fluids
                                            arho(f) = q_src(eqn_idx%cont%beg + f - 1)%sf(oo(1), oo(2), oo(3))
                                            alf(f) = q_src(eqn_idx%adv%beg + f - 1)%sf(oo(1), oo(2), oo(3))
                                            rh = rh + arho(f)
                                        end do
                                        do f = eqn_idx%mom%beg, eqn_idx%mom%end
                                            ke = ke + 0.5_wp*q_src(f)%sf(oo(1), oo(2), oo(3))**2/max(rh, sgm_eps)
                                        end do
                                        en = q_src(eqn_idx%E)%sf(oo(1), oo(2), oo(3))
                                        if (amode) then
                                            ! HLL Method 1: the rhs carries u*(alpha*_l - alpha*_r)/dx, u the cell's normal velocity
                                            sc = -q_src(eqn_idx%mom%beg + ${D}$ - 1)%sf(oo(1), oo(2), oo(3))/max(rh, sgm_eps)
                                        else
                                            sc = f_amr_usrc_coef(arho, alf, ke, en, eq, altss)
                                        end if
                                    else
                                        sc = q_src(eq)%sf(oo(1), oo(2), oo(3))
                                    end if
                                    fb = fb - sc*(du/real(nch, wp) - cu)
                                end if
                                ig = 0; if (eq <= ieg) ig = 2
                                if (side == 0) then
                                    rhs_vf(eq)%sf(oo(1), oo(2), oo(3)) = rhs_vf(eq)%sf(oo(1), oo(2), oo(3)) + (creg(${D}$)%lo(eq, &
                                           & c1, c2, k) - fb)/areal(1 + ig, k, ${D}$)
                                else
                                    rhs_vf(eq)%sf(oo(1), oo(2), oo(3)) = rhs_vf(eq)%sf(oo(1), oo(2), &
                                           & oo(3)) + (fb - creg(${D}$)%hi(eq, c1, c2, k))/areal(2 + ig, k, ${D}$)
                                end if
                            end do
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end do

        end subroutine s_amr_apply_reflux_d${D}$
    #:endfor

    !> Zero register slots slo..shi of freg (fine) or creg in every active direction.
    impure subroutine s_amr_zero_registers(fine, slo, shi)

        logical, intent(in) :: fine
        integer, intent(in) :: slo, shi
        integer             :: d, ta, tb, eq, t1, t2, t1_hi, t2_hi, islot, nr

        if (shi < slo) return
        nr = amr_nreg
        do d = 1, num_dims
            ta = merge(2, 1, d == 1); tb = merge(2, 3, d == 3)
            t1_hi = merge(rf(ta), rc(ta) - 1, fine); t2_hi = merge(rf(tb), rc(tb) - 1, fine)
            $:GPU_PARALLEL_LOOP(collapse=4)
            do islot = slo, shi
                do t2 = 0, t2_hi
                    do t1 = 0, t1_hi
                        do eq = 1, nr
                            if (fine) then
                                freg(d)%lo(eq, t1, t2, islot) = 0._wp
                                freg(d)%hi(eq, t1, t2, islot) = 0._wp
                            else
                                creg(d)%lo(eq, t1, t2, islot) = 0._wp
                                creg(d)%hi(eq, t1, t2, islot) = 0._wp
                            end if
                        end do
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
        end do

    end subroutine s_amr_zero_registers

    !> Berger-Colella state reflux: q(outside) += w*dtl*(F_coarse - Fbar_fine)/m on the low face and the negative on the high face,
    !! per active dim, with F_coarse = creg and Fbar_fine = freg averaged over the rr**(ndim-1) covering fine faces; the volume
    !! fractions also take their alpha*div(u) correction (s_amr_apply_reflux), alpha from q at the outside cell. Framing is
    !! caller-passed: islot dense register slot; olo/ohi outside coarse-cell index below/above the face; glo/ghi creg-local loop
    !! range; woff transverse write origin; w_lo/w_hi per-face weight; mlo/mhi outside-cell width. A zero weight skips the write
    !! because the outside index may be out of bounds on an unowned face.
    impure subroutine s_amr_reflux_apply_faces(q, islot, rr, dtl, olo, ohi, glo, ghi, woff, w_lo, w_hi, mlo, mhi, mlo_e, mhi_e)

        type(scalar_field), dimension(sys_size), intent(inout) :: q
        integer, intent(in)                                    :: islot, rr, olo(3), ohi(3), glo(3), ghi(3), woff(3)
        real(wp), intent(in)                                   :: dtl, w_lo(3), w_hi(3), mlo(3), mhi(3)
        !> the divisors of the rows eq <= E (axisymmetric radial faces: s_amr_coarse_tables)
        real(wp), intent(in) :: mlo_e(3), mhi_e(3)
        integer :: eq, g1, g2, f10, f20, dd1, dd2, nch, dd1_hi, dd2_hi, ol, oh, wa, wb, gla, gha, glb, ghb, iu, ab, ae, ib, ie, &
            & ic, f, ich, icw, ieg
        logical  :: dta, dtb, ext, usrc, altss, amode
        real(wp) :: fb, wl, wh, ml, mh, ml2, mh2, du, cu, sc, mm, ke_lo, ke_hi, en_lo, en_hi, un_lo, un_hi

        #:if not MFC_CASE_OPTIMIZATION and FIXED_BOUNDS
            real(wp), dimension(amd_num_fluids_max) :: ar_lo, ar_hi, al_lo, al_hi
        #:else
            real(wp), dimension(num_fluids) :: ar_lo, ar_hi, al_lo, al_hi
        #:endif

        ! Loop bounds are hoisted to scalars: array-element bounds would force the host arrays present on the device (ACC present
        ! error). One thread per transverse cell walks the equations in turn: the outside cells' state the source coefficients
        ! need is read before this thread writes them. The two faces are written out, not looped over: CCE's OpenACC lowering
        ! fails on a runtime side loop with side-indexed private arrays ("Subtree parent problem").

        call s_amr_usrc_ranges(iu, ab, ae, ib, ie, ic, ext); altss = alt_soundspeed; amode = amr_reg_amode; ieg = eqn_idx%E
        icw = amr_reg_st
        #:for D, TA, TB, IDX in [(1, 2, 3, 'ol, wa + g1, wb + g2'), (2, 1, 3, 'wa + g1, ol, wb + g2'), (3, 1, 2, &
                                  & 'wa + g1, wb + g2, ol')]
            if (amr_dim(${D}$) .and. (w_lo(${D}$) /= 0._wp .or. w_hi(${D}$) /= 0._wp)) then
                dta = amr_dim(${TA}$); dtb = amr_dim(${TB}$)
                nch = rr**count([dta, dtb]); dd1_hi = merge(rr - 1, 0, dta); dd2_hi = merge(rr - 1, 0, dtb)
                gla = glo(${TA}$); gha = ghi(${TA}$); glb = glo(${TB}$); ghb = ghi(${TB}$); wa = woff(${TA}$); wb = woff(${TB}$)
                ol = olo(${D}$); oh = ohi(${D}$); wl = w_lo(${D}$); wh = w_hi(${D}$); ml = mlo(${D}$); mh = mhi(${D}$)
                ml2 = mlo_e(${D}$); mh2 = mhi_e(${D}$)
                $:GPU_PARALLEL_LOOP(collapse=2, private='[eq, f10, f20, dd1, dd2, fb, du, cu, sc, mm, usrc, f, ich, ke_lo, ke_hi, &
                                    & en_lo, en_hi, un_lo, un_hi, ar_lo, ar_hi, al_lo, al_hi]', firstprivate='[iu, ab, ae, ib, &
                                    & ie, ic, ext, altss, amode, icw, ieg]')
                do g2 = glb, ghb
                    do g1 = gla, gha
                        f10 = 0; if (dta) f10 = rr*g1
                        f20 = 0; if (dtb) f20 = rr*g2
                        #:for S, O, W, M, OP in [('lo', 'ol', 'wl', 'ml', '+'), ('hi', 'oh', 'wh', 'mh', '-')]
                            if (ext .and. ${W}$ /= 0._wp) then
                                ke_${S}$ = 0._wp; mm = 0._wp
                                do f = 1, num_fluids
                                    ar_${S}$(f) = q(eqn_idx%cont%beg + f - 1)%sf(${IDX.replace('ol', O)}$)
                                    al_${S}$(f) = q(eqn_idx%adv%beg + f - 1)%sf(${IDX.replace('ol', O)}$)
                                    mm = mm + ar_${S}$(f)
                                end do
                                do f = eqn_idx%mom%beg, eqn_idx%mom%end
                                    ke_${S}$ = ke_${S}$ + 0.5_wp*q(f)%sf(${IDX.replace('ol', O)}$)**2/max(mm, sgm_eps)
                                end do
                                en_${S}$ = q(eqn_idx%E)%sf(${IDX.replace('ol', O)}$)
                                un_${S}$ = q(eqn_idx%mom%beg + ${D}$ - 1)%sf(${IDX.replace('ol', O)}$)/max(mm, sgm_eps)
                            end if
                        #:endfor
                        do eq = 1, sys_size
                            usrc = (eq >= ab .and. eq <= ae) .or. (eq >= ib .and. eq <= ie) .or. eq == ic
                            ich = iu; if (amode .and. usrc) ich = iu + eq - ab  ! HLL Method 1: this fluid's interface alpha
                            #:for S, O, W, M, OP in [('lo', 'ol', 'wl', 'ml', '+'), ('hi', 'oh', 'wh', 'mh', '-')]
                                if (${W}$ /= 0._wp) then
                                    fb = 0._wp; du = 0._wp
                                    do dd2 = 0, dd2_hi
                                        do dd1 = 0, dd1_hi
                                            fb = fb + freg(${D}$)%${S}$(eq, f10 + dd1, f20 + dd2, islot)
                                            if (usrc) du = du + freg(${D}$)%${S}$(ich, f10 + dd1, f20 + dd2, islot)
                                        end do
                                    end do
                                    fb = fb/real(nch, wp)
                                    if (icw > 0 .and. eq == eqn_idx%E) then
                                        ! capillary work of the momentum correction at the cell velocity
                                        mm = 0._wp
                                        do f = eqn_idx%cont%beg, eqn_idx%cont%end
                                            mm = mm + q(f)%sf(${IDX.replace('ol', O)}$)
                                        end do
                                        do f = 0, num_dims - 1
                                            fb = fb + q(eqn_idx%mom%beg + f)%sf(${IDX.replace('ol', O)}$)/max(mm, &
                                                        & sgm_eps)*creg(${D}$)%${S}$(icw + f, g1, g2, islot)
                                        end do
                                    end if
                                    if (usrc) then
                                        cu = creg(${D}$)%${S}$(ich, g1, g2, islot)
                                        if (ext .and. amode) then
                                            sc = -un_${S}$
                                        else if (ext .and. eq /= ic) then
                                            sc = f_amr_usrc_coef(ar_${S}$, al_${S}$, ke_${S}$, en_${S}$, eq, altss)
                                        else
                                            sc = q(eq)%sf(${IDX.replace('ol', O)}$)
                                        end if
                                        fb = fb - sc*(du/real(nch, wp) - cu)
                                    end if
                                    q(eq)%sf(${IDX.replace('ol', O)}$) = q(eq)%sf(${IDX.replace('ol', O)}$) &
                                      & ${OP}$ ${W}$*dtl*(creg(${D}$)%${S}$(eq, g1, g2, islot) - fb)/merge(${M}$2, ${M}$, eq <= ieg)
                                end if
                            #:endfor
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if
        #:endfor

    end subroutine s_amr_reflux_apply_faces

    !> Equations whose rhs carries a face-velocity term the reflux corrects (s_amr_capture_total's amr_reg_u channel): the volume
    !! fractions [ab:ae], with the 6-equation model the internal energies [ib:ie] (empty ranges otherwise), and the colour function
    !! ic (c*div(u), coefficient c; 0 without surface tension). ext: some of the [ab:ae], [ib:ie] coefficients need the cell's
    !! pressure (alt_soundspeed's K, the internal energies' alpha_k*p), not alpha alone.
    impure subroutine s_amr_usrc_ranges(iu, ab, ae, ib, ie, ic, ext)

        integer, intent(out) :: iu, ab, ae, ib, ie, ic
        logical, intent(out) :: ext

        iu = amr_reg_u; ab = eqn_idx%adv%beg; ae = merge(eqn_idx%adv%end, ab - 1, iu > 0); ib = 1; ie = 0
        if (iu > 0 .and. model_eqns == model_eqns_6eq .and. .not. amr_reg_amode) then
            ib = eqn_idx%int_en%beg; ie = eqn_idx%int_en%end
        end if
        ic = merge(eqn_idx%c, 0, iu > 0 .and. surface_tension)
        ext = iu > 0 .and. (amr_reg_amode .or. alt_soundspeed .or. model_eqns == model_eqns_6eq)

    end subroutine s_amr_usrc_ranges

    !> Coefficient s of the face velocity in equation eq's rhs at one cell, which carries s*(u_r - u_l)/dx (m_rhs), from the cell's
    !! partial densities arho, volume fractions alf, kinetic energy ke and total energy en: alpha_j for a volume fraction, plus K on
    !! the first and minus K on the last with alt_soundspeed (K = a1 a2 (B2 - B1)/(a1 B2 + a2 B1)), and -alpha_k*p for a 6-equation
    !! internal energy. p is the mixture pressure of the cell, as the conversion computes it (no chemistry).
    function f_amr_usrc_coef(arho, alf, ke, en, eq, altss) result(sc)

        $:GPU_ROUTINE(function_name='f_amr_usrc_coef', parallelism='[seq]', cray_inline=True)

        #:if not MFC_CASE_OPTIMIZATION and FIXED_BOUNDS
            real(wp), dimension(amd_num_fluids_max), intent(in) :: arho, alf
        #:else
            real(wp), dimension(num_fluids), intent(in) :: arho, alf
        #:endif
        real(wp), intent(in) :: ke, en
        integer, intent(in)  :: eq
        logical, intent(in)  :: altss
        real(wp)             :: sc, rho, gam, pinf, qv, pres, b1, b2, kk, a1, a2, r1, r2
        logical              :: adv

        adv = eq >= eqn_idx%adv%beg .and. eq <= eqn_idx%adv%end
        sc = 0._wp
        if (adv) sc = alf(eq - eqn_idx%adv%beg + 1)
        if (adv .and. .not. altss) return
        call s_compute_mixture_coefficients(arho, alf, rho, gam, pinf, qv)
        pres = f_pressure(en - ke, gam, pinf, qv)
        if (adv) then
            a1 = alf(1); a2 = alf(2); r1 = arho(1); r2 = arho(2)  ! scalars into the device routine (Cray OpenACC)
            call s_phase_bulk_modulus(pres, a1, r1, 1, b1)
            call s_phase_bulk_modulus(pres, a2, r2, 2, b2)
            kk = a1*a2*(b2 - b1)/(a1*b2 + a2*b1)
            if (eq == eqn_idx%adv%beg) sc = sc + kk
            if (eq == eqn_idx%adv%end) sc = sc - kk
        else
            sc = -alf(eq - eqn_idx%int_en%beg + 1)*pres
        end if

    end function f_amr_usrc_coef

    !> amr_rk_w from the rows (c1, c2, c3, c4) of q <- (c1*q + c2*q^n + c3*dt*L(q))/c4, one per stage; amr_rk_c are the stage times
    !! c(1:ns) of the stepper.
    impure subroutine s_amr_set_rk_table(coef, c)

        real(wp), intent(in) :: coef(:,:), c(:)
        integer              :: s, t, ns

        ns = size(coef, 1)
        allocate (amr_rk_w(ns), amr_rk_c(ns))
        amr_rk_c = c(1:ns)
        do s = 1, ns
            amr_rk_w(s) = coef(s, 3)/coef(s, 4)
            do t = s + 1, ns
                amr_rk_w(s) = amr_rk_w(s)*coef(t, 1)/coef(t, 4)
            end do
        end do

    end subroutine s_amr_set_rk_table

    impure subroutine s_finalize_amr_registers()

        integer    :: d
        integer(8) :: slot_bytes, reg_bytes

        if (.not. amr) return
        slot_bytes = 0_8
        do d = 1, num_dims
            reg_bytes = storage_size(creg(d)%lo, kind=8)/8_8*(size(creg(d)%lo, kind=8) + size(creg(d)%hi, &
                                     & kind=8) + size(freg(d)%lo, kind=8) + size(freg(d)%hi, kind=8))
            call s_mem_note(MEM_REG, reg_bytes)
            slot_bytes = slot_bytes + reg_bytes/int(max(amr_reg_cap, 1), 8)
            @:DEALLOCATE(creg(d)%lo, creg(d)%hi, freg(d)%lo, freg(d)%hi)
        end do
        call s_mem_note_reg_slot(slot_bytes)
        @:DEALLOCATE(bcap, aint, areal)
        if (allocated(freg_ring)) then
            @:DEALLOCATE(freg_ring)
        end if
        if (allocated(amr_reg_of)) deallocate (amr_reg_of)
        if (allocated(amr_rk_w)) deallocate (amr_rk_w, amr_rk_c)
        amr_reg_n = 0; amr_reg_cur = 0

    end subroutine s_finalize_amr_registers

end module m_amr_registers
