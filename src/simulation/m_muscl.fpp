!>
!! @file
!! @brief Contains module m_muscl

#:include 'macros.fpp'

!> @brief MUSCL reconstruction with interface sharpening for contact-preserving advection
module m_muscl

    use m_derived_types
    use m_global_parameters
    use m_variables_conversion
    use m_constants, only: muscl_order_first_order, muscl_order_second_order, muscl_lim_unlimited, muscl_lim_minmod, &
        & muscl_lim_mc, muscl_lim_van_albada, muscl_lim_van_leer, muscl_lim_superbee
#ifdef MFC_OpenACC
    use openacc
#endif

    use m_mpi_proxy
    use m_helper
    use m_thinc
    use m_helper_basic, only: f_optional_true
    use m_nvtx

    private; public :: s_initialize_muscl_module, s_muscl, s_finalize_muscl_module

    integer :: v_size
    $:GPU_DECLARE(create='[v_size]')

    type(int_bounds_info) :: is1_muscl, is2_muscl, is3_muscl
    $:GPU_DECLARE(create='[is1_muscl, is2_muscl, is3_muscl]')

    !> @name The cell-average variables that will be MUSCL-reconstructed, unpacked into an array for performance
    !> @{
    real(wp), allocatable, dimension(:,:,:,:) :: v_rs_ws_muscl
    !> @}
    $:GPU_DECLARE(create='[v_rs_ws_muscl]')

contains

    !> Limited slope from the forward (slopeL) and backward (slopeR) differences
    function f_muscl_slope(slopeL, slopeR) result(slope)

        $:GPU_ROUTINE(parallelism='[seq]')
        real(wp), intent(in) :: slopeL, slopeR
        real(wp)             :: slope

        slope = 0._wp

        if (muscl_lim == muscl_lim_unlimited) then  ! unlimited (central difference)
            slope = 5e-1_wp*(slopeL + slopeR)
        else if (muscl_lim == muscl_lim_minmod) then  ! minmod
            if (slopeL*slopeR > 0._wp) then
                slope = min(abs(slopeL), abs(slopeR))
            end if
            if (slopeL < 0._wp) slope = -slope
        else if (muscl_lim == muscl_lim_mc) then  ! MC
            if (slopeL*slopeR > 0._wp) then
                slope = min(2._wp*abs(slopeL), 2._wp*abs(slopeR))
                slope = min(slope, 5e-1_wp*(abs(slopeL) + abs(slopeR)))
            end if
            if (slopeL < 0._wp) slope = -slope
        else if (muscl_lim == muscl_lim_van_albada) then  ! Van Albada
            if (slopeL*slopeR > 0._wp) then
                ! (a + b)ab/(a^2 + b^2) = M r(1 + r)/(1 + r^2), r = m/M <= 1: no underflow to 0/0
                slope = min(abs(slopeL), abs(slopeR))/max(abs(slopeL), abs(slopeR))
                slope = sign(max(abs(slopeL), abs(slopeR))*slope*(1._wp + slope)/(1._wp + slope*slope), slopeL)
            end if
        else if (muscl_lim == muscl_lim_van_leer) then  ! Van Leer
            if (slopeL*slopeR > 0._wp) then
                slope = 2._wp*slopeL*slopeR/(slopeL + slopeR)
            end if
        else if (muscl_lim == muscl_lim_superbee) then  ! SUPERBEE
            if (slopeL*slopeR > 0._wp) then
                slope = -1._wp*min(-min(2._wp*abs(slopeL), abs(slopeR)), -min(abs(slopeL), 2._wp*abs(slopeR)))
            end if
            if (slopeL < 0._wp) slope = -slope
        end if

    end function f_muscl_slope

    !> Allocate and initialize MUSCL reconstruction working arrays
    subroutine s_initialize_muscl_module()

        ! Initializing in x-direction
        is1_muscl%beg = -buff_size; is1_muscl%end = m - is1_muscl%beg
        if (n == 0) then
            is2_muscl%beg = 0
        else
            is2_muscl%beg = -buff_size
        end if

        is2_muscl%end = n - is2_muscl%beg

        if (p == 0) then
            is3_muscl%beg = 0
        else
            is3_muscl%beg = -buff_size
        end if

        is3_muscl%end = p - is3_muscl%beg

        ! sized on m/n/p_alloc so it holds the largest AMR fine frame (as the WENO work arrays are)
        @:ALLOCATE(v_rs_ws_muscl(is1_muscl%beg:m_alloc - is1_muscl%beg, is2_muscl%beg:n_alloc - is2_muscl%beg, &
                   & is3_muscl%beg:p_alloc - is3_muscl%beg, 1:sys_size))

        if (n == 0) return

        ! initializing in y-direction
        is2_muscl%beg = -buff_size; is2_muscl%end = n - is2_muscl%beg
        is1_muscl%beg = -buff_size; is1_muscl%end = m - is1_muscl%beg

        if (p == 0) then
            is3_muscl%beg = 0
        else
            is3_muscl%beg = -buff_size
        end if

        is3_muscl%end = p - is3_muscl%beg

        if (p == 0) return

        ! initializing in z-direction
        is2_muscl%beg = -buff_size; is2_muscl%end = n - is2_muscl%beg
        is1_muscl%beg = -buff_size; is1_muscl%end = m - is1_muscl%beg
        is3_muscl%beg = -buff_size; is3_muscl%end = p - is3_muscl%beg

    end subroutine s_initialize_muscl_module

    !> Perform MUSCL reconstruction of left and right cell-boundary values from cell-averaged variables
    subroutine s_muscl(v_vf, vL_rs_vf_x, vR_rs_vf_x, muscl_dir, is1_muscl_d, is2_muscl_d, is3_muscl_d, packed)

        type(scalar_field), dimension(1:), intent(in) :: v_vf
        real(wp), dimension(idwbuff(1)%beg:,idwbuff(2)%beg:,idwbuff(3)%beg:,1:), intent(inout) :: vL_rs_vf_x, vR_rs_vf_x
        integer, intent(in) :: muscl_dir
        type(int_bounds_info), intent(in) :: is1_muscl_d, is2_muscl_d, is3_muscl_d
        logical, optional, intent(in) :: packed  !< v_rs_ws_muscl holds v_vf
        integer :: j, k, l, i, q
        real(wp) :: slopeL, slopeR, slope
        real(wp) :: rho, gam, pinf, rc2, rc, wL, wR, dp, du

        is1_muscl = is1_muscl_d
        is2_muscl = is2_muscl_d
        is3_muscl = is3_muscl_d

        $:GPU_UPDATE(device='[is1_muscl, is2_muscl, is3_muscl]')

        if (muscl_order == muscl_order_first_order) then
            if (muscl_dir == 1) then
                $:GPU_PARALLEL_LOOP(collapse=4)
                do i = 1, ubound(v_vf, 1)
                    do l = is3_muscl%beg, is3_muscl%end
                        do k = is2_muscl%beg, is2_muscl%end
                            do j = is1_muscl%beg, is1_muscl%end
                                vL_rs_vf_x(j, k, l, i) = v_vf(i)%sf(j, k, l)
                                vR_rs_vf_x(j, k, l, i) = v_vf(i)%sf(j, k, l)
                            end do
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            else if (muscl_dir == 2) then
                $:GPU_PARALLEL_LOOP(collapse=4)
                do i = 1, ubound(v_vf, 1)
                    do l = is3_muscl%beg, is3_muscl%end
                        do j = is1_muscl%beg, is1_muscl%end
                            do k = is2_muscl%beg, is2_muscl%end
                                vL_rs_vf_x(k, j, l, i) = v_vf(i)%sf(k, j, l)
                                vR_rs_vf_x(k, j, l, i) = v_vf(i)%sf(k, j, l)
                            end do
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            else if (muscl_dir == 3) then
                $:GPU_PARALLEL_LOOP(collapse=4)
                do i = 1, ubound(v_vf, 1)
                    do j = is1_muscl%beg, is1_muscl%end
                        do k = is2_muscl%beg, is2_muscl%end
                            do l = is3_muscl%beg, is3_muscl%end
                                vL_rs_vf_x(l, k, j, i) = v_vf(i)%sf(l, k, j)
                                vR_rs_vf_x(l, k, j, i) = v_vf(i)%sf(l, k, j)
                            end do
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if
        end if

        v_size = ubound(v_vf, 1)
        $:GPU_UPDATE(device='[v_size]')

        if (muscl_order /= muscl_order_first_order .and. .not. f_optional_true(packed)) then
            $:GPU_PARALLEL_LOOP(private='[j, k, l, i]', collapse=4)
            do i = 1, v_size
                do l = idwbuff(3)%beg, idwbuff(3)%end
                    do k = idwbuff(2)%beg, idwbuff(2)%end
                        do j = idwbuff(1)%beg, idwbuff(1)%end
                            v_rs_ws_muscl(j, k, l, i) = v_vf(i)%sf(j, k, l)
                        end do
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
        end if

        if (muscl_order == muscl_order_second_order) then
            ! MUSCL Reconstruction
            #:for MUSCL_DIR, XYZ, STENCIL_VAR, COORDS, X_BND, Y_BND, Z_BND in &
                    [(1, 'x', 'j', '{STENCIL_IDX}, k, l', 'is1_muscl', 'is2_muscl', 'is3_muscl'), &
                     (2, 'y', 'k', 'j, {STENCIL_IDX}, l', 'is2_muscl', 'is1_muscl', 'is3_muscl'), &
                     (3, 'z', 'l', 'j, k, {STENCIL_IDX}', 'is3_muscl', 'is2_muscl', 'is1_muscl')]
                #:set SV = STENCIL_VAR
                #:set SF = lambda offs: COORDS.format(STENCIL_IDX = SV + offs)
                if (muscl_dir == ${MUSCL_DIR}$) then
                    $:GPU_PARALLEL_LOOP(collapse=4,private='[i, j, k, l, slopeL, slopeR, slope]')
                    do l = ${Z_BND}$%beg, ${Z_BND}$%end
                        do k = ${Y_BND}$%beg, ${Y_BND}$%end
                            do j = ${X_BND}$%beg, ${X_BND}$%end
                                do i = 1, v_size
                                    slopeL = v_rs_ws_muscl(${SF(' + 1')}$, i) - v_rs_ws_muscl(${SF('')}$, i)
                                    slopeR = v_rs_ws_muscl(${SF('')}$, i) - v_rs_ws_muscl(${SF(' - 1')}$, i)
                                    slope = 0._wp

                                    if (muscl_lim == muscl_lim_unlimited) then  ! unlimited (central difference)
                                        slope = 5e-1_wp*(slopeL + slopeR)
                                    else if (muscl_lim == muscl_lim_minmod) then  ! minmod
                                        if (slopeL*slopeR > 0._wp) then
                                            slope = min(abs(slopeL), abs(slopeR))
                                        end if
                                        if (slopeL < 0._wp) slope = -slope
                                    else if (muscl_lim == muscl_lim_mc) then  ! MC
                                        if (slopeL*slopeR > 0._wp) then
                                            slope = min(2._wp*abs(slopeL), 2._wp*abs(slopeR))
                                            slope = min(slope, 5e-1_wp*(abs(slopeL) + abs(slopeR)))
                                        end if
                                        if (slopeL < 0._wp) slope = -slope
                                    else if (muscl_lim == muscl_lim_van_albada) then  ! Van Albada
                                        if (slopeL*slopeR > 0._wp) then
                                            ! (a + b)ab/(a^2 + b^2) = M r(1 + r)/(1 + r^2), r = m/M <= 1: no underflow to 0/0
                                            slope = min(abs(slopeL), abs(slopeR))/max(abs(slopeL), abs(slopeR))
                                            slope = sign(max(abs(slopeL), &
                                                         & abs(slopeR))*slope*(1._wp + slope)/(1._wp + slope*slope), slopeL)
                                        end if
                                    else if (muscl_lim == muscl_lim_van_leer) then  ! Van Leer
                                        if (slopeL*slopeR > 0._wp) then
                                            slope = 2._wp*slopeL*slopeR/(slopeL + slopeR)
                                        end if
                                    else if (muscl_lim == muscl_lim_superbee) then  ! SUPERBEE
                                        if (slopeL*slopeR > 0._wp) then
                                            slope = -1._wp*min(-min(2._wp*abs(slopeL), abs(slopeR)), -min(abs(slopeL), &
                                                               & 2._wp*abs(slopeR)))
                                        end if
                                        if (slopeL < 0._wp) slope = -slope
                                    end if
                                    slope = f_muscl_slope(slopeL, slopeR)

                                    ! reconstruct from left side
                                    vL_rs_vf_x(j, k, l, i) = v_rs_ws_muscl(${SF('')}$, i) - (5.e-1_wp*slope)

                                    ! reconstruct from the right side
                                    vR_rs_vf_x(j, k, l, i) = v_rs_ws_muscl(${SF('')}$, i) + (5.e-1_wp*slope)
                                end do
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()

                    ! The pass indexes cont, mom, E and adv absolutely, so it needs the whole primitive vector (not a split call)
                    if (muscl_char .and. v_size == sys_size) then
                        ! Limit p, the normal velocity and the partial densities in characteristic variables
                        $:GPU_PARALLEL_LOOP(collapse=3,private='[i, j, k, l, q, rho, gam, pinf, rc2, rc, wL, wR, dp, du, slope]')
                        do l = ${Z_BND}$%beg, ${Z_BND}$%end
                            do k = ${Y_BND}$%beg, ${Y_BND}$%end
                                do j = ${X_BND}$%beg, ${X_BND}$%end
                                    rho = 0._wp; gam = 0._wp; pinf = 0._wp
                                    $:GPU_LOOP(parallelism='[seq]')
                                    do q = 1, num_fluids
                                        rho = rho + v_rs_ws_muscl(${SF('')}$, eqn_idx%cont%beg + q - 1)
                                        gam = gam + v_rs_ws_muscl(${SF('')}$, eqn_idx%adv%beg + q - 1)*gammas(q)
                                        pinf = pinf + v_rs_ws_muscl(${SF('')}$, eqn_idx%adv%beg + q - 1)*pi_infs(q)
                                    end do
                                    rc2 = ((gam + 1._wp)*v_rs_ws_muscl(${SF('')}$, eqn_idx%E) + pinf)/gam  ! rho c^2
                                    if (rho > 0._wp .and. gam > 0._wp .and. rc2 > 0._wp) then
                                        rc = sqrt(rho*rc2)  ! rho c
                                        i = eqn_idx%mom%beg + ${MUSCL_DIR}$ - 1
                                        ! acoustic waves p -/+ rho c u_n, then back to p and u_n
                                        #:for SGN, W in [('-', 'wL'), ('+', 'wR')]
                                            ${W}$ = f_muscl_slope(v_rs_ws_muscl(${SF(' + 1')}$, &
                                                                  & eqn_idx%E) - v_rs_ws_muscl(${SF('')}$, &
                                                                  & eqn_idx%E) ${SGN}$ rc*(v_rs_ws_muscl(${SF(' + 1')}$, &
                                                                  & i) - v_rs_ws_muscl(${SF('')}$, i)), v_rs_ws_muscl(${SF('')}$, &
                                                                  & eqn_idx%E) - v_rs_ws_muscl(${SF(' - 1')}$, &
                                                                  & eqn_idx%E) ${SGN}$ rc*(v_rs_ws_muscl(${SF('')}$, &
                                                                  & i) - v_rs_ws_muscl(${SF(' - 1')}$, i)))
                                        #:endfor
                                        dp = 5e-1_wp*(wR + wL)
                                        du = 5e-1_wp*(wR - wL)/rc
                                        vL_rs_vf_x(j, k, l, eqn_idx%E) = v_rs_ws_muscl(${SF('')}$, eqn_idx%E) - 5e-1_wp*dp
                                        vR_rs_vf_x(j, k, l, eqn_idx%E) = v_rs_ws_muscl(${SF('')}$, eqn_idx%E) + 5e-1_wp*dp
                                        vL_rs_vf_x(j, k, l, i) = v_rs_ws_muscl(${SF('')}$, i) - 5e-1_wp*du
                                        vR_rs_vf_x(j, k, l, i) = v_rs_ws_muscl(${SF('')}$, i) + 5e-1_wp*du
                                        ! entropy waves: partial densities less their acoustic part (alpha_k rho_k / rho c^2) dp
                                        $:GPU_LOOP(parallelism='[seq]')
                                        do q = eqn_idx%cont%beg, eqn_idx%cont%end
                                            slope = f_muscl_slope(v_rs_ws_muscl(${SF(' + 1')}$, q) - v_rs_ws_muscl(${SF('')}$, &
                                                                  & q) - v_rs_ws_muscl(${SF('')}$, &
                                                                  & q)/rc2*(v_rs_ws_muscl(${SF(' + 1')}$, &
                                                                  & eqn_idx%E) - v_rs_ws_muscl(${SF('')}$, eqn_idx%E)), &
                                                                  & v_rs_ws_muscl(${SF('')}$, q) - v_rs_ws_muscl(${SF(' - 1')}$, &
                                                                  & q) - v_rs_ws_muscl(${SF('')}$, &
                                                                  & q)/rc2*(v_rs_ws_muscl(${SF('')}$, &
                                                                  & eqn_idx%E) - v_rs_ws_muscl(${SF(' - 1')}$, &
                                                                  & eqn_idx%E))) + v_rs_ws_muscl(${SF('')}$, q)/rc2*dp
                                            vL_rs_vf_x(j, k, l, q) = v_rs_ws_muscl(${SF('')}$, q) - 5e-1_wp*slope
                                            vR_rs_vf_x(j, k, l, q) = v_rs_ws_muscl(${SF('')}$, q) + 5e-1_wp*slope
                                        end do
                                    end if
                                end do
                            end do
                        end do
                        $:END_GPU_PARALLEL_LOOP()
                    end if
                end if
            #:endfor
        end if

        if (int_comp > 0 .and. v_size >= eqn_idx%adv%end) then
            call nvtxStartRange("WENO-INTCOMP")
            #:for MUSCL_DIR, XYZ in [(1, 'x'), (2, 'y'), (3, 'z')]
                if (muscl_dir == ${MUSCL_DIR}$) then
                    call s_thinc_compression(v_rs_ws_muscl, vL_rs_vf_x, vR_rs_vf_x, muscl_dir, is1_muscl, is2_muscl, is3_muscl)
                end if
            #:endfor
            call nvtxEndRange()
        end if

    end subroutine s_muscl

    !> Finalize the MUSCL module
    subroutine s_finalize_muscl_module()

        @:DEALLOCATE(v_rs_ws_muscl)

    end subroutine s_finalize_muscl_module

end module m_muscl
