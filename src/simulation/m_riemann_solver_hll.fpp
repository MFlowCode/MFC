!>
!! @file
!! @brief Contains module m_riemann_solver_hll

!> @brief HLL approximate Riemann solver, Harten et al. SIAM Review (1983)
#:include 'case.fpp'
#:include 'macros.fpp'

module m_riemann_solver_hll

    use m_derived_types
    use m_global_parameters
    use m_variables_conversion
    use m_graded, only: s_grade_Re, Re_graded_flag, s_grade_Ca_inv, Ca_inv_graded_flag
    use m_eos
    use m_constants, only: avg_state_roe, avg_state_arithmetic, wave_speeds_direct, wave_speeds_pressure
    use m_chemistry
    use m_thermochem, only: gas_constant, get_mixture_molecular_weight, get_species_enthalpies_rt, molecular_weights
    use m_thermochem_state, only: get_mixture_caloric_state
    use m_riemann_state

    implicit none

contains

    !> HLL approximate Riemann solver, Harten et al. SIAM Review (1983)
    subroutine s_hll_riemann_solver(qL_prim_rsx_vf, dqL_prim_dx_vf, dqL_prim_dy_vf, dqL_prim_dz_vf, qL_prim_vf, qR_prim_rsx_vf, &
                                    & dqR_prim_dx_vf, dqR_prim_dy_vf, dqR_prim_dz_vf, qR_prim_vf, q_prim_vf, norm_dir, ix, iy, iz)

        real(wp), dimension(idwbuff(1)%beg:,idwbuff(2)%beg:,idwbuff(3)%beg:,1:), intent(inout) :: qL_prim_rsx_vf, qR_prim_rsx_vf
        type(scalar_field), dimension(sys_size), intent(in) :: q_prim_vf
        type(scalar_field), allocatable, dimension(:), intent(inout) :: qL_prim_vf, qR_prim_vf
        type(scalar_field), allocatable, dimension(:), intent(inout) :: dqL_prim_dx_vf, dqR_prim_dx_vf, dqL_prim_dy_vf, &
             & dqR_prim_dy_vf, dqL_prim_dz_vf, dqR_prim_dz_vf

        ! Intercell fluxes
        real(wp)                          :: flux_tau_L, flux_tau_R
        integer, intent(in)               :: norm_dir
        type(int_bounds_info), intent(in) :: ix, iy, iz

        ! Compiled only when case optimization selects this solver

        #:if not MFC_CASE_OPTIMIZATION or riemann_solver in (-1, 1)
            #:if not MFC_CASE_OPTIMIZATION and USING_AMD
                real(wp), dimension(3) :: alpha_rho_L, alpha_rho_R
                real(wp), dimension(3) :: vel_L, vel_R
                real(wp), dimension(3) :: alpha_L, alpha_R
                real(wp), dimension(3) :: Ca_inv_rs_graded_L, Ca_inv_rs_graded_R
            #:else
                real(wp), dimension(num_fluids) :: alpha_rho_L, alpha_rho_R
                real(wp), dimension(num_vels)   :: vel_L, vel_R
                real(wp), dimension(num_fluids) :: alpha_L, alpha_R
                real(wp), dimension(num_fluids) :: Ca_inv_rs_graded_L, Ca_inv_rs_graded_R
            #:endif
            real(wp), dimension(${NUM_SPECIES}$) :: Ys_L, Ys_R, R_species, h_iL, h_iR
            real(wp), dimension(${NUM_SPECIES}$) :: Cp_iL, Cp_iR, Xs_L, Xs_R, Gamma_iL, Gamma_iR
            real(wp)                             :: rho_L, rho_R
            real(wp)                             :: pres_L, pres_R
            real(wp)                             :: E_L, E_R
            real(wp)                             :: H_L, H_R
            real(wp)                             :: c_sum_Yi_Phi
            real(wp)                             :: T_L, T_R
            real(wp)                             :: Y_L, Y_R
            real(wp)                             :: MW_L, MW_R
            real(wp)                             :: R_gas_L, R_gas_R
            real(wp)                             :: Cp_L, Cp_R
            real(wp)                             :: Cv_L, Cv_R
            real(wp)                             :: Gamm_L, Gamm_R
            real(wp)                             :: gamma_L, gamma_R
            real(wp)                             :: pi_inf_L, pi_inf_R
            real(wp)                             :: qv_L, qv_R
            real(wp)                             :: c_L, c_R
            real(wp), dimension(6)               :: tau_e_L, tau_e_R
            real(wp), dimension(3)               :: xi_field_L, xi_field_R
            real(wp)                             :: Ca_inv_L, Ca_inv_R, Ca_inv_2_L, Ca_inv_2_R
            real(wp)                             :: trB_L, trB_R, J_L, J_R, trBinv_L, trBinv_R
            real(wp)                             :: B_nn_L, B_nn_R, Binv_nn_L, Binv_nn_R
            real(wp)                             :: damage_L, damage_R
            !> Specific latent-heat reservoir either side of the interface. Its conserved form is the density alpha_l*rho_l*Lambda,
            !! so it advects like a partial density (see m_derived_types.fpp).
            real(wp)               :: lambda_L, lambda_R
            real(wp)               :: solid_partial_density_L, solid_partial_density_R
            real(wp), dimension(2) :: Re_L, Re_R
            ! Second extent follows master's three-tier idiom (m_riemann_solver_hypo_hlld.fpp): a Fypp literal under case
            ! optimization, a literal on AMD, the runtime bound elsewhere. Re_size_max never exceeds num_fluids.
            #:if MFC_CASE_OPTIMIZATION
                real(wp) :: Res_graded_L(2, ${num_fluids}$), Res_graded_R(2, ${num_fluids}$)
            #:elif USING_AMD
                real(wp) :: Res_graded_L(2, 3), Res_graded_R(2, 3)
            #:else
                real(wp) :: Res_graded_L(2, num_fluids), Res_graded_R(2, num_fluids)
            #:endif
            real(wp) :: rho_avg
            real(wp) :: H_avg
            real(wp) :: qv_avg
            real(wp) :: gamma_avg
            real(wp) :: c_avg
            real(wp) :: s_L, s_R, s_M, s_P, s_S
            real(wp) :: vel_interface
            logical  :: need_nc_vel
            real(wp) :: xi_M, xi_P
            real(wp) :: ptilde_L, ptilde_R
            real(wp) :: vel_L_rms, vel_R_rms, vel_avg_rms
            real(wp) :: Ms_L, Ms_R, pres_SL, pres_SR
            !> Longitudinal signal speed per side: the acoustic c stiffened by the elastic tangent modulus where an elastic model is
            !! active, c itself otherwise. Shared by both wave-speed estimates, so the pressure-based one cannot silently drop the
            !! elastic term.
            real(wp)                  :: c_elas_L, c_elas_R
            real(wp)                  :: alpha_L_sum, alpha_R_sum
            real(wp)                  :: pcorr       !< low Mach number correction
            type(riemann_states)      :: c_fast, pres_mag
            type(riemann_states_vec3) :: B
            type(riemann_states)      :: Ga          !< Gamma (Lorentz factor)
            type(riemann_states)      :: vdotB, B2
            type(riemann_states_vec3) :: b4          !< 4-magnetic field components (spatial: b4x, b4y, b4z)
            type(riemann_states_vec3) :: cm          !< Conservative momentum variables
            integer                   :: i, j, k, l  !< Generic loop iterators
            integer                   :: j_re        !< Generic loop iterator over a Res channel's fluids
            ! Populating the buffers of the left and right Riemann problem states variables, based on the choice of boundary
            ! conditions

            call s_populate_riemann_states_variables_buffers(qL_prim_rsx_vf, dqL_prim_dx_vf, dqL_prim_dy_vf, dqL_prim_dz_vf, &
                & qR_prim_rsx_vf, dqR_prim_dx_vf, dqR_prim_dy_vf, dqR_prim_dz_vf, norm_dir, ix, iy, iz)

            ! Reshaping inputted data based on dimensional splitting direction
            call s_initialize_riemann_solver(norm_dir)
            need_nc_vel = hypo_nc_mode == hypo_nc_mode_interface .or. (alt_soundspeed .and. .not. hll_u_interface)
            #:for NORM_DIR, XYZ, STENCIL_VAR, COORDS, X_BND, Y_BND, Z_BND in &
                    [(1, 'x', 'j', '{STENCIL_IDX}, k, l', 'is1', 'is2', 'is3'), &
                     (2, 'y', 'k', 'j, {STENCIL_IDX}, l', 'is2', 'is1', 'is3'), &
                     (3, 'z', 'l', 'j, k, {STENCIL_IDX}', 'is3', 'is2', 'is1')]
                #:set SV = STENCIL_VAR
                #:set SF = lambda offs: COORDS.format(STENCIL_IDX = SV + offs)
                if (norm_dir == ${NORM_DIR}$) then
                    $:GPU_PARALLEL_LOOP(collapse=3, privateArrays='[alpha_rho_L, alpha_rho_R, vel_L, vel_R, alpha_L, alpha_R, &
                                        & tau_e_L, tau_e_R, xi_field_L, xi_field_R, Re_L, Re_R, Res_graded_L, Res_graded_R, &
                                        & Ca_inv_rs_graded_L, Ca_inv_rs_graded_R, Ys_L, Ys_R, R_species, h_iL, h_iR, Cp_iL, &
                                        & Cp_iR, Xs_L, Xs_R, Gamma_iL, Gamma_iR]', private='[i, j, k, l, j_re, c_elas_L, &
                                        & c_elas_R, s_L, s_R, s_M, s_P, s_S, xi_M, xi_P, c_fast, pres_mag, B, Ga, vdotB, B2, b4, &
                                        & cm, pcorr, rho_L, rho_R, pres_L, pres_R, E_L, E_R, H_L, H_R, c_sum_Yi_Phi, T_L, T_R, &
                                        & Y_L, Y_R, MW_L, MW_R, R_gas_L, R_gas_R, Cp_L, Cp_R, Cv_L, Cv_R, Gamm_L, Gamm_R, &
                                        & gamma_L, gamma_R, pi_inf_L, pi_inf_R, qv_L, qv_R, qv_avg, c_L, c_R, Ca_inv_L, Ca_inv_R, &
                                        & Ca_inv_2_L, Ca_inv_2_R, trB_L, trB_R, J_L, J_R, trBinv_L, trBinv_R, B_nn_L, B_nn_R, &
                                        & Binv_nn_L, Binv_nn_R, damage_L, damage_R, lambda_L, lambda_R, solid_partial_density_L, &
                                        & solid_partial_density_R, rho_avg, H_avg, c_avg, gamma_avg, ptilde_L, ptilde_R, &
                                        & vel_L_rms, vel_R_rms, vel_avg_rms, Ms_L, Ms_R, pres_SL, pres_SR, alpha_L_sum, &
                                        & alpha_R_sum, flux_tau_L, flux_tau_R, vel_interface]', copyin='[norm_dir]', firstprivate='[need_nc_vel]')
                    do l = ${Z_BND}$%beg, ${Z_BND}$%end
                        do k = ${Y_BND}$%beg, ${Y_BND}$%end
                            do j = ${X_BND}$%beg, ${X_BND}$%end
                                $:GPU_LOOP(parallelism='[seq]')
                                do i = 1, eqn_idx%cont%end
                                    alpha_rho_L(i) = qL_prim_rsx_vf(${SF('')}$, i)
                                    alpha_rho_R(i) = qR_prim_rsx_vf(${SF(' + 1')}$, i)
                                end do

                                vel_L_rms = 0._wp; vel_R_rms = 0._wp

                                $:GPU_LOOP(parallelism='[seq]')
                                do i = 1, num_vels
                                    vel_L(i) = qL_prim_rsx_vf(${SF('')}$, eqn_idx%cont%end + i)
                                    vel_R(i) = qR_prim_rsx_vf(${SF(' + 1')}$, eqn_idx%cont%end + i)
                                    vel_L_rms = vel_L_rms + vel_L(i)**2._wp
                                    vel_R_rms = vel_R_rms + vel_R(i)**2._wp
                                end do

                                $:GPU_LOOP(parallelism='[seq]')
                                do i = 1, num_fluids
                                    alpha_L(i) = qL_prim_rsx_vf(${SF('')}$, eqn_idx%E + i)
                                    alpha_R(i) = qR_prim_rsx_vf(${SF(' + 1')}$, eqn_idx%E + i)
                                end do

                                pres_L = qL_prim_rsx_vf(${SF('')}$, eqn_idx%E)
                                pres_R = qR_prim_rsx_vf(${SF(' + 1')}$, eqn_idx%E)

                                if (mhd) then
                                    if (n == 0) then  ! 1D: constant Bx; By, Bz as variables
                                        B%L(1) = Bx0
                                        B%R(1) = Bx0
                                        B%L(2) = qL_prim_rsx_vf(${SF('')}$, eqn_idx%B%beg)
                                        B%R(2) = qR_prim_rsx_vf(${SF(' + 1')}$, eqn_idx%B%beg)
                                        B%L(3) = qL_prim_rsx_vf(${SF('')}$, eqn_idx%B%beg + 1)
                                        B%R(3) = qR_prim_rsx_vf(${SF(' + 1')}$, eqn_idx%B%beg + 1)
                                    else  ! 2D/3D: Bx, By, Bz as variables
                                        B%L(1) = qL_prim_rsx_vf(${SF('')}$, eqn_idx%B%beg)
                                        B%R(1) = qR_prim_rsx_vf(${SF(' + 1')}$, eqn_idx%B%beg)
                                        B%L(2) = qL_prim_rsx_vf(${SF('')}$, eqn_idx%B%beg + 1)
                                        B%R(2) = qR_prim_rsx_vf(${SF(' + 1')}$, eqn_idx%B%beg + 1)
                                        B%L(3) = qL_prim_rsx_vf(${SF('')}$, eqn_idx%B%beg + 2)
                                        B%R(3) = qR_prim_rsx_vf(${SF(' + 1')}$, eqn_idx%B%beg + 2)
                                    end if
                                end if

                                rho_L = 0._wp
                                gamma_L = 0._wp
                                pi_inf_L = 0._wp
                                qv_L = 0._wp

                                rho_R = 0._wp
                                gamma_R = 0._wp
                                pi_inf_R = 0._wp
                                qv_R = 0._wp

                                alpha_L_sum = 0._wp
                                alpha_R_sum = 0._wp

                                pres_mag%L = 0._wp
                                pres_mag%R = 0._wp

                                if (mpp_lim) then
                                    $:GPU_LOOP(parallelism='[seq]')
                                    do i = 1, num_fluids
                                        alpha_rho_L(i) = max(0._wp, alpha_rho_L(i))
                                        alpha_L(i) = min(max(0._wp, alpha_L(i)), 1._wp)
                                        alpha_L_sum = alpha_L_sum + alpha_L(i)
                                        alpha_rho_R(i) = max(0._wp, alpha_rho_R(i))
                                        alpha_R(i) = min(max(0._wp, alpha_R(i)), 1._wp)
                                        alpha_R_sum = alpha_R_sum + alpha_R(i)
                                    end do

                                    alpha_L = alpha_L/max(alpha_L_sum, sgm_eps)
                                    alpha_R = alpha_R/max(alpha_R_sum, sgm_eps)
                                end if

                                call s_compute_mixture_coefficients(alpha_rho_L, alpha_L, rho_L, gamma_L, pi_inf_L, qv_L)
                                call s_compute_mixture_coefficients(alpha_rho_R, alpha_R, rho_R, gamma_R, pi_inf_R, qv_R)

                                if (rmt) then
                                    ! zeroed first: only num_dims entries are set below, but s_grade_Ca_inv (further down)
                                    ! always reads all 3 components, so the unset ones (1D/2D) must not be left as
                                    ! whatever garbage was on the stack from a previous call
                                    xi_field_L = 0._wp; xi_field_R = 0._wp
                                    $:GPU_LOOP(parallelism='[seq]')
                                    do i = 1, num_dims
                                        xi_field_L(i) = qL_prim_rsx_vf(${SF('')}$, eqn_idx%xi%beg - 1 + i)
                                        xi_field_R(i) = qR_prim_rsx_vf(${SF(' + 1')}$, eqn_idx%xi%beg - 1 + i)
                                    end do
                                end if

                                if (viscous) then
                                    if (graded) then
                                        call s_grade_interface_reynolds(xi_field_L, Res_graded_L)
                                        call s_grade_interface_reynolds(xi_field_R, Res_graded_R)
                                        call s_compute_interface_reynolds(alpha_L, Re_L, Res_graded_L)
                                        call s_compute_interface_reynolds(alpha_R, Re_R, Res_graded_R)
                                    else
                                        call s_compute_interface_reynolds(alpha_L, Re_L)
                                        call s_compute_interface_reynolds(alpha_R, Re_R)
                                    end if
                                end if

                                if (chemistry) then
                                    ! Only the Roe path writes this; zero it so the arithmetic path reads nothing undefined.
                                    c_sum_Yi_Phi = 0._wp
                                    $:GPU_LOOP(parallelism='[seq]')
                                    do i = eqn_idx%species%beg, eqn_idx%species%end
                                        Ys_L(i - eqn_idx%species%beg + 1) = qL_prim_rsx_vf(${SF('')}$, i)
                                        Ys_R(i - eqn_idx%species%beg + 1) = qR_prim_rsx_vf(${SF(' + 1')}$, i)
                                    end do

                                    call get_mixture_molecular_weight(Ys_L, MW_L)
                                    call get_mixture_molecular_weight(Ys_R, MW_R)
                                    Xs_L(1:num_species) = Ys_L(1:num_species)*MW_L/molecular_weights(:)
                                    Xs_R(1:num_species) = Ys_R(1:num_species)*MW_R/molecular_weights(:)

                                    R_gas_L = gas_constant/MW_L
                                    R_gas_R = gas_constant/MW_R
                                    T_L = pres_L/rho_L/R_gas_L
                                    T_R = pres_R/rho_R/R_gas_R

                                    call get_mixture_caloric_state(T_L, Ys_L, Cp_iL, Cp_L, Cv_L, E_L)
                                    call get_mixture_caloric_state(T_R, Ys_R, Cp_iR, Cp_R, Cv_R, E_R)

                                    if (chem_params%gamma_method == 1) then
                                        ! gamma_method = 1: Ref. Section 2.3.1 Formulation of doi:10.7907/ZKW8-ES97.
                                        Gamma_iL(1:num_species) = Cp_iL(1:num_species)/(Cp_iL(1:num_species) - 1.0_wp)
                                        Gamma_iR(1:num_species) = Cp_iR(1:num_species)/(Cp_iR(1:num_species) - 1.0_wp)

                                        gamma_L = sum(Xs_L(1:num_species)/(Gamma_iL(1:num_species) - 1.0_wp))
                                        gamma_R = sum(Xs_R(1:num_species)/(Gamma_iR(1:num_species) - 1.0_wp))
                                    else if (chem_params%gamma_method == 2) then
                                        ! gamma_method = 2: c_p / c_v where c_p, c_v are specific heats.
                                        Gamm_L = Cp_L/Cv_L
                                        gamma_L = 1.0_wp/(Gamm_L - 1.0_wp)
                                        Gamm_R = Cp_R/Cv_R
                                        gamma_R = 1.0_wp/(Gamm_R - 1.0_wp)
                                    end if

                                    E_L = rho_L*E_L + 5.e-1*rho_L*vel_L_rms
                                    E_R = rho_R*E_R + 5.e-1*rho_R*vel_R_rms
                                    H_L = (E_L + pres_L)/rho_L
                                    H_R = (E_R + pres_R)/rho_R
                                else if (mhd .and. relativity) then
                                    Ga%L = 1._wp/sqrt(1._wp - vel_L_rms)
                                    Ga%R = 1._wp/sqrt(1._wp - vel_R_rms)
                                    #:if not MFC_CASE_OPTIMIZATION or num_vels > 2
                                        vdotB%L = vel_L(1)*B%L(1) + vel_L(2)*B%L(2) + vel_L(3)*B%L(3)
                                        vdotB%R = vel_R(1)*B%R(1) + vel_R(2)*B%R(2) + vel_R(3)*B%R(3)

                                        b4%L(1:3) = B%L(1:3)/Ga%L + Ga%L*vel_L(1:3)*vdotB%L
                                        b4%R(1:3) = B%R(1:3)/Ga%R + Ga%R*vel_R(1:3)*vdotB%R
                                        B2%L = B%L(1)**2._wp + B%L(2)**2._wp + B%L(3)**2._wp
                                        B2%R = B%R(1)**2._wp + B%R(2)**2._wp + B%R(3)**2._wp
                                    #:endif

                                    pres_mag%L = 0.5_wp*(B2%L/Ga%L**2._wp + vdotB%L**2._wp)
                                    pres_mag%R = 0.5_wp*(B2%R/Ga%R**2._wp + vdotB%R**2._wp)

                                    H_L = f_relativistic_enthalpy(pres_L, rho_L, gamma_L)
                                    H_R = f_relativistic_enthalpy(pres_R, rho_R, gamma_R)
                                    #:if not MFC_CASE_OPTIMIZATION or num_vels > 2
                                        cm%L(1:3) = (rho_L*H_L*Ga%L**2 + B2%L)*vel_L(1:3) - vdotB%L*B%L(1:3)
                                        cm%R(1:3) = (rho_R*H_R*Ga%R**2 + B2%R)*vel_R(1:3) - vdotB%R*B%R(1:3)
                                    #:endif

                                    E_L = rho_L*H_L*Ga%L**2 - pres_L + 0.5_wp*(B2%L + vel_L_rms*B2%L - vdotB%L**2._wp) - rho_L*Ga%L
                                    E_R = rho_R*H_R*Ga%R**2 - pres_R + 0.5_wp*(B2%R + vel_R_rms*B2%R - vdotB%R**2._wp) - rho_R*Ga%R
                                else if (mhd .and. .not. relativity) then
                                    #:if not MFC_CASE_OPTIMIZATION or num_vels > 2
                                        pres_mag%L = 0.5_wp*(B%L(1)**2._wp + B%L(2)**2._wp + B%L(3)**2._wp)
                                        pres_mag%R = 0.5_wp*(B%R(1)**2._wp + B%R(2)**2._wp + B%R(3)**2._wp)
                                    #:endif
                                    call s_compute_energy(pres_L, alpha_rho_L, alpha_L, vel_L_rms, E_L)
                                    E_L = E_L + pres_mag%L
                                    ! includes magnetic energy
                                    call s_compute_energy(pres_R, alpha_rho_R, alpha_R, vel_R_rms, E_R)
                                    E_R = E_R + pres_mag%R
                                    H_L = (E_L + pres_L - pres_mag%L)/rho_L
                                    ! stagnation enthalpy here excludes magnetic energy (only used to find speed of sound)
                                    H_R = (E_R + pres_R - pres_mag%R)/rho_R
                                else
                                    call s_compute_energy(pres_L, alpha_rho_L, alpha_L, vel_L_rms, E_L)
                                    call s_compute_energy(pres_R, alpha_rho_R, alpha_R, vel_R_rms, E_R)
                                    H_L = (E_L + pres_L)/rho_L
                                    H_R = (E_R + pres_R)/rho_R
                                end if

                                ! elastic energy update
                                ! HLL handles hypoelasticity as inline branches like this one - one of three code
                                ! shapes (cf. HLLC inline, and the separate HLLD dual-pass module). See s_riemann_solver.
                                if (hypoelasticity .or. hyperelasticity) then
                                    $:GPU_LOOP(parallelism='[seq]')
                                    do i = 1, eqn_idx%stress%end - eqn_idx%stress%beg + 1
                                        tau_e_L(i) = qL_prim_rsx_vf(${SF('')}$, eqn_idx%stress%beg - 1 + i)
                                        tau_e_R(i) = qR_prim_rsx_vf(${SF(' + 1')}$, eqn_idx%stress%beg - 1 + i)
                                    end do
                                end if

                                if (graded .and. (hypoelasticity .or. hyperelasticity)) then
                                    call s_grade_interface_Ca_inv(xi_field_L, Ca_inv_rs_graded_L)
                                    call s_grade_interface_Ca_inv(xi_field_R, Ca_inv_rs_graded_R)
                                end if

                                if (hypoelasticity) then
                                    damage_L = 0._wp; damage_R = 0._wp
                                    if (cont_damage) then
                                        damage_L = qL_prim_rsx_vf(${SF('')}$, eqn_idx%damage)
                                        damage_R = qR_prim_rsx_vf(${SF(' + 1')}$, eqn_idx%damage)
                                    end if

                                    if (graded) then
                                        call s_compute_hypoelastic_interface_energy(num_fluids, alpha_L, alpha_R, damage_L, &
                                            & damage_R, tau_e_L, tau_e_R, Ca_inv_L, Ca_inv_R, E_L, E_R, Ca_inv_rs_graded_L, &
                                            & Ca_inv_rs_graded_R)
                                    else
                                        call s_compute_hypoelastic_interface_energy(num_fluids, alpha_L, alpha_R, damage_L, &
                                            & damage_R, tau_e_L, tau_e_R, Ca_inv_L, Ca_inv_R, E_L, E_R)
                                    end if
                                end if

                                if (hyperelasticity) then
                                    ! The elastic strain energy was already subtracted from the pressure field in
                                    ! s_hyperelastic_rmt_stress_update, so pres_L/pres_R (hence E_L/E_R above) are
                                    ! already mechanically consistent -- no separate energy correction here.
                                    trB_L = qL_prim_rsx_vf(${SF('')}$, eqn_idx%trB)
                                    trB_R = qR_prim_rsx_vf(${SF(' + 1')}$, eqn_idx%trB)
                                    J_L = qL_prim_rsx_vf(${SF('')}$, eqn_idx%Jdet)
                                    J_R = qR_prim_rsx_vf(${SF(' + 1')}$, eqn_idx%Jdet)
                                    trBinv_L = qL_prim_rsx_vf(${SF('')}$, eqn_idx%trBinv)
                                    trBinv_R = qR_prim_rsx_vf(${SF(' + 1')}$, eqn_idx%trBinv)
                                    ! Direction-aligned (dir_idx(1)) diagonal entries of B and B^-1, for the exact
                                    ! B_nn/B^-1_nn the direct wave speed needs (see f_hyperelastic_signal_speed)
                                    B_nn_L = qL_prim_rsx_vf(${SF('')}$, eqn_idx%Bdiag%beg - 1 + dir_idx(1))
                                    B_nn_R = qR_prim_rsx_vf(${SF(' + 1')}$, eqn_idx%Bdiag%beg - 1 + dir_idx(1))
                                    Binv_nn_L = qL_prim_rsx_vf(${SF('')}$, eqn_idx%Binvdiag%beg - 1 + dir_idx(1))
                                    Binv_nn_R = qR_prim_rsx_vf(${SF(' + 1')}$, eqn_idx%Binvdiag%beg - 1 + dir_idx(1))

                                    Ca_inv_L = 0._wp; Ca_inv_R = 0._wp
                                    Ca_inv_2_L = 0._wp; Ca_inv_2_R = 0._wp
                                    $:GPU_LOOP(parallelism='[seq]')
                                    do i = 1, num_fluids
                                        if (graded) then
                                            Ca_inv_L = Ca_inv_L + alpha_L(i)*Ca_inv_rs_graded_L(i)
                                            Ca_inv_R = Ca_inv_R + alpha_R(i)*Ca_inv_rs_graded_R(i)
                                        else
                                            Ca_inv_L = Ca_inv_L + alpha_L(i)*Ca_invs_rs(i)
                                            Ca_inv_R = Ca_inv_R + alpha_R(i)*Ca_invs_rs(i)
                                        end if
                                        ! Ca_inv_2 mixing is not graded (same as m_hyperelastic.fpp's own Ca_inv_2_local)
                                        Ca_inv_2_L = Ca_inv_2_L + alpha_L(i)*Ca_inv_2s_rs(i)
                                        Ca_inv_2_R = Ca_inv_2_R + alpha_R(i)*Ca_inv_2s_rs(i)
                                    end do
                                end if

                                ! Only the pressure-based wave-speed estimate reads the averaged state, and the Roe
                                ! average costs eight square roots per face.
                                if (wave_speeds == wave_speeds_pressure) then
                                    call s_compute_average_state(rho_L, rho_R, vel_L, vel_R, H_L, H_R, gamma_L, gamma_R, qv_L, &
                                                                 & qv_R, rho_avg, vel_avg_rms, H_avg, gamma_avg, qv_avg)
                                    if (chemistry .and. avg_state == avg_state_roe) then
                                        R_species(1:num_species) = gas_constant/molecular_weights
                                        call get_species_enthalpies_rt(T_L, h_iL)
                                        call get_species_enthalpies_rt(T_R, h_iR)
                                        h_iL(1:num_species) = h_iL(1:num_species)*R_species(1:num_species)*T_L
                                        h_iR(1:num_species) = h_iR(1:num_species)*R_species(1:num_species)*T_R
                                        call s_compute_chemistry_average_state(rho_L, rho_R, T_L, T_R, Ys_L, Ys_R, R_species, &
                                                                               & h_iL, h_iR, Cp_iL, Cp_iR, vel_avg_rms, &
                                                                               & gamma_avg, c_sum_Yi_Phi)
                                    end if
                                end if

                                call s_compute_speed_of_sound(pres_L, rho_L, gamma_L, pi_inf_L, alpha_L, c_L, alpha_rho_L)

                                call s_compute_speed_of_sound(pres_R, rho_R, gamma_R, pi_inf_R, alpha_R, c_R, alpha_rho_R)

                                if (wave_speeds == wave_speeds_pressure) then
                                    call s_compute_speed_of_sound_avg(pres_R, rho_avg, gamma_avg, pi_inf_R, qv_avg, vel_avg_rms, &
                                                                      & H_avg, c_sum_Yi_Phi, alpha_R, c_avg, alpha_rho_R)
                                end if

                                if (mhd) then
                                    call s_compute_fast_magnetosonic_speed(rho_L, c_L, B%L, norm_dir, c_fast%L, H_L)
                                    call s_compute_fast_magnetosonic_speed(rho_R, c_R, B%R, norm_dir, c_fast%R, H_R)
                                end if

                                if (viscous) then
                                    if (chemistry) then
                                        call compute_viscosity_and_inversion(T_L, Ys_L, T_R, Ys_R, Re_L(1), Re_R(1))
                                    end if
                                    $:GPU_LOOP(parallelism='[seq]')
                                    do i = 1, 2
                                        Re_avg_rsx_vf(${SF('')}$, i) = 2._wp/(1._wp/Re_L(i) + 1._wp/Re_R(i))
                                    end do
                                end if

                                ! Longitudinal signal speed per side. Built once and used by both estimates below: the
                                ! pressure-based one used to take the bare acoustic c, which omits the elastic term and
                                ! under-estimates the fastest characteristic of an elastic material.
                                if (hypoelasticity) then
                                    ! Elastic wave speed, Rodriguez et al. JCP (2019)
                                    c_elas_L = f_elastic_signal_speed(c_L, Ca_inv_L, tau_e_L(dir_idx_tau(1)), rho_L)
                                    c_elas_R = f_elastic_signal_speed(c_R, Ca_inv_R, tau_e_R(dir_idx_tau(1)), rho_R)
                                else if (hyperelasticity) then
                                    ! Hyperelastic wave speed from the acoustic tensor (see misc/hyperelastic_acoustic_tensor.py)
                                    c_elas_L = f_hyperelastic_signal_speed(c_L, Ca_inv_L, Ca_inv_2_L, trB_L, B_nn_L, trBinv_L, &
                                                                           & Binv_nn_L, J_L, rho_L)
                                    c_elas_R = f_hyperelastic_signal_speed(c_R, Ca_inv_R, Ca_inv_2_R, trB_R, B_nn_R, trBinv_R, &
                                                                           & Binv_nn_R, J_R, rho_R)
                                else
                                    c_elas_L = c_L
                                    c_elas_R = c_R
                                end if

                                ! Wave speed estimates (wave_speeds=1: direct, wave_speeds=2: pressure-based)
                                if (wave_speeds == wave_speeds_direct) then
                                    if (mhd) then
                                        ! MHD: use fast magnetosonic speed
                                        s_L = min(vel_L(dir_idx(1)) - c_fast%L, vel_R(dir_idx(1)) - c_fast%R)
                                        s_R = max(vel_R(dir_idx(1)) + c_fast%R, vel_L(dir_idx(1)) + c_fast%L)
                                    else
                                        s_L = min(vel_L(dir_idx(1)) - c_elas_L, vel_R(dir_idx(1)) - c_elas_R)
                                        s_R = max(vel_R(dir_idx(1)) + c_elas_R, vel_L(dir_idx(1)) + c_elas_L)
                                    end if

                                    if (hyper_cleaning) then
                                        ! Dedner GLM divergence cleaning, Dedner et al. JCP (2002)
                                        s_L = min(s_L, -hyper_cleaning_speed)
                                        s_R = max(s_R, hyper_cleaning_speed)
                                    end if

                                    s_S = (pres_R - pres_L + rho_L*vel_L(dir_idx(1))*(s_L - vel_L(dir_idx(1))) &
                                           & - rho_R*vel_R(dir_idx(1))*(s_R - vel_R(dir_idx(1))))/(rho_L*(s_L - vel_L(dir_idx(1))) &
                                           & - rho_R*(s_R - vel_R(dir_idx(1))))
                                else if (wave_speeds == wave_speeds_pressure) then
                                    pres_SL = 5.e-1_wp*(pres_L + pres_R + rho_avg*c_avg*(vel_L(dir_idx(1)) - vel_R(dir_idx(1))))

                                    pres_SR = pres_SL

                                    ! Low Mach correction: Thornber et al. JCP (2008)
                                    Ms_L = max(1._wp, &
                                               & sqrt(1._wp + 5.e-1_wp*(f_isentrope_exponent(gamma_L) + 1._wp) &
                                               & /f_isentrope_exponent(gamma_L)*(pres_SL - pres_L)/(pres_L &
                                               & + f_isentrope_pressure(pi_inf_L, gamma_L))))
                                    Ms_R = max(1._wp, &
                                               & sqrt(1._wp + 5.e-1_wp*(f_isentrope_exponent(gamma_R) + 1._wp) &
                                               & /f_isentrope_exponent(gamma_R)*(pres_SR - pres_R)/(pres_R &
                                               & + f_isentrope_pressure(pi_inf_R, gamma_R))))

                                    s_L = vel_L(dir_idx(1)) - c_elas_L*Ms_L
                                    s_R = vel_R(dir_idx(1)) + c_elas_R*Ms_R

                                    s_S = 5.e-1_wp*((vel_L(dir_idx(1)) + vel_R(dir_idx(1))) + (pres_L - pres_R)/(rho_avg*c_avg))
                                end if

                                ! s_M/s_L and s_P/s_R as merges: they are 0/0 at a sonic face (s_L or s_R = 0, reached in single
                                ! precision)
                                s_M = min(0._wp, s_L); s_P = max(0._wp, s_R)

                                xi_M = (5.e-1_wp + sign(5.e-1_wp, s_L)) + (5.e-1_wp - sign(5.e-1_wp, &
                                        & s_L))*(5.e-1_wp + sign(5.e-1_wp, s_R))
                                xi_P = (5.e-1_wp - sign(5.e-1_wp, s_R)) + (5.e-1_wp - sign(5.e-1_wp, &
                                        & s_L))*(5.e-1_wp + sign(5.e-1_wp, s_R))

                                ! HLL intercell flux: F* = (s_R*F_L - s_L*F_R + s_L*s_R*(U_R - U_L)) / (s_R - s_L) Low Mach
                                ! correction
                                pcorr = f_low_Mach_pcorr_hll(vel_L_rms, vel_R_rms, c_L, c_R, rho_L, rho_R, s_M, s_P)

                                ! ptilde is the Euler-Euler bubble pressure correction. m_bubbles_EE.fpp computes it into ptil
                                ! and states there that it is a diagnostic which never feeds back into the solution, and
                                ! nothing in the repository ever assigns these two locals -- so the bubbles_euler momentum and
                                ! energy fluxes below were reading uninitialized stack. Zero is what that documented design
                                ! asks for, and it makes the flux deterministic.
                                ptilde_L = 0._wp; ptilde_R = 0._wp

                                ! Mass
                                if (.not. relativity) then
                                    $:GPU_LOOP(parallelism='[seq]')
                                    do i = 1, eqn_idx%cont%end
                                        flux_rsx_vf(${SF('')}$, &
                                                    & i) = (s_M*alpha_rho_R(i)*vel_R(norm_dir) - s_P*alpha_rho_L(i) &
                                                    & *vel_L(norm_dir) + s_M*s_P*(alpha_rho_L(i) - alpha_rho_R(i)))/(s_M - s_P)
                                    end do
                                else if (relativity) then
                                    $:GPU_LOOP(parallelism='[seq]')
                                    do i = 1, eqn_idx%cont%end
                                        flux_rsx_vf(${SF('')}$, &
                                                    & i) = (s_M*Ga%R*alpha_rho_R(i)*vel_R(norm_dir) - s_P*Ga%L*alpha_rho_L(i) &
                                                    & *vel_L(norm_dir) + s_M*s_P*(Ga%L*alpha_rho_L(i) - Ga%R*alpha_rho_R(i))) &
                                                    & /(s_M - s_P)
                                    end do
                                end if

                                ! Momentum
                                if (mhd .and. (.not. relativity)) then
                                    $:GPU_LOOP(parallelism='[seq]')
                                    do i = 1, 3
                                        ! Flux of rho*v_i in the ${XYZ}$ direction = rho * v_i * v_${XYZ}$ - B_i * B_${XYZ}$ +
                                        ! delta_(${XYZ}$,i) * p_tot
                                        flux_rsx_vf(${SF('')}$, &
                                                    & eqn_idx%cont%end + i) = (s_M*(rho_R*vel_R(i)*vel_R(norm_dir) - B%R(i) &
                                                    & *B%R(norm_dir) + dir_flg(i)*(pres_R + pres_mag%R)) - s_P*(rho_L*vel_L(i) &
                                                    & *vel_L(norm_dir) - B%L(i)*B%L(norm_dir) + dir_flg(i)*(pres_L + pres_mag%L)) &
                                                    & + s_M*s_P*(rho_L*vel_L(i) - rho_R*vel_R(i)))/(s_M - s_P)
                                    end do
                                else if (mhd .and. relativity) then
                                    $:GPU_LOOP(parallelism='[seq]')
                                    do i = 1, 3
                                        ! Flux of m_i in the ${XYZ}$ direction = m_i * v_${XYZ}$ - b_i/Gamma * B_${XYZ}$ +
                                        ! delta_(${XYZ}$,i) * p_tot
                                        flux_rsx_vf(${SF('')}$, &
                                                    & eqn_idx%cont%end + i) = (s_M*(cm%R(i)*vel_R(norm_dir) - b4%R(i) &
                                                    & /Ga%R*B%R(norm_dir) + dir_flg(i)*(pres_R + pres_mag%R)) - s_P*(cm%L(i) &
                                                    & *vel_L(norm_dir) - b4%L(i)/Ga%L*B%L(norm_dir) + dir_flg(i)*(pres_L &
                                                    & + pres_mag%L)) + s_M*s_P*(cm%L(i) - cm%R(i)))/(s_M - s_P)
                                    end do
                                else if (bubbles_euler) then
                                    $:GPU_LOOP(parallelism='[seq]')
                                    do i = 1, num_vels
                                        flux_rsx_vf(${SF('')}$, &
                                                    & eqn_idx%cont%end + dir_idx(i)) = (s_M*(rho_R*vel_R(dir_idx(1)) &
                                                    & *vel_R(dir_idx(i)) + dir_flg(dir_idx(i))*(pres_R - ptilde_R)) &
                                                    & - s_P*(rho_L*vel_L(dir_idx(1))*vel_L(dir_idx(i)) + dir_flg(dir_idx(i)) &
                                                    & *(pres_L - ptilde_L)) + s_M*s_P*(rho_L*vel_L(dir_idx(i)) &
                                                    & - rho_R*vel_R(dir_idx(i))))/(s_M - s_P) + merge(1._wp, 0._wp, &
                                                    & s_L < 0._wp)*merge(1._wp, 0._wp, &
                                                    & s_R > 0._wp)*pcorr*(vel_R(dir_idx(i)) - vel_L(dir_idx(i)))
                                    end do
                                else if (hypoelasticity .or. hyperelasticity) then
                                    ! Same momentum-flux form for both: the stress enters identically regardless of
                                    ! whether it came from a rate law (hypoelasticity) or an algebraic function of the
                                    ! deformation gradient (hyperelasticity).
                                    $:GPU_LOOP(parallelism='[seq]')
                                    do i = 1, num_vels
                                        flux_rsx_vf(${SF('')}$, &
                                                    & eqn_idx%cont%end + dir_idx(i)) = (s_M*(rho_R*vel_R(dir_idx(1)) &
                                                    & *vel_R(dir_idx(i)) + dir_flg(dir_idx(i))*pres_R - tau_e_R(dir_idx_tau(i))) &
                                                    & - s_P*(rho_L*vel_L(dir_idx(1))*vel_L(dir_idx(i)) + dir_flg(dir_idx(i)) &
                                                    & *pres_L - tau_e_L(dir_idx_tau(i))) + s_M*s_P*(rho_L*vel_L(dir_idx(i)) &
                                                    & - rho_R*vel_R(dir_idx(i))))/(s_M - s_P)
                                    end do
                                else
                                    $:GPU_LOOP(parallelism='[seq]')
                                    do i = 1, num_vels
                                        flux_rsx_vf(${SF('')}$, &
                                                    & eqn_idx%cont%end + dir_idx(i)) = (s_M*(rho_R*vel_R(dir_idx(1)) &
                                                    & *vel_R(dir_idx(i)) + dir_flg(dir_idx(i))*pres_R) &
                                                    & - s_P*(rho_L*vel_L(dir_idx(1))*vel_L(dir_idx(i)) + dir_flg(dir_idx(i)) &
                                                    & *pres_L) + s_M*s_P*(rho_L*vel_L(dir_idx(i)) - rho_R*vel_R(dir_idx(i)))) &
                                                    & /(s_M - s_P) + merge(1._wp, 0._wp, s_L < 0._wp)*merge(1._wp, 0._wp, &
                                                    & s_R > 0._wp)*pcorr*(vel_R(dir_idx(i)) - vel_L(dir_idx(i)))
                                    end do
                                end if

                                ! Energy
                                if (mhd .and. (.not. relativity)) then
                                    ! energy flux = (E + p + p_mag) * v_${XYZ}$ - B_${XYZ}$ * (v_x*B_x + v_y*B_y + v_z*B_z)
                                    #:if not MFC_CASE_OPTIMIZATION or num_vels > 2
                                        flux_rsx_vf(${SF('')}$, &
                                                    & eqn_idx%E) = (s_M*(vel_R(norm_dir)*(E_R + pres_R + pres_mag%R) &
                                                    & - B%R(norm_dir)*(vel_R(1)*B%R(1) + vel_R(2)*B%R(2) + vel_R(3)*B%R(3))) &
                                                    & - s_P*(vel_L(norm_dir)*(E_L + pres_L + pres_mag%L) - B%L(norm_dir)*(vel_L(1) &
                                                    & *B%L(1) + vel_L(2)*B%L(2) + vel_L(3)*B%L(3))) + s_M*s_P*(E_L - E_R))/(s_M &
                                                    & - s_P)
                                    #:endif
                                else if (mhd .and. relativity) then
                                    ! energy flux = m_${XYZ}$ - mass flux Hard-coded for single-component for now
                                    flux_rsx_vf(${SF('')}$, &
                                                & eqn_idx%E) = (s_M*(cm%R(norm_dir) - Ga%R*alpha_rho_R(1)*vel_R(norm_dir)) &
                                                & - s_P*(cm%L(norm_dir) - Ga%L*alpha_rho_L(1)*vel_L(norm_dir)) + s_M*s_P*(E_L &
                                                & - E_R))/(s_M - s_P)
                                else if (bubbles_euler) then
                                    flux_rsx_vf(${SF('')}$, &
                                                & eqn_idx%E) = (s_M*vel_R(dir_idx(1))*(E_R + pres_R - ptilde_R) &
                                                & - s_P*vel_L(dir_idx(1))*(E_L + pres_L - ptilde_L) + s_M*s_P*(E_L - E_R))/(s_M &
                                                & - s_P) + merge(1._wp, 0._wp, s_L < 0._wp)*merge(1._wp, 0._wp, &
                                                & s_R > 0._wp)*pcorr*(vel_R_rms - vel_L_rms)/2._wp
                                else if (hypoelasticity .or. hyperelasticity) then
                                    flux_tau_L = 0._wp; flux_tau_R = 0._wp
                                    $:GPU_LOOP(parallelism='[seq]')
                                    do i = 1, num_dims
                                        flux_tau_L = flux_tau_L + tau_e_L(dir_idx_tau(i))*vel_L(dir_idx(i))
                                        flux_tau_R = flux_tau_R + tau_e_R(dir_idx_tau(i))*vel_R(dir_idx(i))
                                    end do
                                    flux_rsx_vf(${SF('')}$, &
                                                & eqn_idx%E) = (s_M*(vel_R(dir_idx(1))*(E_R + pres_R) - flux_tau_R) &
                                                & - s_P*(vel_L(dir_idx(1))*(E_L + pres_L) - flux_tau_L) + s_M*s_P*(E_L - E_R)) &
                                                & /(s_M - s_P)
                                else
                                    flux_rsx_vf(${SF('')}$, &
                                                & eqn_idx%E) = (s_M*vel_R(dir_idx(1))*(E_R + pres_R) - s_P*vel_L(dir_idx(1))*(E_L &
                                                & + pres_L) + s_M*s_P*(E_L - E_R))/(s_M - s_P) + merge(1._wp, 0._wp, &
                                                & s_L < 0._wp)*merge(1._wp, 0._wp, s_R > 0._wp)*pcorr*(vel_R_rms - vel_L_rms)/2._wp
                                end if

                                ! Elastic Stresses. hyperelasticity does not need a flux here: its stress is slaved
                                ! algebraically to the current reference map (s_hyperelastic_rmt_stress_update
                                ! overwrites q_cons_vf(stress) from the deformation gradient at the start of every RHS
                                ! call), so whatever this flux's divergence would integrate into it is discarded
                                ! before it is ever read again. Only xi itself (below) needs to be advected.
                                if (hypoelasticity) then
                                    do i = 1, eqn_idx%stress%end - eqn_idx%stress%beg + 1  ! TODO: this indexing may be slow
                                        flux_rsx_vf(${SF('')}$, &
                                                    & eqn_idx%stress%beg - 1 + i) = (s_M*(rho_R*vel_R(dir_idx(1))*tau_e_R(i)) &
                                                    & - s_P*(rho_L*vel_L(dir_idx(1))*tau_e_L(i)) + s_M*s_P*(rho_L*tau_e_L(i) &
                                                    & - rho_R*tau_e_R(i)))/(s_M - s_P)
                                    end do
                                end if

                                ! Reference map: \rho \xi advected with the flow
                                if (rmt) then
                                    $:GPU_LOOP(parallelism='[seq]')
                                    do i = 1, num_dims
                                        flux_rsx_vf(${SF('')}$, &
                                                    & eqn_idx%xi%beg - 1 + i) = (s_M*(rho_R*vel_R(dir_idx(1))*xi_field_R(i)) &
                                                    & - s_P*(rho_L*vel_L(dir_idx(1))*xi_field_L(i)) + s_M*s_P*(rho_L*xi_field_L(i) &
                                                    & - rho_R*xi_field_R(i)))/(s_M - s_P)
                                    end do
                                end if

                                ! Latent-heat reservoir flux: U_Lambda = alpha_l*rho_l*Lambda, so it advects exactly like
                                ! a partial density. The reacting liquid is fluid 1 (lp in m_phase_change.fpp), so its
                                ! partial density alpha_rho(1) is the scaling -- unlike damage below, which sums over every
                                ! damageable solid.
                                if (eqn_idx%lambda > 0) then
                                    lambda_L = qL_prim_rsx_vf(${SF('')}$, eqn_idx%lambda)
                                    lambda_R = qR_prim_rsx_vf(${SF(' + 1')}$, eqn_idx%lambda)
                                    flux_rsx_vf(${SF('')}$, &
                                                & eqn_idx%lambda) = (s_M*(alpha_rho_R(1)*vel_R(dir_idx(1))*lambda_R) &
                                                & - s_P*(alpha_rho_L(1)*vel_L(dir_idx(1))*lambda_L) + s_M*s_P*(alpha_rho_L(1) &
                                                & *lambda_L - alpha_rho_R(1)*lambda_R))/(s_M - s_P)
                                end if

                                ! Damage flux: U_D = m_s*D (damageable-solid partial mass)
                                if (cont_damage) then
                                    solid_partial_density_L = 0._wp; solid_partial_density_R = 0._wp
                                    $:GPU_LOOP(parallelism='[seq]')
                                    do i = 1, num_fluids
                                        if (Ca_invs_rs(i) > verysmall) then
                                            solid_partial_density_L = solid_partial_density_L + alpha_rho_L(i)
                                            solid_partial_density_R = solid_partial_density_R + alpha_rho_R(i)
                                        end if
                                    end do
                                    flux_rsx_vf(${SF('')}$, &
                                                & eqn_idx%damage) = (s_M*(solid_partial_density_R*vel_R(dir_idx(1))*damage_R) &
                                                & - s_P*(solid_partial_density_L*vel_L(dir_idx(1))*damage_L) &
                                                & + s_M*s_P*(solid_partial_density_L*damage_L - solid_partial_density_R*damage_R)) &
                                                & /(s_M - s_P)
                                end if

                                ! Export interface velocity for NC RHS and viscous work
                                if (need_nc_vel .or. viscous) then
                                    $:GPU_LOOP(parallelism='[seq]')
                                    do i = 1, num_dims
                                        if (0._wp <= s_L) then
                                            vel_interface = vel_L(dir_idx(i))
                                        else if (s_R <= 0._wp) then
                                            vel_interface = vel_R(dir_idx(i))
                                        else
                                            vel_interface = (s_R*vel_L(dir_idx(i)) - s_L*vel_R(dir_idx(i)))/(s_R - s_L)
                                        end if
                                        if (need_nc_vel) nc_iface_vel_rsx_vf(${SF('')}$, dir_idx(i)) = vel_interface
                                        if (viscous) vel_src_rsx_vf(${SF('')}$, dir_idx(i)) = vel_interface
                                    end do
                                end if

                                if (.not. hll_u_interface) then  ! HLL Method 1: per-fluid alpha interface flux
                                    ! Branchless: s_M/s_P fold the upwinding, so signs of s_L/s_R need no
                                    ! per-thread branches (which diverge across GPU warps)
                                    $:GPU_LOOP(parallelism='[seq]')
                                    do i = eqn_idx%adv%beg, eqn_idx%adv%end
                                        flux_rsx_vf(${SF('')}$, i) = (qL_prim_rsx_vf(${SF('')}$, &
                                                    & i) - qR_prim_rsx_vf(${SF(' + 1')}$, i))*s_M*s_P/(s_M - s_P)
                                        flux_src_rsx_vf(${SF('')}$, i) = (s_M*qR_prim_rsx_vf(${SF(' + 1')}$, &
                                                        & i) - s_P*qL_prim_rsx_vf(${SF('')}$, i))/(s_M - s_P)
                                    end do
                                else  ! HLL Method 2: shared velocity interface flux
                                    $:GPU_LOOP(parallelism='[seq]')
                                    do i = eqn_idx%adv%beg, eqn_idx%adv%end
                                        if (0._wp <= s_L) then
                                            flux_rsx_vf(${SF('')}$, i) = qL_prim_rsx_vf(${SF('')}$, i)*vel_L(dir_idx(1))
                                        else if (s_R <= 0._wp) then
                                            flux_rsx_vf(${SF('')}$, i) = qR_prim_rsx_vf(${SF(' + 1')}$, i)*vel_R(dir_idx(1))
                                        else
                                            flux_rsx_vf(${SF('')}$, i) = (s_R*qL_prim_rsx_vf(${SF('')}$, &
                                                        & i)*vel_L(dir_idx(1)) - s_L*qR_prim_rsx_vf(${SF(' + 1')}$, &
                                                        & i)*vel_R(dir_idx(1)) + s_L*s_R*(qR_prim_rsx_vf(${SF(' + 1')}$, &
                                                        & i) - qL_prim_rsx_vf(${SF('')}$, i)))/(s_R - s_L)
                                        end if
                                    end do
                                    if (0._wp <= s_L) then
                                        flux_src_rsx_vf(${SF('')}$, eqn_idx%adv%beg) = vel_L(dir_idx(1))
                                    else if (s_R <= 0._wp) then
                                        flux_src_rsx_vf(${SF('')}$, eqn_idx%adv%beg) = vel_R(dir_idx(1))
                                    else
                                        flux_src_rsx_vf(${SF('')}$, &
                                                        & eqn_idx%adv%beg) = (s_R*vel_L(dir_idx(1)) - s_L*vel_R(dir_idx(1)))/(s_R &
                                                        & - s_L)
                                    end if
                                end if

                                if (bubbles_euler) then
                                    ! From HLLC: Kills mass transport @ bubble gas density
                                    if (num_fluids > 1) then
                                        flux_rsx_vf(${SF('')}$, eqn_idx%cont%end) = 0._wp
                                    end if
                                end if

                                if (chemistry) then
                                    $:GPU_LOOP(parallelism='[seq]')
                                    do i = eqn_idx%species%beg, eqn_idx%species%end
                                        Y_L = qL_prim_rsx_vf(${SF('')}$, i)
                                        Y_R = qR_prim_rsx_vf(${SF(' + 1')}$, i)

                                        flux_rsx_vf(${SF('')}$, &
                                                    & i) = (s_M*Y_R*rho_R*vel_R(dir_idx(1)) - s_P*Y_L*rho_L*vel_L(dir_idx(1)) &
                                                    & + s_M*s_P*(Y_L*rho_L - Y_R*rho_R))/(s_M - s_P)
                                        flux_src_rsx_vf(${SF('')}$, i) = 0._wp
                                    end do
                                end if

                                ! MHD: magnetic flux and Maxwell stress contributions
                                if (mhd) then
                                    if (n == 0) then  ! 1D: d/dx flux only & Bx = Bx0 = const.
                                        ! B_y flux = v_x * B_y - v_y * Bx0 B_z flux = v_x * B_z - v_z * Bx0
                                        $:GPU_LOOP(parallelism='[seq]')
                                        do i = 0, 1
                                            flux_rsx_vf(j, k, l, &
                                                        & eqn_idx%B%beg + i) = (s_M*(vel_R(1)*B%R(2 + i) - vel_R(2 + i)*Bx0) &
                                                        & - s_P*(vel_L(1)*B%L(2 + i) - vel_L(2 + i)*Bx0) + s_M*s_P*(B%L(2 + i) &
                                                        & - B%R(2 + i)))/(s_M - s_P)
                                        end do
                                    else  ! 2D/3D: Bx, By, Bz /= const. but zero flux component in the same direction
                                        ! B_x d/d${XYZ}$ flux = (1 - delta(x,${XYZ}$)) * (v_${XYZ}$ * B_x - v_x * B_${XYZ}$) B_y
                                        ! d/d${XYZ}$ flux = (1 - delta(y,${XYZ}$)) * (v_${XYZ}$ * B_y - v_y * B_${XYZ}$) B_z
                                        ! d/d${XYZ}$
                                        ! flux = (1 - delta(z,${XYZ}$)) * (v_${XYZ}$ * B_z - v_z * B_${XYZ}$)
                                        $:GPU_LOOP(parallelism='[seq]')
                                        do i = 0, 2
                                            flux_rsx_vf(${SF('')}$, &
                                                        & eqn_idx%B%beg + i) = (s_M*(vel_R(dir_idx(1))*B%R(i + 1) - vel_R(i + 1) &
                                                        & *B%R(norm_dir)) - s_P*(vel_L(dir_idx(1))*B%L(i + 1) - vel_L(i + 1) &
                                                        & *B%L(norm_dir)) + s_M*s_P*(B%L(i + 1) - B%R(i + 1)))/(s_M - s_P)
                                        end do

                                        if (hyper_cleaning) then
                                            ! propagate magnetic field divergence as a wave
                                            flux_rsx_vf(${SF('')}$, eqn_idx%B%beg + norm_dir - 1) = flux_rsx_vf(${SF('')}$, &
                                                        & eqn_idx%B%beg + norm_dir - 1) + (s_M*qR_prim_rsx_vf(${SF(' + 1')}$, &
                                                        & eqn_idx%psi) - s_P*qL_prim_rsx_vf(${SF('')}$, eqn_idx%psi))/(s_M - s_P)

                                            flux_rsx_vf(${SF('')}$, &
                                                        & eqn_idx%psi) = (hyper_cleaning_speed**2*(s_M*B%R(norm_dir) &
                                                        & - s_P*B%L(norm_dir)) + s_M*s_P*(qL_prim_rsx_vf(${SF('')}$, &
                                                        & eqn_idx%psi) - qR_prim_rsx_vf(${SF(' + 1')}$, eqn_idx%psi)))/(s_M - s_P)
                                        else
                                            ! Without hyperbolic cleaning, make sure flux of B_normal is identically zero
                                            flux_rsx_vf(${SF('')}$, eqn_idx%B%beg + norm_dir - 1) = 0._wp
                                        end if
                                    end if
                                    flux_src_rsx_vf(${SF('')}$, eqn_idx%adv%beg) = 0._wp
                                end if

                                #:if (NORM_DIR == 2)
                                    if (cyl_coord) then
                                        ! Substituting the advective flux into the inviscid geometrical source flux
                                        $:GPU_LOOP(parallelism='[seq]')
                                        do i = 1, eqn_idx%E
                                            flux_gsrc_rsx_vf(${SF('')}$, i) = flux_rsx_vf(${SF('')}$, i)
                                        end do
                                        ! Recalculating the radial momentum geometric source flux
                                        flux_gsrc_rsx_vf(${SF('')}$, eqn_idx%cont%end + 2) = flux_rsx_vf(${SF('')}$, &
                                                         & eqn_idx%cont%end + 2) - (s_M*pres_R - s_P*pres_L)/(s_M - s_P)
                                        ! Geometrical source of the void fraction(s) is zero
                                        $:GPU_LOOP(parallelism='[seq]')
                                        do i = eqn_idx%adv%beg, eqn_idx%adv%end
                                            if (.not. hll_u_interface) then
                                                flux_gsrc_rsx_vf(${SF('')}$, i) = flux_rsx_vf(${SF('')}$, i)
                                            else
                                                flux_gsrc_rsx_vf(${SF('')}$, i) = 0._wp
                                            end if
                                        end do

                                        ! The reservoir advects conservatively, so its geometric source is the
                                        ! advective flux. Kept out of the hypoelasticity block below, where damage's
                                        ! equivalent lives: damage requires hypoelasticity and the reservoir does not,
                                        ! so sharing that guard would leave the reservoir's geometric source unset for
                                        ! an axisymmetric case without an elastic model.
                                        if (eqn_idx%lambda > 0) then
                                            flux_gsrc_rsx_vf(${SF('')}$, eqn_idx%lambda) = flux_rsx_vf(${SF('')}$, eqn_idx%lambda)
                                        end if

                                        ! Reference map: rho*xi advects conservatively, exactly as the partial densities
                                        ! above do, so its geometric source is its advective flux. Outside any elasticity
                                        ! guard on purpose -- rmt is reachable with graded and hypoelasticity in an
                                        ! axisymmetric case, and sharing such a guard would leave this unset there, which
                                        ! is the mistake the reservoir's entry beside it was written to avoid.
                                        if (rmt) then
                                            $:GPU_LOOP(parallelism='[seq]')
                                            do i = eqn_idx%xi%beg, eqn_idx%xi%end
                                                flux_gsrc_rsx_vf(${SF('')}$, i) = flux_rsx_vf(${SF('')}$, i)
                                            end do
                                        end if
                                    end if

                                    if (cyl_coord .and. hypoelasticity) then
                                        ! += tau_sigmasigma using HLL
                                        flux_gsrc_rsx_vf(${SF('')}$, eqn_idx%cont%end + 2) = flux_gsrc_rsx_vf(${SF('')}$, &
                                                         & eqn_idx%cont%end + 2) + (s_M*tau_e_R(4) - s_P*tau_e_L(4))/(s_M - s_P)

                                        $:GPU_LOOP(parallelism='[seq]')
                                        do i = eqn_idx%stress%beg, eqn_idx%stress%end
                                            flux_gsrc_rsx_vf(${SF('')}$, i) = flux_rsx_vf(${SF('')}$, i)
                                        end do

                                        ! Damage advects conservatively, so its geometric source is the advective flux
                                        if (cont_damage) then
                                            flux_gsrc_rsx_vf(${SF('')}$, eqn_idx%damage) = flux_rsx_vf(${SF('')}$, eqn_idx%damage)
                                        end if
                                    end if
                                #:endif
                                #:if (NORM_DIR == 3)
                                    if (grid_geometry == 3) then
                                        $:GPU_LOOP(parallelism='[seq]')
                                        do i = 1, sys_size
                                            flux_gsrc_rsx_vf(${SF('')}$, i) = 0._wp
                                        end do
                                        flux_gsrc_rsx_vf(${SF('')}$, eqn_idx%mom%beg + 1) = -flux_rsx_vf(${SF('')}$, &
                                                         & eqn_idx%mom%end) + (s_M*pres_R - s_P*pres_L)/(s_M - s_P)
                                        flux_gsrc_rsx_vf(${SF('')}$, eqn_idx%mom%end) = flux_rsx_vf(${SF('')}$, eqn_idx%mom%beg + 1)
                                    end if
                                #:endif
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()
                end if
            #:endfor

            if (viscous) then
                if (weno_Re_flux) then
                    call s_compute_viscous_source_flux(qL_prim_vf(eqn_idx%mom%beg:eqn_idx%mom%end), &
                                                       & dqL_prim_dx_vf(eqn_idx%mom%beg:eqn_idx%mom%end), &
                                                       & dqL_prim_dy_vf(eqn_idx%mom%beg:eqn_idx%mom%end), &
                                                       & dqL_prim_dz_vf(eqn_idx%mom%beg:eqn_idx%mom%end), &
                                                       & qR_prim_vf(eqn_idx%mom%beg:eqn_idx%mom%end), &
                                                       & dqR_prim_dx_vf(eqn_idx%mom%beg:eqn_idx%mom%end), &
                                                       & dqR_prim_dy_vf(eqn_idx%mom%beg:eqn_idx%mom%end), &
                                                       & dqR_prim_dz_vf(eqn_idx%mom%beg:eqn_idx%mom%end), q_prim_vf, norm_dir)
                else
                    call s_compute_viscous_source_flux(q_prim_vf(eqn_idx%mom%beg:eqn_idx%mom%end), &
                                                       & dqL_prim_dx_vf(eqn_idx%mom%beg:eqn_idx%mom%end), &
                                                       & dqL_prim_dy_vf(eqn_idx%mom%beg:eqn_idx%mom%end), &
                                                       & dqL_prim_dz_vf(eqn_idx%mom%beg:eqn_idx%mom%end), &
                                                       & q_prim_vf(eqn_idx%mom%beg:eqn_idx%mom%end), &
                                                       & dqR_prim_dx_vf(eqn_idx%mom%beg:eqn_idx%mom%end), &
                                                       & dqR_prim_dy_vf(eqn_idx%mom%beg:eqn_idx%mom%end), &
                                                       & dqR_prim_dz_vf(eqn_idx%mom%beg:eqn_idx%mom%end), q_prim_vf, norm_dir)
                end if
            end if
        #:endif

    end subroutine s_hll_riemann_solver

end module m_riemann_solver_hll
