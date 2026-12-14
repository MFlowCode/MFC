!>
!! @file
!! @brief Contains module m_riemann_solver_hllc

!> @brief HLLC Riemann solver with contact restoration, Toro et al. Shock Waves (1994)
#:include 'case.fpp'
#! AMD OpenMP: assume allocatables present (see OMP_DEFAULT_STR); name a conditional array only under its condition.
#:set MFC_OMP_PRESENT_ALLOCATABLE = True
#:include 'macros.fpp'

#! Tangential interface velocity of the viscous work: the central average. The contact-upwinded state switches on sign(s_S), which
#! is round-off at a no-slip wall face, where the two sides differ by order one across the ghost mirror (#2453).
#:def VISC_TAN_VEL_SRC()
    $:GPU_LOOP(parallelism='[seq]')
    do i = 2, num_dims
        vel_src_rs_vf(${SF('')}$, dir_idx(i)) = 5.e-1_wp*(vel_L(dir_idx(i)) + vel_R(dir_idx(i)))
    end do
#:enddef

module m_riemann_solver_hllc

    use m_derived_types
    use m_global_parameters
    use m_variables_conversion
    use m_eos
    use m_bubbles
    use m_constants, only: model_eqns_5eq, model_eqns_6eq, avg_state_roe, avg_state_arithmetic, wave_speeds_direct, &
        & wave_speeds_pressure
    use m_bubbles_EE
    use m_surface_tension
    use m_chemistry
    use m_thermochem, only: gas_constant, get_mixture_molecular_weight, get_species_enthalpies_rt, molecular_weights
    use m_thermochem_state, only: get_mixture_caloric_state
    use m_riemann_state
    use m_ibm, only: ib_markers, ib_markers_fine, ibw_fine, ib_wall_src, ib_wall_theta, ibw_e, ibw_u, ibw_a, ibw_m, ibw_v, ibw_f, &
        & inj_alpha_trace

    implicit none

contains

    !> HLLC Riemann solver with contact restoration, Toro et al. Shock Waves (1994)
    subroutine s_hllc_riemann_solver(qL_prim_rs_vf, dqL_prim_dx_vf, dqL_prim_dy_vf, dqL_prim_dz_vf, qL_prim_vf, qR_prim_rs_vf, &
                                     & dqR_prim_dx_vf, dqR_prim_dy_vf, dqR_prim_dz_vf, qR_prim_vf, q_prim_vf, norm_dir, ix, iy, iz)

        real(wp), dimension(idwbuff(1)%beg:,idwbuff(2)%beg:,idwbuff(3)%beg:,1:), intent(inout) :: qL_prim_rs_vf, qR_prim_rs_vf
        type(scalar_field), dimension(sys_size), intent(in) :: q_prim_vf
        type(scalar_field), allocatable, dimension(:), intent(inout) :: qL_prim_vf, qR_prim_vf
        type(scalar_field), allocatable, dimension(:), intent(inout) :: dqL_prim_dx_vf, dqR_prim_dx_vf, dqL_prim_dy_vf, &
             & dqR_prim_dy_vf, dqL_prim_dz_vf, dqR_prim_dz_vf

        ! Intercell fluxes
        integer, intent(in)               :: norm_dir
        type(int_bounds_info), intent(in) :: ix, iy, iz

        ! Compiled only when case optimization selects this solver

        #:if not MFC_CASE_OPTIMIZATION or riemann_solver in (-1, 2)
            #:if not MFC_CASE_OPTIMIZATION and FIXED_BOUNDS
                real(wp), dimension(amd_num_fluids_max) :: alpha_rho_L, alpha_rho_R
                real(wp), dimension(amd_num_fluids_max) :: alpha_L, alpha_R
                real(wp), dimension(amd_num_fluids_max) :: alpha_lim_L, alpha_lim_R
                real(wp), dimension(num_dims_max)       :: vel_L, vel_R
            #:else
                real(wp), dimension(num_fluids) :: alpha_rho_L, alpha_rho_R
                real(wp), dimension(num_fluids) :: alpha_L, alpha_R
                !> Post-limiter volume fractions (alpha_L/R retain the pre-limiter loads used downstream)
                real(wp), dimension(num_fluids) :: alpha_lim_L, alpha_lim_R
                real(wp), dimension(num_dims)   :: vel_L, vel_R
            #:endif

            real(wp)                             :: rho_L, rho_R
            real(wp)                             :: pres_L, pres_R
            real(wp)                             :: E_L, E_R
            real(wp)                             :: H_L, H_R
            real(wp), dimension(${NUM_SPECIES}$) :: Ys_L, Ys_R, Xs_L, Xs_R, Gamma_iL, Gamma_iR, Cp_iL, Cp_iR, R_species, h_iL, h_iR
            real(wp)                             :: c_sum_Yi_Phi
            real(wp)                             :: T_L, T_R
            real(wp)                             :: MW_L, MW_R
            real(wp)                             :: R_gas_L, R_gas_R
            real(wp)                             :: Cp_L, Cp_R
            real(wp)                             :: Cv_L, Cv_R
            real(wp)                             :: Gamm_L, Gamm_R
            real(wp)                             :: Y_L, Y_R
            real(wp)                             :: gamma_L, gamma_R
            real(wp)                             :: pi_inf_L, pi_inf_R
            real(wp)                             :: qv_L, qv_R
            real(wp)                             :: c_L, c_R
            real(wp), dimension(2)               :: Re_L, Re_R
            real(wp)                             :: rho_avg
            real(wp)                             :: H_avg
            real(wp)                             :: gamma_avg
            real(wp)                             :: qv_avg
            real(wp)                             :: c_avg
            real(wp)                             :: s_L, s_R, s_M, s_P, s_S
            real(wp)                             :: xi_L, xi_R        !< Left and right wave speeds functions
            real(wp)                             :: xi_L_m1, xi_R_m1  !< xi_L/R - 1, computed without cancellation
            real(wp)                             :: xi_M, xi_P
            real(wp)                             :: xi_MP, xi_PP
            #:if not MFC_CASE_OPTIMIZATION and FIXED_BOUNDS
                real(wp), dimension(amd_nb_max) :: R0_L, R0_R
                real(wp), dimension(amd_nb_max) :: V0_L, V0_R
                real(wp), dimension(amd_nb_max) :: P0_L, P0_R
                real(wp), dimension(amd_nb_max) :: pbw_L, pbw_R
            #:else
                real(wp), dimension(nb) :: R0_L, R0_R
                real(wp), dimension(nb) :: V0_L, V0_R
                real(wp), dimension(nb) :: P0_L, P0_R
                real(wp), dimension(nb) :: pbw_L, pbw_R
            #:endif

            real(wp)               :: alpha_L_sum, alpha_R_sum, nbub_L, nbub_R
            real(wp)               :: ptilde_L, ptilde_R
            real(wp)               :: PbwR3Lbar, PbwR3Rbar
            real(wp)               :: R3Lbar, R3Rbar
            real(wp)               :: R3V2Lbar, R3V2Rbar
            real(wp), dimension(6) :: tau_e_L, tau_e_R
            real(wp)               :: G_L, G_R
            real(wp)               :: damage_L, damage_R
            real(wp)               :: solid_partial_density_L, solid_partial_density_R
            real(wp)               :: vel_L_rms, vel_R_rms, vel_avg_rms
            real(wp)               :: rho_Star, E_Star, p_Star, p_K_Star, vel_K_star
            real(wp)               :: alpha_K_star, alpha_rho_K_star, p_isen_L, p_isen_R, e_K_star
            real(wp)               :: pres_SL, pres_SR, Ms_L, Ms_R
            real(wp)               :: pcorr       !< low Mach number correction
            logical                :: ib_fw       !< ib_flux_wall: a face between a fluid cell and a body's cell
            integer                :: fw_o        !< its body cell's offset from the face's left cell (0 or 1)
            real(wp)               :: fw_a, fw_m  !< signed share of the wall rates, their mass flux
            !> without chemistry: signed normal velocity of an injection face; a fluid's volume fraction in it
            real(wp) :: fw_v, fw_al
            integer  :: fw_f                !< without chemistry: the injected fluid (0 = impermeable)
            real(wp) :: csf_dp_L, csf_dp_R  !< face capillary pressure sigma*kappa_f*c (surface_tension_model = 2)
            integer  :: i, j, k, l, q       !< Generic loop iterators

            ! HLLC star-state helpers
            ! Constant upper bound: sys_size is a runtime value even under case optimization (a per-thread heap array)
            real(wp) :: U_L(${AMD_SYS_SIZE_MAX}$), U_R(${AMD_SYS_SIZE_MAX}$)
            real(wp) :: F_L(${AMD_SYS_SIZE_MAX}$), F_R(${AMD_SYS_SIZE_MAX}$), F_star_L(${AMD_SYS_SIZE_MAX}$), &
                 & F_star_R(${AMD_SYS_SIZE_MAX}$), F_HLLC(${AMD_SYS_SIZE_MAX}$)
            real(wp) :: u_n_HLLC, u_t_HLLC, u_t2_HLLC
            real(wp) :: pres_tot_L, pres_tot_R
            real(wp) :: u_n_L, u_n_R, u_t_L, u_t_R
            real(wp) :: u_t2_L, u_t2_R
            real(wp) :: tau_nn_L, tau_nn_R, tau_nt_L, tau_nt_R, tau_tt_L, tau_tt_R
            real(wp) :: tau_nt2_L, tau_nt2_R, tau_t2t2_L, tau_t2t2_R, tau_t1t2_L, tau_t1t2_R
            real(wp) :: tau_qq_L, tau_qq_R
            real(wp) :: p_face, tau_qq_face
            real(wp) :: A_L, A_R, denom_A
            real(wp) :: u_t_star, tau_nt_star
            real(wp) :: u_t2_star, tau_nt2_star
            real(wp) :: pres_tot_star
            integer  :: idx_phys

            ! ADC (HLL -> HLLC)
            real(wp)            :: F_HLL(${AMD_SYS_SIZE_MAX}$)
            real(wp)            :: u_n_HLL_trace, u_t_HLL_trace
            real(wp)            :: u_t2_HLL_trace
            real(wp)            :: p_face_HLL, tau_qq_face_HLL, tau_nn_HLL
            real(wp)            :: phi
            real(wp)            :: Sigma_L, Sigma_R, dSigma, Sigma_ref
            real(wp)            :: a_L_ref, a_R_ref, a_ref
            real(wp)            :: du_t, dtau_nt
            real(wp)            :: du_t2, dtau_nt2
            real(wp)            :: sensor_ptot, sensor_vt, sensor_tnt, sensor_combined
            real(wp), parameter :: ADC_power = 1.0_wp

            ! Populating the buffers of the left and right Riemann problem states variables, based on the choice of boundary
            ! conditions

            call s_populate_riemann_states_variables_buffers(qL_prim_rs_vf, dqL_prim_dx_vf, dqL_prim_dy_vf, dqL_prim_dz_vf, &
                & qR_prim_rs_vf, dqR_prim_dx_vf, dqR_prim_dy_vf, dqR_prim_dz_vf, norm_dir, ix, iy, iz)

            ! Reshaping inputted data based on dimensional splitting direction

            call s_initialize_riemann_solver(norm_dir)

            #:for NORM_DIR, XYZ, STENCIL_VAR, COORDS, X_BND, Y_BND, Z_BND in &
                    [(1, 'x', 'j', '{STENCIL_IDX}, k, l', 'is1', 'is2', 'is3'), &
                     (2, 'y', 'k', 'j, {STENCIL_IDX}, l', 'is2', 'is1', 'is3'), &
                     (3, 'z', 'l', 'j, k, {STENCIL_IDX}', 'is3', 'is2', 'is1')]
                #:set SV = STENCIL_VAR
                #:set SF = lambda offs: COORDS.format(STENCIL_IDX = SV + offs)
                if (norm_dir == ${NORM_DIR}$) then
                    ! 6-EQUATION MODEL WITH HLLC star-state flux with contact wave speed s_S
                    if (model_eqns == model_eqns_6eq) then
                        ! 6-equation model (model_eqns=3): separate phasic internal energies
                        $:GPU_PARALLEL_LOOP(collapse=3, privateArrays='[vel_L, vel_R, Re_L, Re_R, alpha_L, alpha_R, alpha_rho_L, &
                                            & alpha_rho_R, Ys_L, Ys_R, Xs_L, Xs_R, Gamma_iL, Gamma_iR, Cp_iL, Cp_iR, R_species]', &
                                            & private='[i, j, k, l, pcorr, rho_L, rho_R, pres_L, pres_R, E_L, E_R, H_L, H_R, &
                                            & c_sum_Yi_Phi, T_L, T_R, Y_L, Y_R, MW_L, MW_R, R_gas_L, R_gas_R, Cp_L, Cp_R, Cv_L, &
                                            & Cv_R, Gamm_L, Gamm_R, gamma_L, gamma_R, pi_inf_L, pi_inf_R, qv_L, qv_R, qv_avg, &
                                            & c_L, c_R, rho_avg, H_avg, c_avg, gamma_avg, ptilde_L, ptilde_R, vel_L_rms, &
                                            & vel_R_rms, vel_avg_rms, Ms_L, Ms_R, pres_SL, pres_SR, alpha_L_sum, alpha_R_sum, &
                                            & rho_Star, E_Star, p_Star, p_K_Star, vel_K_star, s_L, s_R, s_M, s_P, s_S, xi_M, &
                                            & xi_P, xi_L, xi_R, xi_L_m1, xi_R_m1, xi_MP, xi_PP, alpha_K_star, alpha_rho_K_star, &
                                            & p_isen_L, p_isen_R, e_K_star]')
                        do l = ${Z_BND}$%beg, ${Z_BND}$%end
                            do k = ${Y_BND}$%beg, ${Y_BND}$%end
                                do j = ${X_BND}$%beg, ${X_BND}$%end
                                    vel_L_rms = 0._wp; vel_R_rms = 0._wp
                                    rho_L = 0._wp; rho_R = 0._wp
                                    gamma_L = 0._wp; gamma_R = 0._wp
                                    pi_inf_L = 0._wp; pi_inf_R = 0._wp
                                    qv_L = 0._wp; qv_R = 0._wp
                                    alpha_L_sum = 0._wp; alpha_R_sum = 0._wp

                                    $:GPU_LOOP(parallelism='[seq]')
                                    do i = 1, num_dims
                                        vel_L(i) = qL_prim_rs_vf(${SF('')}$, eqn_idx%cont%end + i)
                                        vel_R(i) = qR_prim_rs_vf(${SF(' + 1')}$, eqn_idx%cont%end + i)
                                        vel_L_rms = vel_L_rms + vel_L(i)**2._wp
                                        vel_R_rms = vel_R_rms + vel_R(i)**2._wp
                                    end do

                                    pres_L = qL_prim_rs_vf(${SF('')}$, eqn_idx%E)
                                    pres_R = qR_prim_rs_vf(${SF(' + 1')}$, eqn_idx%E)

                                    if (mpp_lim) then
                                        $:GPU_LOOP(parallelism='[seq]')
                                        do i = 1, num_fluids
                                            qL_prim_rs_vf(${SF('')}$, i) = max(0._wp, qL_prim_rs_vf(${SF('')}$, i))
                                            qL_prim_rs_vf(${SF('')}$, eqn_idx%E + i) = min(max(0._wp, qL_prim_rs_vf(${SF('')}$, &
                                                          & eqn_idx%E + i)), 1._wp)
                                            alpha_L_sum = alpha_L_sum + qL_prim_rs_vf(${SF('')}$, eqn_idx%E + i)
                                        end do

                                        $:GPU_LOOP(parallelism='[seq]')
                                        do i = 1, num_fluids
                                            qR_prim_rs_vf(${SF(' + 1')}$, i) = max(0._wp, qR_prim_rs_vf(${SF(' + 1')}$, i))
                                            qR_prim_rs_vf(${SF(' + 1')}$, eqn_idx%E + i) = min(max(0._wp, &
                                                          & qR_prim_rs_vf(${SF(' + 1')}$, eqn_idx%E + i)), 1._wp)
                                            alpha_R_sum = alpha_R_sum + qR_prim_rs_vf(${SF(' + 1')}$, eqn_idx%E + i)
                                        end do

                                        $:GPU_LOOP(parallelism='[seq]')
                                        do i = 1, num_fluids
                                            qL_prim_rs_vf(${SF('')}$, eqn_idx%E + i) = qL_prim_rs_vf(${SF('')}$, &
                                                          & eqn_idx%E + i)/max(alpha_L_sum, sgm_eps)
                                            qR_prim_rs_vf(${SF(' + 1')}$, eqn_idx%E + i) = qR_prim_rs_vf(${SF(' + 1')}$, &
                                                          & eqn_idx%E + i)/max(alpha_R_sum, sgm_eps)
                                        end do
                                    end if

                                    $:GPU_LOOP(parallelism='[seq]')
                                    do i = 1, num_fluids
                                        alpha_rho_L(i) = qL_prim_rs_vf(${SF('')}$, i)
                                        alpha_rho_R(i) = qR_prim_rs_vf(${SF(' + 1')}$, i)
                                        alpha_L(i) = qL_prim_rs_vf(${SF('')}$, eqn_idx%adv%beg + i - 1)
                                        alpha_R(i) = qR_prim_rs_vf(${SF(' + 1')}$, eqn_idx%adv%beg + i - 1)
                                    end do

                                    call s_compute_mixture_coefficients(alpha_rho_L, alpha_L, rho_L, gamma_L, pi_inf_L, qv_L)
                                    call s_compute_mixture_coefficients(alpha_rho_R, alpha_R, rho_R, gamma_R, pi_inf_R, qv_R)

                                    if (viscous) then
                                        call s_compute_interface_reynolds(alpha_L, Re_L)
                                        call s_compute_interface_reynolds(alpha_R, Re_R)
                                    end if

                                    call s_compute_energy(pres_L, alpha_rho_L, alpha_L, vel_L_rms, E_L)
                                    call s_compute_energy(pres_R, alpha_rho_R, alpha_R, vel_R_rms, E_R)

                                    H_L = (E_L + pres_L)/rho_L
                                    H_R = (E_R + pres_R)/rho_R

                                    ! Only the Roe path writes this, and chemistry is unreachable at model_eqns = 6eq; zero it
                                    ! so the sound speed below never reads an undefined value.
                                    c_sum_Yi_Phi = 0._wp

                                    ! Only the pressure-based wave-speed estimate reads the averaged state, and the Roe
                                    ! average costs eight square roots per face.
                                    if (wave_speeds == wave_speeds_pressure) then
                                        call s_compute_average_state(rho_L, rho_R, vel_L, vel_R, H_L, H_R, gamma_L, gamma_R, &
                                                                     & qv_L, qv_R, rho_avg, vel_avg_rms, H_avg, gamma_avg, qv_avg)
                                    end if

                                    call s_compute_speed_of_sound(pres_L, rho_L, gamma_L, pi_inf_L, alpha_L, c_L, alpha_rho_L)

                                    call s_compute_speed_of_sound(pres_R, rho_R, gamma_R, pi_inf_R, alpha_R, c_R, alpha_rho_R)

                                    ! Only the pressure-based wave-speed estimate reads the averaged state, and building it
                                    ! costs eight square roots per face under the Roe average.
                                    if (wave_speeds == wave_speeds_pressure) then
                                        call s_compute_speed_of_sound_avg(pres_R, rho_avg, gamma_avg, pi_inf_R, qv_avg, &
                                                                          & vel_avg_rms, H_avg, c_sum_Yi_Phi, alpha_R, c_avg, &
                                                                          & alpha_rho_R)
                                    end if

                                    if (viscous) then
                                        $:GPU_LOOP(parallelism='[seq]')
                                        do i = 1, 2
                                            Re_avg_rs_vf(${SF('')}$, i) = 2._wp/(1._wp/Re_L(i) + 1._wp/Re_R(i))
                                        end do
                                    end if

                                    ! Low Mach correction
                                    if (low_Mach == 2) then
                                        call s_apply_low_Mach_velocity(vel_L_rms, vel_R_rms, c_L, c_R, vel_L(dir_idx(1)), &
                                                                       & vel_R(dir_idx(1)))
                                    end if

                                    ! COMPUTING THE DIRECT WAVE SPEEDS
                                    if (wave_speeds == wave_speeds_direct) then
                                        s_L = min(vel_L(dir_idx(1)) - c_L, vel_R(dir_idx(1)) - c_R)
                                        s_R = max(vel_R(dir_idx(1)) + c_R, vel_L(dir_idx(1)) + c_L)
                                        s_S = (pres_R - pres_L + rho_L*vel_L(dir_idx(1))*(s_L - vel_L(dir_idx(1))) &
                                               & - rho_R*vel_R(dir_idx(1))*(s_R - vel_R(dir_idx(1))))/(rho_L*(s_L &
                                               & - vel_L(dir_idx(1))) - rho_R*(s_R - vel_R(dir_idx(1))))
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

                                        s_L = vel_L(dir_idx(1)) - c_L*Ms_L
                                        s_R = vel_R(dir_idx(1)) + c_R*Ms_R

                                        s_S = 5.e-1_wp*((vel_L(dir_idx(1)) + vel_R(dir_idx(1))) + (pres_L - pres_R)/(rho_avg*c_avg))
                                    end if

                                    ! follows Einfeldt et al. s_M/P = min/max(0.,s_L/R)
                                    ! s_M/s_L and s_P/s_R as merges: they are 0/0 at a sonic face (s_L or s_R = 0, reached in single
                                    ! precision)
                                    s_M = min(0._wp, s_L); s_P = max(0._wp, s_R)

                                    ! goes with q_star_L/R = xi_L/R * (variable) xi_L/R = ( ( s_L/R - u_L/R )/(s_L/R - s_star) )
                                    xi_L = (s_L - vel_L(dir_idx(1)))/min(s_L - s_S, -sgm_eps)
                                    xi_R = (s_R - vel_R(dir_idx(1)))/max(s_R - s_S, sgm_eps)
                                    xi_L_m1 = (s_S - vel_L(dir_idx(1)))/min(s_L - s_S, -sgm_eps)
                                    xi_R_m1 = (s_S - vel_R(dir_idx(1)))/max(s_R - s_S, sgm_eps)

                                    ! goes with numerical star velocity in x/y/z directions xi_P/M = 0.5 +/m sgn(0.5,s_star)
                                    xi_M = (5.e-1_wp + sign(0.5_wp, s_S))
                                    xi_P = (5.e-1_wp - sign(0.5_wp, s_S))

                                    ! goes with the numerical velocity in x/y/z directions xi_P/M (pressure) = min/max(0.
                                    ! sgn(1,sL/sR))
                                    xi_MP = -min(0._wp, sign(1._wp, s_L))
                                    xi_PP = max(0._wp, sign(1._wp, s_R))

                                    E_star = xi_M*(E_L + xi_MP*(xi_L*(E_L + (s_S - vel_L(dir_idx(1)))*(rho_L*s_S + pres_L/(s_L &
                                                   & - vel_L(dir_idx(1))))) - E_L)) + xi_P*(E_R + xi_PP*(xi_R*(E_R + (s_S &
                                                   & - vel_R(dir_idx(1)))*(rho_R*s_S + pres_R/(s_R - vel_R(dir_idx(1))))) - E_R))
                                    p_Star = xi_M*(pres_L + xi_MP*(rho_L*(s_L - vel_L(dir_idx(1)))*(s_S - vel_L(dir_idx(1))))) &
                                                   & + xi_P*(pres_R + xi_PP*(rho_R*(s_R - vel_R(dir_idx(1)))*(s_S &
                                                   & - vel_R(dir_idx(1)))))

                                    rho_Star = xi_M*(rho_L*(xi_MP*xi_L + 1._wp - xi_MP)) + xi_P*(rho_R*(xi_PP*xi_R + 1._wp - xi_PP))

                                    vel_K_Star = vel_L(dir_idx(1))*(1._wp - xi_MP) + xi_MP*vel_R(dir_idx(1)) + xi_MP*xi_PP*(s_S &
                                                       & - vel_R(dir_idx(1)))

                                    ! Low Mach correction
                                    pcorr = f_low_Mach_pcorr_hllc(vel_L_rms, vel_R_rms, c_L, c_R, rho_L, rho_R, s_L, s_R, &
                                                                  & vel_L(dir_idx(1)), vel_R(dir_idx(1)))

                                    ! COMPUTING FLUXES MASS FLUX.
                                    $:GPU_LOOP(parallelism='[seq]')
                                    do i = 1, eqn_idx%cont%end
                                        flux_rs_vf(${SF('')}$, i) = xi_M*qL_prim_rs_vf(${SF('')}$, &
                                                   & i)*(vel_L(dir_idx(1)) + s_M*xi_L_m1) + xi_P*qR_prim_rs_vf(${SF(' + 1')}$, &
                                                   & i)*(vel_R(dir_idx(1)) + s_P*xi_R_m1)
                                    end do

                                    ! MOMENTUM FLUX. f = \rho u u - \sigma, q = \rho u, q_star = \xi * \rho*(s_star, v, w)
                                    $:GPU_LOOP(parallelism='[seq]')
                                    do i = 1, num_dims
                                        flux_rs_vf(${SF('')}$, &
                                                   & eqn_idx%cont%end + dir_idx(i)) = rho_Star*vel_K_Star*(dir_flg(dir_idx(i)) &
                                                   & *vel_K_Star + (1._wp - dir_flg(dir_idx(i)))*(xi_M*vel_L(dir_idx(i)) &
                                                   & + xi_P*vel_R(dir_idx(i)))) + dir_flg(dir_idx(i))*p_Star + merge(1._wp, &
                                                   & 0._wp, s_L < 0._wp)*merge(1._wp, 0._wp, s_R > 0._wp)*dir_flg(dir_idx(i))*pcorr
                                    end do

                                    ! ENERGY FLUX. f = u*(E-\sigma), q = E, q_star = \xi*E+(s-u)(\rho s_star - \sigma/(s-u))
                                    flux_rs_vf(${SF('')}$, eqn_idx%E) = (E_star + p_Star)*vel_K_Star + merge(1._wp, 0._wp, &
                                               & s_L < 0._wp)*merge(1._wp, 0._wp, s_R > 0._wp)*pcorr*s_S

                                    ! VOLUME FRACTION FLUX.
                                    $:GPU_LOOP(parallelism='[seq]')
                                    do i = eqn_idx%adv%beg, eqn_idx%adv%end
                                        flux_rs_vf(${SF('')}$, i) = xi_M*qL_prim_rs_vf(${SF('')}$, &
                                                   & i)*s_S + xi_P*qR_prim_rs_vf(${SF(' + 1')}$, i)*s_S
                                    end do

                                    ! Advection velocity source: interface velocity for volume fraction transport
                                    vel_src_rs_vf(${SF('')}$, &
                                                  & dir_idx(1)) = xi_M*(vel_L(dir_idx(1)) + (s_S*(xi_MP*xi_L_m1 + 1) &
                                                  & - vel_L(dir_idx(1)))) + xi_P*(vel_R(dir_idx(1)) + (s_S*(xi_PP*xi_R_m1 + 1) &
                                                  & - vel_R(dir_idx(1))))
                                    $:VISC_TAN_VEL_SRC()

                                    ! INTERNAL ENERGIES ADVECTION FLUX. K-th pressure and velocity in preparation for the internal
                                    ! energy flux
                                    $:GPU_LOOP(parallelism='[seq]')
                                    do i = 1, num_fluids
                                        ! Phasic isentrope p* from the upwind state: closed form for stiffened gas, integrated
                                        ! for a state-dependent EOS.
                                        call s_phase_pressure_on_isentrope(pres_L, alpha_rho_L(i)/max(alpha_L(i), sgm_eps), xi_L, &
                                                                           & i, p_isen_L)
                                        call s_phase_pressure_on_isentrope(pres_R, alpha_rho_R(i)/max(alpha_R(i), sgm_eps), xi_R, &
                                                                           & i, p_isen_R)
                                        p_K_Star = xi_M*(xi_MP*(p_isen_L - pres_L) + pres_L) + xi_P*(xi_PP*(p_isen_R - pres_R) &
                                                         & + pres_R)

                                        alpha_K_star = xi_M*qL_prim_rs_vf(${SF('')}$, &
                                                                          & i + eqn_idx%adv%beg - 1) &
                                                                          & + xi_P*qR_prim_rs_vf(${SF(' + 1')}$, &
                                                                          & i + eqn_idx%adv%beg - 1)
                                        alpha_rho_K_star = xi_M*qL_prim_rs_vf(${SF('')}$, &
                                                                              & i + eqn_idx%cont%beg - 1) &
                                                                              & + xi_P*qR_prim_rs_vf(${SF(' + 1')}$, &
                                                                              & i + eqn_idx%cont%beg - 1)
                                        ! Star partial density xi_K alpha_rho, blended like p_K_Star: a state-dependent EOS reads
                                        ! its coefficients at the star density, not the upwind one.
                                        call s_phase_internal_energy(p_K_Star, alpha_K_star, &
                                                                     & alpha_rho_K_star*(1._wp + xi_M*xi_MP*(xi_L - 1._wp) &
                                                                     & + xi_P*xi_PP*(xi_R - 1._wp)), i, e_K_star)
                                        flux_rs_vf(${SF('')}$, i + eqn_idx%int_en%beg - 1) = e_K_star*vel_K_Star + merge(1._wp, &
                                                   & 0._wp, s_L < 0._wp)*merge(1._wp, 0._wp, &
                                                   & s_R > 0._wp)*pcorr*s_S*(xi_M*qL_prim_rs_vf(${SF('')}$, &
                                                   & i + eqn_idx%adv%beg - 1) + xi_P*qR_prim_rs_vf(${SF(' + 1')}$, &
                                                   & i + eqn_idx%adv%beg - 1))
                                    end do

                                    flux_src_rs_vf(${SF('')}$, eqn_idx%adv%beg) = vel_src_rs_vf(${SF('')}$, dir_idx(1))

                                    ! COLOR FUNCTION FLUX
                                    if (surface_tension) then
                                        flux_rs_vf(${SF('')}$, eqn_idx%c) = (xi_M*qL_prim_rs_vf(${SF('')}$, &
                                                   & eqn_idx%c) + xi_P*qR_prim_rs_vf(${SF(' + 1')}$, eqn_idx%c))*s_S
                                    end if

                                    ! Geometrical source flux for cylindrical coordinates
                                    #:if (NORM_DIR == 2)
                                        if (cyl_coord) then
                                            ! Substituting the advective flux into the inviscid geometrical source flux
                                            $:GPU_LOOP(parallelism='[seq]')
                                            do i = 1, eqn_idx%E
                                                flux_gsrc_rs_vf(${SF('')}$, i) = flux_rs_vf(${SF('')}$, i)
                                            end do
                                            $:GPU_LOOP(parallelism='[seq]')
                                            do i = eqn_idx%int_en%beg, eqn_idx%int_en%end
                                                flux_gsrc_rs_vf(${SF('')}$, i) = flux_rs_vf(${SF('')}$, i)
                                            end do
                                            ! Recalculating the radial momentum geometric source flux
                                            flux_gsrc_rs_vf(${SF('')}$, &
                                                            & eqn_idx%mom%beg - 1 + dir_idx(1)) = flux_gsrc_rs_vf(${SF('')}$, &
                                                            & eqn_idx%mom%beg - 1 + dir_idx(1)) - p_Star
                                            ! Geometrical source of the void fraction(s) is zero
                                            $:GPU_LOOP(parallelism='[seq]')
                                            do i = eqn_idx%adv%beg, eqn_idx%adv%end
                                                flux_gsrc_rs_vf(${SF('')}$, i) = 0._wp
                                            end do
                                        end if
                                    #:endif
                                    #:if (NORM_DIR == 3)
                                        if (grid_geometry == 3) then
                                            $:GPU_LOOP(parallelism='[seq]')
                                            do i = 1, sys_size
                                                flux_gsrc_rs_vf(${SF('')}$, i) = 0._wp
                                            end do
                                            flux_gsrc_rs_vf(${SF('')}$, &
                                                            & eqn_idx%mom%beg - 1 + dir_idx(1)) = flux_gsrc_rs_vf(${SF('')}$, &
                                                            & eqn_idx%mom%beg - 1 + dir_idx(1)) - p_Star

                                            flux_gsrc_rs_vf(${SF('')}$, eqn_idx%mom%end) = flux_rs_vf(${SF('')}$, &
                                                            & eqn_idx%mom%beg + 1)
                                        end if
                                    #:endif
                                end do
                            end do
                        end do
                        $:END_GPU_PARALLEL_LOOP()
                    else if (model_eqns == model_eqns_5eq .and. bubbles_euler) then
                        ! 5-equation model with Euler-Euler bubble dynamics
                        $:GPU_PARALLEL_LOOP(collapse=3, privateArrays='[R0_L, R0_R, V0_L, V0_R, P0_L, P0_R, pbw_L, pbw_R, vel_L, &
                                            & vel_R, alpha_L, alpha_R, alpha_rho_L, alpha_rho_R, Re_L, Re_R, Ys_L, Ys_R, Cp_iL, &
                                            & Cp_iR, Xs_L, Xs_R, Gamma_iL, Gamma_iR]', private='[i, q, rho_avg, h_avg, gamma_avg, &
                                            & pcorr, rho_L, rho_R, pres_L, pres_R, E_L, E_R, H_L, H_R, gamma_L, gamma_R, &
                                            & pi_inf_L, pi_inf_R, qv_L, qv_R, qv_avg, c_L, c_R, c_avg, vel_L_rms, vel_R_rms, &
                                            & vel_avg_rms, Ms_L, Ms_R, pres_SL, pres_SR, alpha_L_sum, alpha_R_sum, s_L, s_R, s_M, &
                                            & s_P, s_S, xi_M, xi_P, xi_L, xi_R, xi_L_m1, xi_R_m1, xi_MP, xi_PP, nbub_L, nbub_R, &
                                            & PbwR3Lbar, PbwR3Rbar, R3Lbar, R3Rbar, R3V2Lbar, R3V2Rbar]')
                        do l = ${Z_BND}$%beg, ${Z_BND}$%end
                            do k = ${Y_BND}$%beg, ${Y_BND}$%end
                                do j = ${X_BND}$%beg, ${X_BND}$%end
                                    vel_L_rms = 0._wp; vel_R_rms = 0._wp
                                    rho_L = 0._wp; rho_R = 0._wp
                                    gamma_L = 0._wp; gamma_R = 0._wp
                                    pi_inf_L = 0._wp; pi_inf_R = 0._wp
                                    qv_L = 0._wp; qv_R = 0._wp

                                    $:GPU_LOOP(parallelism='[seq]')
                                    do i = 1, num_fluids
                                        alpha_rho_L(i) = qL_prim_rs_vf(${SF('')}$, i)
                                        alpha_rho_R(i) = qR_prim_rs_vf(${SF(' + 1')}$, i)
                                        alpha_L(i) = qL_prim_rs_vf(${SF('')}$, eqn_idx%E + i)
                                        alpha_R(i) = qR_prim_rs_vf(${SF(' + 1')}$, eqn_idx%E + i)
                                    end do

                                    vel_L_rms = 0._wp; vel_R_rms = 0._wp

                                    $:GPU_LOOP(parallelism='[seq]')
                                    do i = 1, num_dims
                                        vel_L(i) = qL_prim_rs_vf(${SF('')}$, eqn_idx%cont%end + i)
                                        vel_R(i) = qR_prim_rs_vf(${SF(' + 1')}$, eqn_idx%cont%end + i)
                                        vel_L_rms = vel_L_rms + vel_L(i)**2._wp
                                        vel_R_rms = vel_R_rms + vel_R(i)**2._wp
                                    end do

                                    call s_compute_mixture_coefficients(alpha_rho_L, alpha_L, rho_L, gamma_L, pi_inf_L, qv_L)
                                    call s_compute_mixture_coefficients(alpha_rho_R, alpha_R, rho_R, gamma_R, pi_inf_R, qv_R)

                                    if (viscous) then
                                        if (num_fluids == 1) then  ! Need to consider case with num_fluids >= 2
                                            $:GPU_LOOP(parallelism='[seq]')
                                            do i = 1, 2
                                                Re_L(i) = dflt_real
                                                Re_R(i) = dflt_real

                                                if (Re_size(i) > 0) Re_L(i) = 0._wp
                                                if (Re_size(i) > 0) Re_R(i) = 0._wp

                                                $:GPU_LOOP(parallelism='[seq]')
                                                do q = 1, Re_size(i)
                                                    Re_L(i) = (1._wp - qL_prim_rs_vf(${SF('')}$, eqn_idx%E + Re_idx(i, &
                                                         & q)))/Res_gs(i, q) + Re_L(i)
                                                    Re_R(i) = (1._wp - qR_prim_rs_vf(${SF(' + 1')}$, eqn_idx%E + Re_idx(i, &
                                                         & q)))/Res_gs(i, q) + Re_R(i)
                                                end do

                                                Re_L(i) = 1._wp/max(Re_L(i), sgm_eps)
                                                Re_R(i) = 1._wp/max(Re_R(i), sgm_eps)
                                            end do
                                        end if
                                    end if

                                    pres_L = qL_prim_rs_vf(${SF('')}$, eqn_idx%E)
                                    pres_R = qR_prim_rs_vf(${SF(' + 1')}$, eqn_idx%E)

                                    call s_compute_energy(pres_L, alpha_rho_L, alpha_L, vel_L_rms, E_L)
                                    call s_compute_energy(pres_R, alpha_rho_R, alpha_R, vel_R_rms, E_R)

                                    H_L = (E_L + pres_L)/rho_L
                                    H_R = (E_R + pres_R)/rho_R

                                    if (avg_state == avg_state_arithmetic) then
                                        $:GPU_LOOP(parallelism='[seq]')
                                        do i = 1, nb
                                            R0_L(i) = qL_prim_rs_vf(${SF('')}$, rs(i))
                                            R0_R(i) = qR_prim_rs_vf(${SF(' + 1')}$, rs(i))

                                            V0_L(i) = qL_prim_rs_vf(${SF('')}$, vs(i))
                                            V0_R(i) = qR_prim_rs_vf(${SF(' + 1')}$, vs(i))
                                            if (.not. polytropic .and. .not. qbmm) then
                                                P0_L(i) = qL_prim_rs_vf(${SF('')}$, ps(i))
                                                P0_R(i) = qR_prim_rs_vf(${SF(' + 1')}$, ps(i))
                                            end if
                                        end do

                                        if (.not. qbmm) then
                                            if (adv_n) then
                                                nbub_L = qL_prim_rs_vf(${SF('')}$, eqn_idx%n)
                                                nbub_R = qR_prim_rs_vf(${SF(' + 1')}$, eqn_idx%n)
                                            else
                                                nbub_L = 0._wp
                                                nbub_R = 0._wp
                                                $:GPU_LOOP(parallelism='[seq]')
                                                do i = 1, nb
                                                    nbub_L = nbub_L + (R0_L(i)**3._wp)*weight(i)
                                                    nbub_R = nbub_R + (R0_R(i)**3._wp)*weight(i)
                                                end do

                                                nbub_L = (3._wp/(4._wp*pi))*qL_prim_rs_vf(${SF('')}$, eqn_idx%E + num_fluids)/nbub_L
                                                nbub_R = (3._wp/(4._wp*pi))*qR_prim_rs_vf(${SF(' + 1')}$, &
                                                          & eqn_idx%E + num_fluids)/nbub_R
                                            end if
                                        else
                                            ! nb stored in 0th moment of first R0 bin in variable conversion module
                                            nbub_L = qL_prim_rs_vf(${SF('')}$, eqn_idx%bub%beg)
                                            nbub_R = qR_prim_rs_vf(${SF(' + 1')}$, eqn_idx%bub%beg)
                                        end if

                                        $:GPU_LOOP(parallelism='[seq]')
                                        do i = 1, nb
                                            if (.not. qbmm) then
                                                pbw_L(i) = f_cpbw_KM(R0(i), R0_L(i), V0_L(i), P0_L(i))
                                                pbw_R(i) = f_cpbw_KM(R0(i), R0_R(i), V0_R(i), P0_R(i))
                                            end if
                                        end do

                                        if (qbmm) then
                                            PbwR3Lbar = mom_sp_rs_vf(${SF('')}$, 4)
                                            PbwR3Rbar = mom_sp_rs_vf(${SF(' + 1')}$, 4)

                                            R3Lbar = mom_sp_rs_vf(${SF('')}$, 1)
                                            R3Rbar = mom_sp_rs_vf(${SF(' + 1')}$, 1)

                                            R3V2Lbar = mom_sp_rs_vf(${SF('')}$, 3)
                                            R3V2Rbar = mom_sp_rs_vf(${SF(' + 1')}$, 3)
                                        else
                                            PbwR3Lbar = 0._wp
                                            PbwR3Rbar = 0._wp

                                            R3Lbar = 0._wp
                                            R3Rbar = 0._wp

                                            R3V2Lbar = 0._wp
                                            R3V2Rbar = 0._wp

                                            $:GPU_LOOP(parallelism='[seq]')
                                            do i = 1, nb
                                                PbwR3Lbar = PbwR3Lbar + pbw_L(i)*(R0_L(i)**3._wp)*weight(i)
                                                PbwR3Rbar = PbwR3Rbar + pbw_R(i)*(R0_R(i)**3._wp)*weight(i)

                                                R3Lbar = R3Lbar + (R0_L(i)**3._wp)*weight(i)
                                                R3Rbar = R3Rbar + (R0_R(i)**3._wp)*weight(i)

                                                R3V2Lbar = R3V2Lbar + (R0_L(i)**3._wp)*(V0_L(i)**2._wp)*weight(i)
                                                R3V2Rbar = R3V2Rbar + (R0_R(i)**3._wp)*(V0_R(i)**2._wp)*weight(i)
                                            end do
                                        end if

                                        rho_avg = 5.e-1_wp*(rho_L + rho_R)
                                        H_avg = 5.e-1_wp*(H_L + H_R)
                                        gamma_avg = 5.e-1_wp*(gamma_L + gamma_R)
                                        qv_avg = 5.e-1_wp*(qv_L + qv_R)
                                        vel_avg_rms = 0._wp

                                        $:GPU_LOOP(parallelism='[seq]')
                                        do i = 1, num_dims
                                            vel_avg_rms = vel_avg_rms + (5.e-1_wp*(vel_L(i) + vel_R(i)))**2._wp
                                        end do
                                    end if

                                    call s_compute_speed_of_sound(pres_L, rho_L, gamma_L, pi_inf_L, alpha_L, c_L, alpha_rho_L)

                                    call s_compute_speed_of_sound(pres_R, rho_R, gamma_R, pi_inf_R, alpha_R, c_R, alpha_rho_R)

                                    ! Only the pressure-based wave-speed estimate reads the averaged state, and building it
                                    ! costs eight square roots per face under the Roe average.
                                    if (wave_speeds == wave_speeds_pressure) then
                                        ! Zero, not c_sum_Yi_Phi: this loop never forms the chemistry average, and
                                        ! chemistry with bubbles_euler/qbmm is prohibited, so the branch is unreachable.
                                        call s_compute_speed_of_sound_avg(pres_R, rho_avg, gamma_avg, pi_inf_R, qv_avg, &
                                                                          & vel_avg_rms, H_avg, 0._wp, alpha_R, c_avg, alpha_rho_R)
                                    end if

                                    if (viscous) then
                                        $:GPU_LOOP(parallelism='[seq]')
                                        do i = 1, 2
                                            Re_avg_rs_vf(${SF('')}$, i) = 2._wp/(1._wp/Re_L(i) + 1._wp/Re_R(i))
                                        end do
                                    end if

                                    ! Low Mach correction
                                    if (low_Mach == 2) then
                                        call s_apply_low_Mach_velocity(vel_L_rms, vel_R_rms, c_L, c_R, vel_L(dir_idx(1)), &
                                                                       & vel_R(dir_idx(1)))
                                    end if

                                    if (wave_speeds == wave_speeds_direct) then
                                        s_L = min(vel_L(dir_idx(1)) - c_L, vel_R(dir_idx(1)) - c_R)
                                        s_R = max(vel_R(dir_idx(1)) + c_R, vel_L(dir_idx(1)) + c_L)

                                        s_S = (pres_R - pres_L + rho_L*vel_L(dir_idx(1))*(s_L - vel_L(dir_idx(1))) &
                                               & - rho_R*vel_R(dir_idx(1))*(s_R - vel_R(dir_idx(1))))/(rho_L*(s_L &
                                               & - vel_L(dir_idx(1))) - rho_R*(s_R - vel_R(dir_idx(1))))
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

                                        s_L = vel_L(dir_idx(1)) - c_L*Ms_L
                                        s_R = vel_R(dir_idx(1)) + c_R*Ms_R

                                        s_S = 5.e-1_wp*((vel_L(dir_idx(1)) + vel_R(dir_idx(1))) + (pres_L - pres_R)/(rho_avg*c_avg))
                                    end if

                                    ! follows Einfeldt et al. s_M/P = min/max(0.,s_L/R)
                                    ! s_M/s_L and s_P/s_R as merges: they are 0/0 at a sonic face (s_L or s_R = 0, reached in single
                                    ! precision)
                                    s_M = min(0._wp, s_L); s_P = max(0._wp, s_R)

                                    ! goes with q_star_L/R = xi_L/R * (variable) xi_L/R = ( ( s_L/R - u_L/R )/(s_L/R - s_star) )
                                    xi_L = (s_L - vel_L(dir_idx(1)))/min(s_L - s_S, -sgm_eps)
                                    xi_R = (s_R - vel_R(dir_idx(1)))/max(s_R - s_S, sgm_eps)
                                    xi_L_m1 = (s_S - vel_L(dir_idx(1)))/min(s_L - s_S, -sgm_eps)
                                    xi_R_m1 = (s_S - vel_R(dir_idx(1)))/max(s_R - s_S, sgm_eps)

                                    ! goes with numerical velocity in x/y/z directions xi_P/M = 0.5 +/m sgn(0.5,s_star)
                                    xi_M = (5.e-1_wp + sign(5.e-1_wp, s_S))
                                    xi_P = (5.e-1_wp - sign(5.e-1_wp, s_S))

                                    ! Low Mach correction
                                    pcorr = f_low_Mach_pcorr_hllc(vel_L_rms, vel_R_rms, c_L, c_R, rho_L, rho_R, s_L, s_R, &
                                                                  & vel_L(dir_idx(1)), vel_R(dir_idx(1)))

                                    $:GPU_LOOP(parallelism='[seq]')
                                    do i = 1, eqn_idx%cont%end
                                        flux_rs_vf(${SF('')}$, i) = xi_M*qL_prim_rs_vf(${SF('')}$, &
                                                   & i)*(vel_L(dir_idx(1)) + s_M*xi_L_m1) + xi_P*qR_prim_rs_vf(${SF(' + 1')}$, &
                                                   & i)*(vel_R(dir_idx(1)) + s_P*xi_R_m1)
                                    end do

                                    if (bubbles_euler .and. (num_fluids > 1)) then
                                        ! Kill mass transport @ gas density
                                        flux_rs_vf(${SF('')}$, eqn_idx%cont%end) = 0._wp
                                    end if

                                    ! Momentum flux. f = \rho u u + p I, q = \rho u, q_star = \xi * \rho*(s_star, v, w)

                                    ! Include p_tilde

                                    if (avg_state == avg_state_arithmetic) then
                                        if (alpha_L(num_fluids) < small_alf .or. R3Lbar < small_alf) then
                                            pres_L = pres_L - alpha_L(num_fluids)*pres_L
                                        else
                                            pres_L = pres_L - alpha_L(num_fluids)*(pres_L - PbwR3Lbar/R3Lbar &
                                                                      & - rho_L*R3V2Lbar/R3Lbar)
                                        end if

                                        if (alpha_R(num_fluids) < small_alf .or. R3Rbar < small_alf) then
                                            pres_R = pres_R - alpha_R(num_fluids)*pres_R
                                        else
                                            pres_R = pres_R - alpha_R(num_fluids)*(pres_R - PbwR3Rbar/R3Rbar &
                                                                      & - rho_R*R3V2Rbar/R3Rbar)
                                        end if
                                    end if

                                    $:GPU_LOOP(parallelism='[seq]')
                                    do i = 1, num_dims
                                        flux_rs_vf(${SF('')}$, &
                                                   & eqn_idx%cont%end + dir_idx(i)) = xi_M*(rho_L*(vel_L(dir_idx(1)) &
                                                   & *vel_L(dir_idx(i)) + s_M*(xi_L*(dir_flg(dir_idx(i))*s_S + (1._wp &
                                                   & - dir_flg(dir_idx(i)))*vel_L(dir_idx(i))) - vel_L(dir_idx(i)))) &
                                                   & + dir_flg(dir_idx(i))*(pres_L)) + xi_P*(rho_R*(vel_R(dir_idx(1)) &
                                                   & *vel_R(dir_idx(i)) + s_P*(xi_R*(dir_flg(dir_idx(i))*s_S + (1._wp &
                                                   & - dir_flg(dir_idx(i)))*vel_R(dir_idx(i))) - vel_R(dir_idx(i)))) &
                                                   & + dir_flg(dir_idx(i))*(pres_R)) + merge(1._wp, 0._wp, &
                                                   & s_L < 0._wp)*merge(1._wp, 0._wp, s_R > 0._wp)*dir_flg(dir_idx(i))*pcorr
                                    end do

                                    ! Energy flux. f = u*(E+p), q = E, q_star = \xi*E+(s-u)(\rho s_star + p/(s-u))
                                    flux_rs_vf(${SF('')}$, &
                                               & eqn_idx%E) = xi_M*(vel_L(dir_idx(1))*(E_L + pres_L) + s_M*(xi_L*(E_L + (s_S &
                                               & - vel_L(dir_idx(1)))*(rho_L*s_S + (pres_L)/(s_L - vel_L(dir_idx(1))))) - E_L)) &
                                               & + xi_P*(vel_R(dir_idx(1))*(E_R + pres_R) + s_P*(xi_R*(E_R + (s_S &
                                               & - vel_R(dir_idx(1)))*(rho_R*s_S + (pres_R)/(s_R - vel_R(dir_idx(1))))) - E_R)) &
                                               & + merge(1._wp, 0._wp, s_L < 0._wp)*merge(1._wp, 0._wp, s_R > 0._wp)*pcorr*s_S

                                    ! Volume fraction flux
                                    $:GPU_LOOP(parallelism='[seq]')
                                    do i = eqn_idx%adv%beg, eqn_idx%adv%end
                                        flux_rs_vf(${SF('')}$, i) = xi_M*qL_prim_rs_vf(${SF('')}$, &
                                                   & i)*(vel_L(dir_idx(1)) + s_M*xi_L_m1) + xi_P*qR_prim_rs_vf(${SF(' + 1')}$, &
                                                   & i)*(vel_R(dir_idx(1)) + s_P*xi_R_m1)
                                    end do

                                    ! Advection velocity source: interface velocity for volume fraction transport
                                    vel_src_rs_vf(${SF('')}$, &
                                                  & dir_idx(1)) = xi_M*(vel_L(dir_idx(1)) + s_M*xi_L_m1) + xi_P*(vel_R(dir_idx(1)) &
                                                  & + s_P*xi_R_m1)
                                    $:VISC_TAN_VEL_SRC()

                                    flux_src_rs_vf(${SF('')}$, eqn_idx%adv%beg) = vel_src_rs_vf(${SF('')}$, dir_idx(1))

                                    ! Add advection flux for bubble variables
                                    $:GPU_LOOP(parallelism='[seq]')
                                    do i = eqn_idx%bub%beg, eqn_idx%bub%end
                                        flux_rs_vf(${SF('')}$, i) = xi_M*nbub_L*qL_prim_rs_vf(${SF('')}$, &
                                                   & i)*(vel_L(dir_idx(1)) + s_M*xi_L_m1) &
                                                   & + xi_P*nbub_R*qR_prim_rs_vf(${SF(' + 1')}$, &
                                                   & i)*(vel_R(dir_idx(1)) + s_P*xi_R_m1)
                                    end do

                                    if (qbmm) then
                                        flux_rs_vf(${SF('')}$, &
                                                   & eqn_idx%bub%beg) = xi_M*nbub_L*(vel_L(dir_idx(1)) + s_M*xi_L_m1) &
                                                   & + xi_P*nbub_R*(vel_R(dir_idx(1)) + s_P*xi_R_m1)
                                    end if

                                    if (adv_n) then
                                        flux_rs_vf(${SF('')}$, &
                                                   & eqn_idx%n) = xi_M*nbub_L*(vel_L(dir_idx(1)) + s_M*xi_L_m1) &
                                                   & + xi_P*nbub_R*(vel_R(dir_idx(1)) + s_P*xi_R_m1)
                                    end if

                                    ! Geometrical source flux for cylindrical coordinates
                                    #:if (NORM_DIR == 2)
                                        if (cyl_coord) then
                                            ! Substituting the advective flux into the inviscid geometrical source flux
                                            $:GPU_LOOP(parallelism='[seq]')
                                            do i = 1, eqn_idx%E
                                                flux_gsrc_rs_vf(${SF('')}$, i) = flux_rs_vf(${SF('')}$, i)
                                            end do
                                            ! Recalculating the radial momentum geometric source flux
                                            flux_gsrc_rs_vf(${SF('')}$, &
                                                            & eqn_idx%cont%end + dir_idx(1)) &
                                                            & = f_compute_hllc_star_momentum_flux(rho_L, rho_R, &
                                                            & vel_L(dir_idx(1)), vel_R(dir_idx(1)), s_M, s_P, s_S, xi_L, xi_R, &
                                                            & xi_M, xi_P)
                                            ! Geometrical source of the void fraction(s) is zero
                                            $:GPU_LOOP(parallelism='[seq]')
                                            do i = eqn_idx%adv%beg, eqn_idx%adv%end
                                                flux_gsrc_rs_vf(${SF('')}$, i) = 0._wp
                                            end do
                                        end if
                                    #:endif
                                    #:if (NORM_DIR == 3)
                                        if (grid_geometry == 3) then
                                            $:GPU_LOOP(parallelism='[seq]')
                                            do i = 1, sys_size
                                                flux_gsrc_rs_vf(${SF('')}$, i) = 0._wp
                                            end do

                                            flux_gsrc_rs_vf(${SF('')}$, &
                                                            & eqn_idx%mom%beg + 1) = -f_compute_hllc_star_momentum_flux(rho_L, &
                                                            & rho_R, vel_L(dir_idx(1)), vel_R(dir_idx(1)), s_M, s_P, s_S, xi_L, &
                                                            & xi_R, xi_M, xi_P)
                                            flux_gsrc_rs_vf(${SF('')}$, eqn_idx%mom%end) = flux_rs_vf(${SF('')}$, &
                                                            & eqn_idx%mom%beg + 1)
                                        end if
                                    #:endif
                                end do
                            end do
                        end do
                        $:END_GPU_PARALLEL_LOOP()
                        #:for HYPO in [True, False]
                            #:if HYPO
                            else if (hypoelasticity) then
                            #:else
                            else
                            #:endif
                            ! 5-equation model (model_eqns=2): mixture total energy, volume fraction advection. Emitted twice --
                            ! once specialized for hypoelasticity, once pure-fluid. The #:if HYPO guards strip every hypoelastic
                            ! statement and private variable from the pure-fluid emission, keeping its body and directive
                            ! identical to the single kernel a build without hypoelasticity would compile. Sharing one kernel
                            ! pinned it at the GPU register ceiling for every HLLC user.
                            ! Private variables come from one list: both emissions take _hllc_s*/_hllc_a*, only the hypoelastic one
                            ! adds _hllc_e*/_hllc_ea (separate lists drifted and raced under OpenMP offload).
                            #:set _hllc_s1 = ['i', 'j', 'k', 'l', 'q', 'T_L', 'T_R', 'vel_L_rms', 'vel_R_rms', 'pres_L', 'pres_R', &
                                & 'rho_L', 'gamma_L', 'pi_inf_L', 'qv_L', 'rho_R', 'gamma_R']
                            #:set _hllc_s2 = ['pi_inf_R', 'qv_R', 'alpha_L_sum', 'alpha_R_sum', 'E_L', 'E_R', 'MW_L', 'MW_R', &
                                & 'R_gas_L', 'R_gas_R', 'Cp_L', 'Cp_R', 'Cv_L', 'Cv_R', 'c_sum_Yi_Phi']
                            #:set _hllc_s3 = ['Gamm_L', 'Gamm_R', 'Y_L', 'Y_R', 'H_L', 'H_R', 'qv_avg', 'rho_avg', 'gamma_avg', &
                                & 'H_avg', 'c_L', 'c_R', 'c_avg', 's_P', 's_M', 'xi_P', 'xi_M', 'xi_L']
                            #:set _hllc_s4 = ['xi_R', 'xi_L_m1', 'xi_R_m1', 'Ms_L', 'Ms_R', 'pres_SL', 'pres_SR', 's_L', 's_R', &
                                & 's_S', 'vel_avg_rms', 'pcorr']
                            #:set _hllc_s5 = ['ib_fw', 'fw_o', 'fw_a', 'fw_m', 'fw_v', 'fw_al', 'fw_f', 'csf_dp_L', 'csf_dp_R']
                            #:set _hllc_a1 = ['vel_L', 'vel_R', 'Re_L', 'Re_R', 'alpha_L', 'alpha_R', 'alpha_rho_L', 'alpha_rho_R', &
                                & 'alpha_lim_L', 'alpha_lim_R']
                            #:set _hllc_a2 = ['Ys_L', 'Ys_R', 'Xs_L', 'Xs_R', 'Gamma_iL', 'Gamma_iR', 'Cp_iL', 'Cp_iR', 'R_species', &
                                & 'h_iL', 'h_iR']
                            #:set _hllc_e1 = ['ptilde_L', 'ptilde_R', 'G_L', 'G_R', 'damage_L', 'damage_R', 'solid_partial_density_L', &
                                & 'solid_partial_density_R']
                            #:set _hllc_ea = ['tau_e_L', 'tau_e_R', 'U_L', 'U_R', 'F_L', 'F_R', 'F_star_L', 'F_star_R', 'F_HLLC', &
                                & 'F_HLL']
                            #:set _hllc_e2 = ['u_n_HLLC', 'u_t_HLLC', 'u_t2_HLLC', 'pres_tot_L', 'pres_tot_R', 'u_n_L', 'u_n_R', &
                                & 'u_t_L', 'u_t_R', 'u_t2_L', 'u_t2_R', 'tau_nn_L', 'tau_nn_R']
                            #:set _hllc_e3 = ['tau_nt_L', 'tau_nt_R', 'tau_tt_L', 'tau_tt_R', 'tau_nt2_L', 'tau_nt2_R', 'tau_t2t2_L', &
                                & 'tau_t2t2_R', 'tau_t1t2_L', 'tau_t1t2_R', 'tau_qq_L', 'tau_qq_R']
                            #:set _hllc_e4 = ['p_face', 'tau_qq_face', 'A_L', 'A_R', 'denom_A', 'u_t_star', 'tau_nt_star', &
                                & 'u_t2_star', 'tau_nt2_star', 'pres_tot_star', 'u_n_HLL_trace']
                            #:set _hllc_e5 = ['u_t_HLL_trace', 'u_t2_HLL_trace', 'p_face_HLL', 'tau_qq_face_HLL', 'tau_nn_HLL', &
                                & 'phi', 'Sigma_L', 'Sigma_R', 'dSigma', 'Sigma_ref', 'a_L_ref']
                            #:set _hllc_e6 = ['a_R_ref', 'a_ref', 'du_t', 'dtau_nt', 'du_t2', 'dtau_nt2', 'sensor_ptot', 'sensor_vt', &
                                & 'sensor_tnt', 'sensor_combined', 'idx_phys']
                            #:if HYPO
                                #:set _hllc_priv = '[' + ', '.join(_hllc_s1 + _hllc_s2 + _hllc_s3 + _hllc_s4 + _hllc_s5 + _hllc_e1 &
                                                                   & + _hllc_e2 + _hllc_e3 + _hllc_e4 + _hllc_e5 + _hllc_e6) + ']'
                                #:set _hllc_arr = '[' + ', '.join(_hllc_a1 + _hllc_a2 + _hllc_ea) + ']'
                            #:else
                                #:set _hllc_priv = '[' + ', '.join(_hllc_s1 + _hllc_s2 + _hllc_s3 + _hllc_s4 + _hllc_s5) + ']'
                                #:set _hllc_arr = '[' + ', '.join(_hllc_a1 + _hllc_a2) + ']'
                            #:endif
                            ! Identical calls on purpose: offload kernels are named by the .fpp line of their GPU_PARALLEL_LOOP, so
                            ! a shared call gives both emissions one name and amdflang launches the wrong one (still on AFAR 24.4:
                            ! merged, non-hypo cases fault in this kernel). Do not merge.
                            #:if HYPO
                                $:GPU_PARALLEL_LOOP(collapse=3, private=_hllc_priv, privateArrays=_hllc_arr, &
                                                    & copyin='[is1, is2, is3]')
                            #:else
                                $:GPU_PARALLEL_LOOP(collapse=3, private=_hllc_priv, privateArrays=_hllc_arr, &
                                                    & copyin='[is1, is2, is3]')
                            #:endif
                            do l = ${Z_BND}$%beg, ${Z_BND}$%end
                                do k = ${Y_BND}$%beg, ${Y_BND}$%end
                                    do j = ${X_BND}$%beg, ${X_BND}$%end
                                        vel_L_rms = 0._wp; vel_R_rms = 0._wp
                                        rho_L = 0._wp; rho_R = 0._wp
                                        gamma_L = 0._wp; gamma_R = 0._wp
                                        pi_inf_L = 0._wp; pi_inf_R = 0._wp
                                        qv_L = 0._wp; qv_R = 0._wp
                                        alpha_L_sum = 0._wp; alpha_R_sum = 0._wp

                                        $:GPU_LOOP(parallelism='[seq]')
                                        do i = 1, num_fluids
                                            alpha_L(i) = qL_prim_rs_vf(${SF('')}$, eqn_idx%E + i)
                                            alpha_R(i) = qR_prim_rs_vf(${SF(' + 1')}$, eqn_idx%E + i)
                                        end do

                                        $:GPU_LOOP(parallelism='[seq]')
                                        do i = 1, num_dims
                                            vel_L(i) = qL_prim_rs_vf(${SF('')}$, eqn_idx%cont%end + i)
                                            vel_R(i) = qR_prim_rs_vf(${SF(' + 1')}$, eqn_idx%cont%end + i)
                                            vel_L_rms = vel_L_rms + vel_L(i)**2._wp
                                            vel_R_rms = vel_R_rms + vel_R(i)**2._wp
                                        end do

                                        pres_L = qL_prim_rs_vf(${SF('')}$, eqn_idx%E)
                                        pres_R = qR_prim_rs_vf(${SF(' + 1')}$, eqn_idx%E)

                                        #:if not HYPO
                                            ! Balanced-force CSF: the face capillary pressure sigma*kappa_f*c of each side. The wave
                                            ! speeds and the momentum flux take the pressure less it, the energy and the sound
                                            ! speed the pressure itself.
                                            csf_dp_L = 0._wp; csf_dp_R = 0._wp
                                            if (surface_tension) then
                                                if (surface_tension_model == surface_tension_model_csf) then
                                                    csf_dp_L = sigma*f_csf_face_kappa(${NORM_DIR}$, ${SF('')}$)
                                                    csf_dp_R = csf_dp_L*qR_prim_rs_vf(${SF(' + 1')}$, eqn_idx%c)
                                                    csf_dp_L = csf_dp_L*qL_prim_rs_vf(${SF('')}$, eqn_idx%c)
                                                end if
                                            end if
                                        #:endif

                                        #:if HYPO
                                            $:GPU_LOOP(parallelism='[seq]')
                                            do i = 1, eqn_idx%stress%end - eqn_idx%stress%beg + 1
                                                tau_e_L(i) = qL_prim_rs_vf(${SF('')}$, eqn_idx%stress%beg - 1 + i)
                                                tau_e_R(i) = qR_prim_rs_vf(${SF(' + 1')}$, eqn_idx%stress%beg - 1 + i)
                                            end do

                                            ! Map physical-basis arrays to directional aliases via stress_perm/dir_idx
                                            u_n_L = vel_L(dir_idx(1)); u_n_R = vel_R(dir_idx(1))
                                            tau_nn_L = tau_e_L(stress_perm(1)); tau_nn_R = tau_e_R(stress_perm(1))
                                            if (n > 0) then
                                                u_t_L = vel_L(dir_idx(2)); u_t_R = vel_R(dir_idx(2))
                                                tau_nt_L = tau_e_L(stress_perm(2)); tau_nt_R = tau_e_R(stress_perm(2))
                                                tau_tt_L = tau_e_L(stress_perm(3)); tau_tt_R = tau_e_R(stress_perm(3))
                                            end if
                                            if (p > 0) then
                                                u_t2_L = vel_L(dir_idx(3)); u_t2_R = vel_R(dir_idx(3))
                                                tau_nt2_L = tau_e_L(stress_perm(4)); tau_nt2_R = tau_e_R(stress_perm(4))
                                                tau_t1t2_L = tau_e_L(stress_perm(5)); tau_t1t2_R = tau_e_R(stress_perm(5))
                                                tau_t2t2_L = tau_e_L(stress_perm(6)); tau_t2t2_R = tau_e_R(stress_perm(6))
                                            end if
                                            pres_tot_L = pres_L - tau_nn_L
                                            pres_tot_R = pres_R - tau_nn_R
                                            if (cyl_coord) then
                                                tau_qq_L = tau_e_L(eqn_idx%stress%end - eqn_idx%stress%beg + 1)
                                                tau_qq_R = tau_e_R(eqn_idx%stress%end - eqn_idx%stress%beg + 1)
                                            else
                                                tau_qq_L = 0._wp
                                                tau_qq_R = 0._wp
                                            end if
                                        #:endif

                                        ! Change this by splitting it into the cases present in the bubbles_euler
                                        if (mpp_lim) then
                                            $:GPU_LOOP(parallelism='[seq]')
                                            do i = 1, num_fluids
                                                qL_prim_rs_vf(${SF('')}$, i) = max(0._wp, qL_prim_rs_vf(${SF('')}$, i))
                                                qL_prim_rs_vf(${SF('')}$, eqn_idx%E + i) = min(max(0._wp, &
                                                              & qL_prim_rs_vf(${SF('')}$, eqn_idx%E + i)), 1._wp)
                                                qR_prim_rs_vf(${SF(' + 1')}$, i) = max(0._wp, qR_prim_rs_vf(${SF(' + 1')}$, i))
                                                qR_prim_rs_vf(${SF(' + 1')}$, eqn_idx%E + i) = min(max(0._wp, &
                                                              & qR_prim_rs_vf(${SF(' + 1')}$, eqn_idx%E + i)), 1._wp)
                                                alpha_L_sum = alpha_L_sum + qL_prim_rs_vf(${SF('')}$, eqn_idx%E + i)
                                                alpha_R_sum = alpha_R_sum + qR_prim_rs_vf(${SF(' + 1')}$, eqn_idx%E + i)
                                            end do

                                            $:GPU_LOOP(parallelism='[seq]')
                                            do i = 1, num_fluids
                                                qL_prim_rs_vf(${SF('')}$, eqn_idx%E + i) = qL_prim_rs_vf(${SF('')}$, &
                                                              & eqn_idx%E + i)/max(alpha_L_sum, sgm_eps)
                                                qR_prim_rs_vf(${SF(' + 1')}$, eqn_idx%E + i) = qR_prim_rs_vf(${SF(' + 1')}$, &
                                                              & eqn_idx%E + i)/max(alpha_R_sum, sgm_eps)
                                            end do
                                        end if

                                        ! Post-limiter loads for the mixture properties; alpha_L/R keep the pre-limiter loads used
                                        ! downstream
                                        $:GPU_LOOP(parallelism='[seq]')
                                        do i = 1, num_fluids
                                            alpha_rho_L(i) = qL_prim_rs_vf(${SF('')}$, i)
                                            alpha_rho_R(i) = qR_prim_rs_vf(${SF(' + 1')}$, i)
                                            alpha_lim_L(i) = qL_prim_rs_vf(${SF('')}$, eqn_idx%E + i)
                                            alpha_lim_R(i) = qR_prim_rs_vf(${SF(' + 1')}$, eqn_idx%E + i)
                                        end do

                                        call s_compute_mixture_coefficients(alpha_rho_L, alpha_lim_L, rho_L, gamma_L, pi_inf_L, &
                                                                            & qv_L)
                                        call s_compute_mixture_coefficients(alpha_rho_R, alpha_lim_R, rho_R, gamma_R, pi_inf_R, &
                                                                            & qv_R)

                                        if (viscous) then
                                            call s_compute_interface_reynolds(alpha_L, Re_L)
                                            call s_compute_interface_reynolds(alpha_R, Re_R)
                                        end if

                                        if (chemistry) then
                                            c_sum_Yi_Phi = 0.0_wp
                                            $:GPU_LOOP(parallelism='[seq]')
                                            do i = eqn_idx%species%beg, eqn_idx%species%end
                                                Ys_L(i - eqn_idx%species%beg + 1) = qL_prim_rs_vf(${SF('')}$, i)
                                                Ys_R(i - eqn_idx%species%beg + 1) = qR_prim_rs_vf(${SF(' + 1')}$, i)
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
                                                !> gamma_method = 1: Ref. Section 2.3.1 Formulation of doi:10.7907/ZKW8-ES97.
                                                Gamma_iL(1:num_species) = Cp_iL(1:num_species)/(Cp_iL(1:num_species) - 1.0_wp)
                                                Gamma_iR(1:num_species) = Cp_iR(1:num_species)/(Cp_iR(1:num_species) - 1.0_wp)

                                                gamma_L = sum(Xs_L(1:num_species)/(Gamma_iL(1:num_species) - 1.0_wp))
                                                gamma_R = sum(Xs_R(1:num_species)/(Gamma_iR(1:num_species) - 1.0_wp))
                                            else if (chem_params%gamma_method == 2) then
                                                !> gamma_method = 2: c_p / c_v where c_p, c_v are specific heats.
                                                Gamm_L = Cp_L/Cv_L; Gamm_R = Cp_R/Cv_R
                                                gamma_L = 1.0_wp/(Gamm_L - 1.0_wp); gamma_R = 1.0_wp/(Gamm_R - 1.0_wp)
                                            end if

                                            E_L = rho_L*E_L + 5.e-1*rho_L*vel_L_rms
                                            E_R = rho_R*E_R + 5.e-1*rho_R*vel_R_rms
                                            H_L = (E_L + pres_L)/rho_L
                                            H_R = (E_R + pres_R)/rho_R
                                        else
                                            call s_compute_energy(pres_L, alpha_rho_L, alpha_lim_L, vel_L_rms, E_L)
                                            call s_compute_energy(pres_R, alpha_rho_R, alpha_lim_R, vel_R_rms, E_R)

                                            H_L = (E_L + pres_L)/rho_L
                                            H_R = (E_R + pres_R)/rho_R
                                        end if

                                        #:if HYPO
                                            ! ENERGY ADJUSTMENTS FOR HYPOELASTIC ENERGY
                                            $:GPU_LOOP(parallelism='[seq]')
                                            do i = 1, eqn_idx%stress%end - eqn_idx%stress%beg + 1
                                                tau_e_L(i) = qL_prim_rs_vf(${SF('')}$, eqn_idx%stress%beg - 1 + i)
                                                tau_e_R(i) = qR_prim_rs_vf(${SF(' + 1')}$, eqn_idx%stress%beg - 1 + i)
                                            end do
                                            damage_L = 0._wp; damage_R = 0._wp
                                            if (cont_damage) then
                                                damage_L = qL_prim_rs_vf(${SF('')}$, eqn_idx%damage)
                                                damage_R = qR_prim_rs_vf(${SF(' + 1')}$, eqn_idx%damage)
                                            end if

                                            call s_compute_hypoelastic_interface_energy(num_fluids, alpha_L, alpha_R, damage_L, &
                                                & damage_R, tau_e_L, tau_e_R, G_L, G_R, E_L, E_R)
                                            ! The acoustic EOS sound speed is based on thermal/kinetic enthalpy. The
                                            ! hypoelastic stress energy remains in E_L/E_R for the conservative state,
                                            ! but must not inflate the base acoustic sound speed used below, so H_L/H_R
                                            ! keep their pre-adjustment values here.
                                        #:else
                                            H_L = (E_L + pres_L)/rho_L
                                            H_R = (E_R + pres_R)/rho_R
                                        #:endif

                                        ! Only the pressure-based wave-speed estimate reads the averaged state, and the Roe
                                        ! average costs eight square roots per face.
                                        if (wave_speeds == wave_speeds_pressure) then
                                            call s_compute_average_state(rho_L, rho_R, vel_L, vel_R, H_L, H_R, gamma_L, gamma_R, &
                                                                         & qv_L, qv_R, rho_avg, vel_avg_rms, H_avg, gamma_avg, &
                                                                         & qv_avg)
                                            if (chemistry .and. avg_state == avg_state_roe) then
                                                R_species(1:num_species) = gas_constant/molecular_weights
                                                call get_species_enthalpies_rt(T_L, h_iL)
                                                call get_species_enthalpies_rt(T_R, h_iR)
                                                h_iL(1:num_species) = h_iL(1:num_species)*R_species(1:num_species)*T_L
                                                h_iR(1:num_species) = h_iR(1:num_species)*R_species(1:num_species)*T_R
                                                call s_compute_chemistry_average_state(rho_L, rho_R, T_L, T_R, Ys_L, Ys_R, &
                                                                                       & R_species, h_iL, h_iR, Cp_iL, Cp_iR, &
                                                                                       & vel_avg_rms, gamma_avg, c_sum_Yi_Phi)
                                            end if
                                        end if

                                        call s_compute_speed_of_sound(pres_L, rho_L, gamma_L, pi_inf_L, alpha_L, c_L, alpha_rho_L)

                                        call s_compute_speed_of_sound(pres_R, rho_R, gamma_R, pi_inf_R, alpha_R, c_R, alpha_rho_R)

                                        ! Only the pressure-based wave-speed estimate reads the averaged state, and building it
                                        ! costs eight square roots per face under the Roe average.
                                        if (wave_speeds == wave_speeds_pressure) then
                                            call s_compute_speed_of_sound_avg(pres_R, rho_avg, gamma_avg, pi_inf_R, qv_avg, &
                                                                              & vel_avg_rms, H_avg, c_sum_Yi_Phi, alpha_R, c_avg, &
                                                                              & alpha_rho_R)
                                        end if

                                        if (viscous) then
                                            if (chemistry) then
                                                call compute_viscosity_and_inversion(T_L, Ys_L, T_R, Ys_R, Re_L(1), Re_R(1))
                                            end if
                                            $:GPU_LOOP(parallelism='[seq]')
                                            do i = 1, 2
                                                Re_avg_rs_vf(${SF('')}$, i) = 2._wp/(1._wp/Re_L(i) + 1._wp/Re_R(i))
                                            end do
                                        end if

                                        ! Low Mach correction
                                        if (low_Mach == 2) then
                                            call s_apply_low_Mach_velocity(vel_L_rms, vel_R_rms, c_L, c_R, vel_L(dir_idx(1)), &
                                                                           & vel_R(dir_idx(1)))
                                        end if

                                        #:if not HYPO
                                            pres_L = pres_L - csf_dp_L
                                            pres_R = pres_R - csf_dp_R
                                        #:endif

                                        if (wave_speeds == wave_speeds_direct) then
                                            #:if HYPO
                                                ! Elastic wave speed, Rodriguez et al. JCP (2019)
                                                s_L = min(vel_L(dir_idx(1)) - f_elastic_signal_speed(c_L, G_L, &
                                                          & tau_e_L(dir_idx_tau(1)), rho_L), &
                                                          & vel_R(dir_idx(1)) - f_elastic_signal_speed(c_R, G_R, &
                                                          & tau_e_R(dir_idx_tau(1)), rho_R))
                                                s_R = max(vel_R(dir_idx(1)) + f_elastic_signal_speed(c_R, G_R, &
                                                          & tau_e_R(dir_idx_tau(1)), rho_R), &
                                                          & vel_L(dir_idx(1)) + f_elastic_signal_speed(c_L, G_L, &
                                                          & tau_e_L(dir_idx_tau(1)), rho_L))
                                                s_S = (pres_R - tau_e_R(dir_idx_tau(1)) - pres_L + tau_e_L(dir_idx_tau(1)) &
                                                       & + rho_L*vel_L(dir_idx(1))*(s_L - vel_L(dir_idx(1))) &
                                                       & - rho_R*vel_R(dir_idx(1))*(s_R - vel_R(dir_idx(1))))/(rho_L*(s_L &
                                                       & - vel_L(dir_idx(1))) - rho_R*(s_R - vel_R(dir_idx(1))))
                                            #:else
                                                s_L = min(vel_L(dir_idx(1)) - c_L, vel_R(dir_idx(1)) - c_R)
                                                s_R = max(vel_R(dir_idx(1)) + c_R, vel_L(dir_idx(1)) + c_L)
                                                s_S = (pres_R - pres_L + rho_L*vel_L(dir_idx(1))*(s_L - vel_L(dir_idx(1))) &
                                                       & - rho_R*vel_R(dir_idx(1))*(s_R - vel_R(dir_idx(1))))/(rho_L*(s_L &
                                                       & - vel_L(dir_idx(1))) - rho_R*(s_R - vel_R(dir_idx(1))))
                                            #:endif
                                        else if (wave_speeds == wave_speeds_pressure) then
                                            pres_SL = 5.e-1_wp*(pres_L + pres_R + rho_avg*c_avg*(vel_L(dir_idx(1)) &
                                                                & - vel_R(dir_idx(1))))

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

                                            s_L = vel_L(dir_idx(1)) - c_L*Ms_L
                                            s_R = vel_R(dir_idx(1)) + c_R*Ms_R

                                            s_S = 5.e-1_wp*((vel_L(dir_idx(1)) + vel_R(dir_idx(1))) + (pres_L - pres_R) &
                                                            & /(rho_avg*c_avg))
                                        end if

                                        ! follows Einfeldt et al. s_M/P = min/max(0.,s_L/R)
                                        ! s_M/s_L and s_P/s_R as merges: they are 0/0 at a sonic face (s_L or s_R = 0, reached in
                                        ! single precision)
                                        s_M = min(0._wp, s_L); s_P = max(0._wp, s_R)

                                        ! goes with q_star_L/R = xi_L/R * (variable) xi_L/R = ( ( s_L/R - u_L/R )/(s_L/R - s_star) )
                                        xi_L = (s_L - vel_L(dir_idx(1)))/min(s_L - s_S, -sgm_eps)
                                        xi_R = (s_R - vel_R(dir_idx(1)))/max(s_R - s_S, sgm_eps)
                                        ! xi_L/R - 1 = (s_S - u_L/R)/(s_L/R - s_star): avoids cancellation when xi \approx 1
                                        xi_L_m1 = (s_S - vel_L(dir_idx(1)))/min(s_L - s_S, -sgm_eps)
                                        xi_R_m1 = (s_S - vel_R(dir_idx(1)))/max(s_R - s_S, sgm_eps)

                                        ! goes with numerical velocity in x/y/z directions xi_P/M = 0.5 +/m sgn(0.5,s_star)
                                        xi_M = (5.e-1_wp + sign(5.e-1_wp, s_S))
                                        xi_P = (5.e-1_wp - sign(5.e-1_wp, s_S))

                                        ! Low Mach correction
                                        pcorr = f_low_Mach_pcorr_hllc(vel_L_rms, vel_R_rms, c_L, c_R, rho_L, rho_R, s_L, s_R, &
                                                                      & vel_L(dir_idx(1)), vel_R(dir_idx(1)))

                                        #:if HYPO
                                            if (n == 0) then
                                                u_t_L = 0._wp; u_t_R = 0._wp
                                                tau_nt_L = 0._wp; tau_nt_R = 0._wp
                                            end if
                                            if (p == 0) then
                                                u_t2_L = 0._wp; u_t2_R = 0._wp
                                                tau_nt2_L = 0._wp; tau_nt2_R = 0._wp
                                            end if
                                            A_L = rho_L*(s_L - vel_L(dir_idx(1)))
                                            A_R = rho_R*(s_R - vel_R(dir_idx(1)))
                                            denom_A = A_R - A_L
                                            u_t_star = (A_R*u_t_R - A_L*u_t_L + (tau_nt_R - tau_nt_L))/(denom_A + sgm_eps)
                                            tau_nt_star = (A_R*tau_nt_R - A_L*tau_nt_L)/(denom_A + sgm_eps)
                                            u_t2_star = (A_R*u_t2_R - A_L*u_t2_L + (tau_nt2_R - tau_nt2_L))/(denom_A + sgm_eps)
                                            tau_nt2_star = (A_R*tau_nt2_R - A_L*tau_nt2_L)/(denom_A + sgm_eps)
                                            pres_tot_star = pres_tot_L + A_L*(s_S - vel_L(dir_idx(1)))
                                        #:endif

                                        ! COMPUTING THE HLLC FLUXES MASS FLUX.
                                        $:GPU_LOOP(parallelism='[seq]')
                                        do i = 1, eqn_idx%cont%end
                                            flux_rs_vf(${SF('')}$, i) = xi_M*qL_prim_rs_vf(${SF('')}$, &
                                                       & i)*(vel_L(dir_idx(1)) + s_M*xi_L_m1) &
                                                       & + xi_P*qR_prim_rs_vf(${SF(' + 1')}$, i)*(vel_R(dir_idx(1)) + s_P*xi_R_m1)
                                        end do

                                        #:if HYPO
                                            flux_rs_vf(${SF('')}$, &
                                                       & eqn_idx%cont%end + dir_idx(1)) = xi_M*(rho_L*(vel_L(dir_idx(1)) &
                                                       & *vel_L(dir_idx(1)) + s_M*(xi_L*s_S - vel_L(dir_idx(1)))) + pres_tot_L) &
                                                       & + xi_P*(rho_R*(vel_R(dir_idx(1))*vel_R(dir_idx(1)) + s_P*(xi_R*s_S &
                                                       & - vel_R(dir_idx(1)))) + pres_tot_R) + merge(1._wp, 0._wp, &
                                                       & s_L < 0._wp)*merge(1._wp, 0._wp, s_R > 0._wp)*pcorr
                                            if (n > 0) then
                                                flux_rs_vf(${SF('')}$, &
                                                           & eqn_idx%cont%end + dir_idx(2)) = xi_M*(rho_L*(vel_L(dir_idx(1)) &
                                                           & *u_t_L + s_M*(xi_L*u_t_star - u_t_L)) - tau_nt_L) &
                                                           & + xi_P*(rho_R*(vel_R(dir_idx(1))*u_t_R + s_P*(xi_R*u_t_star - u_t_R)) &
                                                           & - tau_nt_R)
                                            end if
                                            if (p > 0) then
                                                flux_rs_vf(${SF('')}$, &
                                                           & eqn_idx%cont%end + dir_idx(3)) = xi_M*(rho_L*(vel_L(dir_idx(1)) &
                                                           & *u_t2_L + s_M*(xi_L*u_t2_star - u_t2_L)) - tau_nt2_L) &
                                                           & + xi_P*(rho_R*(vel_R(dir_idx(1))*u_t2_R + s_P*(xi_R*u_t2_star &
                                                           & - u_t2_R)) - tau_nt2_R)
                                            end if

                                            flux_rs_vf(${SF('')}$, &
                                                       & eqn_idx%E) = xi_M*((E_L + pres_tot_L)*vel_L(dir_idx(1)) - u_t_L*tau_nt_L &
                                                       & - u_t2_L*tau_nt2_L + s_M*(xi_L*(E_L + (s_S - vel_L(dir_idx(1))) &
                                                       & *(rho_L*s_S + pres_tot_L/(s_L - vel_L(dir_idx(1)))) + (u_t_L*tau_nt_L &
                                                       & - u_t_star*tau_nt_star)/(s_L - vel_L(dir_idx(1))) + (u_t2_L*tau_nt2_L &
                                                       & - u_t2_star*tau_nt2_star)/(s_L - vel_L(dir_idx(1)))) - E_L)) &
                                                       & + xi_P*((E_R + pres_tot_R)*vel_R(dir_idx(1)) - u_t_R*tau_nt_R &
                                                       & - u_t2_R*tau_nt2_R + s_P*(xi_R*(E_R + (s_S - vel_R(dir_idx(1))) &
                                                       & *(rho_R*s_S + pres_tot_R/(s_R - vel_R(dir_idx(1)))) + (u_t_R*tau_nt_R &
                                                       & - u_t_star*tau_nt_star)/(s_R - vel_R(dir_idx(1))) + (u_t2_R*tau_nt2_R &
                                                       & - u_t2_star*tau_nt2_star)/(s_R - vel_R(dir_idx(1)))) - E_R)) &
                                                       & + merge(1._wp, 0._wp, s_L < 0._wp)*merge(1._wp, 0._wp, &
                                                       & s_R > 0._wp)*pcorr*s_S

                                            if (n == 0) then
                                                flux_rs_vf(${SF('')}$, &
                                                           & eqn_idx%stress%beg) = xi_M*rho_L*tau_nn_L*(vel_L(dir_idx(1)) &
                                                           & + s_M*(xi_L - 1._wp)) + xi_P*rho_R*tau_nn_R*(vel_R(dir_idx(1)) &
                                                           & + s_P*(xi_R - 1._wp))
                                            else if (p == 0) then
                                                if (dir_idx(1) == 1) then
                                                    flux_rs_vf(${SF('')}$, &
                                                               & eqn_idx%stress%beg) = xi_M*rho_L*tau_nn_L*(vel_L(dir_idx(1)) &
                                                               & + s_M*(xi_L - 1._wp)) + xi_P*rho_R*tau_nn_R*(vel_R(dir_idx(1)) &
                                                               & + s_P*(xi_R - 1._wp))
                                                    flux_rs_vf(${SF('')}$, &
                                                               & eqn_idx%stress%beg + 1) = xi_M*(rho_L*vel_L(dir_idx(1))*tau_nt_L &
                                                               & + s_M*(rho_L*xi_L*tau_nt_star - rho_L*tau_nt_L)) &
                                                               & + xi_P*(rho_R*vel_R(dir_idx(1))*tau_nt_R &
                                                               & + s_P*(rho_R*xi_R*tau_nt_star - rho_R*tau_nt_R))
                                                    flux_rs_vf(${SF('')}$, &
                                                               & eqn_idx%stress%beg + 2) = xi_M*rho_L*tau_tt_L*(vel_L(dir_idx(1)) &
                                                               & + s_M*(xi_L - 1._wp)) + xi_P*rho_R*tau_tt_R*(vel_R(dir_idx(1)) &
                                                               & + s_P*(xi_R - 1._wp))
                                                else
                                                    flux_rs_vf(${SF('')}$, &
                                                               & eqn_idx%stress%beg + 2) = xi_M*rho_L*tau_nn_L*(vel_L(dir_idx(1)) &
                                                               & + s_M*(xi_L - 1._wp)) + xi_P*rho_R*tau_nn_R*(vel_R(dir_idx(1)) &
                                                               & + s_P*(xi_R - 1._wp))
                                                    flux_rs_vf(${SF('')}$, &
                                                               & eqn_idx%stress%beg + 1) = xi_M*(rho_L*vel_L(dir_idx(1))*tau_nt_L &
                                                               & + s_M*(rho_L*xi_L*tau_nt_star - rho_L*tau_nt_L)) &
                                                               & + xi_P*(rho_R*vel_R(dir_idx(1))*tau_nt_R &
                                                               & + s_P*(rho_R*xi_R*tau_nt_star - rho_R*tau_nt_R))
                                                    flux_rs_vf(${SF('')}$, &
                                                               & eqn_idx%stress%beg) = xi_M*rho_L*tau_tt_L*(vel_L(dir_idx(1)) &
                                                               & + s_M*(xi_L - 1._wp)) + xi_P*rho_R*tau_tt_R*(vel_R(dir_idx(1)) &
                                                               & + s_P*(xi_R - 1._wp))
                                                end if
                                            else
                                                flux_rs_vf(${SF('')}$, &
                                                           & eqn_idx%stress%beg - 1 + stress_perm(1)) &
                                                           & = xi_M*rho_L*tau_nn_L*(vel_L(dir_idx(1)) + s_M*(xi_L - 1._wp)) &
                                                           & + xi_P*rho_R*tau_nn_R*(vel_R(dir_idx(1)) + s_P*(xi_R - 1._wp))
                                                flux_rs_vf(${SF('')}$, &
                                                           & eqn_idx%stress%beg - 1 + stress_perm(2)) &
                                                           & = xi_M*(rho_L*vel_L(dir_idx(1))*tau_nt_L &
                                                           & + s_M*(rho_L*xi_L*tau_nt_star - rho_L*tau_nt_L)) &
                                                           & + xi_P*(rho_R*vel_R(dir_idx(1))*tau_nt_R &
                                                           & + s_P*(rho_R*xi_R*tau_nt_star - rho_R*tau_nt_R))
                                                flux_rs_vf(${SF('')}$, &
                                                           & eqn_idx%stress%beg - 1 + stress_perm(4)) &
                                                           & = xi_M*(rho_L*vel_L(dir_idx(1))*tau_nt2_L &
                                                           & + s_M*(rho_L*xi_L*tau_nt2_star - rho_L*tau_nt2_L)) &
                                                           & + xi_P*(rho_R*vel_R(dir_idx(1))*tau_nt2_R &
                                                           & + s_P*(rho_R*xi_R*tau_nt2_star - rho_R*tau_nt2_R))
                                                flux_rs_vf(${SF('')}$, &
                                                           & eqn_idx%stress%beg - 1 + stress_perm(3)) &
                                                           & = xi_M*rho_L*tau_tt_L*(vel_L(dir_idx(1)) + s_M*(xi_L - 1._wp)) &
                                                           & + xi_P*rho_R*tau_tt_R*(vel_R(dir_idx(1)) + s_P*(xi_R - 1._wp))
                                                flux_rs_vf(${SF('')}$, &
                                                           & eqn_idx%stress%beg - 1 + stress_perm(6)) &
                                                           & = xi_M*rho_L*tau_t2t2_L*(vel_L(dir_idx(1)) + s_M*(xi_L - 1._wp)) &
                                                           & + xi_P*rho_R*tau_t2t2_R*(vel_R(dir_idx(1)) + s_P*(xi_R - 1._wp))
                                                flux_rs_vf(${SF('')}$, &
                                                           & eqn_idx%stress%beg - 1 + stress_perm(5)) &
                                                           & = xi_M*rho_L*tau_t1t2_L*(vel_L(dir_idx(1)) + s_M*(xi_L - 1._wp)) &
                                                           & + xi_P*rho_R*tau_t1t2_R*(vel_R(dir_idx(1)) + s_P*(xi_R - 1._wp))
                                            end if
                                            if (cyl_coord) then
                                                flux_rs_vf(${SF('')}$, &
                                                           & eqn_idx%stress%end) = xi_M*rho_L*tau_qq_L*(vel_L(dir_idx(1)) &
                                                           & + s_M*(xi_L - 1._wp)) + xi_P*rho_R*tau_qq_R*(vel_R(dir_idx(1)) &
                                                           & + s_P*(xi_R - 1._wp))
                                            end if

                                            ! Damage flux: U_D = m_s*D (damageable-solid partial mass)
                                            if (cont_damage) then
                                                solid_partial_density_L = 0._wp; solid_partial_density_R = 0._wp
                                                $:GPU_LOOP(parallelism='[seq]')
                                                do i = 1, num_fluids
                                                    if (Gs_rs(i) > verysmall) then
                                                        solid_partial_density_L = solid_partial_density_L + alpha_rho_L(i)
                                                        solid_partial_density_R = solid_partial_density_R + alpha_rho_R(i)
                                                    end if
                                                end do
                                                flux_rs_vf(${SF('')}$, &
                                                           & eqn_idx%damage) &
                                                           & = xi_M*solid_partial_density_L*damage_L*(vel_L(dir_idx(1)) &
                                                           & + s_M*(xi_L - 1._wp)) &
                                                           & + xi_P*solid_partial_density_R*damage_R*(vel_R(dir_idx(1)) &
                                                           & + s_P*(xi_R - 1._wp))
                                            end if

                                            if (s_L >= 0._wp) then
                                                u_n_HLLC = vel_L(dir_idx(1)); u_t_HLLC = u_t_L; u_t2_HLLC = u_t2_L
                                            else if (s_R <= 0._wp) then
                                                u_n_HLLC = vel_R(dir_idx(1)); u_t_HLLC = u_t_R; u_t2_HLLC = u_t2_R
                                            else
                                                u_n_HLLC = s_S*(xi_M*xi_L + xi_P*xi_R); u_t_HLLC = u_t_star; u_t2_HLLC = u_t2_star
                                            end if
                                            nc_iface_vel_rs_vf(${SF('')}$, dir_idx(1)) = u_n_HLLC
                                            if (n > 0) nc_iface_vel_rs_vf(${SF('')}$, dir_idx(2)) = u_t_HLLC
                                            if (p > 0) nc_iface_vel_rs_vf(${SF('')}$, dir_idx(3)) = u_t2_HLLC
                                        #:else
                                            $:GPU_LOOP(parallelism='[seq]')
                                            do i = 1, num_dims
                                                ! MOMENTUM FLUX. identity: xi*(dir_flg*s_S+(1-dir_flg)*u_i)-u_i =
                                                ! (dir_flg*s_L/R+(1-dir_flg)*u_i)*xi_m1
                                                flux_rs_vf(${SF('')}$, &
                                                           & eqn_idx%cont%end + dir_idx(i)) = xi_M*(rho_L*(vel_L(dir_idx(1)) &
                                                           & *vel_L(dir_idx(i)) + s_M*(dir_flg(dir_idx(i))*s_L + (1._wp &
                                                           & - dir_flg(dir_idx(i)))*vel_L(dir_idx(i)))*xi_L_m1) &
                                                           & + dir_flg(dir_idx(i))*(pres_L)) + xi_P*(rho_R*(vel_R(dir_idx(1)) &
                                                           & *vel_R(dir_idx(i)) + s_P*(dir_flg(dir_idx(i))*s_R + (1._wp &
                                                           & - dir_flg(dir_idx(i)))*vel_R(dir_idx(i)))*xi_R_m1) &
                                                           & + dir_flg(dir_idx(i))*(pres_R)) + merge(1._wp, 0._wp, &
                                                           & s_L < 0._wp)*merge(1._wp, 0._wp, s_R > 0._wp)*dir_flg(dir_idx(i))*pcorr
                                            end do

                                            ! ENERGY FLUX. f = u*(E-\sigma), q = E, q_star = \xi*E+(s-u)(\rho s_star - \sigma/(s-u))
                                            ! xi*(E+expr)-E = E*xi_m1 + xi*expr avoids E*(xi-1) cancellation
                                            flux_rs_vf(${SF('')}$, &
                                                       & eqn_idx%E) = xi_M*(vel_L(dir_idx(1))*(E_L + pres_L) + s_M*(E_L*xi_L_m1 &
                                                       & + xi_L*(s_S - vel_L(dir_idx(1)))*(rho_L*s_S + pres_L/(s_L &
                                                       & - vel_L(dir_idx(1)))))) + xi_P*(vel_R(dir_idx(1))*(E_R + pres_R) &
                                                       & + s_P*(E_R*xi_R_m1 + xi_R*(s_S - vel_R(dir_idx(1)))*(rho_R*s_S &
                                                       & + pres_R/(s_R - vel_R(dir_idx(1)))))) + merge(1._wp, 0._wp, &
                                                       & s_L < 0._wp)*merge(1._wp, 0._wp, s_R > 0._wp)*pcorr*s_S

                                            ! Balanced-force CSF: the energy flux carries the physical pressure, so the capillary
                                            ! pressure goes back in, with the face velocity of the colour flux
                                            if (surface_tension) then
                                                if (surface_tension_model == surface_tension_model_csf) then
                                                    flux_rs_vf(${SF('')}$, eqn_idx%E) = flux_rs_vf(${SF('')}$, &
                                                               & eqn_idx%E) + xi_M*csf_dp_L*(vel_L(dir_idx(1)) + s_M*xi_L_m1) &
                                                               & + xi_P*csf_dp_R*(vel_R(dir_idx(1)) + s_P*xi_R_m1)
                                                    csf_pc_face%sf(${SF('')}$) = xi_M*csf_dp_L + xi_P*csf_dp_R
                                                end if
                                            end if
                                        #:endif

                                        ! VOLUME FRACTION FLUX.
                                        $:GPU_LOOP(parallelism='[seq]')
                                        do i = eqn_idx%adv%beg, eqn_idx%adv%end
                                            flux_rs_vf(${SF('')}$, i) = xi_M*qL_prim_rs_vf(${SF('')}$, &
                                                       & i)*(vel_L(dir_idx(1)) + s_M*xi_L_m1) &
                                                       & + xi_P*qR_prim_rs_vf(${SF(' + 1')}$, i)*(vel_R(dir_idx(1)) + s_P*xi_R_m1)
                                        end do

                                        ! VOLUME FRACTION SOURCE FLUX.
                                        vel_src_rs_vf(${SF('')}$, &
                                                      & dir_idx(1)) = xi_M*(vel_L(dir_idx(1)) + s_M*xi_L_m1) &
                                                      & + xi_P*(vel_R(dir_idx(1)) + s_P*xi_R_m1)
                                        $:VISC_TAN_VEL_SRC()

                                        ! COLOR FUNCTION FLUX
                                        if (surface_tension) then
                                            flux_rs_vf(${SF('')}$, eqn_idx%c) = xi_M*qL_prim_rs_vf(${SF('')}$, &
                                                       & eqn_idx%c)*(vel_L(dir_idx(1)) + s_M*xi_L_m1) &
                                                       & + xi_P*qR_prim_rs_vf(${SF(' + 1')}$, &
                                                       & eqn_idx%c)*(vel_R(dir_idx(1)) + s_P*xi_R_m1)
                                        end if

                                        flux_src_rs_vf(${SF('')}$, eqn_idx%adv%beg) = vel_src_rs_vf(${SF('')}$, dir_idx(1))

                                        if (chemistry) then
                                            $:GPU_LOOP(parallelism='[seq]')
                                            do i = eqn_idx%species%beg, eqn_idx%species%end
                                                Y_L = qL_prim_rs_vf(${SF('')}$, i)
                                                Y_R = qR_prim_rs_vf(${SF(' + 1')}$, i)

                                                flux_rs_vf(${SF('')}$, &
                                                           & i) = xi_M*rho_L*Y_L*(vel_L(dir_idx(1)) + s_M*xi_L_m1) &
                                                           & + xi_P*rho_R*Y_R*(vel_R(dir_idx(1)) + s_P*xi_R_m1)
                                                flux_src_rs_vf(${SF('')}$, i) = 0.0_wp
                                            end do
                                        end if

                                        ! ib_flux_wall: at a face between fluid and a flux-wall body the species, mass and energy
                                        ! fluxes are, with chemistry, the body cell's wall rates (s_ibm_correct_state) times its
                                        ! area share and the fluid cell's positivity factor, signed into the gas; without, an
                                        ! injection port's fluid at the face's Riemann velocity (other faces impermeable). The
                                        ! momentum flux keeps the pressure terms and replaces what the Riemann mass flux carried
                                        ! with the wall's blowing gas
                                        #:if not HYPO
                                            ib_fw = .false.
                                            if (ib_flux_wall) then
                                                ! an AMR fine slab's markers are ib_markers_fine
                                                if (ibw_fine) then
                                                    ib_fw = (ib_markers_fine%sf(${SF('')}$) == 0) &
                                                             & .neqv. (ib_markers_fine%sf(${SF(' + 1')}$) == 0)
                                                    fw_o = merge(0, 1, ib_markers_fine%sf(${SF('')}$) /= 0)
                                                else
                                                    ib_fw = (ib_markers%sf(${SF('')}$) == 0) .neqv. (ib_markers%sf(${SF(' + 1')}$) &
                                                             & == 0)
                                                    fw_o = merge(0, 1, ib_markers%sf(${SF('')}$) /= 0)
                                                end if
                                                if (ib_fw) ib_fw = ib_wall_src(ibw_a)%sf(${SF(' + fw_o')}$) > 0._wp
                                            end if
                                            if (ib_fw) then
                                                fw_a = real(1 - 2*fw_o, &
                                                            & wp)*ib_wall_src(ibw_a)%sf(${SF(' + fw_o')}$) &
                                                            & *ib_wall_theta%sf(${SF(' + 1 - fw_o')}$)
                                                fw_m = 0._wp
                                                if (chemistry) then
                                                    $:GPU_LOOP(parallelism='[seq]')
                                                    do i = 1, num_species
                                                        flux_rs_vf(${SF('')}$, &
                                                                   & eqn_idx%species%beg + i - 1) &
                                                                   & = fw_a*ib_wall_src(i)%sf(${SF(' + fw_o')}$)
                                                        fw_m = fw_m + flux_rs_vf(${SF('')}$, eqn_idx%species%beg + i - 1)
                                                    end do
                                                    flux_rs_vf(${SF('')}$, eqn_idx%cont%beg) = fw_m
                                                else
                                                    ! The injected fluid (ibw_f; 0 = impermeable) at its port volume fractions and
                                                    ! density (ibw_m), moving at this face's own Riemann velocity when that points
                                                    ! into the fluid (zero otherwise), which is also the face velocity of the
                                                    ! alpha*div(u) source: the fluxes then agree with the pressure field the solver
                                                    ! sees, and the port's flow rate is set through the ghost state (inj_tau)
                                                    fw_f = nint(ib_wall_src(ibw_f)%sf(${SF(' + fw_o')}$))
                                                    fw_v = 0._wp
                                                    if (fw_f > 0) fw_v = real(1 - 2*fw_o, wp)*max(real(1 - 2*fw_o, &
                                                        & wp)*flux_src_rs_vf(${SF('')}$, eqn_idx%adv%beg), 0._wp)
                                                    $:GPU_LOOP(parallelism='[seq]')
                                                    do i = 1, num_fluids
                                                        fw_al = 0._wp
                                                        if (fw_f > 0) fw_al = merge(1._wp - real(num_fluids - 1, &
                                                            & wp)*inj_alpha_trace, inj_alpha_trace, i == fw_f)
                                                        flux_rs_vf(${SF('')}$, &
                                                                   & eqn_idx%cont%beg + i - 1) &
                                                                   & = fw_al*fw_v*ib_wall_src(ibw_m)%sf(${SF(' + fw_o')}$)
                                                        flux_rs_vf(${SF('')}$, eqn_idx%adv%beg + i - 1) = fw_al*fw_v
                                                        fw_m = fw_m + flux_rs_vf(${SF('')}$, eqn_idx%cont%beg + i - 1)
                                                    end do
                                                    flux_src_rs_vf(${SF('')}$, eqn_idx%adv%beg) = fw_v
                                                end if
                                                $:GPU_LOOP(parallelism='[seq]')
                                                do i = 1, num_dims
                                                    flux_rs_vf(${SF('')}$, &
                                                               & eqn_idx%cont%end + i) = dir_flg(i)*(xi_M*pres_L + xi_P*pres_R &
                                                               & + merge(1._wp, 0._wp, s_L < 0._wp)*merge(1._wp, 0._wp, &
                                                               & s_R > 0._wp)*pcorr) + fw_m*ib_wall_src(ibw_u + i &
                                                               & - 1)%sf(${SF(' + fw_o')}$)
                                                end do
                                                if (chemistry) then
                                                    flux_rs_vf(${SF('')}$, &
                                                               & eqn_idx%E) = fw_a*ib_wall_src(ibw_e)%sf(${SF(' + fw_o')}$)
                                                else
                                                    flux_rs_vf(${SF('')}$, &
                                                               & eqn_idx%E) = fw_m*ib_wall_src(ibw_e)%sf(${SF(' + fw_o')}$)
                                                end if
                                            end if
                                        #:endif

                                        #:if HYPO
                                            ! HLLC-ADC blending for hypoelasticity
                                            if (riemann_hypo_ADC) then
                                                ! Build U_L, U_R and F_L, F_R in local-basis layout
                                                $:GPU_LOOP(parallelism='[seq]')
                                                do i = 1, num_fluids
                                                    U_L(i) = alpha_rho_L(i)
                                                    U_R(i) = alpha_rho_R(i)
                                                    U_L(eqn_idx%adv%beg - 1 + i) = alpha_L(i)
                                                    U_R(eqn_idx%adv%beg - 1 + i) = alpha_R(i)
                                                    F_L(i) = alpha_rho_L(i)*u_n_L
                                                    F_R(i) = alpha_rho_R(i)*u_n_R
                                                    F_L(eqn_idx%adv%beg - 1 + i) = alpha_L(i)*u_n_L
                                                    F_R(eqn_idx%adv%beg - 1 + i) = alpha_R(i)*u_n_R
                                                end do

                                                ! Momentum U/F in physical order via dir_idx
                                                U_L(eqn_idx%cont%end + dir_idx(1)) = rho_L*u_n_L
                                                U_R(eqn_idx%cont%end + dir_idx(1)) = rho_R*u_n_R
                                                F_L(eqn_idx%cont%end + dir_idx(1)) = rho_L*u_n_L*u_n_L + pres_tot_L
                                                F_R(eqn_idx%cont%end + dir_idx(1)) = rho_R*u_n_R*u_n_R + pres_tot_R
                                                if (n > 0) then
                                                    U_L(eqn_idx%cont%end + dir_idx(2)) = rho_L*u_t_L
                                                    U_R(eqn_idx%cont%end + dir_idx(2)) = rho_R*u_t_R
                                                    F_L(eqn_idx%cont%end + dir_idx(2)) = rho_L*u_n_L*u_t_L - tau_nt_L
                                                    F_R(eqn_idx%cont%end + dir_idx(2)) = rho_R*u_n_R*u_t_R - tau_nt_R
                                                end if
                                                if (p > 0) then
                                                    U_L(eqn_idx%cont%end + dir_idx(3)) = rho_L*u_t2_L
                                                    U_R(eqn_idx%cont%end + dir_idx(3)) = rho_R*u_t2_R
                                                    F_L(eqn_idx%cont%end + dir_idx(3)) = rho_L*u_n_L*u_t2_L - tau_nt2_L
                                                    F_R(eqn_idx%cont%end + dir_idx(3)) = rho_R*u_n_R*u_t2_R - tau_nt2_R
                                                end if

                                                U_L(eqn_idx%E) = E_L
                                                U_R(eqn_idx%E) = E_R
                                                F_L(eqn_idx%E) = (E_L + pres_tot_L)*u_n_L - u_t_L*tau_nt_L - u_t2_L*tau_nt2_L
                                                F_R(eqn_idx%E) = (E_R + pres_tot_R)*u_n_R - u_t_R*tau_nt_R - u_t2_R*tau_nt2_R

                                                ! Stress U/F in physical order via stress_perm: U = rho*tau, F = rho*u_n*tau
                                                $:GPU_LOOP(parallelism='[seq]')
                                                do i = 1, eqn_idx%stress%end - eqn_idx%stress%beg + 1 - merge(1, 0, cyl_coord)
                                                    idx_phys = eqn_idx%stress%beg - 1 + stress_perm(i)
                                                    U_L(idx_phys) = rho_L*tau_e_L(stress_perm(i))
                                                    U_R(idx_phys) = rho_R*tau_e_R(stress_perm(i))
                                                    F_L(idx_phys) = rho_L*u_n_L*tau_e_L(stress_perm(i))
                                                    F_R(idx_phys) = rho_R*u_n_R*tau_e_R(stress_perm(i))
                                                end do
                                                if (cyl_coord) then
                                                    U_L(eqn_idx%stress%end) = rho_L*tau_qq_L
                                                    U_R(eqn_idx%stress%end) = rho_R*tau_qq_R
                                                    F_L(eqn_idx%stress%end) = rho_L*u_n_L*tau_qq_L
                                                    F_R(eqn_idx%stress%end) = rho_R*u_n_R*tau_qq_R
                                                end if

                                                ! Compute F_HLL (physical order) and HLL trace velocities
                                                if (s_L >= 0._wp) then
                                                    $:GPU_LOOP(parallelism='[seq]')
                                                    do i = 1, sys_size
                                                        F_HLL(i) = F_L(i)
                                                    end do
                                                    u_n_HLL_trace = u_n_L; u_t_HLL_trace = u_t_L; u_t2_HLL_trace = u_t2_L
                                                else if (s_R <= 0._wp) then
                                                    $:GPU_LOOP(parallelism='[seq]')
                                                    do i = 1, sys_size
                                                        F_HLL(i) = F_R(i)
                                                    end do
                                                    u_n_HLL_trace = u_n_R; u_t_HLL_trace = u_t_R; u_t2_HLL_trace = u_t2_R
                                                else
                                                    $:GPU_LOOP(parallelism='[seq]')
                                                    do i = 1, sys_size
                                                        F_HLL(i) = (s_R*F_L(i) - s_L*F_R(i) + s_L*s_R*(U_R(i) - U_L(i)))/(s_R &
                                                              & - s_L + verysmall)
                                                    end do
                                                    u_n_HLL_trace = (s_R*u_n_L - s_L*u_n_R)/(s_R - s_L + verysmall)
                                                    u_t_HLL_trace = 0._wp; u_t2_HLL_trace = 0._wp
                                                    if (n > 0) u_t_HLL_trace = (s_R*u_t_L - s_L*u_t_R)/(s_R - s_L + verysmall)
                                                    if (p > 0) u_t2_HLL_trace = (s_R*u_t2_L - s_L*u_t2_R)/(s_R - s_L + verysmall)
                                                end if

                                                ! ADC sensor
                                                Sigma_L = pres_tot_L
                                                Sigma_R = pres_tot_R
                                                dSigma = Sigma_R - Sigma_L
                                                Sigma_ref = max(max(abs(Sigma_L), abs(Sigma_R)), verysmall)

                                                a_L_ref = sqrt(max(verysmall, c_L*c_L + ((4._wp/3._wp)*G_L + tau_nn_L)/rho_L))
                                                a_R_ref = sqrt(max(verysmall, c_R*c_R + ((4._wp/3._wp)*G_R + tau_nn_R)/rho_R))
                                                a_ref = max(max(a_L_ref, a_R_ref), verysmall)

                                                du_t = u_t_R - u_t_L
                                                dtau_nt = tau_nt_R - tau_nt_L
                                                du_t2 = u_t2_R - u_t2_L
                                                dtau_nt2 = tau_nt2_R - tau_nt2_L

                                                sensor_ptot = (dSigma*dSigma)/((ADC_kappa*Sigma_ref)**2 + verysmall)
                                                sensor_vt = (du_t*du_t + du_t2*du_t2)/((ADC_kappa*a_ref)**2 + verysmall)
                                                sensor_tnt = (dtau_nt*dtau_nt + dtau_nt2*dtau_nt2)/((ADC_kappa*Sigma_ref)**2 &
                                                              & + verysmall)

                                                sensor_combined = sensor_ptot + sensor_tnt + sensor_vt
                                                phi = exp(-(sensor_combined**ADC_power))

                                                ! Blend all flux components: F_HLL is in physical order
                                                $:GPU_LOOP(parallelism='[seq]')
                                                do i = 1, sys_size
                                                    flux_rs_vf(${SF('')}$, i) = F_HLL(i) + phi*(flux_rs_vf(${SF('')}$, &
                                                               & i) - F_HLL(i))
                                                end do

                                                ! Blend interface velocities (scalar HLL traces)
                                                u_n_HLLC = u_n_HLL_trace + phi*(u_n_HLLC - u_n_HLL_trace)
                                                u_t_HLLC = u_t_HLL_trace + phi*(u_t_HLLC - u_t_HLL_trace)
                                                u_t2_HLLC = u_t2_HLL_trace + phi*(u_t2_HLLC - u_t2_HLL_trace)

                                                ! Overwrite vel_src with blended velocities
                                                vel_src_rs_vf(${SF('')}$, dir_idx(1)) = u_n_HLLC
                                                if (n > 0) vel_src_rs_vf(${SF('')}$, dir_idx(2)) = u_t_HLLC
                                                if (p > 0) vel_src_rs_vf(${SF('')}$, dir_idx(3)) = u_t2_HLLC

                                                ! Update advection source flux with ADC-blended face-normal velocity
                                                flux_src_rs_vf(${SF('')}$, eqn_idx%adv%beg) = u_n_HLLC

                                                ! Overwrite nc_iface_vel with blended velocities
                                                nc_iface_vel_rs_vf(${SF('')}$, dir_idx(1)) = u_n_HLLC
                                                if (n > 0) nc_iface_vel_rs_vf(${SF('')}$, dir_idx(2)) = u_t_HLLC
                                                if (p > 0) nc_iface_vel_rs_vf(${SF('')}$, dir_idx(3)) = u_t2_HLLC
                                            end if
                                            ! END HLLC-ADC
                                        #:endif

                                        ! Geometrical source flux for cylindrical coordinates
                                        #:if (NORM_DIR == 2)
                                            #:if HYPO
                                                if (cyl_coord) then
                                                    $:GPU_LOOP(parallelism='[seq]')
                                                    do i = 1, sys_size
                                                        flux_gsrc_rs_vf(${SF('')}$, i) = flux_rs_vf(${SF('')}$, i)
                                                    end do
                                                    ! The color function's c div(u) correction in m_rhs already carries no v/r
                                                    if (surface_tension) flux_gsrc_rs_vf(${SF('')}$, eqn_idx%c) = 0._wp
                                                    if (s_L >= 0._wp) then
                                                        p_face = pres_L; tau_qq_face = tau_qq_L
                                                    else if (s_R <= 0._wp) then
                                                        p_face = pres_R; tau_qq_face = tau_qq_R
                                                    else if (s_S >= 0._wp) then
                                                        p_face = pres_tot_star + tau_nn_L; tau_qq_face = tau_qq_L
                                                    else
                                                        p_face = pres_tot_star + tau_nn_R; tau_qq_face = tau_qq_R
                                                    end if
                                                    flux_gsrc_rs_vf(${SF('')}$, &
                                                                    & eqn_idx%cont%end + dir_idx(1)) = flux_rs_vf(${SF('')}$, &
                                                                    & eqn_idx%cont%end + dir_idx(1)) - p_face + tau_qq_face
                                                    $:GPU_LOOP(parallelism='[seq]')
                                                    do i = eqn_idx%adv%beg, eqn_idx%adv%end
                                                        flux_gsrc_rs_vf(${SF('')}$, i) = 0._wp
                                                    end do
                                                end if
                                            #:else
                                                if (cyl_coord) then
                                                    ! Substituting the advective flux into the inviscid geometrical source flux
                                                    $:GPU_LOOP(parallelism='[seq]')
                                                    do i = 1, eqn_idx%E
                                                        flux_gsrc_rs_vf(${SF('')}$, i) = flux_rs_vf(${SF('')}$, i)
                                                    end do
                                                    ! Species are advected like the mixture density, so they take the same -rho Y
                                                    ! v/r source
                                                    if (chemistry) then
                                                        $:GPU_LOOP(parallelism='[seq]')
                                                        do i = eqn_idx%species%beg, eqn_idx%species%end
                                                            flux_gsrc_rs_vf(${SF('')}$, i) = flux_rs_vf(${SF('')}$, i)
                                                        end do
                                                    end if
                                                    ! Recalculating the radial momentum geometric source flux
                                                    flux_gsrc_rs_vf(${SF('')}$, &
                                                                    & eqn_idx%cont%end + dir_idx(1)) &
                                                                    & = f_compute_hllc_star_momentum_flux(rho_L, rho_R, &
                                                                    & vel_L(dir_idx(1)), vel_R(dir_idx(1)), s_M, s_P, s_S, xi_L, &
                                                                    & xi_R, xi_M, xi_P)
                                                    ! Geometrical source of the void fraction(s) is zero
                                                    $:GPU_LOOP(parallelism='[seq]')
                                                    do i = eqn_idx%adv%beg, eqn_idx%adv%end
                                                        flux_gsrc_rs_vf(${SF('')}$, i) = 0._wp
                                                    end do
                                                end if
                                            #:endif
                                        #:endif
                                        #:if (NORM_DIR == 3)
                                            if (grid_geometry == 3) then
                                                $:GPU_LOOP(parallelism='[seq]')
                                                do i = 1, sys_size
                                                    flux_gsrc_rs_vf(${SF('')}$, i) = 0._wp
                                                end do

                                                flux_gsrc_rs_vf(${SF('')}$, &
                                                                & eqn_idx%mom%beg + 1) = &
                                                                & -f_compute_hllc_star_momentum_flux(rho_L, rho_R, &
                                                                & vel_L(dir_idx(1)), vel_R(dir_idx(1)), s_M, s_P, s_S, xi_L, &
                                                                & xi_R, xi_M, xi_P)
                                                flux_gsrc_rs_vf(${SF('')}$, eqn_idx%mom%end) = flux_rs_vf(${SF('')}$, &
                                                                & eqn_idx%mom%beg + 1)
                                            end if
                                        #:endif
                                    end do
                                end do
                            end do
                            $:END_GPU_PARALLEL_LOOP()
                        #:endfor
                    end if
                end if
            #:endfor
            ! Computing HLLC flux and source flux for Euler system of equations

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

            if (surface_tension .and. surface_tension_model == surface_tension_model_stress) then
                call s_compute_capillary_source_flux(norm_dir, isx, isy, isz)
            end if
        #:endif

    end subroutine s_hllc_riemann_solver

end module m_riemann_solver_hllc
