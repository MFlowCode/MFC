!>
!! @file
!! @brief Contains module m_riemann_state

!> @brief Shared Riemann-solver module state and the per-sweep setup, state-buffer population, viscous source flux, and finalization
!! helpers
#:include 'case.fpp'
#:include 'macros.fpp'

module m_riemann_state

    use m_derived_types
    use m_global_parameters
    use m_constants, only: verysmall, sgm_eps, BC_REFLECTIVE, BC_AXIS
    use m_hb_function
    use m_graded, only: s_grade_Re, Re_graded_flag, s_grade_Ca_inv, Ca_inv_graded_flag

    implicit none

    !> The cell-boundary values of the fluxes (src - source) that are computed through the chosen Riemann problem solver, and the
    !! direct evaluation of source terms, by using the left and right states given in qK_prim_rs_vf, dqK_prim_ds_vf where ds = dx,
    !! dy or dz.
    !> @{
    real(wp), allocatable, dimension(:,:,:,:) :: flux_rsx_vf, flux_src_rsx_vf
    $:GPU_DECLARE(create='[flux_rsx_vf, flux_src_rsx_vf]')
    !> @}

    !> The cell-boundary values of the geometrical source flux that are computed through the chosen Riemann problem solver by using
    !! the left and right states given in qK_prim_rs_vf. Currently 2D axisymmetric for inviscid only.
    !> @{
    real(wp), allocatable, dimension(:,:,:,:) :: flux_gsrc_rsx_vf
    $:GPU_DECLARE(create='[flux_gsrc_rsx_vf]')

    !> Share of the r = y_cb(0) face source flux (mom..E) that the cylindrical axis cell takes in face form beside its cell-centred
    !! viscous and conduction stress: 3D capillary and, with viscosity, species diffusion. Bracketed by s_split_axis_flux, consumed
    !! and zeroed by m_rhs.
    logical                                 :: axis_face_split
    real(wp), allocatable, dimension(:,:,:) :: flux_axis_vf
    $:GPU_DECLARE(create='[flux_axis_vf]')

    real(wp), allocatable, dimension(:,:,:,:) :: nc_iface_vel_rsx_vf
    $:GPU_DECLARE(create='[nc_iface_vel_rsx_vf]')

    !> Dual-pass HLLD second flux set: the hat_R-anchored fluxes (and, for axisymmetric runs, the hat_R interface velocities)
    !! written by the same fused solve that fills flux_rsx / nc_iface_vel_rsx with the hat_L-anchored values. Allocated only when
    !! hypo_nc_mode_dual_pass.
    real(wp), allocatable, dimension(:,:,:,:) :: flux_hatR_rsx_vf
    $:GPU_DECLARE(create='[flux_hatR_rsx_vf]')

    real(wp), allocatable, dimension(:,:,:,:) :: nc_iface_vel_hatR_rsx_vf
    $:GPU_DECLARE(create='[nc_iface_vel_hatR_rsx_vf]')

    real(wp), allocatable, dimension(:,:,:,:) :: flux_gsrc_hatR_rsx_vf
    $:GPU_DECLARE(create='[flux_gsrc_hatR_rsx_vf]')
    !> @}

    ! Cell-boundary velocity from Riemann solution; used for source flux

    real(wp), allocatable, dimension(:,:,:,:) :: vel_src_rsx_vf
    $:GPU_DECLARE(create='[vel_src_rsx_vf]')

    real(wp), allocatable, dimension(:,:,:,:) :: mom_sp_rsx_vf
    $:GPU_DECLARE(create='[mom_sp_rsx_vf]')

    real(wp), allocatable, dimension(:,:,:,:) :: Re_avg_rsx_vf
    $:GPU_DECLARE(create='[Re_avg_rsx_vf]')

    !> @name Indical bounds in the s1-, s2- and s3-directions
    !> @{
    type(int_bounds_info) :: is1, is2, is3
    type(int_bounds_info) :: isx, isy, isz
    !> @}

    $:GPU_DECLARE(create='[is1, is2, is3, isx, isy, isz]')

    real(wp), allocatable, dimension(:) :: Ca_invs_rs
    $:GPU_DECLARE(create='[Ca_invs_rs]')
    real(wp), allocatable, dimension(:) :: Ca_inv_2s_rs  !< Mooney-Rivlin's second material constant (C2), per fluid
    $:GPU_DECLARE(create='[Ca_inv_2s_rs]')

    real(wp), allocatable, dimension(:,:) :: Res_gs
    $:GPU_DECLARE(create='[Res_gs]')

contains

    !> Elastic signal speed of Rodriguez et al. JCP (2019): the acoustic speed stiffened by the shear modulus and the normal elastic
    !! stress. Callers subtract it for the left-going wave and add it for the right-going one.
    function f_elastic_signal_speed(c, Ca_inv, tau, rho) result(a)

        $:GPU_ROUTINE(function_name='f_elastic_signal_speed', parallelism='[seq]', cray_inline=True)

        real(wp), intent(in) :: c, Ca_inv, tau, rho
        real(wp)             :: a

        a = sqrt(max(verysmall, c*c + (((4._wp*Ca_inv)/3._wp) + tau)/rho))

    end function f_elastic_signal_speed

    !> Hyperelastic signal speed: the acoustic speed stiffened by the finite-strain (neo-Hookean/Mooney-Rivlin) tangent stiffness,
    !! derived from the acoustic tensor (Truesdell rate of the Cauchy stress, see misc/hyperelastic_acoustic_tensor.py's main() and
    !! mooney_rivlin(), Step 5). Exact for any B, J, Ca_inv_2 (not an isotropic or small-strain approximation): rho*c_elastic**2 =
    !! (2*Ca_inv/3)*(tr(B) - B_nn) + (4*Ca_inv_2/3)*(5*B^-1_nn - tr(B^-1)). B_nn and B^-1_nn are the direction-aligned (dir_idx(1))
    !! diagonal entries of B and B^-1, stashed by m_hyperelastic.fpp alongside tr(B)/J/tr(B^-1) so neither tensor needs
    !! reconstructing at the interface. Reduces to rho*c_elastic**2 = 4*Ca_inv/3 (the small-strain/hypoelastic constant) at B = I, J
    !! = 1, Ca_inv_2 = 0. Callers subtract it for the left-going wave and add it for the right-going one.
    function f_hyperelastic_signal_speed(c, Ca_inv, Ca_inv_2, trB, B_nn, trBinv, Binv_nn, J, rho) result(a)

        $:GPU_ROUTINE(function_name='f_hyperelastic_signal_speed', parallelism='[seq]', cray_inline=True)

        real(wp), intent(in) :: c, Ca_inv, Ca_inv_2, trB, B_nn, trBinv, Binv_nn, J, rho
        real(wp)             :: a

        a = sqrt(max(verysmall, &
                 & c*c + (2._wp*Ca_inv*(trB - B_nn))/(3._wp*J*rho) + (4._wp*Ca_inv_2*(5._wp*Binv_nn - trBinv))/(3._wp*J*rho)))

    end function f_hyperelastic_signal_speed

    !> Low-Mach parameter of Thornber et al. JCP (2008): the larger of the two face Mach numbers, capped at one so the correction
    !! switches itself off once the flow is no longer low speed.
    function f_low_Mach_zcoef(vel_L_rms, vel_R_rms, c_L, c_R) result(zcoef)

        $:GPU_ROUTINE(function_name='f_low_Mach_zcoef', parallelism='[seq]', cray_inline=True)

        real(wp), intent(in) :: vel_L_rms, vel_R_rms  !< Left and right squared velocity magnitudes
        real(wp), intent(in) :: c_L, c_R              !< Left and right sound speeds
        real(wp)             :: zcoef

        zcoef = min(1._wp, max(vel_L_rms**5.e-1_wp/c_L, vel_R_rms**5.e-1_wp/c_R))

    end function f_low_Mach_zcoef

    !> Low-Mach pressure correction added to the HLL and Lax-Friedrichs fluxes, which restores the pressure jump that the
    !! dissipation of those fluxes over-damps at low Mach number. Zero unless low_Mach == 1.
    function f_low_Mach_pcorr_hll(vel_L_rms, vel_R_rms, c_L, c_R, rho_L, rho_R, s_M, s_P) result(pcorr)

        $:GPU_ROUTINE(function_name='f_low_Mach_pcorr_hll', parallelism='[seq]', cray_inline=True)

        real(wp), intent(in) :: vel_L_rms, vel_R_rms  !< Left and right squared velocity magnitudes
        real(wp), intent(in) :: c_L, c_R              !< Left and right sound speeds
        real(wp), intent(in) :: rho_L, rho_R          !< Left and right densities
        real(wp), intent(in) :: s_M, s_P              !< Clamped left and right wave speeds
        real(wp)             :: pcorr

        pcorr = 0._wp
        if (low_Mach == 1) then
            pcorr = -(s_P - s_M)*(rho_L + rho_R)/8._wp*(f_low_Mach_zcoef(vel_L_rms, vel_R_rms, c_L, c_R) - 1._wp)
        end if

    end function f_low_Mach_pcorr_hll

    !> The same correction for the HLLC flux, where the star state supplies the pressure jump directly and the correction scales
    !! with the mass flux through the acoustic waves instead. Zero unless low_Mach == 1.
    function f_low_Mach_pcorr_hllc(vel_L_rms, vel_R_rms, c_L, c_R, rho_L, rho_R, s_L, s_R, vel_L_norm, vel_R_norm) result(pcorr)

        $:GPU_ROUTINE(function_name='f_low_Mach_pcorr_hllc', parallelism='[seq]', cray_inline=True)

        real(wp), intent(in) :: vel_L_rms, vel_R_rms    !< Left and right squared velocity magnitudes
        real(wp), intent(in) :: c_L, c_R                !< Left and right sound speeds
        real(wp), intent(in) :: rho_L, rho_R            !< Left and right densities
        real(wp), intent(in) :: s_L, s_R                !< Left and right wave speeds
        real(wp), intent(in) :: vel_L_norm, vel_R_norm  !< Left and right wave-normal velocities
        real(wp)             :: pcorr

        pcorr = 0._wp
        if (low_Mach == 1) then
            pcorr = rho_L*rho_R*(s_L - vel_L_norm)*(s_R - vel_R_norm)*(vel_R_norm - vel_L_norm)/(rho_R*(s_R - vel_R_norm) &
                                 & - rho_L*(s_L - vel_L_norm))*(f_low_Mach_zcoef(vel_L_rms, vel_R_rms, c_L, c_R) - 1._wp)
        end if

    end function f_low_Mach_pcorr_hllc

    !> The alternative low-Mach treatment of Thornber et al. JCP (2008) selected by low_Mach == 2: rather than correct the flux,
    !! blend the wave-normal velocities towards their mean before the wave speeds are computed, which is why this mutates its
    !! arguments and must be called ahead of s_L, s_R and s_S. The tangential velocities and vel_L/R_rms are deliberately left
    !! untouched.
    subroutine s_apply_low_Mach_velocity(vel_L_rms, vel_R_rms, c_L, c_R, vel_L_norm, vel_R_norm)

        $:GPU_ROUTINE(function_name='s_apply_low_Mach_velocity', parallelism='[seq]', cray_inline=True)

        real(wp), intent(in)    :: vel_L_rms, vel_R_rms    !< Left and right squared velocity magnitudes
        real(wp), intent(in)    :: c_L, c_R                !< Left and right sound speeds
        real(wp), intent(inout) :: vel_L_norm, vel_R_norm  !< Left and right wave-normal velocities, blended in place
        real(wp)                :: zcoef, vel_L_tmp, vel_R_tmp

        zcoef = f_low_Mach_zcoef(vel_L_rms, vel_R_rms, c_L, c_R)

        vel_L_tmp = 5.e-1_wp*((vel_L_norm + vel_R_norm) + zcoef*(vel_L_norm - vel_R_norm))
        vel_R_tmp = 5.e-1_wp*((vel_L_norm + vel_R_norm) + zcoef*(vel_R_norm - vel_L_norm))

        vel_L_norm = vel_L_tmp
        vel_R_norm = vel_R_tmp

    end subroutine s_apply_low_Mach_velocity

    !> Interface-averaged state that the pressure-based wave-speed estimate reads. avg_state selects between the density-weighted
    !! Roe average, which costs eight square roots per face, and the plain arithmetic mean; unlike the other solver switches this
    !! one is not implied by the call site, so the dispatch stays here.
    subroutine s_compute_average_state(rho_L, rho_R, vel_L, vel_R, H_L, H_R, gamma_L, gamma_R, qv_L, qv_R, rho_avg, vel_avg_rms, &
                                       & H_avg, gamma_avg, qv_avg)

        $:GPU_ROUTINE(function_name='s_compute_average_state', parallelism='[seq]', cray_inline=True)

        real(wp), intent(in) :: rho_L, rho_R      !< Left and right densities
        real(wp), intent(in) :: H_L, H_R          !< Left and right total enthalpies
        real(wp), intent(in) :: gamma_L, gamma_R  !< Left and right specific heat ratio functions
        real(wp), intent(in) :: qv_L, qv_R        !< Left and right reference energies
        #:if not MFC_CASE_OPTIMIZATION and USING_AMD
            real(wp), dimension(3), intent(in) :: vel_L, vel_R
        #:else
            real(wp), dimension(num_vels), intent(in) :: vel_L, vel_R
        #:endif
        real(wp), intent(out) :: rho_avg, H_avg, gamma_avg, qv_avg
        real(wp), intent(out) :: vel_avg_rms  !< Squared magnitude of the averaged velocity, summed over all components
        integer               :: i

        vel_avg_rms = 0._wp

        if (avg_state == avg_state_roe) then
            rho_avg = sqrt(rho_L*rho_R)

            $:GPU_LOOP(parallelism='[seq]')
            do i = 1, num_vels
                vel_avg_rms = vel_avg_rms + (sqrt(rho_L)*vel_L(i) + sqrt(rho_R)*vel_R(i))**2._wp/(sqrt(rho_L) + sqrt(rho_R))**2._wp
            end do

            H_avg = (sqrt(rho_L)*H_L + sqrt(rho_R)*H_R)/(sqrt(rho_L) + sqrt(rho_R))
            gamma_avg = (sqrt(rho_L)*gamma_L + sqrt(rho_R)*gamma_R)/(sqrt(rho_L) + sqrt(rho_R))
            qv_avg = (sqrt(rho_L)*qv_L + sqrt(rho_R)*qv_R)/(sqrt(rho_L) + sqrt(rho_R))
        else
            rho_avg = 5.e-1_wp*(rho_L + rho_R)

            $:GPU_LOOP(parallelism='[seq]')
            do i = 1, num_vels
                vel_avg_rms = vel_avg_rms + (5.e-1_wp*(vel_L(i) + vel_R(i)))**2._wp
            end do

            H_avg = 5.e-1_wp*(H_L + H_R)
            gamma_avg = 5.e-1_wp*(gamma_L + gamma_R)
            qv_avg = 5.e-1_wp*(qv_L + qv_R)
        end if

    end subroutine s_compute_average_state

    !> Roe-averaged reacting-mixture quantities: replaces gamma_avg with the mixture Cp/Cv and builds the c_sum_Yi_Phi term
    !! s_compute_speed_of_sound_avg needs. vel_avg_rms must be the full squared magnitude - its Phi_avg and vel_sum terms cancel to
    !! leave the Roe sound speed, and only do so for the full magnitude.
    subroutine s_compute_chemistry_average_state(rho_L, rho_R, T_L, T_R, Ys_L, Ys_R, R_species, h_iL, h_iR, Cp_iL, Cp_iR, &
        & vel_avg_rms, gamma_avg, c_sum_Yi_Phi)

        $:GPU_ROUTINE(function_name='s_compute_chemistry_average_state', parallelism='[seq]', cray_inline=True)

        real(wp), intent(in) :: rho_L, rho_R  !< Left and right densities
        real(wp), intent(in) :: T_L, T_R      !< Left and right temperatures
        real(wp), intent(in) :: vel_avg_rms   !< Squared magnitude of the averaged velocity
        !> Per-species gas constants, formed by the caller: nvfortran cannot compile a caller that passes the constant
        !! molecular_weights array into a declare-target routine.
        !> Species enthalpies and heat capacities, evaluated by the caller. m_thermochem is called from the loop body rather than
        !! from here: CCE faults the GPU on that call one routine deeper.
        real(wp), dimension(${NUM_SPECIES}$), intent(in) :: Ys_L, Ys_R, R_species, h_iL, h_iR, Cp_iL, Cp_iR
        real(wp), intent(out)                            :: gamma_avg  !< Mixture Cp/Cv, replacing the density-weighted average
        real(wp), intent(out)                            :: c_sum_Yi_Phi
        real(wp), dimension(${NUM_SPECIES}$)             :: Yi_avg, Phi_avg, h_avg_2
        real(wp)                                         :: Cp_avg, Cv_avg, T_avg, eps

        eps = 0.001_wp

        h_avg_2(1:num_species) = (sqrt(rho_L)*h_iL(1:num_species) + sqrt(rho_R)*h_iR(1:num_species))/(sqrt(rho_L) + sqrt(rho_R))
        Yi_avg(1:num_species) = (sqrt(rho_L)*Ys_L(1:num_species) + sqrt(rho_R)*Ys_R(1:num_species))/(sqrt(rho_L) + sqrt(rho_R))
        T_avg = (sqrt(rho_L)*T_L + sqrt(rho_R)*T_R)/(sqrt(rho_L) + sqrt(rho_R))

        if (abs(T_L - T_R) < eps) then
            ! Case when T_L and T_R are very close
            Cp_avg = sum(Yi_avg(1:num_species)*(0.5_wp*Cp_iL(1:num_species) + 0.5_wp*Cp_iR(1:num_species))*R_species(1:num_species))
            Cv_avg = sum(Yi_avg(1:num_species)*((0.5_wp*Cp_iL(1:num_species) + 0.5_wp*Cp_iR(1:num_species)) &
                         & *R_species(1:num_species) - R_species(1:num_species)))
        else
            ! Normal calculation when T_L and T_R are sufficiently different
            Cp_avg = sum(Yi_avg(1:num_species)*(h_iR(1:num_species) - h_iL(1:num_species))/(T_R - T_L))
            Cv_avg = sum(Yi_avg(1:num_species)*((h_iR(1:num_species) - h_iL(1:num_species))/(T_R - T_L) - R_species(1:num_species)))
        end if

        gamma_avg = Cp_avg/Cv_avg

        Phi_avg(1:num_species) = (gamma_avg - 1._wp)*(vel_avg_rms/2.0_wp - h_avg_2(1:num_species)) &
                & + gamma_avg*R_species(1:num_species)*T_avg
        c_sum_Yi_Phi = sum(Yi_avg(1:num_species)*Phi_avg(1:num_species))

    end subroutine s_compute_chemistry_average_state

    !> Dispatch to the subroutines that are utilized to compute the viscous source fluxes for either Cartesian or cylindrical
    !! geometries. For more information please refer to: 1) s_compute_cartesian_viscous_source_flux 2)
    !! s_compute_cylindrical_viscous_source_flux
    subroutine s_compute_viscous_source_flux(velL_vf, dvelL_dx_vf, dvelL_dy_vf, dvelL_dz_vf, velR_vf, dvelR_dx_vf, dvelR_dy_vf, &
        & dvelR_dz_vf, q_prim_vf, norm_dir)

        type(scalar_field), dimension(num_vels), intent(in) :: velL_vf, velR_vf, dvelL_dx_vf, dvelR_dx_vf, dvelL_dy_vf, &
             & dvelR_dy_vf, dvelL_dz_vf, dvelR_dz_vf

        type(scalar_field), dimension(sys_size), intent(in) :: q_prim_vf
        integer, intent(in)                                 :: norm_dir

        if (cyl_coord) then
            call s_compute_cylindrical_viscous_source_flux(velL_vf, dvelL_dx_vf, dvelL_dy_vf, dvelL_dz_vf, velR_vf, dvelR_dx_vf, &
                & dvelR_dy_vf, dvelR_dz_vf, q_prim_vf, norm_dir)
        else
            call s_compute_cartesian_viscous_source_flux(dvelL_dx_vf, dvelL_dy_vf, dvelL_dz_vf, dvelR_dx_vf, dvelR_dy_vf, &
                & dvelR_dz_vf, q_prim_vf, norm_dir)
        end if

    end subroutine s_compute_viscous_source_flux

    !> Populate the left and right Riemann state variable buffers based on boundary conditions
    subroutine s_populate_riemann_states_variables_buffers(qL_prim_rsx_vf, dqL_prim_dx_vf, dqL_prim_dy_vf, dqL_prim_dz_vf, &
        & qR_prim_rsx_vf, dqR_prim_dx_vf, dqR_prim_dy_vf, dqR_prim_dz_vf, norm_dir, ix, iy, iz)

        real(wp), dimension(idwbuff(1)%beg:,idwbuff(2)%beg:,idwbuff(3)%beg:,1:), intent(inout) :: qL_prim_rsx_vf, qR_prim_rsx_vf
        type(scalar_field), allocatable, dimension(:), intent(inout) :: dqL_prim_dx_vf, dqR_prim_dx_vf, dqL_prim_dy_vf, &
             & dqR_prim_dy_vf, dqL_prim_dz_vf, dqR_prim_dz_vf

        integer, intent(in)               :: norm_dir
        type(int_bounds_info), intent(in) :: ix, iy, iz
        integer                           :: i, j, k, l  !< Generic loop iterator

        if (norm_dir == 1) then
            is1 = ix; is2 = iy; is3 = iz
            dir_idx = (/1, 2, 3/); dir_flg = (/1._wp, 0._wp, 0._wp/)
        else if (norm_dir == 2) then
            is1 = iy; is2 = ix; is3 = iz
            dir_idx = (/2, 1, 3/); dir_flg = (/0._wp, 1._wp, 0._wp/)
        else
            is1 = iz; is2 = iy; is3 = ix
            dir_idx = (/3, 1, 2/); dir_flg = (/0._wp, 0._wp, 1._wp/)
        end if

        $:GPU_UPDATE(device='[is1, is2, is3]')

        if (hypoelasticity .or. hyperelasticity) then
            ! dir_idx_tau(1:3) = (nn, nt, nt2): face-normal stress row for wave speeds and momentum flux. stress_perm(1:n_stress) =
            ! full tensor permutation mapping F_HLL local basis index -> physical storage index. Local order: (nn, nt, tt, nt2,
            ! t1t2, t2t2). In 2D only entries 1-3 are used.
            if (norm_dir == 1) then
                dir_idx_tau = (/1, 2, 4/)
                stress_perm = (/1, 2, 3, 4, 5, 6/)
            else if (norm_dir == 2) then
                dir_idx_tau = (/3, 2, 5/)
                stress_perm = (/3, 2, 1, 5, 4, 6/)
            else
                dir_idx_tau = (/6, 4, 5/)
                stress_perm = (/6, 4, 1, 5, 2, 3/)
            end if
        end if

        isx = ix; isy = iy; isz = iz
        ! for stuff in the same module
        $:GPU_UPDATE(device='[isx, isy, isz]')
        ! for stuff in different modules
        $:GPU_UPDATE(device='[dir_idx, dir_flg, dir_idx_tau, stress_perm]')

        ! An AMR fine frame's edges are block faces inside the domain, whose ghost states come from the coarse fill: the bc = -4
        ! extrapolation below belongs to the domain boundary, which the coarse grid handles
        if (amr_in_fine_advance) return

        ! Population of Buffers in x-direction
        if (norm_dir == 1) then
            if (bc_x%beg == BC_RIEMANN_EXTRAP) then  ! Riemann state extrap. BC at beginning
                $:GPU_PARALLEL_LOOP(collapse=3)
                do i = 1, sys_size
                    do l = is3%beg, is3%end
                        do k = is2%beg, is2%end
                            qL_prim_rsx_vf(-1, k, l, i) = qR_prim_rsx_vf(0, k, l, i)
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()

                if (viscous) then
                    $:GPU_PARALLEL_LOOP(collapse=3)
                    do i = eqn_idx%mom%beg, eqn_idx%mom%end
                        do l = isz%beg, isz%end
                            do k = isy%beg, isy%end
                                dqL_prim_dx_vf(i)%sf(-1, k, l) = dqR_prim_dx_vf(i)%sf(0, k, l)
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()

                    if (n > 0) then
                        $:GPU_PARALLEL_LOOP(collapse=3)
                        do i = eqn_idx%mom%beg, eqn_idx%mom%end
                            do l = isz%beg, isz%end
                                do k = isy%beg, isy%end
                                    dqL_prim_dy_vf(i)%sf(-1, k, l) = dqR_prim_dy_vf(i)%sf(0, k, l)
                                end do
                            end do
                        end do
                        $:END_GPU_PARALLEL_LOOP()

                        if (p > 0) then
                            $:GPU_PARALLEL_LOOP(collapse=3)
                            do i = eqn_idx%mom%beg, eqn_idx%mom%end
                                do l = isz%beg, isz%end
                                    do k = isy%beg, isy%end
                                        dqL_prim_dz_vf(i)%sf(-1, k, l) = dqR_prim_dz_vf(i)%sf(0, k, l)
                                    end do
                                end do
                            end do
                            $:END_GPU_PARALLEL_LOOP()
                        end if
                    end if
                end if
            end if

            if (bc_x%end == BC_RIEMANN_EXTRAP) then  ! Riemann state extrap. BC at end
                $:GPU_PARALLEL_LOOP(collapse=3)
                do i = 1, sys_size
                    do l = is3%beg, is3%end
                        do k = is2%beg, is2%end
                            qR_prim_rsx_vf(m + 1, k, l, i) = qL_prim_rsx_vf(m, k, l, i)
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()

                if (viscous) then
                    $:GPU_PARALLEL_LOOP(collapse=3)
                    do i = eqn_idx%mom%beg, eqn_idx%mom%end
                        do l = isz%beg, isz%end
                            do k = isy%beg, isy%end
                                dqR_prim_dx_vf(i)%sf(m + 1, k, l) = dqL_prim_dx_vf(i)%sf(m, k, l)
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()

                    if (n > 0) then
                        $:GPU_PARALLEL_LOOP(collapse=3)
                        do i = eqn_idx%mom%beg, eqn_idx%mom%end
                            do l = isz%beg, isz%end
                                do k = isy%beg, isy%end
                                    dqR_prim_dy_vf(i)%sf(m + 1, k, l) = dqL_prim_dy_vf(i)%sf(m, k, l)
                                end do
                            end do
                        end do
                        $:END_GPU_PARALLEL_LOOP()

                        if (p > 0) then
                            $:GPU_PARALLEL_LOOP(collapse=3)
                            do i = eqn_idx%mom%beg, eqn_idx%mom%end
                                do l = isz%beg, isz%end
                                    do k = isy%beg, isy%end
                                        dqR_prim_dz_vf(i)%sf(m + 1, k, l) = dqL_prim_dz_vf(i)%sf(m, k, l)
                                    end do
                                end do
                            end do
                            $:END_GPU_PARALLEL_LOOP()
                        end if
                    end if
                end if
            end if
            ! END: Population of Buffers in x-direction

            ! Population of Buffers in y-direction
        else if (norm_dir == 2) then
            if (bc_y%beg == BC_RIEMANN_EXTRAP) then  ! Riemann state extrap. BC at beginning
                $:GPU_PARALLEL_LOOP(collapse=3)
                do i = 1, sys_size
                    do l = is3%beg, is3%end
                        do k = is2%beg, is2%end
                            qL_prim_rsx_vf(k, -1, l, i) = qR_prim_rsx_vf(k, 0, l, i)
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()

                if (viscous) then
                    $:GPU_PARALLEL_LOOP(collapse=3)
                    do i = eqn_idx%mom%beg, eqn_idx%mom%end
                        do l = isz%beg, isz%end
                            do j = isx%beg, isx%end
                                dqL_prim_dx_vf(i)%sf(j, -1, l) = dqR_prim_dx_vf(i)%sf(j, 0, l)
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()

                    $:GPU_PARALLEL_LOOP(collapse=3)
                    do i = eqn_idx%mom%beg, eqn_idx%mom%end
                        do l = isz%beg, isz%end
                            do j = isx%beg, isx%end
                                dqL_prim_dy_vf(i)%sf(j, -1, l) = dqR_prim_dy_vf(i)%sf(j, 0, l)
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()

                    if (p > 0) then
                        $:GPU_PARALLEL_LOOP(collapse=3)
                        do i = eqn_idx%mom%beg, eqn_idx%mom%end
                            do l = isz%beg, isz%end
                                do j = isx%beg, isx%end
                                    dqL_prim_dz_vf(i)%sf(j, -1, l) = dqR_prim_dz_vf(i)%sf(j, 0, l)
                                end do
                            end do
                        end do
                        $:END_GPU_PARALLEL_LOOP()
                    end if
                end if
            end if

            if (bc_y%end == BC_RIEMANN_EXTRAP) then  ! Riemann state extrap. BC at end
                $:GPU_PARALLEL_LOOP(collapse=3)
                do i = 1, sys_size
                    do l = is3%beg, is3%end
                        do k = is2%beg, is2%end
                            qR_prim_rsx_vf(k, n + 1, l, i) = qL_prim_rsx_vf(k, n, l, i)
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()

                if (viscous) then
                    $:GPU_PARALLEL_LOOP(collapse=3)
                    do i = eqn_idx%mom%beg, eqn_idx%mom%end
                        do l = isz%beg, isz%end
                            do j = isx%beg, isx%end
                                dqR_prim_dx_vf(i)%sf(j, n + 1, l) = dqL_prim_dx_vf(i)%sf(j, n, l)
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()

                    $:GPU_PARALLEL_LOOP(collapse=3)
                    do i = eqn_idx%mom%beg, eqn_idx%mom%end
                        do l = isz%beg, isz%end
                            do j = isx%beg, isx%end
                                dqR_prim_dy_vf(i)%sf(j, n + 1, l) = dqL_prim_dy_vf(i)%sf(j, n, l)
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()

                    if (p > 0) then
                        $:GPU_PARALLEL_LOOP(collapse=3)
                        do i = eqn_idx%mom%beg, eqn_idx%mom%end
                            do l = isz%beg, isz%end
                                do j = isx%beg, isx%end
                                    dqR_prim_dz_vf(i)%sf(j, n + 1, l) = dqL_prim_dz_vf(i)%sf(j, n, l)
                                end do
                            end do
                        end do
                        $:END_GPU_PARALLEL_LOOP()
                    end if
                end if
            end if
            ! END: Population of Buffers in y-direction

            ! Population of Buffers in z-direction
        else
            if (bc_z%beg == BC_RIEMANN_EXTRAP) then  ! Riemann state extrap. BC at beginning
                $:GPU_PARALLEL_LOOP(collapse=3)
                do i = 1, sys_size
                    do k = is2%beg, is2%end
                        do l = is3%beg, is3%end
                            qL_prim_rsx_vf(l, k, -1, i) = qR_prim_rsx_vf(l, k, 0, i)
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()

                if (viscous) then
                    $:GPU_PARALLEL_LOOP(collapse=3)
                    do i = eqn_idx%mom%beg, eqn_idx%mom%end
                        do k = isy%beg, isy%end
                            do j = isx%beg, isx%end
                                dqL_prim_dx_vf(i)%sf(j, k, -1) = dqR_prim_dx_vf(i)%sf(j, k, 0)
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()
                    $:GPU_PARALLEL_LOOP(collapse=3)
                    do i = eqn_idx%mom%beg, eqn_idx%mom%end
                        do k = isy%beg, isy%end
                            do j = isx%beg, isx%end
                                dqL_prim_dy_vf(i)%sf(j, k, -1) = dqR_prim_dy_vf(i)%sf(j, k, 0)
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()
                    $:GPU_PARALLEL_LOOP(collapse=3)
                    do i = eqn_idx%mom%beg, eqn_idx%mom%end
                        do k = isy%beg, isy%end
                            do j = isx%beg, isx%end
                                dqL_prim_dz_vf(i)%sf(j, k, -1) = dqR_prim_dz_vf(i)%sf(j, k, 0)
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()
                end if
            end if

            if (bc_z%end == BC_RIEMANN_EXTRAP) then  ! Riemann state extrap. BC at end
                $:GPU_PARALLEL_LOOP(collapse=3)
                do i = 1, sys_size
                    do k = is2%beg, is2%end
                        do l = is3%beg, is3%end
                            qR_prim_rsx_vf(l, k, p + 1, i) = qL_prim_rsx_vf(l, k, p, i)
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()

                if (viscous) then
                    $:GPU_PARALLEL_LOOP(collapse=3)
                    do i = eqn_idx%mom%beg, eqn_idx%mom%end
                        do k = isy%beg, isy%end
                            do j = isx%beg, isx%end
                                dqR_prim_dx_vf(i)%sf(j, k, p + 1) = dqL_prim_dx_vf(i)%sf(j, k, p)
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()

                    $:GPU_PARALLEL_LOOP(collapse=3)
                    do i = eqn_idx%mom%beg, eqn_idx%mom%end
                        do k = isy%beg, isy%end
                            do j = isx%beg, isx%end
                                dqR_prim_dy_vf(i)%sf(j, k, p + 1) = dqL_prim_dy_vf(i)%sf(j, k, p)
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()

                    $:GPU_PARALLEL_LOOP(collapse=3)
                    do i = eqn_idx%mom%beg, eqn_idx%mom%end
                        do k = isy%beg, isy%end
                            do j = isx%beg, isx%end
                                dqR_prim_dz_vf(i)%sf(j, k, p + 1) = dqL_prim_dz_vf(i)%sf(j, k, p)
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()
                end if
            end if
        end if
        ! END: Population of Buffers in z-direction

    end subroutine s_populate_riemann_states_variables_buffers

    !> Add sgn times the r-face 0 source flux to flux_axis_vf on a rank holding the cylindrical axis. Calls with sgn = -1 and +1
    !! around a flux contribution isolate it.
    subroutine s_split_axis_flux(sgn)

        real(wp), intent(in) :: sgn
        integer              :: i, j, l

        if (.not. axis_face_split) return
        if (bc_y%beg /= BC_REFLECTIVE .and. bc_y%beg /= BC_AXIS) return

        $:GPU_PARALLEL_LOOP(collapse=3, private='[i, j, l]')
        do i = eqn_idx%mom%beg, eqn_idx%E
            do l = 0, p
                do j = 0, m
                    flux_axis_vf(j, l, i) = flux_axis_vf(j, l, i) + sgn*flux_src_rsx_vf(j, 0, l, i)
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_split_axis_flux

    !> Set up the chosen Riemann solver algorithm for the current direction
    subroutine s_initialize_riemann_solver(norm_dir)

        integer, intent(in) :: norm_dir
        integer             :: i, j, k, l  !< Generic loop iterators

        ! Reshaping Inputted Data in x-direction

        if (norm_dir == 1) then
            if (viscous .or. surface_tension .or. heat_conduction) then
                $:GPU_PARALLEL_LOOP(collapse=4)
                do i = eqn_idx%mom%beg, eqn_idx%E
                    do l = is3%beg, is3%end
                        do k = is2%beg, is2%end
                            do j = is1%beg, is1%end
                                flux_src_rsx_vf(j, k, l, i) = 0._wp
                            end do
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if

            if (chem_params%diffusion) then
                $:GPU_PARALLEL_LOOP(collapse=4)
                do i = eqn_idx%E, eqn_idx%species%end
                    do l = is3%beg, is3%end
                        do k = is2%beg, is2%end
                            do j = is1%beg, is1%end
                                if (i == eqn_idx%E .or. i >= eqn_idx%species%beg) then
                                    flux_src_rsx_vf(j, k, l, i) = 0._wp
                                end if
                            end do
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if

            if (qbmm) then
                $:GPU_PARALLEL_LOOP(collapse=4)
                do i = 1, 4
                    do l = is3%beg, is3%end
                        do k = is2%beg, is2%end
                            do j = is1%beg, is1%end + 1
                                mom_sp_rsx_vf(j, k, l, i) = mom_sp(i)%sf(j, k, l)
                            end do
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if

            ! Reshaping Inputted Data in y-direction
        else if (norm_dir == 2) then
            if (viscous .or. surface_tension .or. heat_conduction) then
                $:GPU_PARALLEL_LOOP(collapse=4)
                do i = eqn_idx%mom%beg, eqn_idx%E
                    do l = is3%beg, is3%end
                        do j = is1%beg, is1%end
                            do k = is2%beg, is2%end
                                flux_src_rsx_vf(k, j, l, i) = 0._wp
                            end do
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if

            if (chem_params%diffusion) then
                $:GPU_PARALLEL_LOOP(collapse=4)
                do i = eqn_idx%E, eqn_idx%species%end
                    do l = is3%beg, is3%end
                        do j = is1%beg, is1%end
                            do k = is2%beg, is2%end
                                if (i == eqn_idx%E .or. i >= eqn_idx%species%beg) then
                                    flux_src_rsx_vf(k, j, l, i) = 0._wp
                                end if
                            end do
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if

            if (qbmm) then
                $:GPU_PARALLEL_LOOP(collapse=4)
                do i = 1, 4
                    do l = is3%beg, is3%end
                        do k = is2%beg, is2%end
                            do j = is1%beg, is1%end + 1
                                mom_sp_rsx_vf(k, j, l, i) = mom_sp(i)%sf(k, j, l)
                            end do
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if

            ! Reshaping Inputted Data in z-direction
        else
            if (viscous .or. surface_tension .or. heat_conduction) then
                $:GPU_PARALLEL_LOOP(collapse=4)
                do i = eqn_idx%mom%beg, eqn_idx%E
                    do j = is1%beg, is1%end
                        do k = is2%beg, is2%end
                            do l = is3%beg, is3%end
                                flux_src_rsx_vf(l, k, j, i) = 0._wp
                            end do
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if

            if (chem_params%diffusion) then
                $:GPU_PARALLEL_LOOP(collapse=4)
                do i = eqn_idx%E, eqn_idx%species%end
                    do j = is1%beg, is1%end
                        do k = is2%beg, is2%end
                            do l = is3%beg, is3%end
                                if (i == eqn_idx%E .or. i >= eqn_idx%species%beg) then
                                    flux_src_rsx_vf(l, k, j, i) = 0._wp
                                end if
                            end do
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if

            if (qbmm) then
                $:GPU_PARALLEL_LOOP(collapse=4)
                do i = 1, 4
                    do l = is3%beg, is3%end
                        do k = is2%beg, is2%end
                            do j = is1%beg, is1%end + 1
                                mom_sp_rsx_vf(l, k, j, i) = mom_sp(i)%sf(l, k, j)
                            end do
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if
        end if

    end subroutine s_initialize_riemann_solver

    !> Compute cylindrical viscous source flux contributions for momentum and energy
    subroutine s_compute_cylindrical_viscous_source_flux(velL_vf, dvelL_dx_vf, dvelL_dy_vf, dvelL_dz_vf, velR_vf, dvelR_dx_vf, &
        & dvelR_dy_vf, dvelR_dz_vf, q_prim_vf, norm_dir)

        type(scalar_field), dimension(num_dims), intent(in) :: velL_vf, velR_vf
        type(scalar_field), dimension(num_dims), intent(in) :: dvelL_dx_vf, dvelR_dx_vf
        type(scalar_field), dimension(num_dims), intent(in) :: dvelL_dy_vf, dvelR_dy_vf
        type(scalar_field), dimension(num_dims), intent(in) :: dvelL_dz_vf, dvelR_dz_vf
        type(scalar_field), dimension(sys_size), intent(in) :: q_prim_vf
        integer, intent(in)                                 :: norm_dir

        ! Local variables

        #:if not MFC_CASE_OPTIMIZATION and USING_AMD
            real(wp), dimension(3) :: avg_v_int     !< Averaged interface velocity (\f$v_x, v_y, v_z\f$) (grid directions).
            real(wp), dimension(3) :: avg_dvdx_int  !< Averaged interface \f$\partial v_i/\partial x\f$ (grid dir 1).
            real(wp), dimension(3) :: avg_dvdy_int  !< Averaged interface \f$\partial v_i/\partial y\f$ (grid dir 2).
            real(wp), dimension(3) :: avg_dvdz_int  !< Averaged interface \f$\partial v_i/\partial z\f$ (grid dir 3).
            real(wp), dimension(3) :: vel_src_int   !< Interface velocity (\f$v_1,v_2,v_3\f$) (grid directions) for viscous work.

            !> Shear stress vector (\f$\sigma_{N1}, \sigma_{N2}, \sigma_{N3}\f$) on N-face (grid directions).
            real(wp), dimension(3) :: stress_vector_shear
        #:else
            real(wp), dimension(num_dims) :: avg_v_int     !< Averaged interface velocity (\f$v_x, v_y, v_z\f$) (grid directions).
            real(wp), dimension(num_dims) :: avg_dvdx_int  !< Averaged interface \f$\partial v_i/\partial x\f$ (grid dir 1).
            real(wp), dimension(num_dims) :: avg_dvdy_int  !< Averaged interface \f$\partial v_i/\partial y\f$ (grid dir 2).
            real(wp), dimension(num_dims) :: avg_dvdz_int  !< Averaged interface \f$\partial v_i/\partial z\f$ (grid dir 3).
            !> Interface velocity (\f$v_1,v_2,v_3\f$) (grid directions) for viscous work.
            real(wp), dimension(num_dims) :: vel_src_int
            !> Shear stress vector (\f$\sigma_{N1}, \sigma_{N2}, \sigma_{N3}\f$) on N-face (grid directions).
            real(wp), dimension(num_dims) :: stress_vector_shear
        #:endif
        real(wp) :: stress_normal_bulk  !< Normal bulk stress component \f$\sigma_{NN}\f$ on N-face.
        real(wp) :: Re_s, Re_b  !< Effective interface shear and bulk Reynolds numbers.
        real(wp) :: r_eff  !< Effective radius at interface for cylindrical terms.
        real(wp) :: div_v_term_const  !< Common term \f$-(2/3)(\nabla \cdot \mathbf{v}) / \text{Re}_s\f$ for shear stress diagonal.
        real(wp) :: divergence_cyl  !< Full divergence \f$\nabla \cdot \mathbf{v}\f$ in cylindrical coordinates.
        integer :: j, k, l  !< Loop iterators for \f$x, y, z\f$ grid directions.
        integer :: i_vel  !< Loop iterator for velocity components.
        integer :: idx_rp(3)  !< Indices \f$(j,k,l)\f$ of 'right' point for averaging.
        real(wp) :: gamma_dot, D_xx, D_yy, D_zz, D_xy, D_xz, D_yz
        real(wp), dimension(2) :: Re_nn
        real(wp) :: alpha_sum
        integer :: fl

        !> Constant bound: amdflang heap-allocates a runtime-sized kernel private on every thread
        real(wp), dimension(num_fluids_max) :: alpha_avg

        $:GPU_PARALLEL_LOOP(collapse=3, private='[idx_rp, avg_v_int, avg_dvdx_int, avg_dvdy_int, avg_dvdz_int, Re_s, Re_b, &
                            & vel_src_int, r_eff, divergence_cyl, stress_vector_shear, stress_normal_bulk, div_v_term_const, &
                            & gamma_dot, D_xx, D_yy, D_zz, D_xy, D_xz, D_yz, Re_nn, alpha_avg, alpha_sum, fl, i_vel]')
        ! Bounds from isx/isy/isz (device-updated in s_populate_riemann_states_variables_buffers): the caller's bounds are
        ! not current on the device
        do l = isz%beg, isz%end
            do k = isy%beg, isy%end
                do j = isx%beg, isx%end
                    ! Determine indices for the 'right' state for averaging across the interface
                    idx_rp(1) = j; idx_rp(2) = k; idx_rp(3) = l
                    idx_rp(norm_dir) = idx_rp(norm_dir) + 1

                    ! Average velocities and their derivatives at the interface For cylindrical: x-dir ~ axial (z_cyl), y-dir ~
                    ! radial (r_cyl), z-dir ~ azimuthal (theta_cyl)
                    $:GPU_LOOP(parallelism='[seq]')
                    do i_vel = 1, num_dims
                        avg_v_int(i_vel) = 0.5_wp*(velL_vf(i_vel)%sf(j, k, l) + velR_vf(i_vel)%sf(idx_rp(1), idx_rp(2), idx_rp(3)))

                        avg_dvdx_int(i_vel) = 0.5_wp*(dvelL_dx_vf(i_vel)%sf(j, k, l) + dvelR_dx_vf(i_vel)%sf(idx_rp(1), &
                                     & idx_rp(2), idx_rp(3)))
                        if (num_dims > 1) then
                            avg_dvdy_int(i_vel) = 0.5_wp*(dvelL_dy_vf(i_vel)%sf(j, k, l) + dvelR_dy_vf(i_vel)%sf(idx_rp(1), &
                                         & idx_rp(2), idx_rp(3)))
                        else
                            avg_dvdy_int(i_vel) = 0.0_wp
                        end if
                        if (num_dims > 2) then
                            avg_dvdz_int(i_vel) = 0.5_wp*(dvelL_dz_vf(i_vel)%sf(j, k, l) + dvelR_dz_vf(i_vel)%sf(idx_rp(1), &
                                         & idx_rp(2), idx_rp(3)))
                        else
                            avg_dvdz_int(i_vel) = 0.0_wp
                        end if
                    end do

                    ! Non-Newtonian effective shear rate from grid-direction strain components.
                    ! NOTE: curvature corrections to gamma_dot (e.g. hoop strain) are not included
                    ! here - a documented first-version limitation. The Reynolds override and the
                    ! Newtonian path below are exact.
                    if (any_non_newtonian) then
                        D_xx = avg_dvdx_int(1); D_yy = 0._wp; D_zz = 0._wp
                        D_xy = 0._wp; D_xz = 0._wp; D_yz = 0._wp
                        #:if not MFC_CASE_OPTIMIZATION or num_dims > 1
                            if (num_dims > 1) then
                                D_yy = avg_dvdy_int(2)
                                D_xy = 0.5_wp*(avg_dvdy_int(1) + avg_dvdx_int(2))
                            end if
                        #:endif
                        #:if not MFC_CASE_OPTIMIZATION or num_dims > 2
                            if (num_dims > 2) then
                                D_zz = avg_dvdz_int(3)
                                D_xz = 0.5_wp*(avg_dvdz_int(1) + avg_dvdx_int(3))
                                D_yz = 0.5_wp*(avg_dvdz_int(2) + avg_dvdy_int(3))
                            end if
                        #:endif
                        gamma_dot = f_compute_shear_rate_from_components(D_xx, D_yy, D_zz, D_xy, D_xz, D_yz)
                        alpha_sum = 0._wp
                        do fl = 1, num_fluids
                            alpha_avg(fl) = 0.5_wp*(q_prim_vf(eqn_idx%adv%beg + fl - 1)%sf(j, k, &
                                      & l) + q_prim_vf(eqn_idx%adv%beg + fl - 1)%sf(idx_rp(1), idx_rp(2), idx_rp(3)))
                            ! Alphas over/undershoot near interfaces: clamp to [0, 1]; rescale a sum above 1 (3+ fluids)
                            alpha_avg(fl) = min(max(alpha_avg(fl), 0._wp), 1._wp)
                            alpha_sum = alpha_sum + alpha_avg(fl)
                        end do
                        do fl = 1, num_fluids
                            alpha_avg(fl) = alpha_avg(fl)/max(alpha_sum, 1._wp)
                        end do
                        call s_compute_mixture_inv_re(alpha_avg, gamma_dot, Res_gs, Re_nn)
                    end if

                    ! Get Re numbers and interface velocity for viscous work
                    select case (norm_dir)
                    case (1)  ! x-face (axial face in z_cyl direction)
                        if (any_non_newtonian) then
                            Re_s = Re_nn(1)
                            Re_b = Re_nn(2)
                        else
                            Re_s = Re_avg_rsx_vf(j, k, l, 1)
                            Re_b = Re_avg_rsx_vf(j, k, l, 2)
                        end if
                        $:GPU_LOOP(parallelism='[seq]')
                        do i_vel = 1, num_dims
                            vel_src_int(i_vel) = vel_src_rsx_vf(j, k, l, i_vel)
                        end do
                        r_eff = y_cc(k)
                    case (2)  ! y-face (radial face in r_cyl direction)
                        if (any_non_newtonian) then
                            Re_s = Re_nn(1)
                            Re_b = Re_nn(2)
                        else
                            Re_s = Re_avg_rsx_vf(j, k, l, 1)
                            Re_b = Re_avg_rsx_vf(j, k, l, 2)
                        end if
                        $:GPU_LOOP(parallelism='[seq]')
                        do i_vel = 1, num_dims
                            vel_src_int(i_vel) = vel_src_rsx_vf(j, k, l, i_vel)
                        end do
                        r_eff = y_cb(k)
                    case (3)  ! z-face (azimuthal face in theta_cyl direction)
                        if (any_non_newtonian) then
                            Re_s = Re_nn(1)
                            Re_b = Re_nn(2)
                        else
                            Re_s = Re_avg_rsx_vf(j, k, l, 1)
                            Re_b = Re_avg_rsx_vf(j, k, l, 2)
                        end if
                        $:GPU_LOOP(parallelism='[seq]')
                        do i_vel = 1, num_dims
                            vel_src_int(i_vel) = vel_src_rsx_vf(j, k, l, i_vel)
                        end do
                        r_eff = y_cc(k)
                    end select
                    ! The axis face (r = 0) flux is unused (the axis cell takes the cell-centred stress); a unit radius keeps its
                    ! divisions finite under FP traps
                    if (r_eff <= 0._wp) r_eff = 1._wp

                    ! Divergence in cylindrical coordinates (vx=vz_cyl, vy=vr_cyl, vz=vtheta_cyl)
                    #:if not MFC_CASE_OPTIMIZATION or num_dims > 1
                        divergence_cyl = avg_dvdx_int(1) + avg_dvdy_int(2) + avg_v_int(2)/r_eff
                        if (num_dims > 2) then
                            #:if not MFC_CASE_OPTIMIZATION or num_dims > 2
                                divergence_cyl = divergence_cyl + avg_dvdz_int(3)/r_eff
                            #:endif
                        end if
                    #:endif

                    stress_vector_shear = 0.0_wp
                    stress_normal_bulk = 0.0_wp

                    if (shear_stress) then
                        div_v_term_const = -(2.0_wp/3.0_wp)*divergence_cyl/Re_s

                        select case (norm_dir)
                        case (1)  ! X-face (axial normal, z_cyl)
                            stress_vector_shear(1) = (2.0_wp*avg_dvdx_int(1))/Re_s + div_v_term_const
                            if (num_dims > 1) then
                                #:if not MFC_CASE_OPTIMIZATION or num_dims > 1
                                    stress_vector_shear(2) = (avg_dvdy_int(1) + avg_dvdx_int(2))/Re_s
                                #:endif
                            end if
                            if (num_dims > 2) then
                                #:if not MFC_CASE_OPTIMIZATION or num_dims > 2
                                    stress_vector_shear(3) = (avg_dvdz_int(1)/r_eff + avg_dvdx_int(3))/Re_s
                                #:endif
                            end if
                        case (2)  ! Y-face (radial normal, r_cyl)
                            if (num_dims > 1) then
                                #:if not MFC_CASE_OPTIMIZATION or num_dims > 1
                                    stress_vector_shear(1) = (avg_dvdy_int(1) + avg_dvdx_int(2))/Re_s
                                    stress_vector_shear(2) = (2.0_wp*avg_dvdy_int(2))/Re_s + div_v_term_const
                                    if (num_dims > 2) then
                                        #:if not MFC_CASE_OPTIMIZATION or num_dims > 2
                                            stress_vector_shear(3) = (avg_dvdz_int(2)/r_eff - avg_v_int(3)/r_eff + avg_dvdy_int(3) &
                                                                & )/Re_s
                                        #:endif
                                    end if
                                #:endif
                            else
                                stress_vector_shear(1) = (2.0_wp*avg_dvdx_int(1))/Re_s + div_v_term_const
                            end if
                        case (3)  ! Z-face (azimuthal normal, theta_cyl)
                            if (num_dims > 2) then
                                #:if not MFC_CASE_OPTIMIZATION or num_dims > 2
                                    stress_vector_shear(1) = (avg_dvdz_int(1)/r_eff + avg_dvdx_int(3))/Re_s
                                    stress_vector_shear(2) = (avg_dvdz_int(2)/r_eff - avg_v_int(3)/r_eff + avg_dvdy_int(3))/Re_s
                                    stress_vector_shear(3) = (2.0_wp*(avg_dvdz_int(3)/r_eff + avg_v_int(2)/r_eff))/Re_s &
                                                        & + div_v_term_const
                                #:endif
                            end if
                        end select

                        $:GPU_LOOP(parallelism='[seq]')
                        do i_vel = 1, num_dims
                            flux_src_rsx_vf(j, k, l, eqn_idx%mom%beg + i_vel - 1) = flux_src_rsx_vf(j, k, l, &
                                            & eqn_idx%mom%beg + i_vel - 1) - stress_vector_shear(i_vel)
                            flux_src_rsx_vf(j, k, l, eqn_idx%E) = flux_src_rsx_vf(j, k, l, &
                                            & eqn_idx%E) - vel_src_int(i_vel)*stress_vector_shear(i_vel)
                        end do
                    end if

                    if (bulk_stress) then
                        stress_normal_bulk = divergence_cyl/Re_b

                        flux_src_rsx_vf(j, k, l, eqn_idx%mom%beg + norm_dir - 1) = flux_src_rsx_vf(j, k, l, &
                                        & eqn_idx%mom%beg + norm_dir - 1) - stress_normal_bulk
                        flux_src_rsx_vf(j, k, l, eqn_idx%E) = flux_src_rsx_vf(j, k, l, &
                                        & eqn_idx%E) - vel_src_int(norm_dir)*stress_normal_bulk
                    end if
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_compute_cylindrical_viscous_source_flux

    !> Compute Cartesian viscous source flux contributions for momentum and energy
    subroutine s_compute_cartesian_viscous_source_flux(dvelL_dx_vf, dvelL_dy_vf, dvelL_dz_vf, dvelR_dx_vf, dvelR_dy_vf, &
        & dvelR_dz_vf, q_prim_vf, norm_dir)

        ! Arguments
        type(scalar_field), dimension(num_dims), intent(in) :: dvelL_dx_vf, dvelR_dx_vf
        type(scalar_field), dimension(num_dims), intent(in) :: dvelL_dy_vf, dvelR_dy_vf
        type(scalar_field), dimension(num_dims), intent(in) :: dvelL_dz_vf, dvelR_dz_vf
        type(scalar_field), dimension(sys_size), intent(in) :: q_prim_vf
        integer, intent(in)                                 :: norm_dir

        ! Local variables

        #:if not MFC_CASE_OPTIMIZATION and USING_AMD
            real(wp), dimension(3, 3) :: vel_grad_avg          !< Averaged velocity gradient tensor `d(vel_i)/d(coord_j)`.
            real(wp), dimension(3, 3) :: current_tau_shear     !< Current shear stress tensor.
            real(wp), dimension(3, 3) :: current_tau_bulk      !< Current bulk stress tensor.
            real(wp), dimension(3)    :: vel_src_at_interface  !< Interface velocities (u,v,w) for viscous work.
        #:else
            real(wp), dimension(num_dims, num_dims) :: vel_grad_avg  !< Averaged velocity gradient tensor `d(vel_i)/d(coord_j)`.
            real(wp), dimension(num_dims, num_dims) :: current_tau_shear  !< Current shear stress tensor.
            real(wp), dimension(num_dims, num_dims) :: current_tau_bulk  !< Current bulk stress tensor.
            real(wp), dimension(num_dims)           :: vel_src_at_interface  !< Interface velocities (u,v,w) for viscous work.
        #:endif
        integer, dimension(3)  :: idx_right_phys  !< Physical (j,k,l) indices for right state.
        real(wp)               :: Re_shear        !< Interface shear Reynolds number.
        real(wp)               :: Re_bulk         !< Interface bulk Reynolds number.
        integer                :: j_loop          !< Physical x-index loop iterator.
        integer                :: k_loop          !< Physical y-index loop iterator.
        integer                :: l_loop          !< Physical z-index loop iterator.
        integer                :: i_dim           !< Generic dimension/component iterator.
        integer                :: vel_comp_idx    !< Velocity component iterator (1=u, 2=v, 3=w).
        real(wp)               :: divergence_v    !< Velocity divergence at interface.
        real(wp)               :: gamma_dot, D_xx, D_yy, D_zz, D_xy, D_xz, D_yz
        real(wp), dimension(2) :: Re_nn
        real(wp)               :: alpha_sum
        integer                :: fl

        !> Constant bound: amdflang heap-allocates a runtime-sized kernel private on every thread
        real(wp), dimension(num_fluids_max) :: alpha_avg

        $:GPU_PARALLEL_LOOP(collapse=3, private='[idx_right_phys, vel_grad_avg, current_tau_shear, current_tau_bulk, &
                            & vel_src_at_interface, Re_shear, Re_bulk, divergence_v, i_dim, vel_comp_idx, gamma_dot, D_xx, D_yy, &
                            & D_zz, D_xy, D_xz, D_yz, Re_nn, alpha_avg, alpha_sum, fl]')
        do l_loop = isz%beg, isz%end
            do k_loop = isy%beg, isy%end
                do j_loop = isx%beg, isx%end
                    idx_right_phys(1) = j_loop
                    idx_right_phys(2) = k_loop
                    idx_right_phys(3) = l_loop
                    idx_right_phys(norm_dir) = idx_right_phys(norm_dir) + 1

                    vel_grad_avg = 0.0_wp
                    do vel_comp_idx = 1, num_dims
                        vel_grad_avg(vel_comp_idx, 1) = 0.5_wp*(dvelL_dx_vf(vel_comp_idx)%sf(j_loop, k_loop, &
                                     & l_loop) + dvelR_dx_vf(vel_comp_idx)%sf(idx_right_phys(1), idx_right_phys(2), &
                                     & idx_right_phys(3)))
                        if (num_dims > 1) then
                            #:if not MFC_CASE_OPTIMIZATION or num_dims > 1
                                vel_grad_avg(vel_comp_idx, 2) = 0.5_wp*(dvelL_dy_vf(vel_comp_idx)%sf(j_loop, k_loop, &
                                             & l_loop) + dvelR_dy_vf(vel_comp_idx)%sf(idx_right_phys(1), idx_right_phys(2), &
                                             & idx_right_phys(3)))
                            #:endif
                        end if
                        if (num_dims > 2) then
                            #:if not MFC_CASE_OPTIMIZATION or num_dims > 2
                                vel_grad_avg(vel_comp_idx, 3) = 0.5_wp*(dvelL_dz_vf(vel_comp_idx)%sf(j_loop, k_loop, &
                                             & l_loop) + dvelR_dz_vf(vel_comp_idx)%sf(idx_right_phys(1), idx_right_phys(2), &
                                             & idx_right_phys(3)))
                            #:endif
                        end if
                    end do

                    if (any_non_newtonian) then
                        D_xx = vel_grad_avg(1, 1); D_yy = 0._wp; D_zz = 0._wp
                        D_xy = 0._wp; D_xz = 0._wp; D_yz = 0._wp
                        #:if not MFC_CASE_OPTIMIZATION or num_dims > 1
                            if (num_dims > 1) then
                                D_yy = vel_grad_avg(2, 2)
                                D_xy = 0.5_wp*(vel_grad_avg(1, 2) + vel_grad_avg(2, 1))
                            end if
                        #:endif
                        #:if not MFC_CASE_OPTIMIZATION or num_dims > 2
                            if (num_dims > 2) then
                                D_zz = vel_grad_avg(3, 3)
                                D_xz = 0.5_wp*(vel_grad_avg(1, 3) + vel_grad_avg(3, 1))
                                D_yz = 0.5_wp*(vel_grad_avg(2, 3) + vel_grad_avg(3, 2))
                            end if
                        #:endif
                        gamma_dot = f_compute_shear_rate_from_components(D_xx, D_yy, D_zz, D_xy, D_xz, D_yz)
                        alpha_sum = 0._wp
                        do fl = 1, num_fluids
                            alpha_avg(fl) = 0.5_wp*(q_prim_vf(eqn_idx%adv%beg + fl - 1)%sf(j_loop, k_loop, &
                                      & l_loop) + q_prim_vf(eqn_idx%adv%beg + fl - 1)%sf(idx_right_phys(1), idx_right_phys(2), &
                                      & idx_right_phys(3)))
                            ! Alphas over/undershoot near interfaces: clamp to [0, 1]; rescale a sum above 1 (3+ fluids)
                            alpha_avg(fl) = min(max(alpha_avg(fl), 0._wp), 1._wp)
                            alpha_sum = alpha_sum + alpha_avg(fl)
                        end do
                        do fl = 1, num_fluids
                            alpha_avg(fl) = alpha_avg(fl)/max(alpha_sum, 1._wp)
                        end do
                        call s_compute_mixture_inv_re(alpha_avg, gamma_dot, Res_gs, Re_nn)
                    end if

                    divergence_v = 0.0_wp
                    do i_dim = 1, num_dims
                        divergence_v = divergence_v + vel_grad_avg(i_dim, i_dim)
                    end do

                    vel_src_at_interface = 0.0_wp
                    if (norm_dir == 1) then
                        if (any_non_newtonian) then
                            Re_shear = Re_nn(1)
                            Re_bulk = Re_nn(2)
                        else
                            Re_shear = Re_avg_rsx_vf(j_loop, k_loop, l_loop, 1)
                            Re_bulk = Re_avg_rsx_vf(j_loop, k_loop, l_loop, 2)
                        end if
                        do i_dim = 1, num_dims
                            vel_src_at_interface(i_dim) = vel_src_rsx_vf(j_loop, k_loop, l_loop, i_dim)
                        end do
                    else if (norm_dir == 2) then
                        if (any_non_newtonian) then
                            Re_shear = Re_nn(1)
                            Re_bulk = Re_nn(2)
                        else
                            Re_shear = Re_avg_rsx_vf(j_loop, k_loop, l_loop, 1)
                            Re_bulk = Re_avg_rsx_vf(j_loop, k_loop, l_loop, 2)
                        end if
                        do i_dim = 1, num_dims
                            vel_src_at_interface(i_dim) = vel_src_rsx_vf(j_loop, k_loop, l_loop, i_dim)
                        end do
                    else
                        if (any_non_newtonian) then
                            Re_shear = Re_nn(1)
                            Re_bulk = Re_nn(2)
                        else
                            Re_shear = Re_avg_rsx_vf(j_loop, k_loop, l_loop, 1)
                            Re_bulk = Re_avg_rsx_vf(j_loop, k_loop, l_loop, 2)
                        end if
                        do i_dim = 1, num_dims
                            vel_src_at_interface(i_dim) = vel_src_rsx_vf(j_loop, k_loop, l_loop, i_dim)
                        end do
                    end if

                    if (shear_stress) then
                        call s_calculate_shear_stress_tensor(vel_grad_avg, Re_shear, divergence_v, current_tau_shear)

                        do i_dim = 1, num_dims
                            flux_src_rsx_vf(j_loop, k_loop, l_loop, eqn_idx%mom%beg + i_dim - 1) = flux_src_rsx_vf(j_loop, &
                                            & k_loop, l_loop, eqn_idx%mom%beg + i_dim - 1) - current_tau_shear(norm_dir, i_dim)

                            flux_src_rsx_vf(j_loop, k_loop, l_loop, eqn_idx%E) = flux_src_rsx_vf(j_loop, k_loop, l_loop, &
                                            & eqn_idx%E) - vel_src_at_interface(i_dim)*current_tau_shear(norm_dir, i_dim)
                        end do
                    end if

                    if (bulk_stress) then
                        call s_calculate_bulk_stress_tensor(Re_bulk, divergence_v, current_tau_bulk)

                        do i_dim = 1, num_dims
                            flux_src_rsx_vf(j_loop, k_loop, l_loop, eqn_idx%mom%beg + i_dim - 1) = flux_src_rsx_vf(j_loop, &
                                            & k_loop, l_loop, eqn_idx%mom%beg + i_dim - 1) - current_tau_bulk(norm_dir, i_dim)

                            flux_src_rsx_vf(j_loop, k_loop, l_loop, eqn_idx%E) = flux_src_rsx_vf(j_loop, k_loop, l_loop, &
                                            & eqn_idx%E) - vel_src_at_interface(i_dim)*current_tau_bulk(norm_dir, i_dim)
                        end do
                    end if
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_compute_cartesian_viscous_source_flux

    !> Compute shear stress tensor components
    subroutine s_calculate_shear_stress_tensor(vel_grad_avg, Re_shear, divergence_v, tau_shear_out)

        $:GPU_ROUTINE(parallelism='[seq]')

        ! Arguments
        #:if not MFC_CASE_OPTIMIZATION and USING_AMD
            real(wp), dimension(3, 3), intent(in)  :: vel_grad_avg
            real(wp), dimension(3, 3), intent(out) :: tau_shear_out
        #:else
            real(wp), dimension(num_dims, num_dims), intent(in)  :: vel_grad_avg
            real(wp), dimension(num_dims, num_dims), intent(out) :: tau_shear_out
        #:endif
        real(wp), intent(in) :: Re_shear
        real(wp), intent(in) :: divergence_v

        ! Local variables
        integer :: i_dim  !< Loop iterator for face normal.
        integer :: j_dim  !< Loop iterator for force component direction.
        tau_shear_out = 0.0_wp

        do i_dim = 1, num_dims
            do j_dim = 1, num_dims
                tau_shear_out(i_dim, j_dim) = (vel_grad_avg(j_dim, i_dim) + vel_grad_avg(i_dim, j_dim))/Re_shear
                if (i_dim == j_dim) then
                    tau_shear_out(i_dim, j_dim) = tau_shear_out(i_dim, j_dim) - (2.0_wp/3.0_wp)*divergence_v/Re_shear
                end if
            end do
        end do

    end subroutine s_calculate_shear_stress_tensor

    !> Compute bulk stress tensor components (diagonal only)
    subroutine s_calculate_bulk_stress_tensor(Re_bulk, divergence_v, tau_bulk_out)

        $:GPU_ROUTINE(parallelism='[seq]')

        ! Arguments
        real(wp), intent(in) :: Re_bulk
        real(wp), intent(in) :: divergence_v
        #:if not MFC_CASE_OPTIMIZATION and USING_AMD
            real(wp), dimension(3, 3), intent(out) :: tau_bulk_out
        #:else
            real(wp), dimension(num_dims, num_dims), intent(out) :: tau_bulk_out
        #:endif

        ! Local variables
        integer :: i_dim  !< Loop iterator for diagonal components.
        tau_bulk_out = 0.0_wp

        do i_dim = 1, num_dims
            tau_bulk_out(i_dim, i_dim) = divergence_v/Re_bulk
        end do

    end subroutine s_calculate_bulk_stress_tensor

    !> One interface side's graded Reynolds numbers, evaluated at that side's reference map.
    !!
    !! Every entry starts at the static per-fluid value in Res_gs and only the fluids flagged graded_Re are overridden, so a
    !! case that grades one fluid of several leaves the rest exactly as they were. Shared by every Riemann solver that
    !! supports grading: the values are a property of the state, not of the solver, and duplicating the fill is how the two
    !! would drift apart.
    subroutine s_grade_interface_reynolds(xi_K, Res_K)

        $:GPU_ROUTINE(function_name='s_grade_interface_reynolds', parallelism='[seq]', cray_inline=True)

        real(wp), dimension(3), intent(in) :: xi_K  !< Reference map of this side, all three components
        !> Shear and volume Reynolds numbers, per viscous fluid. Second extent matches the callers' locals.
        #:if MFC_CASE_OPTIMIZATION
            real(wp), dimension(2, ${num_fluids}$), intent(out) :: Res_K
        #:elif USING_AMD
            real(wp), dimension(2, 3), intent(out) :: Res_K
        #:else
            real(wp), dimension(2, num_fluids), intent(out) :: Res_K
        #:endif
        integer :: i, q

        $:GPU_LOOP(parallelism='[seq]')
        do i = 1, 2
            $:GPU_LOOP(parallelism='[seq]')
            do q = 1, Re_size_max
                Res_K(i, q) = Res_gs(i, q)
            end do
            $:GPU_LOOP(parallelism='[seq]')
            do q = 1, Re_size(i)
                if (Re_graded_flag(Re_idx(i, q))) call s_grade_Re(xi_K(1), xi_K(2), xi_K(3), Re_idx(i, q), i, Res_K(i, q))
            end do
        end do

    end subroutine s_grade_interface_reynolds

    !> One interface side's graded shear moduli, evaluated at that side's reference map. Same contract as the Reynolds version
    !! above: start from the static per-fluid table, override only the flagged fluids.
    subroutine s_grade_interface_Ca_inv(xi_K, Ca_inv_rs_K)

        $:GPU_ROUTINE(function_name='s_grade_interface_Ca_inv', parallelism='[seq]', cray_inline=True)

        real(wp), dimension(3), intent(in) :: xi_K
        #:if not MFC_CASE_OPTIMIZATION and USING_AMD
            real(wp), dimension(3), intent(out) :: Ca_inv_rs_K
        #:else
            real(wp), dimension(num_fluids), intent(out) :: Ca_inv_rs_K
        #:endif
        integer :: i

        $:GPU_LOOP(parallelism='[seq]')
        do i = 1, num_fluids
            Ca_inv_rs_K(i) = Ca_invs_rs(i)
            if (Ca_inv_graded_flag(i)) call s_grade_Ca_inv(xi_K(1), xi_K(2), xi_K(3), i, Ca_inv_rs_K(i))
        end do

    end subroutine s_grade_interface_Ca_inv

    !> Compute the shear and volume Reynolds numbers of one Riemann state by inverse-weighting the fluid Reynolds numbers with the
    !! volume fractions.
    subroutine s_compute_interface_reynolds(alpha_K, Re_K, Res)

        $:GPU_ROUTINE(function_name='s_compute_interface_reynolds', parallelism='[seq]', cray_inline=True)

        #:if not MFC_CASE_OPTIMIZATION and USING_AMD
            real(wp), dimension(3), intent(in) :: alpha_K
        #:else
            real(wp), dimension(num_fluids), intent(in) :: alpha_K
        #:endif
        real(wp), dimension(2), intent(out) :: Re_K
        ! Graded Re override for this interface; absent, Res_gs is used (unchanged behavior). Second extent matches the
        ! callers' locals, not Res_gs, which is a module array and keeps its Re_size_max bound.
        #:if MFC_CASE_OPTIMIZATION
            real(wp), optional, dimension(2, ${num_fluids}$), intent(in) :: Res
        #:elif USING_AMD
            real(wp), optional, dimension(2, 3), intent(in) :: Res
        #:else
            real(wp), optional, dimension(2, num_fluids), intent(in) :: Res
        #:endif
        integer :: i, q  !< Loop iterators

        $:GPU_LOOP(parallelism='[seq]')
        do i = 1, 2
            Re_K(i) = dflt_real

            if (Re_size(i) > 0) Re_K(i) = 0._wp

            if (present(Res)) then
                $:GPU_LOOP(parallelism='[seq]')
                do q = 1, Re_size(i)
                    Re_K(i) = alpha_K(Re_idx(i, q))/Res(i, q) + Re_K(i)
                end do
            else
                $:GPU_LOOP(parallelism='[seq]')
                do q = 1, Re_size(i)
                    Re_K(i) = alpha_K(Re_idx(i, q))/Res_gs(i, q) + Re_K(i)
                end do
            end if

            Re_K(i) = 1._wp/max(Re_K(i), sgm_eps)
        end do

    end subroutine s_compute_interface_reynolds

    !> Accumulate the hypoelastic stress contribution to the energies of the left and right Riemann states: mix the shear modulus
    !! over the fluids, add the elastic energy of each stress component (doubled for the shear components) on each side whose
    !! mixture modulus is non-negligible, then scale the returned moduli by the continuum damage state when damage is modeled
    !! (energy uses the undamaged modulus; the damaged moduli feed the callers' wave speeds). The elastic shear stresses are loaded
    !! from the state buffers by the caller, which reuses them for the stress fluxes and elastic wave speeds. The Ca_inv > verysmall
    !! per-side gate is a deliberate maintainer ruling that replaces HLL's former hard-coded Ca_inv > 1000 stability floor, retiring
    !! its "TODO take out if statement if stable without".
    subroutine s_compute_hypoelastic_interface_energy(nf, alpha_L, alpha_R, damage_L, damage_R, tau_e_L, tau_e_R, Ca_inv_L, &
        & Ca_inv_R, E_L, E_R, Ca_inv_rs_L, Ca_inv_rs_R)

        $:GPU_ROUTINE(function_name='s_compute_hypoelastic_interface_energy', parallelism='[seq]', cray_inline=True)

        integer, intent(in)                 :: nf                  !< Number of fluids to mix the shear modulus over
        real(wp), dimension(nf), intent(in) :: alpha_L, alpha_R    !< Left and right volume fractions
        real(wp), intent(in)                :: damage_L, damage_R  !< Continuum damage states (referenced only when cont_damage)
        real(wp), dimension(6), intent(in)  :: tau_e_L, tau_e_R    !< Left and right elastic shear stresses
        real(wp), intent(out)               :: Ca_inv_L, Ca_inv_R  !< Left and right mixture shear moduli
        real(wp), intent(inout)             :: E_L, E_R            !< Left and right state energies
        ! Graded Ca_inv override, per side, same shape as the module's own Ca_invs_rs; absent, Ca_invs_rs is used
        ! (unchanged behavior).
        real(wp), dimension(nf), intent(in), optional :: Ca_inv_rs_L, Ca_inv_rs_R
        integer                                       :: i  !< Loop iterator

        Ca_inv_L = 0._wp; Ca_inv_R = 0._wp

        if (present(Ca_inv_rs_L)) then
            $:GPU_LOOP(parallelism='[seq]')
            do i = 1, nf
                Ca_inv_L = Ca_inv_L + alpha_L(i)*Ca_inv_rs_L(i)
                Ca_inv_R = Ca_inv_R + alpha_R(i)*Ca_inv_rs_R(i)
            end do
        else
            $:GPU_LOOP(parallelism='[seq]')
            do i = 1, nf
                Ca_inv_L = Ca_inv_L + alpha_L(i)*Ca_invs_rs(i)
                Ca_inv_R = Ca_inv_R + alpha_R(i)*Ca_invs_rs(i)
            end do
        end if

        ! Elastic energy uses the undamaged modulus, so this loop precedes the damage scaling
        $:GPU_LOOP(parallelism='[seq]')
        do i = 1, eqn_idx%stress%end - eqn_idx%stress%beg + 1
            ! Elastic contribution to energy if Ca_inv large enough
            if (Ca_inv_L > verysmall) then
                E_L = E_L + (tau_e_L(i)*tau_e_L(i))/(4._wp*Ca_inv_L)
                ! Double for shear stresses
                if (${IS_SHEAR('eqn_idx%stress%beg - 1 + i')}$) then
                    E_L = E_L + (tau_e_L(i)*tau_e_L(i))/(4._wp*Ca_inv_L)
                end if
            end if
            if (Ca_inv_R > verysmall) then
                E_R = E_R + (tau_e_R(i)*tau_e_R(i))/(4._wp*Ca_inv_R)
                ! Double for shear stresses
                if (${IS_SHEAR('eqn_idx%stress%beg - 1 + i')}$) then
                    E_R = E_R + (tau_e_R(i)*tau_e_R(i))/(4._wp*Ca_inv_R)
                end if
            end if
        end do

        ! Damage scaling applies only to the returned moduli (used for wave speeds)
        if (cont_damage) then
            Ca_inv_L = Ca_inv_L*max((1._wp - damage_L), 0._wp)
            Ca_inv_R = Ca_inv_R*max((1._wp - damage_R), 0._wp)
        end if

    end subroutine s_compute_hypoelastic_interface_energy

    !> Compute the advective part of the HLLC star-state momentum flux in the wave-normal direction (pressure excluded), used to
    !! assemble the geometrical source flux of the cylindrical and azimuthal sweeps.
    function f_compute_hllc_star_momentum_flux(rho_L, rho_R, vel_L_norm, vel_R_norm, s_M, s_P, s_S, xi_L, xi_R, xi_M, xi_P, &
        & dir_flg_norm) result(flux_mom)

        $:GPU_ROUTINE(function_name='f_compute_hllc_star_momentum_flux', parallelism='[seq]', cray_inline=True)

        real(wp), intent(in) :: rho_L, rho_R            !< Left and right densities
        real(wp), intent(in) :: vel_L_norm, vel_R_norm  !< Left and right wave-normal velocities
        real(wp), intent(in) :: s_M, s_P, s_S           !< Clamped left/right and contact wave speeds
        real(wp), intent(in) :: xi_L, xi_R, xi_M, xi_P  !< Star-state compression factors and upwind selectors
        real(wp), intent(in) :: dir_flg_norm            !< Direction flag of the wave-normal direction
        real(wp)             :: flux_mom

        flux_mom = xi_M*(rho_L*(vel_L_norm*vel_L_norm + s_M*(xi_L*(dir_flg_norm*s_S + (1._wp - dir_flg_norm)*vel_L_norm) &
                         & - vel_L_norm))) + xi_P*(rho_R*(vel_R_norm*vel_R_norm + s_P*(xi_R*(dir_flg_norm*s_S + (1._wp &
                         & - dir_flg_norm)*vel_R_norm) - vel_R_norm)))

    end function f_compute_hllc_star_momentum_flux

    !> Reshape and copy the Riemann-solver flux buffers back to the physical-space output arrays for the selected sweep direction,
    !! finalizing the Riemann solve. Two variants are emitted from one template so the shared unpermute logic cannot drift apart:
    !! the plain routine also copies the advection flux_src set and the grid_geometry==3 z-sweep geometric source flux, while the
    !! _hatR variant unpermutes the hat_R-anchored flux_hatR_rs* set of the fused dual-pass HLLD solve (called between the two RHS
    !! assemblies) and is a strict subset: flux_src is anchor-independent (already finalized with the hat_L set) and its geometric
    !! source flux only exists for the axisymmetric y-sweep.
    #:for SUFFIX in ['', '_hatR']
        #:set INFIX = 'hatR_' if SUFFIX else ''
        #:if SUFFIX == ''
            subroutine s_finalize_riemann_solver(flux_vf, flux_src_vf, flux_gsrc_vf, norm_dir)

                type(scalar_field), dimension(sys_size), intent(inout) :: flux_vf, flux_src_vf, flux_gsrc_vf

            #:else
                subroutine s_finalize_riemann_solver_hatR(flux_vf, flux_gsrc_vf, norm_dir)

                    type(scalar_field), dimension(sys_size), intent(inout) :: flux_vf, flux_gsrc_vf

                #:endif
                integer, intent(in) :: norm_dir
                integer             :: i, j, k, l  !< Generic loop iterators
                ! Reshaping Outputted Data in y-direction

                if (norm_dir == 2) then
                    $:GPU_PARALLEL_LOOP(collapse=3)
                    do l = is3%beg, is3%end
                        do j = is1%beg, is1%end
                            do k = is2%beg, is2%end
                                $:GPU_LOOP(parallelism='[seq]')
                                do i = 1, sys_size
                                    flux_vf(i)%sf(k, j, l) = flux_${INFIX}$rsx_vf(k, j, l, i)
                                end do
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()

                    if (cyl_coord) then
                        $:GPU_PARALLEL_LOOP(collapse=4)
                        do i = 1, sys_size
                            do l = is3%beg, is3%end
                                do j = is1%beg, is1%end
                                    do k = is2%beg, is2%end
                                        flux_gsrc_vf(i)%sf(k, j, l) = flux_gsrc_${INFIX}$rsx_vf(k, j, l, i)
                                    end do
                                end do
                            end do
                        end do
                        $:END_GPU_PARALLEL_LOOP()
                    end if

                    #:if SUFFIX == ''
                        $:GPU_PARALLEL_LOOP(collapse=3)
                        do l = is3%beg, is3%end
                            do j = is1%beg, is1%end
                                do k = is2%beg, is2%end
                                    flux_src_vf(eqn_idx%adv%beg)%sf(k, j, l) = flux_src_rsx_vf(k, j, l, eqn_idx%adv%beg)
                                end do
                            end do
                        end do
                        $:END_GPU_PARALLEL_LOOP()

                        ! Copy the per-fluid flux_src entries only for the alpha-interface representation. HLLD
                        ! (adv_src_mode_none) writes only the adv%beg row, so its per-fluid entries are never
                        ! initialized and must not be copied out; nothing consumes them in that mode.
                        if (adv_src_mode == adv_src_mode_alpha_iface) then
                            $:GPU_PARALLEL_LOOP(collapse=4)
                            do i = eqn_idx%adv%beg + 1, eqn_idx%adv%end
                                do l = is3%beg, is3%end
                                    do j = is1%beg, is1%end
                                        do k = is2%beg, is2%end
                                            flux_src_vf(i)%sf(k, j, l) = flux_src_rsx_vf(k, j, l, i)
                                        end do
                                    end do
                                end do
                            end do
                            $:END_GPU_PARALLEL_LOOP()
                        end if
                    #:endif
                    ! Reshaping Outputted Data in z-direction
                else if (norm_dir == 3) then
                    $:GPU_PARALLEL_LOOP(collapse=3)
                    do j = is1%beg, is1%end
                        do k = is2%beg, is2%end
                            do l = is3%beg, is3%end
                                $:GPU_LOOP(parallelism='[seq]')
                                do i = 1, sys_size
                                    flux_vf(i)%sf(l, k, j) = flux_${INFIX}$rsx_vf(l, k, j, i)
                                end do
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()
                    #:if SUFFIX == ''
                        if (grid_geometry == 3) then
                            $:GPU_PARALLEL_LOOP(collapse=4)
                            do i = 1, sys_size
                                do j = is1%beg, is1%end
                                    do k = is2%beg, is2%end
                                        do l = is3%beg, is3%end
                                            flux_gsrc_vf(i)%sf(l, k, j) = flux_gsrc_rsx_vf(l, k, j, i)
                                        end do
                                    end do
                                end do
                            end do
                            $:END_GPU_PARALLEL_LOOP()
                        end if

                        $:GPU_PARALLEL_LOOP(collapse=3)
                        do j = is1%beg, is1%end
                            do k = is2%beg, is2%end
                                do l = is3%beg, is3%end
                                    flux_src_vf(eqn_idx%adv%beg)%sf(l, k, j) = flux_src_rsx_vf(l, k, j, eqn_idx%adv%beg)
                                end do
                            end do
                        end do
                        $:END_GPU_PARALLEL_LOOP()

                        ! Copy the per-fluid flux_src entries only for the alpha-interface representation. HLLD
                        ! (adv_src_mode_none) writes only the adv%beg row, so its per-fluid entries are never
                        ! initialized and must not be copied out; nothing consumes them in that mode.
                        if (adv_src_mode == adv_src_mode_alpha_iface) then
                            $:GPU_PARALLEL_LOOP(collapse=4)
                            do i = eqn_idx%adv%beg + 1, eqn_idx%adv%end
                                do j = is1%beg, is1%end
                                    do k = is2%beg, is2%end
                                        do l = is3%beg, is3%end
                                            flux_src_vf(i)%sf(l, k, j) = flux_src_rsx_vf(l, k, j, i)
                                        end do
                                    end do
                                end do
                            end do
                            $:END_GPU_PARALLEL_LOOP()
                        end if
                    #:endif
                else if (norm_dir == 1) then
                    $:GPU_PARALLEL_LOOP(collapse=3)
                    do l = is3%beg, is3%end
                        do k = is2%beg, is2%end
                            do j = is1%beg, is1%end
                                $:GPU_LOOP(parallelism='[seq]')
                                do i = 1, sys_size
                                    flux_vf(i)%sf(j, k, l) = flux_${INFIX}$rsx_vf(j, k, l, i)
                                end do
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()

                    #:if SUFFIX == ''
                        $:GPU_PARALLEL_LOOP(collapse=3)
                        do l = is3%beg, is3%end
                            do k = is2%beg, is2%end
                                do j = is1%beg, is1%end
                                    flux_src_vf(eqn_idx%adv%beg)%sf(j, k, l) = flux_src_rsx_vf(j, k, l, eqn_idx%adv%beg)
                                end do
                            end do
                        end do
                        $:END_GPU_PARALLEL_LOOP()

                        ! Copy the per-fluid flux_src entries only for the alpha-interface representation. HLLD
                        ! (adv_src_mode_none) writes only the adv%beg row, so its per-fluid entries are never
                        ! initialized and must not be copied out; nothing consumes them in that mode.
                        if (adv_src_mode == adv_src_mode_alpha_iface) then
                            $:GPU_PARALLEL_LOOP(collapse=4)
                            do i = eqn_idx%adv%beg + 1, eqn_idx%adv%end
                                do l = is3%beg, is3%end
                                    do k = is2%beg, is2%end
                                        do j = is1%beg, is1%end
                                            flux_src_vf(i)%sf(j, k, l) = flux_src_rsx_vf(j, k, l, i)
                                        end do
                                    end do
                                end do
                            end do
                            $:END_GPU_PARALLEL_LOOP()
                        end if
                    #:endif
                end if

            end subroutine s_finalize_riemann_solver${SUFFIX}$
        #:endfor
    end module m_riemann_state
