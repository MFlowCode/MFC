!>
!! @file
!! @brief Contains module m_chemistry
!! @author Henry Le Berre <hberre3@gatech.edu>

#:include 'macros.fpp'
#:include 'case.fpp'

!> @brief Multi-species chemistry interface for thermodynamic properties, reaction rates, and transport coefficients
module m_chemistry

    use m_thermochem, only: num_species, molecular_weights, get_temperature, get_net_production_rates, &
        & get_creation_destruction_rates, get_mole_fractions, get_species_binary_mass_diffusivities, &
        & get_species_mass_diffusivities_mixavg, gas_constant, get_mixture_molecular_weight, get_mixture_energy_mass, &
        & get_mixture_thermal_conductivity_mixavg, get_species_enthalpies_rt, get_mixture_viscosity_mixavg, &
        & get_mixture_specific_heat_cp_mass, get_mixture_specific_heat_cv_mass, get_mixture_enthalpy_mass
    use m_thermochem_state, only: get_mixavg_transport_state, get_species_enthalpies_mass
    use m_global_parameters

    implicit none

    type(int_bounds_info) :: isc1, isc2, isc3
    $:GPU_DECLARE(create='[isc1, isc2, isc3]')

    !> Largest species loss rate (1/s) of the explicit reaction source since last reset: a bound on the Jacobian spectral radius
    real(wp)            :: chem_loss_max = 0._wp
    real(wp), parameter :: y_floor_stiff = 1.e-16_wp

contains

    !> Compute mixture viscosities for left and right states and invert them for use as reciprocal Reynolds numbers.
    subroutine compute_viscosity_and_inversion(T_L, Ys_L, T_R, Ys_R, Re_L, Re_R)

        $:GPU_ROUTINE(function_name='compute_viscosity_and_inversion',parallelism='[seq]', cray_inline=True)

        real(wp), intent(inout)                         :: T_L, T_R, Re_L, Re_R
        real(wp), dimension(num_species), intent(inout) :: Ys_R, Ys_L

        call get_mixture_viscosity_mixavg(T_L, Ys_L, Re_L)
        call get_mixture_viscosity_mixavg(T_R, Ys_R, Re_R)
        ! Convert dynamic viscosity to inverse (MFC stores 1/mu for Reynolds number convention)
        Re_L = 1.0_wp/Re_L
        Re_R = 1.0_wp/Re_R

    end subroutine compute_viscosity_and_inversion

    !> Effective Reynolds numbers 1/(rho*D) from the largest local transport diffusivity D -- mu/rho with viscous, and
    !! lambda/(rho*cv) and the mixture-averaged diffusivities of the species present with chem_params%diffusion -- so the viscous dt
    !! limit (dx^2*rho*Re) tracks the transport actually integrated, summed over the num_dims directions.
    subroutine s_compute_transport_dt_re(pres, rho, T, Ys, Re)

        $:GPU_ROUTINE(function_name='s_compute_transport_dt_re',parallelism='[seq]', cray_inline=True)

        real(wp), intent(in)                         :: pres, rho, T
        real(wp), dimension(num_species), intent(in) :: Ys
        real(wp), dimension(2), intent(out)          :: Re
        real(wp)                                     :: D_max, prop, cv
        real(wp), dimension(num_species)             :: D_k
        integer                                      :: i

        D_max = 0._wp
        if (viscous) then
            call get_mixture_viscosity_mixavg(T, Ys, prop)
            D_max = prop/rho
        end if
        if (chem_params%diffusion) then
            ! cv, not cp: a cell cannot expand within a step, so the grid-scale mode of T diffuses at lambda/(rho*cv)
            call get_mixture_thermal_conductivity_mixavg(T, Ys, prop)
            call get_mixture_specific_heat_cv_mass(T, Ys, cv)
            D_max = max(D_max, prop/(rho*cv))
            if (chem_params%transport_model == 1) then
                call get_species_mass_diffusivities_mixavg(pres, T, Ys, D_k)
                ! A species with Y = 0 has no flux and nothing to amplify, so only the species present limit dt
                $:GPU_LOOP(parallelism='[seq]')
                do i = 1, num_species
                    if (Ys(i) /= 0._wp) D_max = max(D_max, D_k(i))
                end do
            end if
        end if
        ! The diffusion numbers of the num_dims directions add up
        Re(:) = 1._wp/(rho*real(num_dims, wp)*max(D_max, sgm_eps))

    end subroutine s_compute_transport_dt_re

    !> Initialize the temperature field from conservative variables by inverting the energy equation.
    subroutine s_compute_q_T_sf(q_T_sf, q_cons_vf, bounds)

        ! Initialize the temperature field at the start of the simulation to reasonable values. Temperature is computed the regular
        ! way using the conservative variables.

        type(scalar_field), intent(inout)                   :: q_T_sf
        type(scalar_field), dimension(sys_size), intent(in) :: q_cons_vf
        type(int_bounds_info), dimension(1:3), intent(in)   :: bounds
        integer                                             :: x, y, z, eqn
        real(wp)                                            :: energy, T_in
        real(wp), dimension(num_species)                    :: Ys

        do z = bounds(3)%beg, bounds(3)%end
            do y = bounds(2)%beg, bounds(2)%end
                do x = bounds(1)%beg, bounds(1)%end
                    do eqn = eqn_idx%species%beg, eqn_idx%species%end
                        Ys(eqn - eqn_idx%species%beg + 1) = q_cons_vf(eqn)%sf(x, y, z)/q_cons_vf(eqn_idx%cont%beg)%sf(x, y, z)
                    end do

                    ! e = E - 1/2*|u|^2 cons. eqn_idx%E = \rho E cons. eqn_idx%cont%beg = \rho (1-fluid model) cons. eqn_idx%mom%beg
                    ! + i = \rho u_i
                    energy = q_cons_vf(eqn_idx%E)%sf(x, y, z)/q_cons_vf(eqn_idx%cont%beg)%sf(x, y, z)
                    do eqn = eqn_idx%mom%beg, eqn_idx%mom%end
                        energy = energy - 0.5_wp*(q_cons_vf(eqn)%sf(x, y, z)/q_cons_vf(eqn_idx%cont%beg)%sf(x, y, z))**2._wp
                    end do

                    T_in = real(q_T_sf%sf(x, y, z), kind=wp)
                    call get_temperature(energy, dflt_T_guess, Ys, .true., T_in)
                    q_T_sf%sf(x, y, z) = T_in
                end do
            end do
        end do

    end subroutine s_compute_q_T_sf

    !> Compute the temperature field from primitive variables using the ideal gas law and mixture molecular weight.
    subroutine s_compute_T_from_primitives(q_T_sf, q_prim_vf, bounds)

        type(scalar_field), intent(inout)                   :: q_T_sf
        type(scalar_field), dimension(sys_size), intent(in) :: q_prim_vf
        type(int_bounds_info), dimension(1:3), intent(in)   :: bounds
        integer                                             :: x, y, z, i
        real(wp), dimension(num_species)                    :: Ys
        real(wp)                                            :: mix_mol_weight

        do z = bounds(3)%beg, bounds(3)%end
            do y = bounds(2)%beg, bounds(2)%end
                do x = bounds(1)%beg, bounds(1)%end
                    do i = eqn_idx%species%beg, eqn_idx%species%end
                        Ys(i - eqn_idx%species%beg + 1) = q_prim_vf(i)%sf(x, y, z)
                    end do

                    call get_mixture_molecular_weight(Ys, mix_mol_weight)
                    q_T_sf%sf(x, y, z) = q_prim_vf(eqn_idx%E)%sf(x, y, z)*mix_mol_weight/(gas_constant*q_prim_vf(1)%sf(x, y, z))
                end do
            end do
        end do

    end subroutine s_compute_T_from_primitives

    !> Add chemical reaction source terms to the species transport RHS using net production rates.
    subroutine s_compute_chemistry_reaction_flux(rhs_vf, q_cons_qp, q_T_sf, q_prim_qp, bounds, track_stiff)

        type(scalar_field), dimension(sys_size), intent(inout) :: rhs_vf
        type(scalar_field), intent(inout) :: q_T_sf
        type(scalar_field), dimension(sys_size), intent(inout) :: q_cons_qp, q_prim_qp
        type(int_bounds_info), dimension(1:3), intent(in) :: bounds
        logical, intent(in) :: track_stiff  !< also record the max species loss rate (chem_loss_max)
        integer :: x, y, z
        integer :: eqn
        real(wp) :: T
        real(wp) :: rho, omega_m, loss_max
        real(wp), dimension(${NUM_SPECIES}$) :: Ys
        real(wp), dimension(${NUM_SPECIES}$) :: omega, ddot

        loss_max = 0._wp
        $:GPU_PARALLEL_LOOP(collapse=3, private='[Ys, omega, ddot, eqn, T, rho, omega_m]', reduction='[[loss_max]]', &
                            & reductionOp='[MAX]', copyin='[bounds, track_stiff]')
        do z = bounds(3)%beg, bounds(3)%end
            do y = bounds(2)%beg, bounds(2)%end
                do x = bounds(1)%beg, bounds(1)%end
                    $:GPU_LOOP(parallelism='[seq]')
                    do eqn = eqn_idx%species%beg, eqn_idx%species%end
                        Ys(eqn - eqn_idx%species%beg + 1) = q_prim_qp(eqn)%sf(x, y, z)
                    end do

                    rho = q_cons_qp(eqn_idx%cont%end)%sf(x, y, z)
                    T = q_T_sf%sf(x, y, z)

                    if (track_stiff) then
                        call get_creation_destruction_rates(rho, T, Ys, omega, ddot)
                        $:GPU_LOOP(parallelism='[seq]')
                        do eqn = 1, num_species
                            ! pseudo-first-order loss rate of species eqn: bounds the Jacobian spectral radius
                            loss_max = max(loss_max, molecular_weights(eqn)*ddot(eqn)/(rho*max(Ys(eqn), y_floor_stiff)))
                            omega(eqn) = omega(eqn) - ddot(eqn)
                        end do
                    else
                        call get_net_production_rates(rho, T, Ys, omega)
                    end if

                    $:GPU_LOOP(parallelism='[seq]')
                    do eqn = eqn_idx%species%beg, eqn_idx%species%end
                        omega_m = molecular_weights(eqn - eqn_idx%species%beg + 1)*omega(eqn - eqn_idx%species%beg + 1)
                        rhs_vf(eqn)%sf(x, y, z) = rhs_vf(eqn)%sf(x, y, z) + omega_m
                    end do
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()
        chem_loss_max = max(chem_loss_max, loss_max)

    end subroutine s_compute_chemistry_reaction_flux

    !> Operator-split integration of the reaction source with an alpha-QSS (Mott quasi-steady-state) reactor. Called after the flow
    !! update: each cell's constant-(rho, e) reactor is advanced over dtime with chem_params%reaction_substeps predictor-corrector
    !! sub-steps -- or, when adap_substeps = T, an adaptive count nsub clamped to [reaction_substeps, reaction_substeps_max] and
    !! sized once per rank from the rank's stiffest cell -- updating the species partial densities and temperature in place. Mixture
    !! density, momentum, and total energy are unchanged (reactions convert chemical to thermal energy at fixed internal energy).
    !! The alpha-QSS update treats each species' destruction as a pseudo-first-order loss, so it is stable for stiff ignition where
    !! an explicit source would overshoot and diverge, and relaxes to the correct chemical equilibrium rather than over-heating.
    !! Reaction is split from the flow update at first order (Lie-Trotter), and each sub-step renormalizes the mass fractions to sum
    !! to one (which does not strictly conserve elemental composition).
    subroutine s_chemistry_reaction_substep(q_cons_vf, q_T_sf, dtime, bounds)

        type(scalar_field), dimension(sys_size), intent(inout) :: q_cons_vf
        type(scalar_field), intent(inout)                      :: q_T_sf
        real(wp), intent(in)                                   :: dtime
        type(int_bounds_info), dimension(1:3), intent(in)      :: bounds
        integer                                                :: x, y, z, eqn, s, nsub
        real(wp)                                               :: rho, energy, T, T_new, dt_sub, Ysum
        real(wp)                                               :: wr, loss_i, prod_p, loss_p, Lbar, pbar
        real(wp)                                               :: stiff_max, cell_stiff
        real(wp), parameter                                    :: y_floor = 1.e-16_wp
        ! stiff_target: fractional net composition change per sub-step targeted when sizing the adaptive
        ! nsub. An uncalibrated engineering default -- alpha-QSS is unconditionally stable, so it trades
        ! accuracy for cost (never stability), and the cost is bounded by reaction_substeps_max.
        real(wp), parameter                  :: stiff_target = 0.5_wp
        real(wp), dimension(${NUM_SPECIES}$) :: Ys, cdot, ddot, y0, prod0, Lloss, alp

        if (chem_params%adap_substeps) then
            ! Pass 1: per-rank local stiffness probe -> adapt nsub for this step, no MPI. Each rank
            ! sizes its own work from the largest fractional net species change any of its cells sees.
            stiff_max = 0._wp
            $:GPU_PARALLEL_LOOP(collapse=3, private='[Ys, cdot, eqn, rho, T, T_new, energy, wr, cell_stiff]', &
                                & reduction='[[stiff_max]]', reductionOp='[MAX]', copyin='[bounds, dtime]')
            do z = bounds(3)%beg, bounds(3)%end
                do y = bounds(2)%beg, bounds(2)%end
                    do x = bounds(1)%beg, bounds(1)%end
                        rho = q_cons_vf(eqn_idx%cont%beg)%sf(x, y, z)
                        $:GPU_LOOP(parallelism='[seq]')
                        do eqn = eqn_idx%species%beg, eqn_idx%species%end
                            Ys(eqn - eqn_idx%species%beg + 1) = q_cons_vf(eqn)%sf(x, y, z)/rho
                        end do
                        ! q_T_sf still holds the pre-update RK-stage temperature; re-solve T from the fresh
                        ! post-advection internal energy so a just-shock-heated cell is probed at its true
                        ! (hot) temperature. Otherwise the stiffness is under-read and nsub under-sizes
                        ! exactly at an ignition front.
                        energy = q_cons_vf(eqn_idx%E)%sf(x, y, z)/rho
                        $:GPU_LOOP(parallelism='[seq]')
                        do eqn = eqn_idx%mom%beg, eqn_idx%mom%end
                            energy = energy - 0.5_wp*(q_cons_vf(eqn)%sf(x, y, z)/rho)**2
                        end do
                        T = q_T_sf%sf(x, y, z)
                        call get_temperature(energy, T, Ys, .true., T_new)
                        T = T_new
                        ! Net rate (creation - destruction) on purpose: nsub sizes the accuracy of the
                        ! composition trajectory, which is set by how fast Ys actually moves, not by the
                        ! raw forward/reverse magnitudes. In fast partial equilibrium the net is ~0 and the
                        ! composition is static, so the floor is adequate; the alpha-QSS update is itself
                        ! unconditionally stable, so an under-sized nsub loses accuracy, never stability.
                        call get_net_production_rates(rho, T, Ys, cdot)  ! net omega in cdot
                        cell_stiff = 0._wp
                        $:GPU_LOOP(parallelism='[seq]')
                        do eqn = 1, num_species
                            wr = molecular_weights(eqn)/rho
                            cell_stiff = max(cell_stiff, dtime*abs(wr*cdot(eqn))/max(Ys(eqn), y_floor))
                        end do
                        stiff_max = max(stiff_max, cell_stiff)
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
            nsub = ceiling(max(real(chem_params%reaction_substeps, wp), min(real(chem_params%reaction_substeps_max, wp), &
                           & stiff_max/stiff_target)))
        else
            nsub = chem_params%reaction_substeps
        end if
        dt_sub = dtime/real(nsub, wp)

        $:GPU_PARALLEL_LOOP(collapse=3, private='[Ys, cdot, ddot, y0, prod0, Lloss, alp, eqn, s, rho, energy, T, T_new, Ysum, wr, &
                            & loss_i, prod_p, loss_p, Lbar, pbar]', copyin='[bounds, dt_sub, nsub]')
        do z = bounds(3)%beg, bounds(3)%end
            do y = bounds(2)%beg, bounds(2)%end
                do x = bounds(1)%beg, bounds(1)%end
                    rho = q_cons_vf(eqn_idx%cont%beg)%sf(x, y, z)

                    $:GPU_LOOP(parallelism='[seq]')
                    do eqn = eqn_idx%species%beg, eqn_idx%species%end
                        Ys(eqn - eqn_idx%species%beg + 1) = q_cons_vf(eqn)%sf(x, y, z)/rho
                    end do

                    ! internal energy per mass, held fixed through the reactor sub-steps
                    energy = q_cons_vf(eqn_idx%E)%sf(x, y, z)/rho
                    $:GPU_LOOP(parallelism='[seq]')
                    do eqn = eqn_idx%mom%beg, eqn_idx%mom%end
                        energy = energy - 0.5_wp*(q_cons_vf(eqn)%sf(x, y, z)/rho)**2
                    end do

                    ! re-solve T from the fresh internal energy so the first predictor sub-step starts
                    ! from the post-advection state (q_T_sf holds the pre-update RK-stage temperature).
                    T = q_T_sf%sf(x, y, z)
                    call get_temperature(energy, T, Ys, .true., T_new)
                    T = T_new

                    do s = 1, nsub
                        ! predictor: rates at the start of the sub-step (one fused pass fills both)
                        call get_creation_destruction_rates(rho, T, Ys, cdot, ddot)
                        $:GPU_LOOP(parallelism='[seq]')
                        do eqn = 1, num_species
                            y0(eqn) = Ys(eqn)
                            wr = molecular_weights(eqn)/rho
                            prod0(eqn) = wr*cdot(eqn)  ! mass-fraction production
                            loss_i = wr*ddot(eqn)  ! mass-fraction loss
                            Lloss(eqn) = loss_i/max(Ys(eqn), y_floor)  ! pseudo-first-order loss rate
                            alp(eqn) = f_qss_alpha(dt_sub*Lloss(eqn))
                            Ys(eqn) = y0(eqn) + dt_sub*(prod0(eqn) - Lloss(eqn)*y0(eqn))/(1._wp + alp(eqn)*dt_sub*Lloss(eqn))
                        end do
                        ! corrector: re-evaluate rates at the predicted state (T is the Newton guess; T_new is intent(out))
                        call get_temperature(energy, T, Ys, .true., T_new)
                        call get_creation_destruction_rates(rho, T_new, Ys, cdot, ddot)
                        Ysum = 0._wp
                        $:GPU_LOOP(parallelism='[seq]')
                        do eqn = 1, num_species
                            wr = molecular_weights(eqn)/rho
                            prod_p = wr*cdot(eqn)
                            loss_p = wr*ddot(eqn)
                            Lbar = 0.5_wp*(Lloss(eqn) + loss_p/max(Ys(eqn), y_floor))
                            alp(eqn) = f_qss_alpha(dt_sub*Lbar)
                            pbar = alp(eqn)*prod_p + (1._wp - alp(eqn))*prod0(eqn)
                            Ys(eqn) = y0(eqn) + dt_sub*(pbar - Lbar*y0(eqn))/(1._wp + alp(eqn)*dt_sub*Lbar)
                            Ysum = Ysum + Ys(eqn)
                        end do
                        if (Ysum > y_floor) then
                            $:GPU_LOOP(parallelism='[seq]')
                            do eqn = 1, num_species
                                Ys(eqn) = Ys(eqn)/Ysum
                            end do
                        else
                            ! Degenerate corrector (every species vanished): keep the sub-step's starting composition
                            $:GPU_LOOP(parallelism='[seq]')
                            do eqn = 1, num_species
                                Ys(eqn) = y0(eqn)
                            end do
                        end if
                        call get_temperature(energy, T, Ys, .true., T_new)
                        T = T_new
                    end do

                    $:GPU_LOOP(parallelism='[seq]')
                    do eqn = eqn_idx%species%beg, eqn_idx%species%end
                        q_cons_vf(eqn)%sf(x, y, z) = rho*Ys(eqn - eqn_idx%species%beg + 1)
                    end do
                    q_T_sf%sf(x, y, z) = T
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_chemistry_reaction_substep

    !> alpha-QSS weight for a sub-step with dt*(loss rate) = r. (1 - alpha)*r < 1 for every r >= 0, so a step from non-negative mass
    !! fractions with non-negative production stays non-negative.
    pure function f_qss_alpha(r) result(alp)

        $:GPU_ROUTINE(parallelism='[seq]')
        real(wp), intent(in) :: r
        real(wp)             :: alp

        alp = (180._wp + r*(60._wp + r*(11._wp + r)))/(360._wp + r*(60._wp + r*(12._wp + r)))

    end function f_qss_alpha

    !> Compute species mass diffusion fluxes at cell interfaces using mixture-averaged diffusivities.
    subroutine s_compute_chemistry_diffusion_flux(idir, q_prim_qp, flux_src_flat, irx, iry, irz, q_T_sf, ib_marks, wall_a, ib_mode)

        type(scalar_field), dimension(sys_size), intent(in) :: q_prim_qp
        !> Flat (x, y, z, var) source-flux buffer; a plain-array dummy because src/common cannot `use m_riemann_state`.
        real(wp), dimension(-1:,-1:,-1:,1:), intent(inout) :: flux_src_flat
        type(int_bounds_info), intent(in)                  :: irx, iry, irz
        integer, intent(in)                                :: idir
        type(scalar_field), intent(in)                     :: q_T_sf
        !> ib_mode 0: no immersed body. 1: q_T_sf holds the mirrored conduction temperature in body cells (m_ibm), which supply only
        !! the face temperature difference, so their properties use the cell's own state temperature p W/(rho R). 2: also the
        !! reacting-wall area share of each body cell (ib_flux_wall, wall_a): those faces carry the surface rates in the Riemann
        !! flux, so diffusion keeps only conduction there. A kernel names ib_marks (and wall_a) only in the modes that use them, so
        !! they may be unallocated otherwise
        type(integer_field), intent(in)      :: ib_marks
        type(scalar_field), intent(in)       :: wall_a
        integer, intent(in)                  :: ib_mode
        real(wp), dimension(${NUM_SPECIES}$) :: Xs_L, Xs_R, Xs_cell, Ys_L, Ys_R, Ys_cell
        real(wp), dimension(${NUM_SPECIES}$) :: mass_diffusivities_mixavg1, mass_diffusivities_mixavg2
        real(wp), dimension(${NUM_SPECIES}$) :: mass_diffusivities_mixavg_Cell, dXk_dxi, h_l, h_r, h_k
        real(wp), dimension(${NUM_SPECIES}$) :: Mass_Diffu_Flux, dYk_dxi
        real(wp)                             :: Mass_Diffu_Energy
        real(wp)                             :: MW_L, MW_R, MW_cell, T_L, T_R, P_L, P_R, rho_L, rho_R, rho_cell, rho_Vic, Tp_L, Tp_R
        real(wp)                             :: lambda_L, lambda_R, lambda_Cell, dT_dxi, grid_spacing
        real(wp)                             :: Cp_L, Cp_R
        real(wp)                             :: diffusivity_L, diffusivity_R, diffusivity_cell
        real(wp)                             :: hmix_L, hmix_R, dh_dxi
        real(wp)                             :: Y_up, Y_dn, Y_up2, dY_up, dY_dn, Y_sum
        integer                              :: x, y, z, i, eqn
        integer, dimension(3)                :: offsets

        isc1 = irx; isc2 = iry; isc3 = irz

        $:GPU_UPDATE(device='[isc1, isc2, isc3]')

        if (chemistry) then
            ! Set offsets based on direction using array indexing
            offsets = 0
            offsets(idir) = 1
            ! Model 1: Mixture-Average Transport
            if (chem_params%transport_model == 1) then
                ! Note: Added 'i' and 'eqn' to private list.
                #:set _diff_names1 = ['x', 'y', 'z', 'i', 'eqn', 'Ys_L', 'Ys_R', 'Ys_cell', 'Xs_L', 'Xs_R', 'mass_diffusivities_mixavg1', &
                        & 'mass_diffusivities_mixavg2', 'mass_diffusivities_mixavg_Cell', 'h_l', 'h_r', 'Xs_cell', &
                        & 'h_k', 'dXk_dxi', 'Mass_Diffu_Flux', 'Mass_Diffu_Energy', 'MW_L', 'MW_R', 'MW_cell', 'T_L', &
                        & 'T_R', 'P_L', 'P_R', 'rho_L', 'rho_R', 'rho_cell', 'rho_Vic', 'lambda_L', 'lambda_R', 'lambda_Cell', &
                        & 'dT_dxi', 'grid_spacing', 'Y_up', 'Y_dn', 'Y_up2', 'dY_up', 'dY_dn', 'Y_sum', 'Tp_L', 'Tp_R']
                #:set _diff_priv1 = '[' + ', '.join(_diff_names1) + ']'
                #:for MODE in [0, 1, 2]
                    #:set MARKS = MODE > 0
                    #:set WALL = MODE == 2
                    if (ib_mode == ${MODE}$) then
                        $:GPU_PARALLEL_LOOP(collapse=3, private=_diff_priv1, copyin='[offsets]')
                        do z = isc3%beg, isc3%end
                            do y = isc2%beg, isc2%end
                                do x = isc1%beg, isc1%end
                                    ! Calculate grid spacing using direction-based indexing
                                    select case (idir)
                                    case (1)
                                        grid_spacing = x_cc(x + 1) - x_cc(x)
                                    case (2)
                                        grid_spacing = y_cc(y + 1) - y_cc(y)
                                    case (3)
                                        grid_spacing = z_cc(z + 1) - z_cc(z)
                                        ! 3D cylindrical: z is theta, so the face gradient is (1/r) d/dtheta
                                        if (grid_geometry == 3) grid_spacing = y_cc(y)*grid_spacing
                                    end select

                                    ! Extract species mass fractions
                                    $:GPU_LOOP(parallelism='[seq]')
                                    do i = eqn_idx%species%beg, eqn_idx%species%end
                                        Ys_L(i - eqn_idx%species%beg + 1) = q_prim_qp(i)%sf(x, y, z)
                                        Ys_R(i - eqn_idx%species%beg + 1) = q_prim_qp(i)%sf(x + offsets(1), y + offsets(2), &
                                             & z + offsets(3))
                                        Ys_cell(i - eqn_idx%species%beg + 1) = 0.5_wp*(Ys_L(i - eqn_idx%species%beg + 1) + Ys_R(i &
                                                & - eqn_idx%species%beg + 1))
                                    end do

                                    P_L = q_prim_qp(eqn_idx%E)%sf(x, y, z)
                                    P_R = q_prim_qp(eqn_idx%E)%sf(x + offsets(1), y + offsets(2), z + offsets(3))

                                    rho_L = q_prim_qp(1)%sf(x, y, z)
                                    rho_R = q_prim_qp(1)%sf(x + offsets(1), y + offsets(2), z + offsets(3))

                                    T_L = q_T_sf%sf(x, y, z)
                                    T_R = q_T_sf%sf(x + offsets(1), y + offsets(2), z + offsets(3))

                                    rho_cell = 0.5_wp*(rho_L + rho_R)
                                    dT_dxi = (T_R - T_L)/grid_spacing

                                    ! Temperature the properties are evaluated at: q_T_sf's, except in a body cell (see ib_mode)
                                    Tp_L = T_L
                                    Tp_R = T_R
                                    #:if MARKS
                                        call get_mixture_molecular_weight(Ys_L, MW_L)
                                        call get_mixture_molecular_weight(Ys_R, MW_R)
                                        Tp_L = f_property_temperature(T_L, P_L, MW_L, rho_L, ib_marks, x, y, z)
                                        Tp_R = f_property_temperature(T_R, P_R, MW_R, rho_R, ib_marks, x + offsets(1), &
                                                                      & y + offsets(2), z + offsets(3))
                                    #:endif

                                    ! Transport state and species enthalpies [J/kg] of each side
                                    call get_mixavg_transport_state(P_L, Tp_L, Ys_L, MW_L, Xs_L, mass_diffusivities_mixavg1, &
                                                                    & lambda_L)
                                    call get_mixavg_transport_state(P_R, Tp_R, Ys_R, MW_R, Xs_R, mass_diffusivities_mixavg2, &
                                                                    & lambda_R)
                                    MW_cell = 0.5_wp*(MW_L + MW_R)

                                    call get_species_enthalpies_mass(Tp_L, h_l)
                                    call get_species_enthalpies_mass(Tp_R, h_r)

                                    ! Calculate species properties and gradients
                                    $:GPU_LOOP(parallelism='[seq]')
                                    do i = eqn_idx%species%beg, eqn_idx%species%end
                                        Xs_cell(i - eqn_idx%species%beg + 1) = 0.5_wp*(Xs_L(i - eqn_idx%species%beg + 1) + Xs_R(i &
                                                & - eqn_idx%species%beg + 1))
                                        h_k(i - eqn_idx%species%beg + 1) = 0.5_wp*(h_l(i - eqn_idx%species%beg + 1) + h_r(i &
                                            & - eqn_idx%species%beg + 1))
                                        dXk_dxi(i - eqn_idx%species%beg + 1) = (Xs_R(i - eqn_idx%species%beg + 1) - Xs_L(i &
                                                & - eqn_idx%species%beg + 1))/grid_spacing
                                    end do

                                    ! Calculate mixture-averaged diffusivities
                                    $:GPU_LOOP(parallelism='[seq]')
                                    do i = eqn_idx%species%beg, eqn_idx%species%end
                                        mass_diffusivities_mixavg_Cell(i - eqn_idx%species%beg + 1) &
                                                                       & = (mass_diffusivities_mixavg2(i - eqn_idx%species%beg &
                                                                       & + 1) + mass_diffusivities_mixavg1(i &
                                                                       & - eqn_idx%species%beg + 1))/2.0_wp
                                    end do

                                    lambda_Cell = 0.5_wp*(lambda_R + lambda_L)

                                    ! Calculate mass diffusion fluxes
                                    rho_Vic = 0.0_wp
                                    Mass_Diffu_Energy = 0.0_wp

                                    $:GPU_LOOP(parallelism='[seq]')
                                    do eqn = eqn_idx%species%beg, eqn_idx%species%end
                                        Mass_Diffu_Flux(eqn - eqn_idx%species%beg + 1) &
                                                        & = rho_cell*mass_diffusivities_mixavg_Cell(eqn - eqn_idx%species%beg + 1) &
                                                        & *molecular_weights(eqn - eqn_idx%species%beg + 1)/MW_cell*dXk_dxi(eqn &
                                                        & - eqn_idx%species%beg + 1)
                                        rho_Vic = rho_Vic + Mass_Diffu_Flux(eqn - eqn_idx%species%beg + 1)
                                        Mass_Diffu_Energy = Mass_Diffu_Energy + h_k(eqn - eqn_idx%species%beg + 1) &
                                            & *Mass_Diffu_Flux(eqn - eqn_idx%species%beg + 1)
                                    end do

                                    ! The correction flux Y_k*rho_Vic is advective: Y at the face is the van Leer-limited upwind
                                    ! reconstruction along the correction velocity (second order where smooth, between the
                                    ! neighbours so Y >= 0), renormalised so sum Y = 1. The first-order upwind cell made the species
                                    ! first order.
                                    Y_sum = 0._wp
                                    $:GPU_LOOP(parallelism='[seq]')
                                    do i = 1, num_species
                                        if (rho_Vic >= 0._wp) then
                                            Y_up = Ys_L(i); Y_dn = Ys_R(i)
                                            Y_up2 = q_prim_qp(eqn_idx%species%beg + i - 1)%sf(x - offsets(1), y - offsets(2), &
                                                              & z - offsets(3))
                                        else
                                            Y_up = Ys_R(i); Y_dn = Ys_L(i)
                                            Y_up2 = q_prim_qp(eqn_idx%species%beg + i - 1)%sf(x + 2*offsets(1), y + 2*offsets(2), &
                                                              & z + 2*offsets(3))
                                        end if
                                        dY_dn = Y_dn - Y_up
                                        dY_up = Y_up - Y_up2
                                        Ys_cell(i) = Y_up
                                        if (dY_up*dY_dn > 0._wp) Ys_cell(i) = Y_up + dY_up*dY_dn/(dY_up + dY_dn)
                                        Y_sum = Y_sum + Ys_cell(i)
                                    end do
                                    $:GPU_LOOP(parallelism='[seq]')
                                    do i = 1, num_species
                                        Ys_cell(i) = Ys_cell(i)/Y_sum
                                    end do

                                    ! Apply corrections for mass conservation
                                    $:GPU_LOOP(parallelism='[seq]')
                                    do eqn = eqn_idx%species%beg, eqn_idx%species%end
                                        Mass_Diffu_Energy = Mass_Diffu_Energy - h_k(eqn - eqn_idx%species%beg + 1)*Ys_cell(eqn &
                                            & - eqn_idx%species%beg + 1)*rho_Vic
                                        Mass_Diffu_Flux(eqn - eqn_idx%species%beg + 1) = Mass_Diffu_Flux(eqn &
                                                        & - eqn_idx%species%beg + 1) - rho_Vic*Ys_cell(eqn - eqn_idx%species%beg &
                                                        & + 1)
                                    end do

                                    #:if WALL
                                        if (f_flux_wall_face(x, y, z, offsets, ib_marks, wall_a)) then
                                            Mass_Diffu_Flux = 0._wp
                                            Mass_Diffu_Energy = 0._wp
                                        end if
                                    #:endif

                                    ! Add thermal conduction contribution
                                    Mass_Diffu_Energy = lambda_Cell*dT_dxi + Mass_Diffu_Energy

                                    ! Update flux arrays
                                    flux_src_flat(x, y, z, eqn_idx%E) = flux_src_flat(x, y, z, eqn_idx%E) - Mass_Diffu_Energy

                                    $:GPU_LOOP(parallelism='[seq]')
                                    do eqn = eqn_idx%species%beg, eqn_idx%species%end
                                        flux_src_flat(x, y, z, eqn) = flux_src_flat(x, y, z, &
                                                      & eqn) - Mass_Diffu_Flux(eqn - eqn_idx%species%beg + 1)
                                    end do
                                end do
                            end do
                        end do
                        $:END_GPU_PARALLEL_LOOP()
                    end if
                #:endfor

                ! Model 2: Unity Lewis Number
            else if (chem_params%transport_model == 2) then
                ! Note: Added ALL scalars and 'i'/'eqn' to private list to prevent race conditions.
                #:set _diff_names2 = ['x', 'y', 'z', 'i', 'eqn', 'Ys_L', 'Ys_R', 'Ys_cell', 'dYk_dxi', 'Mass_Diffu_Flux', 'grid_spacing', &
                        & 'MW_L', 'MW_R', 'MW_cell', 'P_L', 'P_R', 'rho_L', 'rho_R', 'rho_cell', 'T_L', 'T_R', 'Cp_L', &
                        & 'Cp_R', 'hmix_L', 'hmix_R', 'dh_dxi', 'lambda_L', 'lambda_R', 'lambda_Cell', 'diffusivity_L', &
                        & 'diffusivity_R', 'diffusivity_cell', 'Mass_Diffu_Energy', 'Tp_L', 'Tp_R']
                #:set _diff_priv2 = '[' + ', '.join(_diff_names2) + ']'
                #:for MODE in [0, 1, 2]
                    #:set MARKS = MODE > 0
                    #:set WALL = MODE == 2
                    if (ib_mode == ${MODE}$) then
                        $:GPU_PARALLEL_LOOP(collapse=3, private=_diff_priv2, copyin='[offsets]')
                        do z = isc3%beg, isc3%end
                            do y = isc2%beg, isc2%end
                                do x = isc1%beg, isc1%end
                                    ! Calculate grid spacing using direction-based indexing
                                    select case (idir)
                                    case (1)
                                        grid_spacing = x_cc(x + 1) - x_cc(x)
                                    case (2)
                                        grid_spacing = y_cc(y + 1) - y_cc(y)
                                    case (3)
                                        grid_spacing = z_cc(z + 1) - z_cc(z)
                                        ! 3D cylindrical: z is theta, so the face gradient is (1/r) d/dtheta
                                        if (grid_geometry == 3) grid_spacing = y_cc(y)*grid_spacing
                                    end select

                                    ! Extract species mass fractions
                                    $:GPU_LOOP(parallelism='[seq]')
                                    do i = eqn_idx%species%beg, eqn_idx%species%end
                                        Ys_L(i - eqn_idx%species%beg + 1) = q_prim_qp(i)%sf(x, y, z)
                                        Ys_R(i - eqn_idx%species%beg + 1) = q_prim_qp(i)%sf(x + offsets(1), y + offsets(2), &
                                             & z + offsets(3))
                                        Ys_cell(i - eqn_idx%species%beg + 1) = 0.5_wp*(Ys_L(i - eqn_idx%species%beg + 1) + Ys_R(i &
                                                & - eqn_idx%species%beg + 1))
                                    end do

                                    ! Calculate molecular weights and mole fractions
                                    call get_mixture_molecular_weight(Ys_L, MW_L)
                                    call get_mixture_molecular_weight(Ys_R, MW_R)
                                    MW_cell = 0.5_wp*(MW_L + MW_R)

                                    P_L = q_prim_qp(eqn_idx%E)%sf(x, y, z)
                                    P_R = q_prim_qp(eqn_idx%E)%sf(x + offsets(1), y + offsets(2), z + offsets(3))

                                    rho_L = q_prim_qp(1)%sf(x, y, z)
                                    rho_R = q_prim_qp(1)%sf(x + offsets(1), y + offsets(2), z + offsets(3))

                                    T_L = q_T_sf%sf(x, y, z)
                                    T_R = q_T_sf%sf(x + offsets(1), y + offsets(2), z + offsets(3))

                                    rho_cell = 0.5_wp*(rho_L + rho_R)

                                    ! As in model 1; the enthalpy is continued linearly from the properties' temperature to q_T_sf's
                                    Tp_L = T_L
                                    Tp_R = T_R
                                    #:if MARKS
                                        Tp_L = f_property_temperature(T_L, P_L, MW_L, rho_L, ib_marks, x, y, z)
                                        Tp_R = f_property_temperature(T_R, P_R, MW_R, rho_R, ib_marks, x + offsets(1), &
                                                                      & y + offsets(2), z + offsets(3))
                                    #:endif

                                    call get_mixture_specific_heat_cp_mass(Tp_L, Ys_L, Cp_L)
                                    call get_mixture_specific_heat_cp_mass(Tp_R, Ys_R, Cp_R)
                                    call get_mixture_enthalpy_mass(Tp_L, Ys_L, hmix_L)
                                    call get_mixture_enthalpy_mass(Tp_R, Ys_R, hmix_R)
                                    dh_dxi = (hmix_R + Cp_R*(T_R - Tp_R) - hmix_L - Cp_L*(T_L - Tp_L))/grid_spacing

                                    ! Get transport properties
                                    call get_mixture_thermal_conductivity_mixavg(Tp_L, Ys_L, lambda_L)
                                    call get_mixture_thermal_conductivity_mixavg(Tp_R, Ys_R, lambda_R)

                                    ! Calculate species properties and gradients
                                    $:GPU_LOOP(parallelism='[seq]')
                                    do i = eqn_idx%species%beg, eqn_idx%species%end
                                        dYk_dxi(i - eqn_idx%species%beg + 1) = (Ys_R(i - eqn_idx%species%beg + 1) - Ys_L(i &
                                                & - eqn_idx%species%beg + 1))/grid_spacing
                                    end do

                                    ! Calculate mixture-averaged diffusivities
                                    diffusivity_L = lambda_L/rho_L/Cp_L
                                    diffusivity_R = lambda_R/rho_R/Cp_R

                                    lambda_Cell = 0.5_wp*(lambda_R + lambda_L)
                                    diffusivity_cell = 0.5_wp*(diffusivity_R + diffusivity_L)

                                    ! Calculate mass diffusion fluxes
                                    Mass_Diffu_Energy = 0.0_wp

                                    $:GPU_LOOP(parallelism='[seq]')
                                    do eqn = eqn_idx%species%beg, eqn_idx%species%end
                                        Mass_Diffu_Flux(eqn - eqn_idx%species%beg + 1) = rho_cell*diffusivity_cell*dYk_dxi(eqn &
                                                        & - eqn_idx%species%beg + 1)
                                    end do
                                    Mass_Diffu_Energy = rho_cell*diffusivity_cell*dh_dxi
                                    #:if WALL
                                        if (f_flux_wall_face(x, y, z, offsets, ib_marks, wall_a)) then
                                            Mass_Diffu_Flux = 0._wp
                                            Mass_Diffu_Energy = lambda_Cell*(T_R - T_L)/grid_spacing
                                        end if
                                    #:endif

                                    ! Update flux arrays
                                    flux_src_flat(x, y, z, eqn_idx%E) = flux_src_flat(x, y, z, eqn_idx%E) - Mass_Diffu_Energy

                                    $:GPU_LOOP(parallelism='[seq]')
                                    do eqn = eqn_idx%species%beg, eqn_idx%species%end
                                        flux_src_flat(x, y, z, eqn) = flux_src_flat(x, y, z, &
                                                      & eqn) - Mass_Diffu_Flux(eqn - eqn_idx%species%beg + 1)
                                    end do
                                end do
                            end do
                        end do
                        $:END_GPU_PARALLEL_LOOP()
                    end if
                #:endfor
            end if
        end if

    end subroutine s_compute_chemistry_diffusion_flux

    !> Temperature the diffusion properties of cell (x, y, z) are evaluated at: q_T_sf's value T, except in an immersed-body cell,
    !! where T is the conduction temperature (m_ibm) and the cell's own state temperature p W/(rho R) is used
    function f_property_temperature(T, P, MW, rho, ib_marks, x, y, z) result(Tp)

        $:GPU_ROUTINE(function_name='f_property_temperature', parallelism='[seq]', cray_inline=True)

        real(wp), intent(in)            :: T, P, MW, rho
        type(integer_field), intent(in) :: ib_marks
        integer, intent(in)             :: x, y, z
        real(wp)                        :: Tp

        Tp = T
        if (ib_marks%sf(x, y, z) /= 0) Tp = P*MW/(rho*gas_constant)

    end function f_property_temperature

    !> Whether the face between cell (x, y, z) and its neighbour at + offsets is a flux-wall face (ib_flux_wall): one side is an
    !! immersed-body cell with a wall area share
    function f_flux_wall_face(x, y, z, offsets, ib_marks, wall_a) result(on)

        $:GPU_ROUTINE(function_name='f_flux_wall_face', parallelism='[seq]', cray_inline=True)

        integer, intent(in)               :: x, y, z
        integer, dimension(3), intent(in) :: offsets
        type(integer_field), intent(in)   :: ib_marks
        type(scalar_field), intent(in)    :: wall_a
        logical                           :: on

        if (ib_marks%sf(x, y, z) /= 0) then
            on = ib_marks%sf(x + offsets(1), y + offsets(2), z + offsets(3)) == 0 .and. wall_a%sf(x, y, z) > 0._wp
        else
            on = ib_marks%sf(x + offsets(1), y + offsets(2), z + offsets(3)) /= 0 .and. wall_a%sf(x + offsets(1), y + offsets(2), &
                             & z + offsets(3)) > 0._wp
        end if

    end function f_flux_wall_face

    !> Frozen gamma = c_v/R of a reacting ideal-gas mixture (MFC's convention 1/(gamma_ratio - 1)) at mass fractions Ys, with T =
    !! p/(rho R). The acoustic CFL computes the same value; the probe and post-process sound speeds use this one.
    subroutine s_compute_frozen_gamma(Ys, pres, rho, gamma)

        real(wp), intent(in)  :: Ys(num_species)
        real(wp), intent(in)  :: pres, rho
        real(wp), intent(out) :: gamma
        real(wp)              :: mw, R_mix, T, cv

        call get_mixture_molecular_weight(Ys, mw)
        R_mix = gas_constant/mw
        T = pres/(rho*R_mix)
        call get_mixture_specific_heat_cv_mass(T, Ys, cv)
        gamma = cv/R_mix

    end subroutine s_compute_frozen_gamma

end module m_chemistry
