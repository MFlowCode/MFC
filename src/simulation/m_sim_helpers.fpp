!>
!! @file
!! @brief Contains module m_sim_helpers

#:include 'case.fpp'
#:include 'macros.fpp'

!> @brief Simulation helper routines for cell state, CFL calculation, and stability checks
module m_sim_helpers

    use m_derived_types
    use m_global_parameters
    use m_variables_conversion
    use m_constants, only: model_eqns_5eq
    use m_thermochem, only: num_species, get_specific_gas_constant, get_mixture_specific_heat_cv_mass

    implicit none

    private; public :: s_compute_cell_state, s_compute_cell_diffusivity, s_compute_stability_from_dt, s_compute_dt_from_cfl, &
        & s_compute_cfl_gamma, s_compute_cfl_gamma_from_partials, s_amr_scale_stability, f_amr_cyl3_fine_tlim, dt_limiter, &
        & dt_limiter_names

    !> Criterion currently limiting the adaptive time step (ICFL, VCFL, CCFL, TCFL, the collision cap, or the ramp limiter)
    character(len=4)                          :: dt_limiter = 'none'
    character(len=4), dimension(6), parameter :: dt_limiter_names = (/'ICFL', 'VCFL', 'CCFL', 'TCFL', 'COLL', 'WCOL'/)

contains

    !> Brackbill's capillary density (rho_1 + rho_2)/2 from the phase densities of an interface cell. Zero where a phase is absent,
    !! so single-phase cells, which carry no capillary force, impose no capillary limit
    subroutine s_compute_capillary_rho(alpha, alpha_rho, rho_c)

        $:GPU_ROUTINE(function_name='s_compute_capillary_rho', parallelism='[seq]', cray_inline=True)
        #:if not MFC_CASE_OPTIMIZATION and FIXED_BOUNDS
            real(wp), dimension(amd_num_fluids_max), intent(in) :: alpha, alpha_rho
        #:else
            real(wp), dimension(num_fluids), intent(in) :: alpha, alpha_rho
        #:endif
        real(wp), intent(out) :: rho_c
        integer               :: i

        rho_c = 0._wp
        if (minval(alpha(1:num_fluids)) < capillary_alpha_min) return
        $:GPU_LOOP(parallelism='[seq]')
        do i = 1, num_fluids
            rho_c = rho_c + alpha_rho(i)/alpha(i)
        end do
        rho_c = rho_c/real(num_fluids, wp)

    end subroutine s_compute_capillary_rho

    !> Computes the modified dtheta for Fourier filtering in azimuthal direction
    function f_compute_filtered_dtheta(k, l) result(fltr_dtheta)

        $:GPU_ROUTINE(parallelism='[seq]')
        integer, intent(in) :: k, l
        real(wp)            :: fltr_dtheta
        integer             :: Nfq

        if (grid_geometry == 3 .and. bc_y%beg < 0) then
            ! Only the rank holding the axis filters its first rings (s_apply_fourier_filter)
            if (k == 0) then
                fltr_dtheta = 2._wp*pi*y_cb(0)/3._wp
            else if (k <= fourier_rings) then
                Nfq = min(floor(2._wp*real(k, wp)*pi), (p + 1)/2 + 1)
                fltr_dtheta = 2._wp*pi*y_cb(k - 1)/real(Nfq, wp)
            else
                fltr_dtheta = y_cb(k - 1)*dz(l)
            end if
        else if (grid_geometry == 3) then
            fltr_dtheta = y_cb(k - 1)*dz(l)
        else
            fltr_dtheta = 0._wp
        end if

    end function f_compute_filtered_dtheta

    !> 3D cylindrical AMR: the inviscid time limit min(dx/(|u|+c), dy/(|v|+c), dtheta_f/(|w|+c)) of the finest cells over coarse
    !! cell (j, k, l), refined rf times. Their axial and radial widths are the coarse ones over rf; their azimuthal width is each
    !! fine ring's own, as f_compute_filtered_dtheta takes it on level 0: a fine block filters global fine ring jg <
    !! rf*(fourier_rings + 1) (s_apply_fourier_filter_block) out of rf*(p + 1) cells, which is not the coarse width over rf.
    function f_amr_cyl3_fine_tlim(vel, c, j, k, l, rf) result(tlim)

        $:GPU_ROUTINE(parallelism='[seq]')
        real(wp), dimension(num_vels), intent(in) :: vel
        real(wp), intent(in)                      :: c, rf
        integer, intent(in)                       :: j, k, l
        real(wp)                                  :: tlim, r_in, hf, arc, fa
        integer                                   :: ir, b, jg, nfq

        ir = nint(rf); hf = dy(k)/real(ir, wp)
        fa = huge(1._wp)
        do b = 0, ir - 1
            jg = ir*k + b
            r_in = y_cb(k - 1) + real(b, wp)*hf
            if (bc_y%beg < 0 .and. jg == 0) then
                arc = 2._wp*pi*(r_in + hf)/3._wp
            else if (bc_y%beg < 0 .and. jg < ir*(fourier_rings + 1)) then
                nfq = min(floor(2._wp*real(jg, wp)*pi), (ir*(p + 1))/2 + 1)
                arc = 2._wp*pi*r_in/real(nfq, wp)
            else
                arc = r_in*dz(l)/real(ir, wp)
            end if
            fa = min(fa, arc)
        end do
        tlim = min(dx(j)/(real(ir, wp)*(abs(vel(1)) + c)), hf/(abs(vel(2)) + c), fa/(abs(vel(3)) + c))

    end function f_amr_cyl3_fine_tlim

    !> Sum over directions of 1/spacing^2 at cell (j, k, l). An explicit diffusion with diffusivity D is RK-stable for D*dt*sum <=
    !! 2.51/4 (RK3; 2/4 for RK1 and RK2), so the diffusive CFL numbers are D*dt*sum
    subroutine s_compute_inv_dx2_sum(j, k, l, s)

        $:GPU_ROUTINE(function_name='s_compute_inv_dx2_sum', parallelism='[seq]', cray_inline=True)
        integer, intent(in)   :: j, k, l
        real(wp), intent(out) :: s

        s = 1._wp/dx(j)**2
        if (n > 0) s = s + 1._wp/dy(k)**2
        if (p > 0) then
            if (grid_geometry == 3) then
                s = s + 1._wp/f_compute_filtered_dtheta(k, l)**2
            else
                s = s + 1._wp/dz(l)**2
            end if
        end if

    end subroutine s_compute_inv_dx2_sum

    !> Momentum diffusivity of the viscous stress: normal stresses diffuse with (4/3 mu + mu_b)/rho, the largest coefficient
    subroutine s_compute_visc_diffusivity(Re_l, rho, nu)

        $:GPU_ROUTINE(function_name='s_compute_visc_diffusivity', parallelism='[seq]', cray_inline=True)
        real(wp), dimension(2), intent(in) :: Re_l
        real(wp), intent(in)               :: rho
        real(wp), intent(out)              :: nu

        nu = (4._wp/(3._wp*Re_l(1)) + 1._wp/Re_l(2))/rho

    end subroutine s_compute_visc_diffusivity

    !> Computes the mixture coefficients, velocity and pressure of one cell
    subroutine s_compute_cell_state(q_prim_vf, pres, rho, gamma, pi_inf, Re, alpha, alpha_rho, vel, vel_sum, qv, j, k, l)

        $:GPU_ROUTINE(function_name='s_compute_cell_state',parallelism='[seq]', cray_inline=True)

        type(scalar_field), intent(in), dimension(sys_size) :: q_prim_vf
        #:if not MFC_CASE_OPTIMIZATION and FIXED_BOUNDS
            real(wp), intent(inout), dimension(amd_num_fluids_max) :: alpha, alpha_rho
            real(wp), intent(inout), dimension(num_dims_max)       :: vel
        #:else
            real(wp), intent(inout), dimension(num_fluids) :: alpha, alpha_rho
            real(wp), intent(inout), dimension(num_vels)   :: vel
        #:endif
        real(wp), intent(inout)               :: rho, gamma, pi_inf, vel_sum, pres
        real(wp), intent(out)                 :: qv
        integer, intent(in)                   :: j, k, l
        real(wp), dimension(2), intent(inout) :: Re
        integer                               :: i

        call s_compute_species_fraction(q_prim_vf, j, k, l, alpha_rho, alpha)

        call s_convert_species_to_mixture_variables_kernel(rho, gamma, pi_inf, qv, alpha, alpha_rho, Re)

        if (igr) then
            $:GPU_LOOP(parallelism='[seq]')
            do i = 1, num_vels
                vel(i) = q_prim_vf(eqn_idx%cont%end + i)%sf(j, k, l)/rho
            end do
        else
            $:GPU_LOOP(parallelism='[seq]')
            do i = 1, num_vels
                vel(i) = q_prim_vf(eqn_idx%cont%end + i)%sf(j, k, l)
            end do
        end if

        vel_sum = 0._wp
        $:GPU_LOOP(parallelism='[seq]')
        do i = 1, num_vels
            vel_sum = vel_sum + vel(i)**2._wp
        end do

        if (igr) then
            pres = (q_prim_vf(eqn_idx%E)%sf(j, k, l) - pi_inf - qv - 5.e-1_wp*rho*vel_sum)/gamma
        else
            pres = q_prim_vf(eqn_idx%E)%sf(j, k, l)
        end if

    end subroutine s_compute_cell_state

    !> For a reacting five-equation mixture, replace the input-file gamma = 1/(gamma_ratio - 1) of cell (j, k, l) with the local
    !! frozen value c_v/R from its composition and T = p/(rho R), so the acoustic CFL limit uses the mixture's sound speed. Leaves
    !! gamma unchanged otherwise.
    subroutine s_compute_cfl_gamma(q_prim_vf, j, k, l, pres, rho, gamma)

        $:GPU_ROUTINE(function_name='s_compute_cfl_gamma', parallelism='[seq]', cray_inline=True)

        type(scalar_field), dimension(sys_size), intent(in) :: q_prim_vf
        integer, intent(in)                                 :: j, k, l
        real(wp), intent(in)                                :: pres, rho
        real(wp), intent(inout)                             :: gamma
        real(wp)                                            :: Ys(num_species), R_mix, T_cell, cv_mix
        integer                                             :: i

        if (chemistry .and. .not. igr .and. model_eqns == model_eqns_5eq) then
            $:GPU_LOOP(parallelism='[seq]')
            do i = 1, num_species
                Ys(i) = q_prim_vf(eqn_idx%species%beg + i - 1)%sf(j, k, l)
            end do
            call get_specific_gas_constant(Ys, R_mix)
            T_cell = pres/rho/R_mix
            call get_mixture_specific_heat_cv_mass(T_cell, Ys, cv_mix)
            gamma = cv_mix/R_mix
        end if

    end subroutine s_compute_cfl_gamma

    !> s_compute_cfl_gamma for a state given by its species partial densities rho*Y_k, as the probes hold it
    subroutine s_compute_cfl_gamma_from_partials(rhoYks, pres, rho, gamma)

        real(wp), intent(in)    :: rhoYks(num_species)
        real(wp), intent(in)    :: pres, rho
        real(wp), intent(inout) :: gamma
        real(wp)                :: Ys(num_species), R_mix, T_cell, cv_mix

        if (chemistry .and. .not. igr .and. model_eqns == model_eqns_5eq .and. rho > 0._wp) then
            Ys = rhoYks/rho
            call get_specific_gas_constant(Ys, R_mix)
            T_cell = pres/rho/R_mix
            call get_mixture_specific_heat_cv_mass(T_cell, Ys, cv_mix)
            gamma = cv_mix/R_mix
        end if

    end subroutine s_compute_cfl_gamma_from_partials

    !> Thermal diffusivity k/(rho cv) of cell state (alpha, alpha_rho) for the explicit conduction step limit, zero without it
    subroutine s_compute_cell_diffusivity(alpha, alpha_rho, Dth)

        $:GPU_ROUTINE(function_name='s_compute_cell_diffusivity', parallelism='[seq]', cray_inline=True)

        #:if not MFC_CASE_OPTIMIZATION and FIXED_BOUNDS
            real(wp), dimension(amd_num_fluids_max), intent(in) :: alpha, alpha_rho
        #:else
            real(wp), dimension(num_fluids), intent(in) :: alpha, alpha_rho
        #:endif
        real(wp), intent(out) :: Dth
        real(wp)              :: k_mix, rho_cv
        integer               :: i

        Dth = 0._wp
        if (heat_conduction) then
            k_mix = 0._wp
            rho_cv = 0._wp
            $:GPU_LOOP(parallelism='[seq]')
            do i = 1, num_fluids
                k_mix = k_mix + alpha(i)*fluid_k_therm(i)
                rho_cv = rho_cv + alpha_rho(i)*cvs(i)
            end do
            Dth = k_mix/max(rho_cv, sgm_eps)
        end if

    end subroutine s_compute_cell_diffusivity

    !> Computes stability criterion for a specified dt
    subroutine s_compute_stability_from_dt(vel, c, rho, Re_l, alpha, alpha_rho, Dth, j, k, l, icfl, vcfl, Rc, ccfl, tcfl)

        $:GPU_ROUTINE(parallelism='[seq]')
        real(wp), intent(in), dimension(num_vels) :: vel
        real(wp), intent(in)                      :: c, rho
        real(wp), intent(inout)                   :: icfl
        real(wp), intent(inout)                   :: vcfl, Rc, ccfl, tcfl
        real(wp), dimension(2), intent(in)        :: Re_l
        real(wp), intent(in)                      :: Dth
        #:if not MFC_CASE_OPTIMIZATION and FIXED_BOUNDS
            real(wp), dimension(amd_num_fluids_max), intent(in) :: alpha, alpha_rho
        #:else
            real(wp), dimension(num_fluids), intent(in) :: alpha, alpha_rho
        #:endif
        integer, intent(in) :: j, k, l
        real(wp)            :: fltr_dtheta
        real(wp)            :: rho_c, nu, inv_dx2

        call s_compute_inv_dx2_sum(j, k, l, inv_dx2)

        ! Inactive criteria stay defined: the AMR scaling multiplies all of them
        vcfl = 0._wp; Rc = huge(1._wp); ccfl = 0._wp

        ! Inviscid CFL calculation
        ! The multi-dimensional CFL terms are written out here rather than
        ! obtained from a shared helper procedure: NVHPC 25.5's fort2 segfaults
        ! when a routine containing a call to that helper is cross-file inlined
        ! by -Minline (the IPO setup in cmake/MFCTargets.cmake).
        if (p > 0) then
            #:if not MFC_CASE_OPTIMIZATION or num_dims > 2
                if (grid_geometry == 3) then
                    fltr_dtheta = f_compute_filtered_dtheta(k, l)
                    icfl = dt/min(dx(j)/(abs(vel(1)) + c), dy(k)/(abs(vel(2)) + c), fltr_dtheta/(abs(vel(3)) + c))
                else
                    icfl = dt/min(dx(j)/(abs(vel(1)) + c), dy(k)/(abs(vel(2)) + c), dz(l)/(abs(vel(3)) + c))
                end if
            #:endif
        else if (n > 0) then
            icfl = dt/min(dx(j)/(abs(vel(1)) + c), dy(k)/(abs(vel(2)) + c))
        else
            icfl = (dt/dx(j))*(abs(vel(1)) + c)
        end if

        ! Viscous calculations
        if (viscous) then
            call s_compute_visc_diffusivity(Re_l, rho, nu)
            vcfl = dt*nu*inv_dx2
            if (p > 0) then
                #:if not MFC_CASE_OPTIMIZATION or num_dims > 2
                    if (grid_geometry == 3) then
                        fltr_dtheta = f_compute_filtered_dtheta(k, l)
                        Rc = min(dx(j)*(abs(vel(1)) + c), dy(k)*(abs(vel(2)) + c), &
                                 & fltr_dtheta*(abs(vel(3)) + c))/max(1._wp/Re_l(1), 1._wp/Re_l(2))
                    else
                        Rc = min(dx(j)*(abs(vel(1)) + c), dy(k)*(abs(vel(2)) + c), dz(l)*(abs(vel(3)) + c))/max(1._wp/Re_l(1), &
                                 & 1._wp/Re_l(2))
                    end if
                #:endif
            else if (n > 0) then
                Rc = min(dx(j)*(abs(vel(1)) + c), dy(k)*(abs(vel(2)) + c))/max(1._wp/Re_l(1), 1._wp/Re_l(2))
            else
                Rc = dx(j)*(abs(vel(1)) + c)/max(1._wp/Re_l(1), 1._wp/Re_l(2))
            end if
        end if

        ! Capillary CFL calculation
        if (surface_tension) then
            call s_compute_capillary_rho(alpha, alpha_rho, rho_c)
            if (rho_c > 0._wp) then
                if (p > 0) then
                    #:if not MFC_CASE_OPTIMIZATION or num_dims > 2
                        if (grid_geometry == 3) then
                            fltr_dtheta = f_compute_filtered_dtheta(k, l)
                            ccfl = dt*sqrt(2._wp*pi*sigma/(rho_c*min(dx(j), dy(k), fltr_dtheta)**3._wp))
                        else
                            ccfl = dt*sqrt(2._wp*pi*sigma/(rho_c*min(dx(j), dy(k), dz(l))**3._wp))
                        end if
                    #:endif
                else if (n > 0) then
                    ccfl = dt*sqrt(2._wp*pi*sigma/(rho_c*min(dx(j), dy(k))**3._wp))
                else
                    ccfl = dt*sqrt(2._wp*pi*sigma/(rho_c*dx(j)**3._wp))
                end if
            end if
        end if

        ! Thermal diffusion CFL
        tcfl = dt*Dth*inv_dx2

    end subroutine s_compute_stability_from_dt

    !> The stability numbers of the finest cell over a coarse cell, from the coarse cell's: rf is its spacing ratio (amr_cfl_rf) and
    !! pw1, pw2, pw3 the powers of it for the inviscid, diffusive and capillary criteria (amr_cfl_pow).
    subroutine s_amr_scale_stability(rf, pw1, pw2, pw3, icfl, vcfl, Rc, ccfl, tcfl)

        $:GPU_ROUTINE(parallelism='[seq]')
        real(wp), intent(in)    :: rf, pw1, pw2, pw3
        real(wp), intent(inout) :: icfl, vcfl, Rc, ccfl, tcfl

        icfl = icfl*rf**pw1
        vcfl = vcfl*rf**pw2
        ccfl = ccfl*rf**pw3
        tcfl = tcfl*rf**pw2
        Rc = Rc/rf

    end subroutine s_amr_scale_stability

    !> Computes the candidate dts for a specified CFL number: max_dt(1) from the inviscid, max_dt(2) the viscous, max_dt(3) the
    !! capillary, and max_dt(4) the thermal diffusion criterion (huge where the criterion is inactive)
    subroutine s_compute_dt_from_cfl(vel, c, max_dt, rho, Re_l, alpha, alpha_rho, Dth, j, k, l)

        $:GPU_ROUTINE(parallelism='[seq]')
        real(wp), dimension(num_vels), intent(in) :: vel
        real(wp), intent(in)                      :: c, rho
        real(wp), dimension(4), intent(out)       :: max_dt
        real(wp), dimension(2), intent(in)        :: Re_l
        real(wp), intent(in)                      :: Dth
        #:if not MFC_CASE_OPTIMIZATION and FIXED_BOUNDS
            real(wp), dimension(amd_num_fluids_max), intent(in) :: alpha, alpha_rho
        #:else
            real(wp), dimension(num_fluids), intent(in) :: alpha, alpha_rho
        #:endif
        integer, intent(in) :: j, k, l
        real(wp)            :: ccfl_dt, rho_c, hmin, nu, inv_dx2
        real(wp)            :: fltr_dtheta

        max_dt(2) = huge(1._wp)
        max_dt(3) = huge(1._wp)
        max_dt(4) = huge(1._wp)

        call s_compute_inv_dx2_sum(j, k, l, inv_dx2)

        ! Inviscid CFL calculation
        ! The multi-dimensional CFL terms are written out here rather than
        ! obtained from a shared helper procedure: NVHPC 25.5's fort2 segfaults
        ! when a routine containing a call to that helper is cross-file inlined
        ! by -Minline (the IPO setup in cmake/MFCTargets.cmake).
        if (p > 0) then
            #:if not MFC_CASE_OPTIMIZATION or num_dims > 2
                if (grid_geometry == 3) then
                    fltr_dtheta = f_compute_filtered_dtheta(k, l)
                    max_dt(1) = cfl_target*min(dx(j)/(abs(vel(1)) + c), dy(k)/(abs(vel(2)) + c), fltr_dtheta/(abs(vel(3)) + c))
                else
                    max_dt(1) = cfl_target*min(dx(j)/(abs(vel(1)) + c), dy(k)/(abs(vel(2)) + c), dz(l)/(abs(vel(3)) + c))
                end if
            #:endif
        else if (n > 0) then
            max_dt(1) = cfl_target*min(dx(j)/(abs(vel(1)) + c), dy(k)/(abs(vel(2)) + c))
        else
            max_dt(1) = cfl_target*(dx(j)/(abs(vel(1)) + c))
        end if

        ! Viscous calculations
        if (chem_params%transport_dt) then
            ! Re from s_compute_transport_dt_re already sums the num_dims directions, so it keeps the min-width form
            hmin = dx(j)
            if (n > 0) hmin = min(hmin, dy(k))
            if (p > 0) then
                if (grid_geometry == 3) then
                    hmin = min(hmin, f_compute_filtered_dtheta(k, l))
                else
                    hmin = min(hmin, dz(l))
                end if
            end if
            max_dt(2) = cfl_target*hmin**2/max(1/(rho*Re_l(1)), 1/(rho*Re_l(2)))
        else if (viscous) then
            call s_compute_visc_diffusivity(Re_l, rho, nu)
            max_dt(2) = min(cfl_target, visc_dt_cap)/(nu*inv_dx2)
        end if

        ! Capillary CFL calculations
        if (surface_tension) then
            ccfl_dt = huge(1._wp)
            call s_compute_capillary_rho(alpha, alpha_rho, rho_c)
            if (rho_c > 0._wp) then
                if (p > 0) then
                    #:if not MFC_CASE_OPTIMIZATION or num_dims > 2
                        if (grid_geometry == 3) then
                            fltr_dtheta = f_compute_filtered_dtheta(k, l)
                            ccfl_dt = cfl_target*sqrt(rho_c*min(dx(j), dy(k), fltr_dtheta)**3._wp/(2._wp*pi*sigma))
                        else
                            ccfl_dt = cfl_target*sqrt(rho_c*min(dx(j), dy(k), dz(l))**3._wp/(2._wp*pi*sigma))
                        end if
                    #:endif
                else if (n > 0) then
                    ccfl_dt = cfl_target*sqrt(rho_c*min(dx(j), dy(k))**3._wp/(2._wp*pi*sigma))
                else
                    ccfl_dt = cfl_target*sqrt(rho_c*dx(j)**3._wp/(2._wp*pi*sigma))
                end if
            end if
            max_dt(3) = ccfl_dt
        end if

        ! Thermal diffusion CFL: dt <= cfl/(D sum(1/dx^2))
        if (Dth > 0._wp) max_dt(4) = cfl_target/(Dth*inv_dx2)

    end subroutine s_compute_dt_from_cfl

end module m_sim_helpers
