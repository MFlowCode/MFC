!>
!! @file m_particles_EL_kernels.fpp
!! @brief Contains module m_particles_EL_kernels

#:include 'macros.fpp'

!> @brief This module contains kernel functions used to map the effect of the lagrangian particles in the Eulerian framework.
module m_particles_EL_kernels

    use m_mpi_proxy       !< Message passing interface (MPI) module proxy
    use m_helper          !< For s_prng_splitmix32 and f_finite_vec
    use m_helper_basic    !< For f_is_finite_gpu
    use m_euler_lagrange  !< s_get_char_vol

    implicit none

contains

    !> Sum of one particle's Gaussian kernel over its stencil, func_s = sum(G V), used to normalize the projection.
    subroutine s_compute_gaussian_contribution(pos, cell, func_s)

        $:GPU_ROUTINE(function_name='s_compute_gaussian_contribution',parallelism='[seq]', cray_inline=True)

        real(wp), intent(in), dimension(3) :: pos
        integer, intent(in), dimension(3)  :: cell
        real(wp), intent(out)              :: func_s
        real(wp)                           :: Vol_loc, func
        real(wp), dimension(3)             :: nodecoord, center
        integer                            :: ip, jp, kp, di, dj, dk, di_beg, di_end, dj_beg, dj_end, dk_beg, dk_end
        integer, dimension(3)              :: cellijk

        ip = cell(1)
        jp = cell(2)
        kp = cell(3)

        di_beg = ip - mapCells_loc
        di_end = ip + mapCells_loc
        dj_beg = jp - mapCells_loc
        dj_end = jp + mapCells_loc
        dk_beg = kp
        dk_end = kp

        if (num_dims == 3) then
            dk_beg = kp - mapCells_loc
            dk_end = kp + mapCells_loc
        end if

        func_s = 0._wp
        do dk = dk_beg, dk_end
            do dj = dj_beg, dj_end
                do di = di_beg, di_end
                    nodecoord(1) = x_cc(di)
                    nodecoord(2) = y_cc(dj)
                    nodecoord(3) = 0._wp
                    if (num_dims == 3) nodecoord(3) = z_cc(dk)

                    cellijk(1) = di
                    cellijk(2) = dj
                    cellijk(3) = dk

                    center(1:2) = pos(1:2)
                    center(3) = 0._wp
                    if (num_dims == 3) center(3) = pos(3)

                    call s_get_char_vol(cellijk(1), cellijk(2), cellijk(3), particle_params%charwidth, Vol_loc)

                    call s_apply_gaussian_anisotropic(center, cellijk, nodecoord, func)

                    func_s = func_s + (func*Vol_loc)
                end do
            end do
        end do

    end subroutine s_compute_gaussian_contribution

    !> Add one particle's contribution to the projected fields ind_start:ind_end with atomic updates.
    subroutine s_gaussian_atomic(rad, vel, pos, force_p, heat_rate, gauSum, cell, updatedvar, ind_start, ind_end)

        $:GPU_ROUTINE(function_name='s_gaussian_atomic',parallelism='[seq]', cray_inline=True)

        real(wp), intent(in) :: rad, heat_rate, gauSum
        real(wp), intent(in), dimension(3) :: pos, vel, force_p
        integer, intent(in), dimension(3) :: cell
        type(scalar_field), dimension(:), intent(inout) :: updatedvar
        integer, intent(in) :: ind_start, ind_end
        real(wp) :: volpart, Vol_loc, func, weight
        real(wp) :: fp_x, fp_y, fp_z, vp_x, vp_y, vp_z
        real(wp) :: addFun
        real(wp), dimension(3) :: nodecoord, center
        integer :: ip, jp, kp, di, dj, dk, di_beg, di_end, dj_beg, dj_end, dk_beg, dk_end, field_ind
        integer, dimension(3) :: cellijk

        volpart = (4._wp/3._wp)*pi*rad**3._wp

        ip = cell(1)
        jp = cell(2)
        kp = cell(3)

        di_beg = ip - mapCells_loc
        di_end = ip + mapCells_loc
        dj_beg = jp - mapCells_loc
        dj_end = jp + mapCells_loc
        dk_beg = kp
        dk_end = kp

        if (num_dims == 3) then
            dk_beg = kp - mapCells_loc
            dk_end = kp + mapCells_loc
        end if

        fp_x = -force_p(1)
        fp_y = -force_p(2)
        fp_z = -force_p(3)

        vp_x = vel(1)
        vp_y = vel(2)
        vp_z = vel(3)

        center(1:2) = pos(1:2)
        center(3) = 0._wp
        if (num_dims == 3) center(3) = pos(3)

        do dk = dk_beg, dk_end
            do dj = dj_beg, dj_end
                do di = di_beg, di_end
                    nodecoord(1) = x_cc(di)
                    nodecoord(2) = y_cc(dj)
                    nodecoord(3) = 0._wp
                    if (num_dims == 3) nodecoord(3) = z_cc(dk)

                    cellijk(1) = di
                    cellijk(2) = dj
                    cellijk(3) = dk

                    call s_get_char_vol(cellijk(1), cellijk(2), cellijk(3), particle_params%charwidth, Vol_loc)

                    call s_apply_gaussian_anisotropic(center, cellijk, nodecoord, func)

                    weight = func/gauSum

                    do field_ind = ind_start, ind_end
                        if (field_ind == part_q_idx%alphaf) then
                            addFun = weight*volpart
                        else if (field_ind <= part_q_idx%alpha_p_up%end) then
                            addFun = weight*volpart*vel(field_ind - part_q_idx%alpha_p_up%beg + 1)
                        else if (field_ind <= part_q_idx%alpha_p_up_squared%end) then
                            addFun = weight*volpart*vel(field_ind - part_q_idx%alpha_p_up_squared%beg + 1)**2
                        else if (field_ind <= part_q_idx%Sm%end) then
                            addFun = -weight*force_p(field_ind - part_q_idx%Sm%beg + 1)
                        else if (field_ind == part_q_idx%SE) then
                            ! Work done on the particle leaves the gas (fp is the force on the gas): -F.u_p, so drag
                            ! dissipation stays in the gas as heat
                            addFun = weight*(fp_x*vp_x + fp_y*vp_y + fp_z*vp_z - heat_rate)
                        end if

                        $:GPU_ATOMIC(atomic='update')
                        updatedvar(field_ind)%sf(cellijk(1), cellijk(2), cellijk(3)) = updatedvar(field_ind)%sf(cellijk(1), &
                                   & cellijk(2), cellijk(3)) + real(addFun, kind=stp)
                    end do
                end do
            end do
        end do

    end subroutine s_gaussian_atomic

    !> Anisotropic Gaussian kernel at nodecoord for a particle at center: each direction is scaled by the local cell width.
    subroutine s_apply_gaussian_anisotropic(center, cellaux, nodecoord, func)

        $:GPU_ROUTINE(function_name='s_apply_gaussian_anisotropic',parallelism='[seq]', cray_inline=True)

        real(wp), dimension(3), intent(in) :: center
        integer, dimension(3), intent(in)  :: cellaux
        real(wp), dimension(3), intent(in) :: nodecoord
        real(wp), intent(out)              :: func
        real(wp)                           :: arg

        arg = kernel_alpha*(((center(1) - nodecoord(1))/dx(cellaux(1)))**2._wp + ((center(2) - nodecoord(2))/dy(cellaux(2)))**2._wp)

        if (num_dims == 3) then
            arg = arg + kernel_alpha*((center(3) - nodecoord(3))/dz(cellaux(3)))**2._wp
        end if

        func = exp(-arg)

    end subroutine s_apply_gaussian_anisotropic

    !> Fluid velocity, density and pressure at the particle by barycentric interpolation.
    subroutine s_interp_fluid_properties(pos, cell, q_prim_vf, wx, wy, wz, fluid_vel, fluid_rho, fluid_pres)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), dimension(3), intent(in)                  :: pos
        integer, dimension(3), intent(in)                   :: cell
        type(scalar_field), dimension(sys_size), intent(in) :: q_prim_vf
        type(scalar_field), dimension(:), intent(in)        :: wx, wy, wz
        real(wp), dimension(3), intent(out)                 :: fluid_vel
        real(wp), intent(out)                               :: fluid_rho, fluid_pres
        integer                                             :: dir, l

        fluid_rho = 0._wp
        fluid_vel = 0._wp  ! z stays 0 in 2D; used in 3-component products

        do dir = 1, num_dims
            fluid_vel(dir) = f_interp_barycentric(pos, cell, q_prim_vf, eqn_idx%mom%beg + dir - 1, wx, wy, wz)
        end do

        do l = 1, num_fluids
            fluid_rho = fluid_rho + f_interp_barycentric(pos, cell, q_prim_vf, l, wx, wy, wz)
        end do
        fluid_pres = f_interp_barycentric(pos, cell, q_prim_vf, eqn_idx%E, wx, wy, wz)

    end subroutine s_interp_fluid_properties

    !> Quasi-steady Nusselt number for a sphere. Gunn and Sun use the superficial Reynolds number.
    function f_particle_nusselt(model, re_p, mach_p, mach_over_re, pr, solids) result(nu)

        $:GPU_ROUTINE(parallelism='[seq]')
        integer, intent(in)  :: model
        real(wp), intent(in) :: re_p, mach_p, mach_over_re, pr, solids
        real(wp)             :: nu, pr_third, phi, gas, re_mean, theta, blend, ratio

        pr_third = pr**(1._wp/3._wp)
        ! Limit the local solids fraction to 0.62 before forming Re_m.
        phi = max(0._wp, min(solids, 0.62_wp))
        gas = 1._wp - phi
        re_mean = gas*re_p
        select case (model)
        case (1)  ! Stokes
            nu = 2._wp
        case (2)  ! Ranz-Marshall (1952)
            nu = 2._wp + 0.6_wp*sqrt(re_p)*pr_third
        case (3)  ! Gunn (1978)
            nu = (7._wp - 10._wp*gas + 5._wp*gas**2)*(1._wp + 0.7_wp*re_mean**0.2_wp*pr_third) + (1.33_wp - 2.4_wp*gas &
                  & + 1.2_wp*gas**2)*re_mean**0.7_wp*pr_third
        case (4)  ! Fox, Rackett and Nicholls (1978), as given in doi:10.3390/aerospace11090742, Eq. (29)
            nu = 2._wp*exp(-mach_p)/(1._wp + 17._wp*mach_over_re) + 0.459_wp*pr**0.33_wp*re_p**0.55_wp*(1._wp &
                           & + 0.5_wp*exp(-17._wp*mach_over_re))/1.5_wp
        case (5)  ! Sun et al. (2015), equations 27 and 30
            ! Below the fit range, hold the solids fraction at 0.1 but retain the local Re_m.
            ratio = min(1._wp, phi/0.1_wp)
            phi = max(phi, 0.1_wp)
            gas = 1._wp - phi
            nu = (-0.46_wp + 1.77_wp*gas + 0.69_wp*gas**2)/gas**3 + (1.37_wp - 2.4_wp*gas + 1.2_wp*gas**2)*re_mean**0.7_wp*pr_third
            theta = 1._wp - 1.6_wp*phi*gas - 3._wp*phi*gas**4*exp(-re_mean**0.4_wp*phi)
            nu = (pi/4._wp)*nu/theta
            if (ratio < 1._wp) then
                blend = ratio**2*(3._wp - 2._wp*ratio)
                nu = blend*nu + (1._wp - blend)*(2._wp + 0.6_wp*sqrt(re_p)*pr_third)
            end if
        case default
            nu = 0._wp
        end select

    end function f_particle_nusselt

    !> Force on one particle from quasi-steady drag, pressure gradient, added mass and drag fluctuations, and the added mass
    !! rmass_add that joins the particle inertia. The fluctuating force advances by a full time step only when advance_fluct (first
    !! RK stage); the other stages reuse it.
    subroutine s_get_particle_force(pos, rad, vel_p, mu_fluid, gamm, seed, fqsfluct, advance_fluct, cell, q_particles, fieldvars, &
                                    & rhs_old, wx, wy, wz, force, rmass_add, new_seed, new_fqsfluct, fluid_vel, fluid_rho, cson, &
                                    & force_status, re_p, mach_p, vol_frac)
        $:GPU_ROUTINE(parallelism='[seq]')
        real(wp), intent(in)                         :: rad, mu_fluid, gamm, fluid_rho, cson
        real(wp), dimension(3), intent(in)           :: pos
        integer, dimension(3), intent(in)            :: cell
        integer(seed_kind), intent(in)               :: seed
        real(wp), dimension(3), intent(in)           :: vel_p, fqsfluct, fluid_vel
        logical, intent(in)                          :: advance_fluct
        type(scalar_field), dimension(:), intent(in) :: q_particles
        type(scalar_field), dimension(:), intent(in) :: fieldvars
        type(scalar_field), dimension(:), intent(in) :: wx, wy, wz
        type(scalar_field), dimension(:), intent(in) :: rhs_old
        real(wp), dimension(3), intent(out)          :: force, new_fqsfluct
        real(wp), intent(out)                        :: rmass_add
        integer(seed_kind), intent(out)              :: new_seed
        integer, intent(out)                         :: force_status  !< 0, or the first non-finite term (see force_term_names)
        real(wp), intent(out)                        :: re_p, mach_p  !< Particle Reynolds and Mach numbers, for diagnostics
        integer(seed_kind)                           :: seed_loc
        real(wp)                                     :: vol, alpha_f
        real(wp), dimension(3)                       :: v_rel, dp
        real(wp)                                     :: particle_diam, gas_mu, vmag
        real(wp)                                     :: slip_velocity_x, slip_velocity_y, slip_velocity_z, beta
        real(wp), intent(out)                        :: vol_frac
        integer                                      :: dir, l

        ! Added pass params
        real(wp)               :: mach, Cam, SDrho, vrel_gradrho, drhodt
        real(wp), dimension(3) :: rhoDuDt, grad_rho, fam, udot_gradu

        ! QS Fluct
        real(wp), dimension(3) :: vel_p_mean, vel2_p_mean

        force = 0._wp
        dp = 0._wp
        grad_rho = 0._wp
        fam = 0._wp
        v_rel = 0._wp
        rhoDuDt = 0._wp
        SDrho = 0._wp
        vmag = 0._wp

        udot_gradu = 0._wp

        vel_p_mean = 0._wp
        vel2_p_mean = 0._wp

        ! Interpolate the projected particle fields and the gradients to the particle
        alpha_f = f_interp_barycentric(pos, cell, q_particles, part_q_idx%alphaf, wx, wy, wz)
        vol_frac = 1._wp - alpha_f

        if (particle_params%qs_fluct_force) then
            do dir = 1, num_dims
                vel_p_mean(dir) = f_interp_barycentric(pos, cell, q_particles, part_q_idx%alpha_p_up%beg + dir - 1, wx, wy, &
                           & wz)/max(vol_frac, verysmall)
                vel2_p_mean(dir) = f_interp_barycentric(pos, cell, q_particles, part_q_idx%alpha_p_up_squared%beg + dir - 1, wx, &
                            & wy, wz)/max(vol_frac, verysmall)
            end do
        end if

        if (particle_params%added_mass_force > 0) then
            drhodt = 0._wp
            do l = eqn_idx%cont%beg, eqn_idx%cont%end
                drhodt = drhodt + rhs_old(l)%sf(cell(1), cell(2), cell(3))  ! mixture density rate
            end do
        end if

        do dir = 1, num_dims
            if (particle_params%pressure_gradient_force .or. particle_params%added_mass_force > 0) then
                dp(dir) = f_interp_barycentric(pos, cell, fieldvars, part_field_idx%dP%beg + dir - 1, wx, wy, wz)
            end if
            if (particle_params%added_mass_force > 0) then
                grad_rho(dir) = f_interp_barycentric(pos, cell, fieldvars, part_field_idx%drho%beg + dir - 1, wx, wy, wz)
                rhoDuDt(dir) = (rhs_old(eqn_idx%mom%beg + dir - 1)%sf(cell(1), cell(2), cell(3)) - fluid_vel(dir)*drhodt)/fluid_rho
                do l = 1, num_dims
                    udot_gradu(dir) = udot_gradu(dir) + fluid_vel(l)*f_interp_barycentric(pos, cell, fieldvars, &
                               & part_field_idx%du%beg + num_dims*(dir - 1) + l - 1, wx, wy, wz)
                end do
            end if
        end do

        v_rel = vel_p - fluid_vel

        if (particle_params%qs_force > 0 .or. particle_params%added_mass_force > 0 .or. particle_params%heat_transfer > 0) then
            ! Quasi-steady Drag Force Parameters
            slip_velocity_x = fluid_vel(1) - vel_p(1)
            slip_velocity_y = fluid_vel(2) - vel_p(2)
            if (num_dims == 3) then
                slip_velocity_z = fluid_vel(3) - vel_p(3)
                vmag = sqrt(slip_velocity_x*slip_velocity_x + slip_velocity_y*slip_velocity_y + slip_velocity_z*slip_velocity_z)
            else if (num_dims == 2) then
                vmag = sqrt(slip_velocity_x*slip_velocity_x + slip_velocity_y*slip_velocity_y)
            end if
            particle_diam = rad*2._wp

            gas_mu = mu_fluid
        end if

        if (particle_params%added_mass_force > 0) then
            rhoDuDt = fluid_rho*(rhoDuDt + udot_gradu)
            vrel_gradrho = dot_product(-v_rel, grad_rho)
            SDrho = drhodt + vel_p(1)*grad_rho(1) + vel_p(2)*grad_rho(2) + vel_p(3)*grad_rho(3)
            mach = vmag/cson
        end if

        ! Step 1: Force component quasi-steady (zero at zero slip, where the correlations are singular)
        if (vmag > 0._wp) then
            select case (particle_params%qs_force)
            case (1)
                beta = f_qs_gidaspow(fluid_rho, cson, gas_mu, gamm, vmag, particle_diam, vol_frac)
                force = force - beta*v_rel
            case (2)
                beta = f_qs_parmar(fluid_rho, cson, gas_mu, gamm, vmag, particle_diam, vol_frac)
                force = force - beta*v_rel
            case (3)
                beta = f_qs_osnes(fluid_rho, cson, gas_mu, gamm, vmag, particle_diam, vol_frac)
                force = force - beta*v_rel
            end select
        end if
        force_status = 0
        if (.not. f_finite_vec(force)) force_status = 1

        ! Step 2: Pressure Gradient Force
        if (particle_params%pressure_gradient_force) then
            vol = (4._wp/3._wp)*pi*(rad**3._wp)
            force = force - vol*dp
            if (force_status == 0 .and. .not. f_finite_vec(force)) force_status = 2
        end if

        ! Step 3: Added Mass Force
        if (particle_params%added_mass_force == 1) then
            vol = (4._wp/3._wp)*pi*(rad**3._wp)
            if (mach > 0.6_wp) then
                Cam = 1._wp + 1.8_wp*(0.6_wp**2) + 7.6_wp*(0.6_wp**4)
            else
                Cam = 1._wp + 1.8_wp*mach**2 + 7.6_wp*mach**4
            end if

            Cam = 0.5_wp*Cam*(1._wp + 0.68_wp*vol_frac**2)
            rmass_add = fluid_rho*vol*Cam

            fam = Cam*vol*(-v_rel*SDrho + rhoDuDt + fluid_vel*(vrel_gradrho))
            force = force + fam
            if (force_status == 0 .and. (.not. f_finite_vec(force) .or. .not. f_is_finite_gpu(rmass_add))) force_status = 3
        else
            rmass_add = 0._wp
        end if

        if (particle_params%qs_fluct_force) then
            ! Step 4: quasi-steady force fluctuations, advanced once per time step
            seed_loc = seed
            if (advance_fluct) then
                call s_compute_qs_fluctuations(vel_p, fluid_vel, fluid_rho, cson, gas_mu, particle_diam, vol_frac, vmag, &
                                               & vel_p_mean, vel2_p_mean, seed_loc, fqsfluct, dt, new_fqsfluct)
            else
                new_fqsfluct = fqsfluct
            end if
            force = force + new_fqsfluct
            new_seed = seed_loc
            if (force_status == 0 .and. .not. f_finite_vec(force)) force_status = 4
        end if

        re_p = 0._wp
        mach_p = 0._wp
        if (vmag > 0._wp) then
            mach_p = vmag/cson
            if (gas_mu > 0._wp) re_p = fluid_rho*vmag*particle_diam/gas_mu
        end if

    end subroutine s_get_particle_force

    !> Stochastic quasi-steady force fluctuations: an Ornstein-Uhlenbeck process for the drag and lift fluctuations, driven by the
    !! granular temperature of the projected particle velocity moments (fluctuations assumed uncorrelated), advanced over dt_loc
    !! with its exact discretization. A. N. Osnes, M. Vartdal, M. Khalloufi, J. Capecelatro, and S. Balachandar, Comprehensive
    !! quasi-steady force correlations for compressible flow through random particle suspensions, Int. J. Multiphase Flow 165,
    !! 104485 (2023). A. M. Lattanzi, V. Tavanashad, S. Subramaniam, and J. Capecelatro, Stochastic model for the hydrodynamic force
    !! in Euler- Lagrange simulations of particle-laden flows, Phys. Rev. Fluids 7, 014301 (2022).
    subroutine s_compute_qs_fluctuations(vel_p, fluid_vel, fluid_rho, cson, gas_mu, particle_diam, vol_frac, vmag, vel_p_mean, &
                                         & vel2_p_mean, seed, fqs_fluct_old, dt_loc, fqs_fluct_new)
        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), dimension(3), intent(in)  :: vel_p, fluid_vel
        real(wp), intent(in)                :: fluid_rho, cson, gas_mu, particle_diam, vol_frac, vmag
        real(wp), dimension(3), intent(in)  :: vel_p_mean, vel2_p_mean
        integer(seed_kind), intent(inout)   :: seed
        real(wp), dimension(3), intent(in)  :: fqs_fluct_old
        real(wp), intent(in)                :: dt_loc
        real(wp), dimension(3), intent(out) :: fqs_fluct_new
        real(wp)                            :: Rep, rmachp, theta, chi, tF_inv, phi_chi
        real(wp)                            :: fq, bq, Fs, sigD, sigT
        real(wp)                            :: decay, noise_amp
        real(wp)                            :: CD_prime, CD_frac, sigmoid_cf, f_CF
        real(wp)                            :: Z1, Z2, cosrand, sinrand
        real(wp), dimension(3)              :: avec, bvec, cvec, dvec, eunit
        real(wp), dimension(3)              :: slip_vel
        real(wp), dimension(5)              :: UnifRnd

        fqs_fluct_new = 0._wp

        ! Particle phase properties
        slip_vel = fluid_vel - vel_p
        if (num_dims == 2) slip_vel(3) = 0._wp  ! Match vmag, so avec is a unit vector
        Rep = fluid_rho*vmag*particle_diam/gas_mu  ! Particle Reynolds number
        rmachp = vmag/cson  ! Particle Mach number

        ! Granular temperature from Eulerian fields \theta = (<u_p^2> - <u_p>^2) / 3
        theta = ((vel2_p_mean(1) + vel2_p_mean(2) + vel2_p_mean(3)) - (vel_p_mean(1)**2 + vel_p_mean(2)**2 + vel_p_mean(3)**2)) &
                 & /3._wp
        if (theta <= verysmall) theta = 0._wp

        ! Fluctuating drag magnitude (Osnes Eqs 9-12)
        fq = 6.52_wp*vol_frac - 22.56_wp*(vol_frac**2) + 49.90_wp*(vol_frac**3)
        Fs = 3._wp*pi*gas_mu*particle_diam*(1._wp + 0.15_wp*((Rep*(1._wp - vol_frac))**0.687_wp))*(1._wp - vol_frac)*vmag
        bq = min(sqrt(20._wp*rmachp), 1._wp)*0.55_wp*(vol_frac**0.7_wp)*(1._wp + tanh((rmachp - 0.5_wp)/0.2_wp))
        sigD = (fq + bq)*Fs

        ! Granular kinetic theory relaxation rate, with the radial distribution function of D. Ma and G. Ahmadi, An equation of
        ! state for dense rigid sphere gases, J. Chem. Phys. 84, 3449 (1986); phi is capped below its singularity at 0.64356
        phi_chi = min(vol_frac, phi_chi_max)
        chi = (1._wp + 2.50_wp*phi_chi + 4.5904_wp*(phi_chi**2) + 4.515439_wp*(phi_chi**3))/((1._wp - (phi_chi/0.64356_wp)**3) &
               & **0.678021_wp)
        tF_inv = (24._wp*vol_frac*chi/particle_diam)*sqrt(theta/pi)

        ! Unit slip velocity direction
        if (vmag > 0._wp) then
            avec = slip_vel/vmag

            ! Project old fluctuating force onto slip direction
            CD_prime = fqs_fluct_old(1)*avec(1) + fqs_fluct_old(2)*avec(2) + fqs_fluct_old(3)*avec(3)
            CD_frac = CD_prime/max(sigD, tiny_positive)
        else
            ! element-wise, not [1, 0, 0]: NVHPC 26.11 leaves device constructor constants undefined (@z_c_N)
            avec(1) = 1._wp; avec(2) = 0._wp; avec(3) = 0._wp
            CD_prime = 0._wp
            sigD = 0._wp
            CD_frac = 0._wp
        end if

        ! Perpendicular fluctuation magnitude
        sigmoid_cf = 1._wp/(1._wp + exp(-CD_frac))
        f_CF = 0.39356905_wp*sigmoid_cf + 0.43758848_wp
        sigT = f_CF*sigD

        ! Build orthonormal basis: eunit = x unless avec is within ~26 deg of x, so |avec x eunit| >= 0.43. The switch at
        ! |avec(1)| = 0.9 is kept off the axes and diagonals, where a roundoff-level tie would make the choice platform-dependent
        if (abs(avec(1)) <= 0.9_wp) then
            eunit(1) = 1._wp; eunit(2) = 0._wp; eunit(3) = 0._wp
        else
            eunit(1) = 0._wp; eunit(2) = 1._wp; eunit(3) = 0._wp
        end if

        ! bvec = avec x eunit
        bvec(1) = avec(2)*eunit(3) - avec(3)*eunit(2)
        bvec(2) = avec(3)*eunit(1) - avec(1)*eunit(3)
        bvec(3) = avec(1)*eunit(2) - avec(2)*eunit(1)
        bvec = bvec/sqrt(bvec(1)**2 + bvec(2)**2 + bvec(3)**2)

        ! cvec = avec x bvec, unit since avec and bvec are orthonormal
        cvec(1) = avec(2)*bvec(3) - avec(3)*bvec(2)
        cvec(2) = avec(3)*bvec(1) - avec(1)*bvec(3)
        cvec(3) = avec(1)*bvec(2) - avec(2)*bvec(1)

        ! Generate random numbers
        call s_prng_splitmix32(UnifRnd(1), seed)
        call s_prng_splitmix32(UnifRnd(2), seed)
        call s_prng_splitmix32(UnifRnd(3), seed)
        call s_prng_splitmix32(UnifRnd(4), seed)
        call s_prng_splitmix32(UnifRnd(5), seed)

        UnifRnd(1) = max(UnifRnd(1), tiny_positive)
        UnifRnd(3) = max(UnifRnd(3), tiny_positive)

        ! Box-Muller transform
        Z1 = sqrt(-2._wp*log(UnifRnd(1)))*cos(2._wp*pi*UnifRnd(2))
        Z2 = sqrt(-2._wp*log(UnifRnd(3)))*cos(2._wp*pi*UnifRnd(4))

        ! Random perpendicular direction, unit since bvec and cvec are orthonormal
        cosrand = cos(2._wp*pi*UnifRnd(5))
        sinrand = sin(2._wp*pi*UnifRnd(5))
        dvec = bvec*cosrand + cvec*sinrand

        ! Exact Ornstein-Uhlenbeck update over dt_loc with relaxation rate tF_inv: the stationary standard deviations are sigD
        ! (along the slip) and sigT (perpendicular); stable for any tF_inv*dt_loc, and equal to Euler-Maruyama as it goes to 0
        decay = exp(-tF_inv*dt_loc)
        noise_amp = sqrt(max(1._wp - decay**2, 0._wp))
        fqs_fluct_new(1) = decay*fqs_fluct_old(1) + noise_amp*(sigD*Z1*avec(1) + sigT*Z2*dvec(1))
        fqs_fluct_new(2) = decay*fqs_fluct_old(2) + noise_amp*(sigD*Z1*avec(2) + sigT*Z2*dvec(2))
        if (num_dims == 3) then
            fqs_fluct_new(3) = decay*fqs_fluct_old(3) + noise_amp*(sigD*Z1*avec(3) + sigT*Z2*dvec(3))
        end if

    end subroutine s_compute_qs_fluctuations

    !> Barycentric Lagrange interpolation of field_vf(field_index) to pos with the precomputed weights, limited to the range of the
    !! stencil values so it cannot overshoot near discontinuities (e.g. a negative density behind a shock).
    function f_interp_barycentric(pos, cell, field_vf, field_index, wx, wy, wz) result(val)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), dimension(3), intent(in)           :: pos
        integer, dimension(3), intent(in)            :: cell
        type(scalar_field), dimension(:), intent(in) :: field_vf
        type(scalar_field), dimension(:), intent(in) :: wx, wy, wz
        integer, intent(in)                          :: field_index
        integer                                      :: i, j, k, ix, jy, kz, npts, npts_z
        integer                                      :: ix_count, jy_count, kz_count
        integer                                      :: hit_x, hit_y, hit_z  ! stencil index of a coincident node, 0 = none
        real(wp)                                     :: fx, fy, fz, weight, numerator, denominator, val, tol
        real(wp)                                     :: f_node, f_min, f_max

        i = cell(1); j = cell(2); k = cell(3)

        npts = particle_params%interpolation_order/2
        npts_z = npts
        if (num_dims == 2) npts_z = 0

        ! Detect on-node coincidence per direction (relative to local spacing)
        hit_x = 0; hit_y = 0; hit_z = 0
        ix_count = 0
        do ix = i - npts, i + npts
            ix_count = ix_count + 1
            tol = node_coincidence_tol*dx(ix)
            if (abs(pos(1) - x_cc(ix)) <= tol) hit_x = ix_count
        end do
        jy_count = 0
        do jy = j - npts, j + npts
            jy_count = jy_count + 1
            tol = node_coincidence_tol*dy(jy)
            if (abs(pos(2) - y_cc(jy)) <= tol) hit_y = jy_count
        end do
        if (num_dims == 3) then
            kz_count = 0
            do kz = k - npts_z, k + npts_z
                kz_count = kz_count + 1
                tol = node_coincidence_tol*dz(kz)
                if (abs(pos(3) - z_cc(kz)) <= tol) hit_z = kz_count
            end do
        end if

        numerator = 0._wp
        denominator = 0._wp
        f_min = huge(1._wp)
        f_max = -huge(1._wp)

        ix_count = 0
        do ix = i - npts, i + npts
            ix_count = ix_count + 1
            if (hit_x /= 0 .and. ix_count /= hit_x) cycle
            if (hit_x /= 0) then
                fx = 1._wp
            else
                fx = wx(ix_count)%sf(i, 1, 1)/(pos(1) - x_cc(ix))
            end if

            jy_count = 0
            do jy = j - npts, j + npts
                jy_count = jy_count + 1
                if (hit_y /= 0 .and. jy_count /= hit_y) cycle
                if (hit_y /= 0) then
                    fy = 1._wp
                else
                    fy = wy(jy_count)%sf(j, 1, 1)/(pos(2) - y_cc(jy))
                end if

                kz_count = 0
                do kz = k - npts_z, k + npts_z
                    kz_count = kz_count + 1
                    if (num_dims == 3) then
                        if (hit_z /= 0 .and. kz_count /= hit_z) cycle
                        if (hit_z /= 0) then
                            fz = 1._wp
                        else
                            fz = wz(kz_count)%sf(k, 1, 1)/(pos(3) - z_cc(kz))
                        end if
                    else
                        fz = 1._wp
                    end if

                    weight = fx*fy*fz
                    f_node = field_vf(field_index)%sf(ix, jy, kz)
                    numerator = numerator + weight*f_node
                    denominator = denominator + weight
                    f_min = min(f_min, f_node)
                    f_max = max(f_max, f_node)
                end do
            end do
        end do

        ! Polynomial interpolation overshoots across a jump; keep the value within the stencil range. A NaN in the stencil is
        ! left to propagate so the particle force check reports it.
        val = numerator/denominator
        if (f_is_finite_gpu(val)) val = max(f_min, min(f_max, val))  ! min/max may drop a NaN, so clamp finite values only

        if (abs(val) <= verysmall) val = 0._wp

    end function f_interp_barycentric

    !> Quasi-steady drag coefficient beta (force = -beta*(u_p - u_f)) with Reynolds- and Mach-number corrections, and a volume-
    !! fraction correction for dilute random arrays. M. Parmar, A. Haselbacher, and S. Balachandar, Improved drag correlation for
    !! spheres and application to shock-tube experiments, AIAA J. 48(6), 1273-1276 (2010). A. S. Sangani, D. Z. Zhang, and A.
    !! Prosperetti, The added mass, Basset, and viscous drag coefficients in nondilute bubbly liquids undergoing small-amplitude
    !! oscillatory motion, Phys. Fluids A 3, 2955 (1991).
    function f_qs_parmar(rho, cson, mu_fluid, gamma, vmag, dp, volume_fraction) result(beta)

        $:GPU_ROUTINE(parallelism='[seq]')
        real(wp), intent(in)   :: rho, cson, mu_fluid, gamma, vmag, dp, volume_fraction
        real(wp)               :: rcd1, rmacr, rcd_mcr, rcd_std, rmach_rat, rcd_M1
        real(wp)               :: rcd_M2, factor, phi_corr
        real(wp), dimension(3) :: C, fM
        real(wp)               :: beta
        real(wp)               :: rmachp, phi, Re, lRe

        rmachp = vmag/cson
        phi = volume_fraction
        ! No Re floor in the drag terms: vmag > 0 here, and each tends to its Stokes limit as Re -> 0
        Re = vmag*dp*rho/mu_fluid
        lRe = log(max(Re, 0.1_wp))  ! bounds the ln(Re) Mach interpolation, fitted at ln Re = 6.48 to 12.21

        rmacr = 0.6_wp  ! Critical rmachp no
        rcd_mcr = (1._wp + 0.15_wp*Re**(0.684_wp)) + (Re/24.0_wp)*(0.513_wp/(1._wp + 483._wp/Re**(0.669_wp)))
        if (rmachp <= rmacr) then
            rcd_std = (1._wp + 0.15_wp*Re**(0.687_wp)) + (Re/24.0_wp)*(0.42_wp/(1._wp + 42500._wp/Re**(1.16_wp)))
            rmach_rat = rmachp/rmacr
            rcd1 = rcd_std + (rcd_mcr - rcd_std)*rmach_rat
        else if (rmachp <= 1.0_wp) then
            rcd_M1 = (1.0_wp + 0.118_wp*Re**0.813_wp) + (Re/24.0_wp)*0.69_wp/(1.0_wp + 3550.0_wp/Re**0.793_wp)
            C(1) = 6.48_wp; C(2) = 9.28_wp; C(3) = 12.21_wp
            fM(1) = -1.884_wp + 8.422_wp*rmachp - 13.70_wp*rmachp**2 + 8.162_wp*rmachp**3
            fM(2) = -2.228_wp + 10.35_wp*rmachp - 16.96_wp*rmachp**2 + 9.840_wp*rmachp**3
            fM(3) = 4.362_wp - 16.91_wp*rmachp + 19.84_wp*rmachp**2 - 6.296_wp*rmachp**3
            factor = f_quadratic_lagrange_interpolation(lRe, C, fM)
            rcd1 = rcd_mcr + (rcd_M1 - rcd_mcr)*factor
        else if (rmachp < 1.75_wp) then
            rcd_M1 = (1.0_wp + 0.118_wp*Re**0.813_wp) + (Re/24.0_wp)*0.69_wp/(1.0_wp + 3550.0_wp/Re**0.793_wp)
            rcd_M2 = (1.0_wp + 0.107_wp*Re**0.867_wp) + (Re/24.0_wp)*0.646_wp/(1.0_wp + 861.0_wp/Re**0.634_wp)
            C(1) = 6.48_wp; C(2) = 8.93_wp; C(3) = 12.21_wp
            fM(1) = -2.963_wp + 4.392_wp*rmachp - 1.169_wp*rmachp**2 - 0.027_wp*rmachp**3 - 0.233_wp*exp((1.0_wp - rmachp)/0.011_wp)
            fM(2) = -6.617_wp + 12.11_wp*rmachp - 6.501_wp*rmachp**2 + 1.182_wp*rmachp**3 - 0.174_wp*exp((1.0_wp - rmachp)/0.010_wp)
            fM(3) = -5.866_wp + 11.57_wp*rmachp - 6.665_wp*rmachp**2 + 1.312_wp*rmachp**3 - 0.350_wp*exp((1.0_wp - rmachp)/0.012_wp)
            factor = f_quadratic_lagrange_interpolation(lRe, C, fM)
            rcd1 = rcd_M1 + (rcd_M2 - rcd_M1)*factor
        else
            rcd1 = (1.0_wp + 0.107_wp*Re**0.867_wp) + (Re/24.0_wp)*0.646_wp/(1.0_wp + 861.0_wp/Re**0.634_wp)
        end if  ! rmachp

        ! Sangani's volume fraction correction for dilute random arrays Capping volume fraction at 0.5
        phi_corr = (1.0_wp + 5.94_wp*min(phi, 0.5_wp))

        beta = rcd1*3.0_wp*pi*mu_fluid*dp

        beta = beta*phi_corr

    end function f_qs_parmar

    !> Quadratic Lagrange interpolant through (C(i), fM(i)), evaluated at x.
    function f_quadratic_lagrange_interpolation(x, C, fM) result(factor)

        $:GPU_ROUTINE(parallelism='[seq]')
        real(wp), intent(in)               :: x
        real(wp), dimension(3), intent(in) :: C, fM
        real(wp)                           :: factor

        factor = fM(1)*(x - C(2))*(x - C(3))/((C(1) - C(2))*(C(1) - C(3))) + fM(2)*(x - C(1))*(x - C(3))/((C(2) - C(1))*(C(2) &
                    & - C(3))) + fM(3)*(x - C(1))*(x - C(2))/((C(3) - C(1))*(C(3) - C(2)))

    end function f_quadratic_lagrange_interpolation

    !> Quasi-steady drag coefficient beta as a function of Re, Ma and volume fraction. A. N. Osnes, M. Vartdal, M. Khalloufi, J.
    !! Capecelatro, and S. Balachandar, Comprehensive quasi-steady force correlations for compressible flow through random particle
    !! suspensions, Int. J. Multiphase Flow 165, 104485 (2023). E. Loth, J. T. Daspit, M. Jeong, T. Nagata, and T. Nonomura,
    !! Supersonic and hypersonic drag coefficients for a sphere, AIAA J. 59(8), 3261-3274 (2021). The rarefied (Re < 45) branch is
    !! reformulated to avoid the singularity as Ma -> 0, and the compression branch uses coefficients that keep J_M, C_M, G_M and
    !! H_M continuous across their switch points, as given in the Appendix of T. Daoud, T. Jackson, and S. Balachandar, A careful
    !! examination of closure models in Euler-Lagrange simulations of compressible multiphase flow in a planar shock particle
    !! curtain problem, Int. J. Multiphase Flow (2026), doi:10.1016/j.ijmultiphaseflow.2026.105740.
    function f_qs_osnes(rho, cson, mu_fluid, gamma, vmag, dp, volume_fraction) result(beta)

        $:GPU_ROUTINE(parallelism='[seq]')
        real(wp), intent(in)   :: rho, cson, mu_fluid, gamma, vmag, dp, volume_fraction
        real(wp)               :: mp, phi, Re, rcd_SN
        real(wp)               :: Knp, fKn, s, cd_loth, CM, GM, HM, cd, sgby2, JMt
        real(wp)               :: beta
        real(wp), dimension(2) :: CDr  !< Loth's rarefied-regime terms
        real(wp), dimension(3) :: b    !< Volume-fraction corrections

        mp = vmag/cson  ! No Mach floor: vmag > 0 here, so Loth's O(M) terms CDr(2) and JMt are not 0/0
        phi = volume_fraction
        ! No Re floor: vmag > 0 here, and every 24/Re term in cd is multiplied by Re/24 in beta (Stokes limit)
        Re = vmag*dp*rho/mu_fluid
        rcd_SN = 1.0_wp + 0.15_wp*Re**(0.687_wp)  ! Schiller-Naumann

        ! Loth's correlation
        if (Re <= 45.0_wp) then
            ! Rarefied-dominated regime
            Knp = sqrt(0.5_wp*pi*gamma)*mp/Re
            fKn = 1.0_wp/(1.0_wp + Knp*(2.514_wp + 0.8_wp*exp(-0.55_wp/max(Knp, 0.01_wp))))
            CDr(1) = (24.0_wp/Re)*rcd_SN*fKn
            sgby2 = sqrt(0.5_wp*gamma)
            s = mp*sgby2
            ! J_M continuous at M = 1 (Daoud et al. 2026, Appendix)
            if (mp <= 1._wp) then
                JMt = 2.26_wp*(mp**4) + 0.14_wp*mp
            else
                JMt = 1.6_wp*(mp**4) + 0.25_wp*(mp**3) + 0.11_wp*(mp**2) + 0.44_wp*mp
            end if
            ! Rarefied term reformulated to avoid the singularity at M = 0 (Daoud et al. 2026, Appendix)
            CDr(2) = (1.0_wp + 2.0_wp*(s**2))*exp(-s**2)*mp/((sgby2**3)*sqrt(pi)) + (4.0_wp*(s**4) + 4.0_wp*(s**2) - 1.0_wp) &
                & *erf(s)/(2.0_wp*(sgby2**4)) + (2.0_wp*(mp**3)/(3.0_wp*sgby2))*sqrt(pi)

            CDr(2) = CDr(2)/(1.0_wp + (((CDr(2)/JMt) - 1.0_wp)*sqrt(Re/45.0_wp)))
            cd_loth = (CDr(1) + CDr(2))/(1.0_wp + (mp**4))
        else
            ! Compression-dominated regime, with coefficients that keep C_M, G_M and H_M continuous at M = 1.5, 0.8 and 1
            ! (Daoud et al. 2026, Appendix)
            if (mp < 1.5_wp) then
                CM = 1.65_wp + 0.65_wp*tanh(4._wp*mp - 3.4_wp)
            else
                CM = 2.18_wp - 0.12913149918318745_wp*tanh(0.9_wp*mp - 2.7_wp)
            end if
            if (mp < 0.8_wp) then
                GM = 166.0_wp*(mp**3) + 3.29_wp*(mp**2) - 10.9_wp*mp + 20._wp
            else
                GM = 5.0_wp + 47.809331200000017_wp*(mp**(-3))
            end if
            if (mp < 1._wp) then
                HM = 0.0239_wp*(mp**3) + 0.212_wp*(mp**2) - 0.074_wp*mp + 1._wp
            else
                HM = 0.93967777777777772_wp + 1.0_wp/(3.5_wp + (mp**5))
            end if
            cd_loth = (24.0_wp/Re)*rcd_SN*HM + 0.42_wp*CM/(1._wp + 42500._wp/Re**(1.16_wp*CM) + GM/sqrt(Re))
        end if

        b(1) = 5.81_wp*phi/((1.0_wp - phi)**2) + 0.48_wp*(phi**(1._wp/3._wp))/((1.0_wp - phi)**3)
        b(2) = ((1.0_wp - phi)**2)*(phi**3)*Re*(0.95_wp + 0.61_wp*(phi**3)/((1.0_wp - phi)**2))
        b(3) = min(sqrt(20.0_wp*mp), &
          & 1.0_wp)*(5.65_wp*phi - 22.0_wp*(phi**2) + 23.4_wp*(phi**3))*(1._wp + tanh((mp - (0.65_wp - 0.24_wp*phi))/0.35_wp))

        cd = cd_loth/(1.0_wp - phi) + b(3) + (24.0_wp/Re)*(1.0_wp - phi)*(b(1) + b(2))
        beta = 3.0_wp*pi*mu_fluid*dp*(Re/24.0_wp)*cd

    end function f_qs_osnes

    !> Quasi-steady drag coefficient beta from the Gidaspow model, converted from per cell volume to per particle with the particle
    !! volume fraction and volume. D. Gidaspow, Multiphase Flow and Fluidization, Academic Press (1994).
    function f_qs_gidaspow(rho, cson, mu_fluid, gamma, vmag, dp, volume_fraction) result(beta)

        $:GPU_ROUTINE(parallelism='[seq]')
        real(wp), intent(in) :: rho, cson, mu_fluid, gamma, vmag, dp, volume_fraction
        real(wp)             :: cd, phifRep, phif
        real(wp)             :: phi, rep
        real(wp)             :: beta

        rep = vmag*dp*rho/mu_fluid
        phi = volume_fraction
        phif = max(1._wp - volume_fraction, 0.0001_wp)

        ! No Re floor: cd*vmag must keep its Stokes limit (vmag > 0 here, so phifRep > 0)
        phifRep = phif*rep

        if (phifRep < 1000.0_wp) then
            cd = 24.0_wp/phifRep*(1.0_wp + 0.15_wp*(phifRep)**0.687_wp)
        else
            cd = 0.44_wp
        end if

        ! Exchange coefficient per unit volume divided by phi in closed form (every term is proportional to phi), so a dilute
        ! particle (phi -> 0) keeps its single-particle drag
        if (phif < 0.8_wp) then
            beta = 150.0_wp*phi*mu_fluid/(phif*dp**2) + 1.75_wp*rho*vmag/dp
        else
            beta = 0.75_wp*cd*rho*vmag/(dp*phif**1.65_wp)
        end if

        beta = beta*(pi*dp**3)/6.0_wp

    end function f_qs_gidaspow

end module m_particles_EL_kernels
