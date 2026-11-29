!>
!! @file
!! @brief Contains module m_acoustic_src

#:include 'macros.fpp'

!> @brief One-way acoustic source injection, Maeda and Colonius JCP (2017)
module m_acoustic_src

    use m_derived_types
    use m_global_parameters
    use m_bubbles
    use m_variables_conversion
    use m_eos
    use m_helper_basic
    use m_constants
    use m_mpi_common, only: s_mpi_allreduce_integer_min, s_mpi_allreduce_integer_max, s_mpi_allreduce_integer_sum

    implicit none

    private; public :: s_initialize_acoustic_src, s_precalculate_acoustic_spatial_sources, s_acoustic_src_calculations, &
        & s_acoustic_src_add_frame, s_acoustic_src_publish, acoustic_supp_lo, acoustic_supp_hi

    !> Global (level-0 index space) bounding box of each source's spatial support, reduced over ranks. The AMR regrid keeps each
    !! wholly inside or outside the blocks. Allocated/filled only when amr with acoustic_source.
    integer, allocatable, dimension(:,:) :: acoustic_supp_lo, acoustic_supp_hi  !< (1:3, 1:num_source)
    integer, allocatable, dimension(:)   :: pulse, support
    $:GPU_DECLARE(create='[pulse, support]')

    logical, allocatable, dimension(:) :: dipole
    $:GPU_DECLARE(create='[dipole]')

    real(wp), allocatable, target, dimension(:,:) :: loc_acoustic
    $:GPU_DECLARE(create='[loc_acoustic]')

    real(wp), allocatable, dimension(:) :: mag, length, height, wavelength, frequency
    real(wp), allocatable, dimension(:) :: gauss_sigma_dist, gauss_sigma_time, npulse, dir, delay
    $:GPU_DECLARE(create='[mag, length, height, wavelength, frequency]')
    $:GPU_DECLARE(create='[gauss_sigma_dist, gauss_sigma_time, npulse, dir, delay]')

    real(wp), allocatable, dimension(:) :: foc_length, aperture
    $:GPU_DECLARE(create='[foc_length, aperture]')

    real(wp), allocatable, dimension(:) :: element_spacing_angle, element_polygon_ratio, rotate_angle
    $:GPU_DECLARE(create='[element_spacing_angle, element_polygon_ratio, rotate_angle]')

    real(wp), allocatable, dimension(:) :: bb_bandwidth, bb_lowest_freq
    $:GPU_DECLARE(create='[bb_bandwidth, bb_lowest_freq]')

    integer, allocatable, dimension(:) :: num_elements, element_on, bb_num_freq
    $:GPU_DECLARE(create='[num_elements, element_on, bb_num_freq]')

    !> @name Acoustic source terms
    !> @{
    real(wp), allocatable, dimension(:,:,:)   :: mass_src, e_src
    real(wp), allocatable, dimension(:,:,:,:) :: mom_src
    !> @}
    $:GPU_DECLARE(create='[mass_src, e_src, mom_src]')

    !> Non-zero source points of every grid frame, flat: row 0 is level 0, row b is AMR block b. Source ai's points in row r are
    !! src_ptr(ai, r):src_ptr(ai + 1, r) - 1, each with its cell, weight, angle (2D) and [xyz]/r ratios (3D).
    integer, allocatable, dimension(:,:)  :: src_ij
    integer, allocatable, dimension(:,:)  :: src_ptr  !< host only
    real(wp), allocatable, dimension(:)   :: src_w, src_ang
    real(wp), allocatable, dimension(:,:) :: src_r
    $:GPU_DECLARE(create='[src_ij, src_w, src_ang, src_r]')

    integer                               :: h_n = 0   !< host point count
    integer, allocatable, dimension(:,:)  :: h_ij      !< host staging of src_ij, src_w, src_ang, src_r
    real(wp), allocatable, dimension(:)   :: h_w, h_ang
    real(wp), allocatable, dimension(:,:) :: h_r
    real(wp), allocatable, dimension(:,:) :: bb_phase  !< level 0's latest broadband phases, reused by the blocks

contains

    !> Initialize the acoustic source module
    impure subroutine s_initialize_acoustic_src

        integer :: i, j  !< generic loop variables

        @:ALLOCATE(loc_acoustic(1:3, 1:num_source), mag(1:num_source), dipole(1:num_source), support(1:num_source), &
                   & length(1:num_source), height(1:num_source), wavelength(1:num_source), frequency(1:num_source), &
                   & gauss_sigma_dist(1:num_source), gauss_sigma_time(1:num_source), foc_length(1:num_source), &
                   & aperture(1:num_source), npulse(1:num_source), pulse(1:num_source), dir(1:num_source), delay(1:num_source), &
                   & element_polygon_ratio(1:num_source), rotate_angle(1:num_source), element_spacing_angle(1:num_source), &
                   & num_elements(1:num_source), element_on(1:num_source), bb_num_freq(1:num_source), bb_bandwidth(1:num_source), bb_lowest_freq(1:num_source))

        do i = 1, num_source
            do j = 1, 3
                loc_acoustic(j, i) = acoustic(i)%loc(j)
            end do
            mag(i) = acoustic(i)%mag
            dipole(i) = acoustic(i)%dipole
            support(i) = acoustic(i)%support
            length(i) = acoustic(i)%length
            height(i) = acoustic(i)%height
            wavelength(i) = acoustic(i)%wavelength
            frequency(i) = acoustic(i)%frequency
            gauss_sigma_dist(i) = acoustic(i)%gauss_sigma_dist
            gauss_sigma_time(i) = acoustic(i)%gauss_sigma_time
            foc_length(i) = acoustic(i)%foc_length
            aperture(i) = acoustic(i)%aperture
            npulse(i) = acoustic(i)%npulse
            pulse(i) = acoustic(i)%pulse
            dir(i) = acoustic(i)%dir
            element_spacing_angle(i) = acoustic(i)%element_spacing_angle
            element_polygon_ratio(i) = acoustic(i)%element_polygon_ratio
            num_elements(i) = acoustic(i)%num_elements
            bb_num_freq(i) = acoustic(i)%bb_num_freq
            bb_bandwidth(i) = acoustic(i)%bb_bandwidth
            bb_lowest_freq(i) = acoustic(i)%bb_lowest_freq

            if (acoustic(i)%element_on == dflt_int) then
                element_on(i) = 0
            else
                element_on(i) = acoustic(i)%element_on
            end if
            if (f_is_default(acoustic(i)%rotate_angle)) then
                rotate_angle(i) = 0._wp
            else
                rotate_angle(i) = acoustic(i)%rotate_angle
            end if
            if (f_is_default(acoustic(i)%delay)) then  ! m_checker guarantees acoustic(i)%delay is set for pulse = 2 (Gaussian)
                delay(i) = 0._wp  ! Defaults to zero for sine and square waves
            else
                delay(i) = acoustic(i)%delay
            end if
        end do
        $:GPU_UPDATE(device='[loc_acoustic, mag, dipole, support, length, height, wavelength, frequency, gauss_sigma_dist, &
                     & gauss_sigma_time, foc_length, aperture, npulse, pulse, dir, delay, element_polygon_ratio, rotate_angle, &
                     & element_spacing_angle, num_elements, element_on, bb_num_freq, bb_bandwidth, bb_lowest_freq]')

        ! sized for a fine block slab too
        @:ALLOCATE(mass_src(0:m_alloc, 0:n_alloc, 0:p_alloc))
        @:ALLOCATE(mom_src(1:num_vels, 0:m_alloc, 0:n_alloc, 0:p_alloc))
        @:ALLOCATE(E_src(0:m_alloc, 0:n_alloc, 0:p_alloc))
        allocate (bb_phase(1:max(1, maxval(bb_num_freq)),1:num_source)); bb_phase = 0._wp
        allocate (src_ptr(1:num_source + 1,0:merge(amr_max_blocks, 0, amr))); src_ptr = 1

        ! host-only helper for the AMR regrid's source-exclusion clipping (filled by the precompute)
        if (amr) allocate (acoustic_supp_lo(1:3,1:num_source), acoustic_supp_hi(1:3,1:num_source))

    end subroutine s_initialize_acoustic_src

    !> Compute mass, momentum, and energy acoustic source terms and add to the RHS
    impure subroutine s_acoustic_src_calculations(q_cons_vf, q_prim_vf, rhs_vf)

        type(scalar_field), dimension(sys_size), intent(inout) :: q_cons_vf  !< Conservative variables
        type(scalar_field), dimension(sys_size), intent(inout) :: q_prim_vf  !< Primitive variables
        type(scalar_field), dimension(sys_size), intent(inout) :: rhs_vf

        #:if not MFC_CASE_OPTIMIZATION and USING_AMD
            real(wp), dimension(3) :: myalpha, myalpha_rho
        #:else
            real(wp), dimension(num_fluids) :: myalpha, myalpha_rho
        #:endif
        real(wp)           :: myRho, pi_inf_mix, qv_dummy
        real(wp)           :: sim_time, c, gamma_mix
        real(wp)           :: blkmod_q, pres_q, alpha_q, alpha_rho_q
        real(wp)           :: frequency_local, gauss_sigma_time_local
        real(wp)           :: mass_src_diff, mom_src_diff
        real(wp)           :: source_temporal
        real(wp)           :: period_BB      !< period of each sine wave in broadband source
        real(wp)           :: sl_BB          !< spectral level at each frequency
        real(wp)           :: ffre_BB        !< source term corresponding to each frequency
        real(wp)           :: sum_BB         !< total source term for the broadband wave
        integer            :: i, j, k, l, q  !< generic loop variables
        integer            :: ai             !< acoustic source index
        integer            :: i0, i1, row, ibm, nmem, o1, o2, o3
        logical            :: freq_conv_flag, gauss_conv_flag
        integer, parameter :: mass_label = 1, mom_label = 2

        sim_time = t_rhs  ! this RK stage's time
        ! a fine frame takes each batch member's own row at its slab offset
        nmem = 1; if (amr_in_fine_advance) nmem = amr_bat_n
        if (amr_in_fine_advance) then
            if (all(src_ptr(1, amr_bat_blk(1:nmem)) == src_ptr(num_source + 1, amr_bat_blk(1:nmem)))) return
        end if

        $:GPU_PARALLEL_LOOP(private='[j, k, l]', collapse=3)
        do l = 0, p
            do k = 0, n
                do j = 0, m
                    mass_src(j, k, l) = 0._wp
                    mom_src(1, j, k, l) = 0._wp
                    e_src(j, k, l) = 0._wp
                    if (n > 0) mom_src(2, j, k, l) = 0._wp
                    if (p > 0) mom_src(3, j, k, l) = 0._wp
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

        ! Keep outer loops sequential because different sources can have very different number of points
        do ibm = 1, nmem
            row = 0; o1 = 0; o2 = 0; o3 = 0
            if (amr_in_fine_advance) then
                row = amr_bat_blk(ibm); o1 = amr_bat_off(1, ibm); o2 = amr_bat_off(2, ibm); o3 = amr_bat_off(3, ibm)
            end if
            do ai = 1, num_source
                ! Skip if the pulse has not started yet for sine and square waves
                if (.not. (sim_time < delay(ai) .and. (pulse(ai) == 1 .or. pulse(ai) == 3))) then
                    ! Decide if frequency need to be converted from wavelength
                    freq_conv_flag = f_is_default(frequency(ai))
                    gauss_conv_flag = f_is_default(gauss_sigma_time(ai))

                    i0 = src_ptr(ai, row); i1 = src_ptr(ai + 1, row) - 1  ! scalars force firstprivate (GPU bug)

                    ! Calculate the broadband source
                    period_BB = 0._wp
                    sl_BB = 0._wp
                    ffre_BB = 0._wp
                    sum_BB = 0._wp

                    ! level 0 draws the random phase shifts (the same on all ranks); the blocks, advanced by their owners only,
                    ! reuse them
                    if (pulse(ai) == 4 .and. .not. amr_in_fine_advance) then
                        call random_number(bb_phase(1:bb_num_freq(ai),ai))
                        call s_mpi_send_random_number(bb_phase(1:bb_num_freq(ai),ai), bb_num_freq(ai))
                    end if

                    do k = 1, bb_num_freq(ai)
                        ! Acoustic period of the wave at each discrete frequency
                        period_BB = 1._wp/(bb_lowest_freq(ai) + k*bb_bandwidth(ai))
                        ! Spectral level at each frequency
                        sl_BB = broadband_spectral_level_constant*mag(ai) + k*mag(ai)/broadband_spectral_level_growth_rate
                        ! Source term corresponding to each frequencies
                        ffre_BB = sqrt((2._wp*sl_BB*bb_bandwidth(ai)))*cos((sim_time)*2._wp*pi/period_BB + 2._wp*pi*bb_phase(k, ai))
                        ! Sum up the source term of each frequency to obtain the total source term for broadband wave
                        sum_BB = sum_BB + ffre_BB
                    end do

                    $:GPU_PARALLEL_LOOP(private='[myalpha, myalpha_rho, myRho, pi_inf_mix, qv_dummy, c, blkmod_q, pres_q, &
                                        & alpha_q, alpha_rho_q, gamma_mix, frequency_local, gauss_sigma_time_local, &
                                        & mass_src_diff, mom_src_diff, source_temporal, j, k, l, q]', copyin = '[sum_BB, &
                                        & freq_conv_flag, gauss_conv_flag, sim_time, ai, o1, o2, o3]')
                    do i = i0, i1
                        j = src_ij(1, i) + o1
                        k = src_ij(2, i) + o2
                        l = src_ij(3, i) + o3

                        ! Compute speed of sound
                        $:GPU_LOOP(parallelism='[seq]')
                        do q = 1, num_fluids
                            myalpha_rho(q) = q_cons_vf(q)%sf(j, k, l)
                            myalpha(q) = q_cons_vf(eqn_idx%adv%beg + q - 1)%sf(j, k, l)
                        end do

                        call s_compute_mixture_coefficients(myalpha_rho, myalpha, myRho, gamma_mix, pi_inf_mix, qv_dummy)

                        ! Mixture sound speed, as s_compute_speed_of_sound computes it. Inlined because that
                        ! call faults CCE OpenACC from this loop (#1794); fold it back once that is isolated.
                        if (any_state_dependent_eos) then  ! frozen mixing of per-phase moduli, as in s_compute_speed_of_sound
                            c = 0._wp
                            $:GPU_LOOP(parallelism='[seq]')
                            do q = 1, num_fluids
                                pres_q = q_prim_vf(eqn_idx%E)%sf(j, k, l)
                                alpha_q = myalpha(q)
                                alpha_rho_q = myalpha_rho(q)
                                call s_phase_bulk_modulus(pres_q, alpha_q, alpha_rho_q, q, blkmod_q)
                                c = c + myalpha(q)*blkmod_q
                            end do
                            c = c/myRho
                        else
                            c = f_bulk_modulus(q_prim_vf(eqn_idx%E)%sf(j, k, l), gamma_mix, pi_inf_mix)/myRho
                        end if
                        if (model_eqns == model_eqns_5eq .and. bubbles_euler .and. .not. (mpp_lim .and. num_fluids > 1)) then
                            c = c/(1._wp - myalpha(num_fluids))
                        end if
                        c = sqrt(c)

                        ! Wavelength to frequency conversion
                        if (pulse(ai) == 1 .or. pulse(ai) == 3) frequency_local = f_frequency_local(freq_conv_flag, ai, c)
                        if (pulse(ai) == 2) gauss_sigma_time_local = f_gauss_sigma_time_local(gauss_conv_flag, ai, c)

                        ! Update momentum source term
                        call s_source_temporal(sim_time, c, ai, mom_label, frequency_local, gauss_sigma_time_local, &
                                               & source_temporal, sum_BB)
                        mom_src_diff = source_temporal*src_w(i)

                        if (dipole(ai)) then  ! Double amplitude & No momentum source term (only works for Planar)
                            mass_src(j, k, l) = mass_src(j, k, l) + 2._wp*mom_src_diff/c
                            E_src(j, k, l) = E_src(j, k, l) + 2._wp*mom_src_diff*c*gamma_mix
                            cycle
                        end if

                        if (n == 0) then  ! 1D
                            mom_src(1, j, k, l) = mom_src(1, j, k, l) + mom_src_diff*sign(1._wp, dir(ai))  ! Left or right-going wave
                        else if (p == 0) then  ! 2D
                            if (support(ai) < 5) then  ! Planar
                                mom_src(1, j, k, l) = mom_src(1, j, k, l) + mom_src_diff*cos(dir(ai))
                                mom_src(2, j, k, l) = mom_src(2, j, k, l) + mom_src_diff*sin(dir(ai))
                            else
                                mom_src(1, j, k, l) = mom_src(1, j, k, l) + mom_src_diff*cos(src_ang(i))
                                mom_src(2, j, k, l) = mom_src(2, j, k, l) + mom_src_diff*sin(src_ang(i))
                            end if
                        else  ! 3D
                            if (support(ai) < 5) then  ! Planar
                                mom_src(1, j, k, l) = mom_src(1, j, k, l) + mom_src_diff*cos(dir(ai))
                                mom_src(2, j, k, l) = mom_src(2, j, k, l) + mom_src_diff*sin(dir(ai))
                            else
                                mom_src(1, j, k, l) = mom_src(1, j, k, l) + mom_src_diff*src_r(1, i)
                                mom_src(2, j, k, l) = mom_src(2, j, k, l) + mom_src_diff*src_r(2, i)
                                mom_src(3, j, k, l) = mom_src(3, j, k, l) + mom_src_diff*src_r(3, i)
                            end if
                        end if

                        ! Update mass source term
                        if (support(ai) < 5) then  ! Planar
                            mass_src_diff = mom_src_diff/c
                        else  ! Spherical or cylindrical support
                            ! Mass source term must be calculated differently using a correction term for spherical and cylindrical
                            ! support
                            call s_source_temporal(sim_time, c, ai, mass_label, frequency_local, gauss_sigma_time_local, &
                                                   & source_temporal, sum_BB)
                            mass_src_diff = source_temporal*src_w(i)
                        end if
                        mass_src(j, k, l) = mass_src(j, k, l) + mass_src_diff

                        ! Update energy source term
                        E_src(j, k, l) = E_src(j, k, l) + mass_src_diff*c**2._wp*gamma_mix
                    end do
                    $:END_GPU_PARALLEL_LOOP()
                end if
            end do
        end do

        ! Update the rhs variables
        $:GPU_PARALLEL_LOOP(private='[j, k, l]',collapse=3)
        do l = 0, p
            do k = 0, n
                do j = 0, m
                    $:GPU_LOOP(parallelism='[seq]')
                    do q = eqn_idx%cont%beg, eqn_idx%cont%end
                        rhs_vf(q)%sf(j, k, l) = rhs_vf(q)%sf(j, k, l) + mass_src(j, k, l)
                    end do
                    $:GPU_LOOP(parallelism='[seq]')
                    do q = eqn_idx%mom%beg, eqn_idx%mom%end
                        rhs_vf(q)%sf(j, k, l) = rhs_vf(q)%sf(j, k, l) + mom_src(q - eqn_idx%cont%end, j, k, l)
                    end do
                    rhs_vf(eqn_idx%E)%sf(j, k, l) = rhs_vf(eqn_idx%E)%sf(j, k, l) + e_src(j, k, l)
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_acoustic_src_calculations

    !> Compute the temporally varying amplitude of the pulse
    elemental subroutine s_source_temporal(sim_time, c, ai, term_index, frequency_local, gauss_sigma_time_local, source, sum_BB)

        $:GPU_ROUTINE(parallelism='[seq]')
        integer, intent(in)   :: ai, term_index
        real(wp), intent(in)  :: sim_time, c, sum_BB
        real(wp), intent(in)  :: frequency_local, gauss_sigma_time_local
        real(wp), intent(out) :: source
        real(wp)              :: omega              !< angular frequency
        real(wp)              :: sine_wave          !< sine function for square wave
        real(wp)              :: foc_length_factor  !< Scale amplitude with radius for spherical support
        ! i.e. Spherical support -> 1/r scaling; Cylindrical support -> 1/sqrt(r) [empirical correction: ^-0.5 -> ^-0.85]
        integer, parameter :: mass_label = 1

        ! An unfocused source leaves foc_length at its unset default (dflt_real < 0, or 0): apply no
        ! radial amplitude scaling. This guards every branch against the silent-corruption the default
        ! would otherwise cause - foc_length(ai)**(-0.85) = pow(negative, non-integer) = NaN on some
        ! compilers (e.g. nvhpc <= 24.3) in 2D, and 1/foc_length = wrong-sign or Inf in 3D/cylindrical.
        if (n == 0 .or. foc_length(ai) <= 0._wp) then
            foc_length_factor = 1._wp
        else if (p == 0 .and. (.not. cyl_coord)) then  ! 2D Cartesian: cylindrical (line-source) spreading
            foc_length_factor = foc_length(ai)**(-0.85_wp)  ! Empirical correction to 1/sqrt(r)
        else  ! 3D or axisymmetric: spherical spreading
            foc_length_factor = 1._wp/foc_length(ai)
        end if

        source = 0._wp

        ! Temporal waveform: sine, Gaussian pulse, square wave, or broadband
        if (pulse(ai) == 1) then  ! Sine wave
            if ((sim_time - delay(ai))*frequency_local > npulse(ai)) return

            omega = 2._wp*pi*frequency_local
            source = mag(ai)*sin((sim_time - delay(ai))*omega)

            if (term_index == mass_label) then
                source = source/c + foc_length_factor*mag(ai)*(cos((sim_time - delay(ai))*omega) - 1._wp)/omega
            end if
        else if (pulse(ai) == 2) then  ! Gaussian pulse
            source = mag(ai)*exp(-0.5_wp*((sim_time - delay(ai))**2._wp)/(gauss_sigma_time_local**2._wp))

            if (term_index == mass_label) then
                source = source/c - foc_length_factor*mag(ai)*sqrt(pi/2)*gauss_sigma_time_local*(erf((sim_time - delay(ai)) &
                    & /(sqrt(2._wp)*gauss_sigma_time_local)) + 1)
            end if
        else if (pulse(ai) == 3) then  ! Square wave
            if ((sim_time - delay(ai))*frequency_local > npulse(ai)) return

            omega = 2._wp*pi*frequency_local
            sine_wave = sin((sim_time - delay(ai))*omega)
            source = mag(ai)*sign(1._wp, sine_wave)

            ! Prevent max-norm differences due to compilers to pass CI
            if (abs(sine_wave) < 1.e-2_wp) then
                source = mag(ai)*sine_wave*1.e2_wp
            end if
        else if (pulse(ai) == 4) then  ! Broadband wave
            source = sum_BB
        end if

    end subroutine s_source_temporal

    !> Pre-compute the level-0 source points (row 0) before time-stepping. With amr: the global support boxes, and every source's
    !! points wholly inside the blocks or wholly outside (static or restored blocks; with amr_max_level > 1, outside).
    impure subroutine s_precalculate_acoustic_spatial_sources

        integer    :: i, j, kb, ai, sidx(3), lo_loc, hi_loc, ncov
        integer(8) :: ncov_glb, npts_glb

        h_n = 0
        call s_acoustic_src_add_frame(0)
        if (amr) then
            sidx = 0
            sidx(1) = start_idx(1)
            if (n_glb > 0) sidx(2) = start_idx(2)
            if (p_glb > 0) sidx(3) = start_idx(3)
            do ai = 1, num_source
                ncov = 0
                do i = src_ptr(ai, 0), src_ptr(ai + 1, 0) - 1
                    do kb = 1, amr_num_blocks
                        if (all((h_ij(:,i) + sidx >= amr_region_lo_all(:,kb) .and. h_ij(:,i) + sidx <= amr_region_hi_all(:, &
                            & kb)) .or. .not. amr_dim)) then
                            ncov = ncov + 1; exit
                        end if
                    end do
                end do
                call s_mpi_allreduce_integer_sum(int(ncov, 8), ncov_glb)
                call s_mpi_allreduce_integer_sum(int(src_ptr(ai + 1, 0) - src_ptr(ai, 0), 8), npts_glb)
                if (ncov_glb > 0 .and. amr_max_level > 1) call s_mpi_abort('amr with acoustic_source and amr_max_level > 1: ' &
                    & // 'the source support overlaps a fine block; move the source or the block apart')
                if (ncov_glb > 0 .and. ncov_glb < npts_glb) call s_mpi_abort('amr with acoustic_source: the source support ' &
                    & // 'straddles a block face; put it wholly inside or wholly outside the blocks')

                do j = 1, 3
                    lo_loc = huge(1); hi_loc = -huge(1)
                    do i = src_ptr(ai, 0), src_ptr(ai + 1, 0) - 1
                        lo_loc = min(lo_loc, h_ij(j, i) + sidx(j))
                        hi_loc = max(hi_loc, h_ij(j, i) + sidx(j))
                    end do
                    call s_mpi_allreduce_integer_min(lo_loc, acoustic_supp_lo(j, ai))
                    call s_mpi_allreduce_integer_max(hi_loc, acoustic_supp_hi(j, ai))
                end do
            end do
        end if
        call s_acoustic_src_publish()

#ifdef MFC_DEBUG
        do ai = 1, num_source
            write (*, '(A,I2,A,I8,A)') 'Acoustic source ', ai, ' has ', src_ptr(ai + 1, 0) - src_ptr(ai, 0), &
                   & ' grid points with non-zero source term'
        end do
#endif

    end subroutine s_precalculate_acoustic_spatial_sources

    !> Append the non-zero source points of the installed grid frame as row `row` (0: level 0; b > 0: block b). row < 0 first drops
    !! every block row.
    impure subroutine s_acoustic_src_add_frame(row)

        integer, intent(in) :: row
        integer             :: j, k, l, ai
        real(wp)            :: w, angle, xyz_to_r_ratios(3)
        real(wp), parameter :: threshold = 1.e-10_wp

        if (row < 0) then
            h_n = src_ptr(num_source + 1, 0) - 1
            if (size(src_ptr, 2) > 1) src_ptr(:,1:) = 1
            return
        end if
        do ai = 1, num_source
            src_ptr(ai, row) = h_n + 1
            do l = 0, p
                do k = 0, n
                    do j = 0, m
                        angle = 0._wp; xyz_to_r_ratios = 0._wp
                        call s_source_spatial(j, k, l, loc_acoustic(:,ai), ai, w, angle, xyz_to_r_ratios)
                        if (abs(w) >= threshold) call s_push_point([j, k, l], w, angle, xyz_to_r_ratios)
                    end do
                end do
            end do
        end do
        src_ptr(num_source + 1, row) = h_n + 1

    end subroutine s_acoustic_src_add_frame

    !> Append one source point to the host staging, growing it by doubling.
    impure subroutine s_push_point(ijk, w, angle, r)

        integer, intent(in)                   :: ijk(3)
        real(wp), intent(in)                  :: w, angle, r(3)
        integer, allocatable, dimension(:,:)  :: tij
        real(wp), allocatable, dimension(:)   :: tw, ta
        real(wp), allocatable, dimension(:,:) :: tr

        if (.not. allocated(h_w)) allocate (h_ij(3, 64), h_w(64), h_ang(64), h_r(3, 64))
        if (h_n == size(h_w)) then
            allocate (tij(3, 2*h_n), tw(2*h_n), ta(2*h_n), tr(3, 2*h_n))
            tij(:,1:h_n) = h_ij; tw(1:h_n) = h_w; ta(1:h_n) = h_ang; tr(:,1:h_n) = h_r
            call move_alloc(tij, h_ij); call move_alloc(tw, h_w); call move_alloc(ta, h_ang); call move_alloc(tr, h_r)
        end if
        h_n = h_n + 1
        h_ij(:,h_n) = ijk; h_w(h_n) = w; h_ang(h_n) = angle; h_r(:,h_n) = r

    end subroutine s_push_point

    !> Copy the staged points of every row to the device.
    impure subroutine s_acoustic_src_publish()

        integer :: np

        np = max(h_n, 1)
        if (allocated(src_w)) then
            @:DEALLOCATE(src_ij, src_w, src_ang, src_r)
        end if
        @:ALLOCATE(src_ij(1:3, 1:np), src_w(1:np), src_ang(1:np), src_r(1:3, 1:np))
        src_ij = 0; src_w = 0._wp; src_ang = 0._wp; src_r = 0._wp
        if (h_n > 0) then
            src_ij(:,1:h_n) = h_ij(:,1:h_n); src_w(1:h_n) = h_w(1:h_n); src_ang(1:h_n) = h_ang(1:h_n); src_r(:,1:h_n) = h_r(:,1:h_n)
        end if
        $:GPU_UPDATE(device='[src_ij, src_w, src_ang, src_r]')

    end subroutine s_acoustic_src_publish

    !> Compute the spatial support of the acoustic source
    subroutine s_source_spatial(j, k, l, loc, ai, source, angle, xyz_to_r_ratios)

        integer, intent(in)                :: j, k, l, ai
        real(wp), dimension(3), intent(in) :: loc
        real(wp), intent(out)              :: source, angle, xyz_to_r_ratios(3)
        real(wp)                           :: sig, r(3)

        ! Calculate sig spatial support width

        if (n == 0) then
            sig = dx(j)
        else if (p == 0) then
            sig = maxval((/dx(j), dy(k)/))
        else
            sig = maxval((/dx(j), dy(k), dz(l)/))
        end if
        sig = sig*acoustic_spatial_support_width

        ! Calculate displacement from acoustic source location
        r(1) = x_cc(j) - loc(1)
        if (n /= 0) r(2) = y_cc(k) - loc(2)
        if (p /= 0) r(3) = z_cc(l) - loc(3)

        if (any(support(ai) == (/1, 2, 3, 4/))) then
            call s_source_spatial_planar(ai, sig, r, source)
        else if (any(support(ai) == (/5, 6, 7/))) then
            call s_source_spatial_transducer(ai, sig, r, source, angle, xyz_to_r_ratios)
        else if (any(support(ai) == (/9, 10, 11/))) then
            call s_source_spatial_transducer_array(ai, sig, r, source, angle, xyz_to_r_ratios)
        end if

    end subroutine s_source_spatial

    !> Compute the spatial support for planar acoustic sources in 1D, 2D, and 3D
    subroutine s_source_spatial_planar(ai, sig, r, source)

        integer, intent(in)   :: ai
        real(wp), intent(in)  :: sig, r(3)
        real(wp), intent(out) :: source
        real(wp)              :: dist

        source = 0._wp

        ! Gaussian spatial pulse profile: exp(-0.5 * (d / sigma)^2) / (sqrt(2*pi) * sigma)
        if (support(ai) == 1) then  ! 1D
            source = 1._wp/(sqrt(2._wp*pi)*sig/2._wp)*exp(-0.5_wp*(r(1)/(sig/2._wp))**2._wp)
        else if (support(ai) == 2 .or. support(ai) == 3) then  ! 2D or 3D
            ! If we let unit vector e = (cos(dir), sin(dir)),
            dist = r(1)*cos(dir(ai)) + r(2)*sin(dir(ai))  ! dot(r,e)
            ! |r - dist*e| < length/2
            if ((r(1) - dist*cos(dir(ai)))**2._wp + (r(2) - dist*sin(dir(ai)))**2._wp < 0.25_wp*length(ai)**2._wp) then
                if (support(ai) /= 3 .or. abs(r(3)) < 0.25_wp*height(ai)) then  ! additional height constraint for 3D
                    source = 1._wp/(sqrt(2._wp*pi)*sig/2._wp)*exp(-0.5_wp*(dist/(sig/2._wp))**2._wp)
                end if
            end if
        end if

    end subroutine s_source_spatial_planar

    !> Compute the spatial support for a single transducer in 2D, 2D axisymmetric, and 3D
    subroutine s_source_spatial_transducer(ai, sig, r, source, angle, xyz_to_r_ratios)

        integer, intent(in)   :: ai
        real(wp), intent(in)  :: sig, r(3)
        real(wp), intent(out) :: source, angle, xyz_to_r_ratios(3)
        real(wp)              :: current_angle, angle_half_aperture, dist, norm

        source = 0._wp  ! If not affected by transducer
        angle = 0._wp
        xyz_to_r_ratios = 0._wp

        if (support(ai) == 5 .or. support(ai) == 6) then  ! 2D or 2D axisymmetric
            current_angle = -atan(r(2)/(foc_length(ai) - r(1)))
            angle_half_aperture = asin((aperture(ai)/2._wp)/(foc_length(ai)))

            if (abs(current_angle) < angle_half_aperture .and. r(1) < foc_length(ai)) then
                dist = foc_length(ai) - sqrt(r(2)**2._wp + (foc_length(ai) - r(1))**2._wp)
                source = 1._wp/(sqrt(2._wp*pi)*sig/2._wp)*exp(-0.5_wp*(dist/(sig/2._wp))**2._wp)
                angle = -atan(r(2)/(foc_length(ai) - r(1)))
            end if
        else if (support(ai) == 7) then  ! 3D
            current_angle = -atan(sqrt(r(2)**2 + r(3)**2)/(foc_length(ai) - r(1)))
            angle_half_aperture = asin((aperture(ai)/2._wp)/(foc_length(ai)))

            if (abs(current_angle) < angle_half_aperture .and. r(1) < foc_length(ai)) then
                dist = foc_length(ai) - sqrt(r(2)**2._wp + r(3)**2._wp + (foc_length(ai) - r(1))**2._wp)
                source = 1._wp/(sqrt(2._wp*pi)*sig/2._wp)*exp(-0.5_wp*(dist/(sig/2._wp))**2._wp)

                norm = sqrt(r(2)**2._wp + r(3)**2._wp + (foc_length(ai) - r(1))**2._wp)
                xyz_to_r_ratios(1) = -(r(1) - foc_length(ai))/norm
                xyz_to_r_ratios(2) = -r(2)/norm
                xyz_to_r_ratios(3) = -r(3)/norm
            end if
        end if

    end subroutine s_source_spatial_transducer

    !> Compute the spatial support for multiple transducers in 2D, 2D axisymmetric, and 3D
    subroutine s_source_spatial_transducer_array(ai, sig, r, source, angle, xyz_to_r_ratios)

        integer, intent(in)   :: ai
        real(wp), intent(in)  :: sig, r(3)
        real(wp), intent(out) :: source, angle, xyz_to_r_ratios(3)
        integer               :: elem, elem_min, elem_max
        real(wp)              :: current_angle, angle_half_aperture, angle_per_elem, dist
        real(wp)              :: angle_min, angle_max, norm
        real(wp)              :: poly_side_length, aperture_element_3D, angle_elem
        real(wp)              :: x2, y2, z2, x3, y3, z3, C, f, half_apert, dist_interp_to_elem_center

        if (element_on(ai) == 0) then  ! Full transducer
            elem_min = 1
            elem_max = num_elements(ai)
        else  ! Transducer element specified
            elem_min = element_on(ai)
            elem_max = element_on(ai)
        end if

        source = 0._wp  ! If not affected by any transducer element
        angle = 0._wp
        xyz_to_r_ratios = 0._wp

        if (support(ai) == 9 .or. support(ai) == 10) then  ! 2D or 2D axisymmetric
            current_angle = -atan(r(2)/(foc_length(ai) - r(1)))
            angle_half_aperture = asin((aperture(ai)/2._wp)/(foc_length(ai)))
            angle_per_elem = (2._wp*angle_half_aperture - (num_elements(ai) - 1._wp)*element_spacing_angle(ai))/num_elements(ai)
            dist = foc_length(ai) - sqrt(r(2)**2._wp + (foc_length(ai) - r(1))**2._wp)

            do elem = elem_min, elem_max
                angle_max = angle_half_aperture - (element_spacing_angle(ai) + angle_per_elem)*(elem - 1._wp)
                angle_min = angle_max - angle_per_elem

                if (current_angle > angle_min .and. current_angle < angle_max .and. r(1) < foc_length(ai)) then
                    source = exp(-0.5_wp*(dist/(sig/2._wp))**2._wp)/(sqrt(2._wp*pi)*sig/2._wp)
                    angle = current_angle
                    exit  ! Assume elements don't overlap
                end if
            end do
        else if (support(ai) == 11) then  ! 3D
            poly_side_length = aperture(ai)*sin(pi/num_elements(ai))
            aperture_element_3D = poly_side_length*element_polygon_ratio(ai)
            f = foc_length(ai)
            half_apert = aperture(ai)/2._wp

            do elem = elem_min, elem_max
                angle_elem = 2._wp*pi*real(elem, wp)/real(num_elements(ai), wp) + rotate_angle(ai)

                ! Point 2 is the elem center
                x2 = f - sqrt(f**2 - half_apert**2)
                y2 = half_apert*cos(angle_elem)
                z2 = half_apert*sin(angle_elem)

                ! Construct a plane normal to the line from the focal point to the elem center, Point 3 is the intercept of the
                ! plane and the line from the focal point to the current location
                C = f**2._wp/((r(1) - f)*(x2 - f) + r(2)*y2 + r(3)*z2)  ! Constant for intermediate step
                x3 = C*(r(1) - f) + f
                y3 = C*r(2)
                z3 = C*r(3)

                dist_interp_to_elem_center = sqrt((x2 - x3)**2._wp + (y2 - y3)**2._wp + (z2 - z3)**2._wp)
                if ((dist_interp_to_elem_center < aperture_element_3D/2._wp) .and. (r(1) < f)) then
                    dist = sqrt((x3 - r(1))**2._wp + (y3 - r(2))**2._wp + (z3 - r(3))**2._wp)
                    source = exp(-0.5_wp*(dist/(sig/2._wp))**2._wp)/(sqrt(2._wp*pi)*sig/2._wp)

                    norm = sqrt(r(2)**2._wp + r(3)**2._wp + (f - r(1))**2._wp)
                    xyz_to_r_ratios(1) = -(r(1) - f)/norm
                    xyz_to_r_ratios(2) = -r(2)/norm
                    xyz_to_r_ratios(3) = -r(3)/norm
                end if
            end do
        end if

    end subroutine s_source_spatial_transducer_array

    !> Convert wavelength to frequency
    elemental function f_frequency_local(freq_conv_flag, ai, c)

        $:GPU_ROUTINE(parallelism='[seq]')
        logical, intent(in)  :: freq_conv_flag
        integer, intent(in)  :: ai
        real(wp), intent(in) :: c
        real(wp)             :: f_frequency_local

        if (freq_conv_flag) then
            f_frequency_local = c/wavelength(ai)
        else
            f_frequency_local = frequency(ai)
        end if

    end function f_frequency_local

    !> Convert Gaussian sigma from distance to time
    function f_gauss_sigma_time_local(gauss_conv_flag, ai, c)

        $:GPU_ROUTINE(parallelism='[seq]')
        logical, intent(in)  :: gauss_conv_flag
        integer, intent(in)  :: ai
        real(wp), intent(in) :: c
        real(wp)             :: f_gauss_sigma_time_local

        if (gauss_conv_flag) then
            f_gauss_sigma_time_local = gauss_sigma_dist(ai)/c
        else
            f_gauss_sigma_time_local = gauss_sigma_time(ai)
        end if

    end function f_gauss_sigma_time_local

end module m_acoustic_src
