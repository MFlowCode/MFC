!>
!! @file
!! @brief Contains module m_data_output

#:include 'macros.fpp'
#:include 'case.fpp'

!> @brief Writes solution data, run-time stability diagnostics (ICFL, VCFL, CCFL, Rc), and probe/center-of-mass files
module m_data_output

    use m_derived_types
    use m_global_parameters
    use m_mpi_proxy
    use m_variables_conversion
    use m_compile_specific
    use m_helper
    use m_helper_basic
    use m_sim_helpers
    use m_delay_file_access
    use m_ibm
    use m_boundary_common
    use m_boundary_io, only: s_write_serial_boundary_condition_files
    use m_euler_lagrange
    use m_bubbles_EL, only: q_beta, lag_id, mtn_pos, mtn_posPrev, mtn_vel, intfc_rad, intfc_vel, bub_R0, Rmax_stats, Rmin_stats, &
        & bub_dphidt, gas_p, gas_mv, gas_mg, gas_betaT, gas_betaC, Rmax_glb, Rmin_glb
    use m_particles_EL, only: q_particles, lag_part_id, particle_pos, particle_posPrev, particle_vel, particle_rad, &
        & particle_mass, particle_seed, f_p, fqs_fluct, fluid_vel_at_particle, density_at_particle
    use m_constants, only: model_eqns_5eq, precision_single, ib_state_nfields
    use m_amr_state, only: f_amr_mg_mu_frac_max, s_get_amr_num_cells

    implicit none

    private
    public :: s_initialize_data_output_module, s_open_run_time_information_file, s_open_probe_files, &
        & s_write_run_time_information, s_write_data_files, s_write_serial_data_files, s_write_parallel_data_files, &
        & s_write_ib_data_file, s_write_probe_files, s_write_ib_state_file, s_write_ib_history, s_close_ib_history, &
        & s_close_run_time_information_file, s_close_probe_files, s_finalize_data_output_module, s_initialize_lag_output, &
        & s_write_lag_particle_evol_if_due, s_write_lag_step_output, s_write_lag_save_data, s_create_D_dir

    !> @name ICFL, VCFL, CCFL, TCFL, and Rc stability criteria extrema over all the time-steps
    !> @{
    real(wp)   :: icfl_max         !< ICFL criterion maximum
    real(wp)   :: vcfl_max         !< VCFL criterion maximum
    real(wp)   :: ccfl_max         !< CCFL criterion maximum
    real(wp)   :: tcfl_max         !< TCFL criterion maximum
    real(wp)   :: Rc_min           !< Rc criterion minimum
    integer(8) :: rt_clock0 = 0_8  !< system_clock count when run_time.inf was opened
    integer    :: run_info_unit    !< File unit of run_time.inf
    !> @}

    !> @name Projection (proj_method) extrema over all the time-steps
    !> @{
    real(wp) :: acfl_max       !< Acoustic CFL maximum; ICFL is advective under the projection
    integer  :: pcg_iters_max  !< Most pressure-solve iterations in one time step
    real(wp) :: pcg_res_max    !< Largest final relative pressure-solve residual of any time step
    !> @}

    type(scalar_field), allocatable, dimension(:) :: q_cons_temp_ds

    !> Per-body history files, one fixed-width text record per body per recorded step (s_write_ib_record): reals per record, and the
    !! units held open for the run (-1 until the first write)
    integer, parameter  :: IB_FORCE_NF = 19, IB_HEAT_NF = 5
    integer             :: ib_hist_file = -1                !< D/ib_forces.dat
    integer             :: ib_heat_file = -1                !< D/ib_heat.dat
    integer             :: probe_unit(num_probes_max) = -1  !< File units of the D/probe<i>_prim.dat files
    integer             :: lag_evol_unit = -1               !< Per-rank Lagrangian evolution files
    integer             :: lag_stats_unit = -1              !< Per-rank bubble statistics files
    integer             :: lag_void_unit = -1               !< D/voidfraction.dat
    real(wp), parameter :: void_stat_min = 5.e-11_wp        !< Volume fraction above which a cell counts in the void statistics
    real(wp)            :: next_write_time                  !< Time of the next particle evolution write

contains

    !> Write data files. Dispatch subroutine that replaces procedure pointer.
    impure subroutine s_write_data_files(q_cons_vf, q_T_sf, q_prim_vf, t_step, bc_type, beta)

        type(scalar_field), dimension(sys_size), intent(inout)     :: q_cons_vf
        type(scalar_field), intent(inout)                          :: q_T_sf
        type(scalar_field), dimension(sys_size), intent(inout)     :: q_prim_vf
        integer, intent(in)                                        :: t_step
        type(integer_field), dimension(1:num_dims,1:2), intent(in) :: bc_type
        type(scalar_field), intent(inout), optional                :: beta

        if (.not. parallel_io) then
            call s_write_serial_data_files(q_cons_vf, q_T_sf, q_prim_vf, t_step, bc_type, beta)
        else
            call s_write_parallel_data_files(q_cons_vf, t_step, beta)
        end if

    end subroutine s_write_data_files

    !> Open the run-time information file and write the stability criteria table header
    impure subroutine s_open_run_time_information_file

        character(LEN=name_len), parameter :: file_name = 'run_time.inf'  !< Name of the run-time information file
        character(LEN=path_len + name_len) :: file_path                   !< Relative path to a file in the case directory
        character(LEN=8)                   :: file_date                   !< Creation date of the run-time information file
        integer                            :: i

        call system_clock(rt_clock0)
        file_path = trim(case_dir) // '/' // trim(file_name)

        open (newunit=run_info_unit, FILE=trim(file_path), form='formatted', STATUS='replace')

        write (run_info_unit, '(A)') 'Description: Stability information at ' // 'each time-step of the simulation. This'
        write (run_info_unit, '(13X,A)') 'data is composed of the inviscid ' // 'Courant-Friedrichs-Lewy (ICFL)'
        write (run_info_unit, '(13X,A)') 'number, the viscous CFL (VCFL) number, ' // 'the capillary CFL (CCFL)'
        write (run_info_unit, '(13X,A)') 'number, the thermal diffusion CFL (TCFL) ' // 'number, and the cell Reynolds (Rc)'
        write (run_info_unit, '(13X,A)') 'number. Please note that only'
        write (run_info_unit, '(13X,A)') 'those stability conditions pertinent ' // 'to the physics included in'
        write (run_info_unit, '(13X,A)') 'the current computation are displayed.'
        if (hypoelasticity) then
            write (run_info_unit, '(13X,A)') 'NOTE: the reported ICFL uses the acoustic ' // 'sound speed only; it may'
            write (run_info_unit, '(13X,A)') 'underestimate the elastic characteristic ' // 'speeds.'
        end if
        if (proj_method) then
            write (run_info_unit, '(13X,A)') 'With proj_method the acoustics are implicit: ' // 'AdvCFL uses the flow speed'
            write (run_info_unit, '(13X,A)') 'alone and is the one limited to 1; AcCFL ' // 'adds the sound speed.'
            write (run_info_unit, '(13X,A)') 'PCG its counts the pressure-solve iterations ' // 'of the step that produced'
            write (run_info_unit, '(13X,A)') 'the state on that row, over all its stages, and PCG res its'
            write (run_info_unit, '(13X,A)') 'largest final residual relative to the initial one.'
        end if

        call date_and_time(DATE=file_date)

        write (run_info_unit, '(A)') 'Date: ' // file_date(5:6) // '/' // file_date(7:8) // '/' // file_date(3:4)

        write (run_info_unit, '(A)') ''; write (run_info_unit, '(A)') ''

        ! Columns two blanks apart; reals and AMR cell counts to four significant digits (ES10.3), bubble count exact
        write (run_info_unit, '(A9,3(2X,A10))', advance="no") 'Time-step', 'dt', 'Time', trim(merge('AdvCFL Max', 'ICFL Max  ', &
               & proj_method))
        if (proj_method) write (run_info_unit, '(2X,A10,2X,A7,2X,A10)', advance="no") 'AcCFL Max', 'PCG its', 'PCG res'
        if (surface_tension) write (run_info_unit, '(2X,A10)', advance="no") 'CCFL Max'
        if (heat_conduction) write (run_info_unit, '(2X,A10)', advance="no") 'TCFL Max'
        if (viscous) write (run_info_unit, '(2X,A10,2X,A10)', advance="no") 'VCFL Max', 'Rc Min'
        if (bubbles_lagrange) write (run_info_unit, '(2X,A10)', advance="no") 'N Bubbles'
        if (amr) then
            write (run_info_unit, '(2X,A10)', advance="no") 'N Cells'
            do i = 0, amr_max_level
                write (run_info_unit, '(2X,A8,I2.2)', advance="no") 'Cells L', i
            end do
        end if

        write (run_info_unit, *)  ! new line

    end subroutine s_open_run_time_information_file

    !> Open flow probe data files for writing
    impure subroutine s_open_probe_files

        character(LEN=path_len + 3*name_len) :: file_path  !< Relative path to the probe data file in the case directory
        integer                              :: i          !< Generic loop iterator
        logical                              :: file_exist
        logical                              :: fresh_start

        ! A run continues from a checkpoint when t_step_start > 0, or under cfl_dt when n_start > 0 (t_step_start stays
        ! at its default there); pick the criterion by mode -- OR-ing them made every cfl_dt run look fresh.

        fresh_start = merge(n_start == 0, t_step_start == 0, cfl_dt)

        do i = 1, num_probes
            write (file_path, '(A,I0,A)') '/D/probe', i, '_prim.dat'
            file_path = trim(case_dir) // trim(file_path)

            inquire (file=trim(file_path), exist=file_exist)

            ! Append only when continuing a run. A fresh start that appends splices the previous run's rows
            ! onto this one's, and nothing in the file marks the join: the time column simply resets partway
            ! down, and the two runs need not even share a grid. Readers see one monotonic series and are
            ! silently wrong.
            if (file_exist .and. .not. fresh_start) then
                open (newunit=probe_unit(i), FILE=trim(file_path), form='formatted', STATUS='old', POSITION='append')
            else
                open (newunit=probe_unit(i), FILE=trim(file_path), form='formatted', STATUS='replace')
            end if
        end do

    end subroutine s_open_probe_files

    !> Write stability criteria extrema to the run-time information file at the given time step
    impure subroutine s_write_run_time_information(q_prim_vf, t_step)

        type(scalar_field), dimension(sys_size), intent(in) :: q_prim_vf
        integer, intent(in)                                 :: t_step
        real(wp)                                            :: rho  !< Cell-avg. density

        #:if not MFC_CASE_OPTIMIZATION and FIXED_BOUNDS
            real(wp), dimension(amd_num_fluids_max) :: alpha, alpha_rho  !< Cell-avg. volume fraction, partial density
            real(wp), dimension(num_dims_max)       :: vel               !< Cell-avg. velocity
        #:else
            real(wp), dimension(num_fluids) :: alpha, alpha_rho  !< Cell-avg. volume fraction, partial density
            real(wp), dimension(num_vels)   :: vel               !< Cell-avg. velocity
        #:endif
        real(wp)               :: vel_sum  !< Cell-avg. velocity sum
        real(wp)               :: pres  !< Cell-avg. pressure
        real(wp)               :: gamma  !< Cell-avg. sp. heat ratio
        real(wp)               :: pi_inf  !< Cell-avg. liquid stiffness function
        real(wp)               :: qv  !< Cell-avg. internal energy reference value
        real(wp)               :: c  !< Cell-avg. sound speed
        real(wp), dimension(2) :: Re  !< Cell-avg. Reynolds numbers
        real(wp)               :: Dth  !< Cell thermal diffusivity
        integer                :: j, k, l
        real(wp)               :: icfl_max_loc, icfl_max_glb  !< ICFL stability extrema on local and global grids
        real(wp)               :: vcfl_max_loc, vcfl_max_glb  !< VCFL stability extrema on local and global grids
        real(wp)               :: ccfl_max_loc, ccfl_max_glb  !< CCFL stability extrema on local and global grids
        real(wp)               :: tcfl_max_loc, tcfl_max_glb  !< TCFL stability extrema on local and global grids
        real(wp)               :: Rc_min_loc, Rc_min_glb  !< Rc stability extrema on local and global grids
        real(wp)               :: icfl, vcfl, ccfl, tcfl, Rc
        real(wp)               :: acfl_max_loc, acfl_max_glb  !< Acoustic CFL extrema under proj_method, whose ICFL is advective
        real(wp)               :: pw1, pw2, pw3  !< amr_cfl_pow (scalars for the kernel)
        logical                :: amr_on  !< host copy of amr for the kernel
        real(wp)               :: mu_frac, mu_frac_max_loc, mu_frac_max_glb  !< Compression as a fraction of the EOS limit
        integer                :: fl  !< Fluid loop iterator
        logical                :: include_cell  !< Cell is fluid, not ghost/inside an IB
        real(wp), dimension(4) :: stab_max_loc, stab_max_glb  !< Max-reduced criteria (ICFL, VCFL, CCFL, TCFL), packed
        real(wp), dimension(1) :: stab_min_loc, stab_min_glb  !< Min-reduced criteria (Rc), packed
        integer(8)             :: n_cells(0:amr_max_level)  !< AMR cells advanced per level

        icfl_max_loc = 0._wp
        vcfl_max_loc = 0._wp
        ccfl_max_loc = 0._wp
        tcfl_max_loc = 0._wp
        Rc_min_loc = huge(1.0_wp)
        mu_frac_max_loc = 0._wp
        acfl_max_loc = 0._wp
        pw1 = amr_cfl_pow(1); pw2 = amr_cfl_pow(2); pw3 = amr_cfl_pow(3); amr_on = amr
        ! Computing Stability Criteria at Current Time-step
        $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, vel, alpha, alpha_rho, Re, Dth, rho, vel_sum, pres, gamma, pi_inf, c, &
                            & qv, icfl, vcfl, Rc, ccfl, tcfl, fl, mu_frac, include_cell]', reduction='[[icfl_max_loc, &
                            & vcfl_max_loc, ccfl_max_loc, tcfl_max_loc, mu_frac_max_loc, acfl_max_loc], [Rc_min_loc]]', &
                            & reductionOp='[max, min]', firstprivate='[pw1, pw2, pw3, amr_on]')
        do l = 0, p
            do k = 0, n
                do j = 0, m
                    ! exclude cells inside of immersed boundaries
                    include_cell = .true.
                    if (ib) include_cell = (ib_markers%sf(j, k, l) == 0)
                    if (include_cell) then
                        call s_compute_cell_state(q_prim_vf, pres, rho, gamma, pi_inf, Re, alpha, alpha_rho, vel, vel_sum, qv, j, &
                                                  & k, l)
                        call s_compute_cell_diffusivity(alpha, alpha_rho, Dth)

                        call s_compute_speed_of_sound(pres, rho, gamma, pi_inf, alpha, c, alpha_rho)

                        ! How close each Mie-Gruneisen phase is to the compression its Hugoniot fit can represent.
                        ! Past 1 there is no shock state to find and the reference curve is fiction, so it is reduced
                        ! out of the kernel and turned into an abort on the host -- s_mpi_abort cannot be called here.
                        if (nvhpc_omp_state_dependent_eos) then
                            $:GPU_LOOP(parallelism='[seq]')
                            do fl = 1, num_fluids
                                if (eoss(fl) == eos_mie_gruneisen) then
                                    mu_frac = (alpha_rho(fl)/max(alpha(fl), &
                                               & sgm_eps)/eos_coeffs(fl)%rho0 - 1._wp)/eos_coeffs(fl)%mu_max
                                    mu_frac_max_loc = max(mu_frac_max_loc, mu_frac)
                                end if
                            end do
                        end if

                        if (any_non_newtonian) then
                            Re(1) = 0._wp
                            do fl = 1, num_fluids
                                if (is_non_newtonian(fl)) then
                                    Re(1) = Re(1) + alpha(fl)*hb_mu_max(fl)
                                else
                                    Re(1) = Re(1) + alpha(fl)*fluid_inv_re(fl)
                                end if
                            end do
                            Re(1) = 1._wp/max(Re(1), sgm_eps)
                        end if

                        call s_compute_stability_from_dt(vel, c, rho, Re, alpha, alpha_rho, Dth, j, k, l, icfl, vcfl, Rc, ccfl, &
                                                         & tcfl)

                        ! Acoustics are implicit under the projection: report their CFL, then make ICFL advective (Cartesian only)
                        if (proj_method) then
                            acfl_max_loc = max(acfl_max_loc, icfl)
                            icfl = dt*abs(vel(1))/dx(j)
                            if (n > 0) icfl = max(icfl, dt*abs(vel(2))/dy(k))
                            #:if not MFC_CASE_OPTIMIZATION or num_dims > 2
                                if (p > 0) icfl = max(icfl, dt*abs(vel(3))/dz(l))
                            #:endif
                        end if
                        if (amr_on) then
                            call s_amr_scale_stability(amr_cfl_rf(j, k, l), pw1, pw2, pw3, icfl, vcfl, Rc, ccfl, tcfl)
                            ! 3D cylindrical: the fine rings' own azimuthal widths (s_compute_dt)
                            if (grid_geometry == 3 .and. amr_cfl_rf(j, k, l) > 1._wp) icfl = dt*amr_cfl_rf(j, k, &
                                & l)**(pw1 - 1._wp)/f_amr_cyl3_fine_tlim(vel, c, j, k, l, amr_cfl_rf(j, k, l))
                        end if

                        icfl_max_loc = max(icfl_max_loc, icfl)
                        vcfl_max_loc = max(vcfl_max_loc, merge(vcfl, 0.0_wp, viscous))
                        ccfl_max_loc = max(ccfl_max_loc, merge(ccfl, 0.0_wp, surface_tension))
                        tcfl_max_loc = max(tcfl_max_loc, merge(tcfl, 0.0_wp, heat_conduction))
                        Rc_min_loc = min(Rc_min_loc, merge(Rc, huge(1.0_wp), viscous))
                    end if
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()
        ! end: Computing Stability Criteria at Current Time-step

        if (num_procs > 1) then
            stab_max_loc = (/icfl_max_loc, vcfl_max_loc, ccfl_max_loc, tcfl_max_loc/)
            stab_min_loc = (/Rc_min_loc/)
            call s_mpi_reduce_stability_criteria_extrema(stab_max_loc, stab_min_loc, n_el_bubs_loc, stab_max_glb, stab_min_glb, &
                & n_el_bubs_glb)
            icfl_max_glb = stab_max_glb(1)
            vcfl_max_glb = stab_max_glb(2)
            ccfl_max_glb = stab_max_glb(3)
            tcfl_max_glb = stab_max_glb(4)
            Rc_min_glb = stab_min_glb(1)
        else
            icfl_max_glb = icfl_max_loc
            if (viscous) vcfl_max_glb = vcfl_max_loc
            if (viscous) Rc_min_glb = Rc_min_loc
            if (surface_tension) ccfl_max_glb = ccfl_max_loc
            if (heat_conduction) tcfl_max_glb = tcfl_max_loc
            if (bubbles_lagrange) n_el_bubs_glb = n_el_bubs_loc
        end if

        if (amr .and. any_state_dependent_eos) mu_frac_max_loc = max(mu_frac_max_loc, f_amr_mg_mu_frac_max())
        mu_frac_max_glb = mu_frac_max_loc
        if (num_procs > 1) call s_mpi_allreduce_max(mu_frac_max_loc, mu_frac_max_glb)
        acfl_max_glb = acfl_max_loc
        if (proj_method .and. num_procs > 1) call s_mpi_allreduce_max(acfl_max_loc, acfl_max_glb)

        if (icfl_max_glb > icfl_max) icfl_max = icfl_max_glb
        acfl_max = max(acfl_max, acfl_max_glb)
        pcg_iters_max = max(pcg_iters_max, proj_pcg_iters)
        pcg_res_max = max(pcg_res_max, proj_pcg_res)

        if (surface_tension) then
            if (ccfl_max_glb > ccfl_max) ccfl_max = ccfl_max_glb
        end if

        if (heat_conduction) then
            if (tcfl_max_glb > tcfl_max) tcfl_max = tcfl_max_glb
        end if

        if (viscous) then
            if (vcfl_max_glb > vcfl_max) vcfl_max = vcfl_max_glb
            if (Rc_min_glb < Rc_min) Rc_min = Rc_min_glb
        end if

        ! Any rank whose own local extremum violates the limit is, by construction of the
        ! max-reduction above, a rank that actually contains the offending cell(s).
        if ((.not. f_approx_equal(icfl_max_loc, icfl_max_loc)) .or. icfl_max_loc > 1._wp) then
            call s_report_icfl_violation(q_prim_vf)
        end if
        call s_mpi_barrier()  ! ensure diagnostic output above is flushed before any rank aborts below

        if (proc_rank == 0) then
            write (run_info_unit, '(I9,3(2X,ES10.3))', advance="no") t_step, dt, mytime, icfl_max_glb
            if (proj_method) write (run_info_unit, '(2X,ES10.3,2X,I7,2X,ES10.3)', advance="no") acfl_max_glb, proj_pcg_iters, &
                & proj_pcg_res
            if (surface_tension) write (run_info_unit, '(2X,ES10.3)', advance="no") ccfl_max_glb
            if (heat_conduction) write (run_info_unit, '(2X,ES10.3)', advance="no") tcfl_max_glb
            if (viscous) write (run_info_unit, '(2X,ES10.3,2X,ES10.3)', advance="no") vcfl_max_glb, Rc_min_glb
            if (bubbles_lagrange) write (run_info_unit, '(2X,I10)', advance="no") n_el_bubs_glb
            if (amr) then
                call s_get_amr_num_cells(n_cells)
                write (run_info_unit, '(*(2X,ES10.3))', advance="no") real(sum(n_cells), wp), real(n_cells, wp)
            end if

            write (run_info_unit, *)  ! new line

            if (mu_frac_max_glb > 1._wp) then
                print *, 'compression as a fraction of the Hugoniot fit limit', mu_frac_max_glb
                call s_mpi_abort('A Mie-Gruneisen phase is compressed past what its Hugoniot fit represents. Exiting.')
            end if

            if (.not. f_approx_equal(icfl_max_glb, icfl_max_glb)) then
                call s_mpi_abort('ICFL is NaN. Exiting.')
            else if (icfl_max_glb > 1._wp) then
                print *, 'icfl', icfl_max_glb
                call s_mpi_abort('ICFL is greater than 1.0. Exiting.')
            end if

            if (viscous) then
                if (.not. f_approx_equal(vcfl_max_glb, vcfl_max_glb)) then
                    call s_mpi_abort('VCFL is NaN. Exiting.')
                else if (vcfl_max_glb > 1._wp) then
                    print *, 'vcfl', vcfl_max_glb
                    call s_mpi_abort('VCFL is greater than 1.0. Exiting.')
                end if
            end if

            if (bubbles_lagrange) then
                if (n_el_bubs_glb == 0) then
                    call s_mpi_abort('No Lagrangian bubbles remain in the domain. Exiting.')
                end if
            end if
        end if

        call s_mpi_barrier()

    end subroutine s_write_run_time_information

    !> Locate the grid cell responsible for an ICFL violation on this rank and report its state plus the nearest immersed-boundary
    !! particles, to aid debugging stability failures in particle-laden high-Mach cases.
    impure subroutine s_report_icfl_violation(q_prim_vf)

        type(scalar_field), dimension(sys_size), intent(in) :: q_prim_vf
        real(wp), dimension(num_fluids)                     :: alpha, alpha_rho
        real(wp), dimension(num_vels)                       :: vel, vel_hit
        real(wp), dimension(2)                              :: Re
        real(wp)                                            :: rho, vel_sum, pres, gamma, pi_inf, qv, c
        real(wp)                                            :: rho_hit, pres_hit, c_hit
        real(wp)                                            :: icfl, vcfl, Rc, ccfl, tcfl, icfl_hit
        integer                                             :: i, j, k, l, fl, j_hit, k_hit, l_hit
        real(wp)                                            :: x_hit, y_hit, z_hit, dist
        logical                                             :: nan_hit
        integer                                             :: near1_id, near2_id
        real(wp)                                            :: near1_dist, near2_dist

        do i = 1, sys_size
            $:GPU_UPDATE(host='[q_prim_vf(i)%sf(:, :, :)]')
        end do
        if (ib) then
            $:GPU_UPDATE(host='[ib_markers%sf]')
        end if

        icfl_hit = -huge(1._wp)
        nan_hit = .false.
        j_hit = 0; k_hit = 0; l_hit = 0

        scan: do l = 0, p
            do k = 0, n
                do j = 0, m
                    if (ib) then
                        if (ib_markers%sf(j, k, l) /= 0) cycle
                    end if

                    call s_compute_cell_state(q_prim_vf, pres, rho, gamma, pi_inf, Re, alpha, alpha_rho, vel, vel_sum, qv, j, k, l)
                    call s_compute_speed_of_sound(pres, rho, gamma, pi_inf, alpha, c, alpha_rho)
                    if (proj_method) c = 0._wp

                    if (any_non_newtonian) then
                        Re(1) = 0._wp
                        do fl = 1, num_fluids
                            if (is_non_newtonian(fl)) then
                                Re(1) = Re(1) + alpha(fl)*hb_mu_max(fl)
                            else
                                Re(1) = Re(1) + alpha(fl)*fluid_inv_re(fl)
                            end if
                        end do
                        Re(1) = 1._wp/max(Re(1), sgm_eps)
                    end if

                    call s_compute_stability_from_dt(vel, c, rho, Re, alpha, alpha_rho, 0._wp, j, k, l, icfl, vcfl, Rc, ccfl, tcfl)
                    if (amr) then
                        call s_amr_scale_stability(amr_cfl_rf(j, k, l), amr_cfl_pow(1), amr_cfl_pow(2), amr_cfl_pow(3), icfl, &
                                                   & vcfl, Rc, ccfl, tcfl)
                        if (grid_geometry == 3 .and. amr_cfl_rf(j, k, l) > 1._wp) icfl = dt*amr_cfl_rf(j, k, &
                            & l)**(amr_cfl_pow(1) - 1._wp)/f_amr_cyl3_fine_tlim(vel, c, j, k, l, amr_cfl_rf(j, k, l))
                    end if

                    if (.not. f_approx_equal(icfl, icfl)) then
                        nan_hit = .true.
                        j_hit = j; k_hit = k; l_hit = l
                        rho_hit = rho; pres_hit = pres; c_hit = c; vel_hit = vel
                        exit scan
                    else if (icfl > icfl_hit) then
                        icfl_hit = icfl
                        j_hit = j; k_hit = k; l_hit = l
                        rho_hit = rho; pres_hit = pres; c_hit = c; vel_hit = vel
                    end if
                end do
            end do
        end do scan

        x_hit = x_cc(j_hit)
        y_hit = 0._wp; if (n > 0) y_hit = y_cc(k_hit)
        z_hit = 0._wp; if (p > 0) z_hit = z_cc(l_hit)

        print '(A,I0,A,I0,A,I0,A,I0,A)', 'ICFL violation on rank ', proc_rank, ': cell (j,k,l) = (', j_hit, ',', k_hit, ',', &
            & l_hit, ')'
        if (nan_hit) then
            print '(A)', '  icfl         = NaN'
        else
            print '(A,ES16.6)', '  icfl         = ', icfl_hit
        end if
        print '(A,3(ES16.6,1X))', '  position     = ', x_hit, y_hit, z_hit
        print '(A,ES16.6,A,ES16.6,A,ES16.6)', '  rho, pres, c = ', rho_hit, ', ', pres_hit, ', ', c_hit
        print '(A,3(ES16.6,1X))', '  velocity     = ', vel_hit
        if (ib) print '(A,I0)', '  ib_markers   = ', ib_markers%sf(j_hit, k_hit, l_hit)

        if (ib .and. num_ibs > 0) then
            near1_id = 0; near1_dist = huge(1._wp)
            near2_id = 0; near2_dist = huge(1._wp)
            do i = 1, num_ibs
                dist = sqrt((x_hit - patch_ib(i)%x_centroid)**2 + (y_hit - patch_ib(i)%y_centroid)**2 + (z_hit &
                            & - patch_ib(i)%z_centroid)**2)
                if (dist < near1_dist) then
                    near2_dist = near1_dist; near2_id = near1_id
                    near1_dist = dist; near1_id = i
                else if (dist < near2_dist) then
                    near2_dist = dist; near2_id = i
                end if
            end do
            if (near1_id > 0) then
                print '(A,I0,A,ES16.6,A,ES16.6,A,3(ES16.6,1X))', '  nearest particle    id=', near1_id, ' dist=', near1_dist, &
                    & ' gap=', near1_dist - patch_ib(near1_id)%radius, ' vel=', patch_ib(near1_id)%vel
                print '(A,3(ES16.6,1X))', '    centroid    = ', patch_ib(near1_id)%x_centroid, patch_ib(near1_id)%y_centroid, &
                    & patch_ib(near1_id)%z_centroid
                print '(A,3(ES16.6,1X))', '    angular_vel = ', patch_ib(near1_id)%angular_vel
                print '(A,3(ES16.6,1X))', '    force       = ', patch_ib(near1_id)%force
                print '(A,3(ES16.6,1X))', '    torque      = ', patch_ib(near1_id)%torque
                print '(A,I0,A,ES16.6,A,ES16.6)', '    moving_ibm  = ', patch_ib(near1_id)%moving_ibm, ' mass=', &
                    & patch_ib(near1_id)%mass, ' moment=', patch_ib(near1_id)%moment
            end if
            if (near2_id > 0) then
                print '(A,I0,A,ES16.6,A,ES16.6,A,3(ES16.6,1X))', '  2nd nearest particle id=', near2_id, ' dist=', near2_dist, &
                    & ' gap=', near2_dist - patch_ib(near2_id)%radius, ' vel=', patch_ib(near2_id)%vel
                print '(A,3(ES16.6,1X))', '    centroid    = ', patch_ib(near2_id)%x_centroid, patch_ib(near2_id)%y_centroid, &
                    & patch_ib(near2_id)%z_centroid
                print '(A,3(ES16.6,1X))', '    angular_vel = ', patch_ib(near2_id)%angular_vel
                print '(A,3(ES16.6,1X))', '    force       = ', patch_ib(near2_id)%force
            end if
        end if

        ! Dump a small x-neighborhood around the violating cell (reaching into the ghost/halo region on either side) to
        ! distinguish a sharp discontinuity at a processor boundary - the signature of stale or corrupted halo/IB state -
        ! from a smoothly diverging field, which indicates a genuine physical/numerical instability.
        print '(A)', '  x-neighborhood (dj, rho, pres, vel) around violating cell:'
        do j = max(-buff_size, j_hit - 3), min(m + buff_size, j_hit + 3)
            call s_compute_cell_state(q_prim_vf, pres, rho, gamma, pi_inf, Re, alpha, alpha_rho, vel, vel_sum, qv, j, k_hit, l_hit)
            print '(A,I0,A,ES16.6,A,ES16.6,A,3(ES16.6,1X))', '    dj=', j - j_hit, ' rho=', rho, ' pres=', pres, ' vel=', vel
        end do

        call flush (6)

    end subroutine s_report_icfl_violation

    !> Write grid and conservative variable data files in serial format
    impure subroutine s_write_serial_data_files(q_cons_vf, q_T_sf, q_prim_vf, t_step, bc_type, beta)

        type(scalar_field), dimension(sys_size), intent(inout) :: q_cons_vf
        type(scalar_field), intent(inout) :: q_T_sf
        type(scalar_field), dimension(sys_size), intent(inout) :: q_prim_vf
        integer, intent(in) :: t_step
        type(scalar_field), intent(inout), optional :: beta
        type(integer_field), dimension(1:num_dims,1:2), intent(in) :: bc_type
        character(LEN=path_len + 2*name_len) :: t_step_dir  !< Relative path to the current time-step directory
        character(LEN=path_len + 3*name_len) :: file_path   !< Relative path to the grid and conservative variables data files
        logical :: file_exist                               !< Logical used to check existence of current time-step directory
        character(LEN=15) :: FMT
        integer :: i, j, k, l, r

        write (t_step_dir, '(A,I0,A,I0)') trim(case_dir) // '/p_all'
        write (t_step_dir, '(a,i0,a,i0)') trim(case_dir) // '/p_all/p', proc_rank, '/', t_step

        file_path = trim(t_step_dir) // '/.'
        call my_inquire(file_path, file_exist)
        if (file_exist) call s_delete_directory(trim(t_step_dir))
        call s_create_directory(trim(t_step_dir))
        ! Serial readers (post_process, restart) need bc_type.dat and bc_buffers.dat in every step directory, not just step 0.
        if (bc_io) call s_write_serial_boundary_condition_files(bc_type, t_step_dir)

        file_path = trim(t_step_dir) // '/x_cb.dat'

        open (2, FILE=trim(file_path), form='unformatted', STATUS='new')
        write (2) x_cb(-1:m); close (2)

        if (n > 0) then
            file_path = trim(t_step_dir) // '/y_cb.dat'

            open (2, FILE=trim(file_path), form='unformatted', STATUS='new')
            write (2) y_cb(-1:n); close (2)

            if (p > 0) then
                file_path = trim(t_step_dir) // '/z_cb.dat'

                open (2, FILE=trim(file_path), form='unformatted', STATUS='new')
                write (2) z_cb(-1:p); close (2)
            end if
        end if

        do i = 1, sys_size
            write (file_path, '(A,I0,A)') trim(t_step_dir) // '/q_cons_vf', i, '.dat'

            open (2, FILE=trim(file_path), form='unformatted', STATUS='new')

            write (2) q_cons_vf(i)%sf(0:m,0:n,0:p); close (2)
        end do

        ! Lagrangian beta (void fraction) written as q_cons_vf(sys_size+1) to match the parallel I/O path and allow post_process to
        ! read it.
        if (euler_lagrange) then
            write (file_path, '(A,I0,A)') trim(t_step_dir) // '/q_cons_vf', sys_size + 1, '.dat'

            open (2, FILE=trim(file_path), form='unformatted', STATUS='new')

            write (2) beta%sf(0:m,0:n,0:p); close (2)
        end if

        if (qbmm .and. .not. polytropic) then
            do i = 1, nb
                do r = 1, nnode
                    write (file_path, '(A,I0,A)') trim(t_step_dir) // '/pb', sys_size + (i - 1)*nnode + r, '.dat'

                    open (2, FILE=trim(file_path), form='unformatted', STATUS='new')

                    write (2) pb_ts(1)%sf(0:m,0:n,0:p,r, i); close (2)
                end do
            end do

            do i = 1, nb
                do r = 1, nnode
                    write (file_path, '(A,I0,A)') trim(t_step_dir) // '/mv', sys_size + (i - 1)*nnode + r, '.dat'

                    open (2, FILE=trim(file_path), form='unformatted', STATUS='new')

                    write (2) mv_ts(1)%sf(0:m,0:n,0:p,r, i); close (2)
                end do
            end do
        end if

        ! Writing the IB markers
        if (ib) then
            call s_write_serial_ib_data(t_step)
        end if

        if (precision == precision_single) then
            FMT = "(2F30.3)"
        else
            FMT = "(2F40.14)"
        end if

        write (t_step_dir, '(A,I0,A,I0)') trim(case_dir) // '/D'
        file_path = trim(t_step_dir) // '/.'

        inquire (FILE=trim(file_path), EXIST=file_exist)

        if (.not. file_exist) call s_create_directory(trim(t_step_dir))

        if ((prim_vars_wrt .or. (n == 0 .and. p == 0)) .and. (.not. igr)) then
            call s_convert_conservative_to_primitive_variables(q_cons_vf, q_T_sf, q_prim_vf, idwint)
            do i = 1, sys_size
                $:GPU_UPDATE(host='[q_prim_vf(i)%sf(:, :, :)]')
            end do
            ! q_prim_vf(eqn_idx%bub%beg) stores the value of nb needed in riemann solvers, so replace with true primitive value
            ! (=1._wp)
            if (qbmm) then
                q_prim_vf(eqn_idx%bub%beg)%sf = 1._wp
            end if
        end if

        if (n == 0 .and. p == 0) then
            if (model_eqns == model_eqns_5eq .and. (.not. igr)) then
                do i = 1, sys_size
                    write (file_path, '(A,I0,A,I2.2,A,I6.6,A)') trim(t_step_dir) // '/prim.', i, '.', proc_rank, '.', t_step, '.dat'

                    open (2, FILE=trim(file_path))
                    do j = 0, m
                        ! todo: revisit change here
                        if (((i >= eqn_idx%adv%beg) .and. (i <= eqn_idx%adv%end))) then
                            write (2, FMT) x_cb(j), q_cons_vf(i)%sf(j, 0, 0)
                        else
                            write (2, FMT) x_cb(j), q_prim_vf(i)%sf(j, 0, 0)
                        end if
                    end do
                    close (2)
                end do
            end if

            do i = 1, sys_size
                write (file_path, '(A,I0,A,I2.2,A,I6.6,A)') trim(t_step_dir) // '/cons.', i, '.', proc_rank, '.', t_step, '.dat'

                open (2, FILE=trim(file_path))
                do j = 0, m
                    write (2, FMT) x_cb(j), q_cons_vf(i)%sf(j, 0, 0)
                end do
                close (2)
            end do

            if (qbmm .and. .not. polytropic) then
                do i = 1, nb
                    do r = 1, nnode
                        write (file_path, '(A,I0,A,I0,A,I2.2,A,I6.6,A)') trim(t_step_dir) // '/pres.', i, '.', r, '.', proc_rank, &
                               & '.', t_step, '.dat'

                        open (2, FILE=trim(file_path))
                        do j = 0, m
                            write (2, FMT) x_cb(j), pb_ts(1)%sf(j, 0, 0, r, i)
                        end do
                        close (2)
                    end do
                end do
                do i = 1, nb
                    do r = 1, nnode
                        write (file_path, '(A,I0,A,I0,A,I2.2,A,I6.6,A)') trim(t_step_dir) // '/mv.', i, '.', r, '.', proc_rank, &
                               & '.', t_step, '.dat'

                        open (2, FILE=trim(file_path))
                        do j = 0, m
                            write (2, FMT) x_cb(j), mv_ts(1)%sf(j, 0, 0, r, i)
                        end do
                        close (2)
                    end do
                end do
            end if
        end if

        if (precision == precision_single) then
            FMT = "(3F30.7)"
        else
            FMT = "(3F40.14)"
        end if

        if ((n > 0) .and. (p == 0)) then
            do i = 1, sys_size
                write (file_path, '(A,I0,A,I2.2,A,I6.6,A)') trim(t_step_dir) // '/cons.', i, '.', proc_rank, '.', t_step, '.dat'
                open (2, FILE=trim(file_path))
                do j = 0, m
                    do k = 0, n
                        write (2, FMT) x_cb(j), y_cb(k), q_cons_vf(i)%sf(j, k, 0)
                    end do
                    write (2, *)
                end do
                close (2)
            end do

            if (present(beta)) then
                write (file_path, '(A,I0,A,I2.2,A,I6.6,A)') trim(t_step_dir) // '/beta.', i, '.', proc_rank, '.', t_step, '.dat'
                open (2, FILE=trim(file_path))
                do j = 0, m
                    do k = 0, n
                        write (2, FMT) x_cb(j), y_cb(k), beta%sf(j, k, 0)
                    end do
                    write (2, *)
                end do
                close (2)
            end if

            if (qbmm .and. .not. polytropic) then
                do i = 1, nb
                    do r = 1, nnode
                        write (file_path, '(A,I0,A,I0,A,I2.2,A,I6.6,A)') trim(t_step_dir) // '/pres.', i, '.', r, '.', proc_rank, &
                               & '.', t_step, '.dat'

                        open (2, FILE=trim(file_path))
                        do j = 0, m
                            do k = 0, n
                                write (2, FMT) x_cb(j), y_cb(k), pb_ts(1)%sf(j, k, 0, r, i)
                            end do
                        end do
                        close (2)
                    end do
                end do
                do i = 1, nb
                    do r = 1, nnode
                        write (file_path, '(A,I0,A,I0,A,I2.2,A,I6.6,A)') trim(t_step_dir) // '/mv.', i, '.', r, '.', proc_rank, &
                               & '.', t_step, '.dat'

                        open (2, FILE=trim(file_path))
                        do j = 0, m
                            do k = 0, n
                                write (2, FMT) x_cb(j), y_cb(k), mv_ts(1)%sf(j, k, 0, r, i)
                            end do
                        end do
                        close (2)
                    end do
                end do
            end if

            if (prim_vars_wrt .and. (.not. igr)) then
                do i = 1, sys_size
                    write (file_path, '(A,I0,A,I2.2,A,I6.6,A)') trim(t_step_dir) // '/prim.', i, '.', proc_rank, '.', t_step, '.dat'

                    open (2, FILE=trim(file_path))

                    do j = 0, m
                        do k = 0, n
                            if (((i >= eqn_idx%cont%beg) .and. (i <= eqn_idx%cont%end)) .or. ((i >= eqn_idx%adv%beg) &
                                & .and. (i <= eqn_idx%adv%end))) then
                                write (2, FMT) x_cb(j), y_cb(k), q_cons_vf(i)%sf(j, k, 0)
                            else
                                write (2, FMT) x_cb(j), y_cb(k), q_prim_vf(i)%sf(j, k, 0)
                            end if
                        end do
                        write (2, *)
                    end do
                    close (2)
                end do
            end if
        end if

        if (precision == precision_single) then
            FMT = "(4F30.7)"
        else
            FMT = "(4F40.14)"
        end if

        if (p > 0) then
            do i = 1, sys_size
                write (file_path, '(A,I0,A,I2.2,A,I6.6,A)') trim(t_step_dir) // '/cons.', i, '.', proc_rank, '.', t_step, '.dat'
                open (2, FILE=trim(file_path))
                do j = 0, m
                    do k = 0, n
                        do l = 0, p
                            write (2, FMT) x_cb(j), y_cb(k), z_cb(l), q_cons_vf(i)%sf(j, k, l)
                        end do
                        write (2, *)
                    end do
                    write (2, *)
                end do
                close (2)
            end do

            if (present(beta)) then
                write (file_path, '(A,I0,A,I2.2,A,I6.6,A)') trim(t_step_dir) // '/beta.', i, '.', proc_rank, '.', t_step, '.dat'
                open (2, FILE=trim(file_path))
                do j = 0, m
                    do k = 0, n
                        do l = 0, p
                            write (2, FMT) x_cb(j), y_cb(k), z_cb(l), beta%sf(j, k, l)
                        end do
                        write (2, *)
                    end do
                    write (2, *)
                end do
                close (2)
            end if

            if (qbmm .and. .not. polytropic) then
                do i = 1, nb
                    do r = 1, nnode
                        write (file_path, '(A,I0,A,I0,A,I2.2,A,I6.6,A)') trim(t_step_dir) // '/pres.', i, '.', r, '.', proc_rank, &
                               & '.', t_step, '.dat'

                        open (2, FILE=trim(file_path))
                        do j = 0, m
                            do k = 0, n
                                do l = 0, p
                                    write (2, FMT) x_cb(j), y_cb(k), z_cb(l), pb_ts(1)%sf(j, k, l, r, i)
                                end do
                            end do
                        end do
                        close (2)
                    end do
                end do
                do i = 1, nb
                    do r = 1, nnode
                        write (file_path, '(A,I0,A,I0,A,I2.2,A,I6.6,A)') trim(t_step_dir) // '/mv.', i, '.', r, '.', proc_rank, &
                               & '.', t_step, '.dat'

                        open (2, FILE=trim(file_path))
                        do j = 0, m
                            do k = 0, n
                                do l = 0, p
                                    write (2, FMT) x_cb(j), y_cb(k), z_cb(l), mv_ts(1)%sf(j, k, l, r, i)
                                end do
                            end do
                        end do
                        close (2)
                    end do
                end do
            end if

            if (prim_vars_wrt .and. (.not. igr)) then
                do i = 1, sys_size
                    write (file_path, '(A,I0,A,I2.2,A,I6.6,A)') trim(t_step_dir) // '/prim.', i, '.', proc_rank, '.', t_step, '.dat'

                    open (2, FILE=trim(file_path))

                    do j = 0, m
                        do k = 0, n
                            do l = 0, p
                                if (((i >= eqn_idx%cont%beg) .and. (i <= eqn_idx%cont%end)) .or. ((i >= eqn_idx%adv%beg) &
                                    & .and. (i <= eqn_idx%adv%end)) .or. ((i >= eqn_idx%species%beg) &
                                    & .and. (i <= eqn_idx%species%end))) then
                                    write (2, FMT) x_cb(j), y_cb(k), z_cb(l), q_cons_vf(i)%sf(j, k, l)
                                else
                                    write (2, FMT) x_cb(j), y_cb(k), z_cb(l), q_prim_vf(i)%sf(j, k, l)
                                end if
                            end do
                            write (2, *)
                        end do
                        write (2, *)
                    end do
                    close (2)
                end do
            end if
        end if

    end subroutine s_write_serial_data_files

    !> Write grid and conservative variable data files in parallel via MPI I/O
    impure subroutine s_write_parallel_data_files(q_cons_vf, t_step, beta, q_T_sf)

        type(scalar_field), dimension(sys_size), intent(inout) :: q_cons_vf
        integer, intent(in)                                    :: t_step
        type(scalar_field), intent(inout), optional            :: beta
        type(scalar_field), intent(inout), optional            :: q_T_sf

#ifdef MFC_MPI
        integer                              :: ifile, ierr, data_size
        integer, dimension(MPI_STATUS_SIZE)  :: status
        integer(kind=MPI_OFFSET_kind)        :: disp
        integer(kind=MPI_OFFSET_kind)        :: m_MOK, n_MOK, p_MOK
        integer(kind=MPI_OFFSET_kind)        :: STP_MOK, var_MOK, str_MOK
        integer(kind=MPI_OFFSET_kind)        :: NVARS_MOK
        integer(kind=MPI_OFFSET_kind)        :: MOK
        character(LEN=path_len + 2*name_len) :: file_loc
        logical                              :: file_exist, dir_check
        character(len=10)                    :: t_step_string
        integer                              :: i        !< Generic loop iterator
        integer                              :: alt_sys  !< Altered system size for the lagrangian subgrid bubble model
        ! Down sampling variables
        integer :: m_ds, n_ds, p_ds
        integer :: m_glb_ds, n_glb_ds, p_glb_ds

        if (down_sample) then
            call s_downsample_data(q_cons_vf, q_cons_temp_ds, m_ds, n_ds, p_ds, m_glb_ds, n_glb_ds, p_glb_ds)
        end if

        if (present(beta)) then
            alt_sys = sys_size + 1
        else
            alt_sys = sys_size
        end if

        if (file_per_process) then
            call s_int_to_str(t_step, t_step_string)

            if (down_sample) then
                call s_initialize_mpi_data_ds(m_ds, n_ds, p_ds)
            else
                if (ib) then
                    call s_initialize_mpi_data(q_cons_vf, ib_markers=ib_markers, ib_mpi_data=MPI_IO_IB_DATA, qbmm_pb=pb_ts(1), &
                                               & qbmm_mv=mv_ts(1))
                else
                    call s_initialize_mpi_data(q_cons_vf, qbmm_pb=pb_ts(1), qbmm_mv=mv_ts(1))
                end if
            end if

            if (proc_rank == 0) then
                file_loc = trim(case_dir) // '/restart_data/lustre_' // trim(t_step_string)
                call my_inquire(file_loc, dir_check)
                if (dir_check .neqv. .true.) then
                    call s_create_directory(trim(file_loc))
                end if
            end if
            call s_mpi_barrier()
            call s_delay_file_access(proc_rank)

            write (file_loc, '(I0,A,i7.7,A)') t_step, '_', proc_rank, '.dat'
            file_loc = trim(case_dir) // '/restart_data/lustre_' // trim(t_step_string) // trim(mpiiofs) // trim(file_loc)
            inquire (FILE=trim(file_loc), EXIST=file_exist)
            if (file_exist .and. proc_rank == 0) then
                call MPI_FILE_DELETE(file_loc, mpi_info_int, ierr)
            end if
            call MPI_FILE_OPEN(MPI_COMM_SELF, file_loc, ior(MPI_MODE_WRONLY, MPI_MODE_CREATE), mpi_info_int, ifile, ierr)
            call s_check_mpi_file_open(ierr, file_loc)

            if (down_sample) then
                data_size = (m_ds + 3)*(n_ds + 3)*(p_ds + 3)
            else
                data_size = (m + 1)*(n + 1)*(p + 1)
            end if

            if (bubbles_euler) then
                do i = 1, sys_size
                    call MPI_FILE_WRITE_ALL(ifile, MPI_IO_DATA%var(i)%sf(:,:,:), data_size*mpi_io_type, mpi_io_p, status, ierr)
                end do
                if (qbmm .and. .not. polytropic) then
                    do i = sys_size + 1, sys_size + 2*nb*nnode
                        call MPI_FILE_WRITE_ALL(ifile, MPI_IO_DATA%var(i)%sf(:,:,:), data_size*mpi_io_type, mpi_io_p, status, ierr)
                    end do
                end if
            else
                if (down_sample) then
                    do i = 1, sys_size
                        call MPI_FILE_WRITE_ALL(ifile, q_cons_temp_ds(i)%sf, data_size*mpi_io_type, mpi_io_p, status, ierr)
                    end do
                else
                    do i = 1, sys_size
                        call MPI_FILE_WRITE_ALL(ifile, MPI_IO_DATA%var(i)%sf(:,:,:), data_size*mpi_io_type, mpi_io_p, status, ierr)
                    end do
                end if
            end if

            call MPI_FILE_CLOSE(ifile, ierr)

            if (ib) then
                call s_write_parallel_ib_data(t_step)
            end if
        else
            if (ib) then
                call s_initialize_mpi_data(q_cons_vf, ib_markers=ib_markers, ib_mpi_data=MPI_IO_IB_DATA, qbmm_pb=pb_ts(1), &
                                           & qbmm_mv=mv_ts(1))
            else if (present(beta)) then
                call s_initialize_mpi_data(q_cons_vf, beta=beta, qbmm_pb=pb_ts(1), qbmm_mv=mv_ts(1))
            else
                call s_initialize_mpi_data(q_cons_vf, qbmm_pb=pb_ts(1), qbmm_mv=mv_ts(1))
            end if

            write (file_loc, '(I0,A)') t_step, '.dat'
            file_loc = trim(case_dir) // '/restart_data' // trim(mpiiofs) // trim(file_loc)
            inquire (FILE=trim(file_loc), EXIST=file_exist)
            if (file_exist .and. proc_rank == 0) then
                call MPI_FILE_DELETE(file_loc, mpi_info_int, ierr)
            end if
            call MPI_FILE_OPEN(MPI_COMM_WORLD, file_loc, ior(MPI_MODE_WRONLY, MPI_MODE_CREATE), mpi_info_int, ifile, ierr)
            call s_check_mpi_file_open(ierr, file_loc)

            data_size = (m + 1)*(n + 1)*(p + 1)

            m_MOK = int(m_glb + 1, MPI_OFFSET_KIND)
            n_MOK = int(n_glb + 1, MPI_OFFSET_KIND)
            p_MOK = int(p_glb + 1, MPI_OFFSET_KIND)
            STP_MOK = int(storage_size(0._stp)/8, MPI_OFFSET_KIND)
            MOK = int(1._wp, MPI_OFFSET_KIND)
            str_MOK = int(name_len, MPI_OFFSET_KIND)
            NVARS_MOK = int(alt_sys, MPI_OFFSET_KIND)

            if (bubbles_euler) then
                do i = 1, sys_size
                    var_MOK = int(i, MPI_OFFSET_KIND)

                    disp = m_MOK*max(MOK, n_MOK)*max(MOK, p_MOK)*STP_MOK*(var_MOK - 1)

                    call MPI_FILE_SET_VIEW(ifile, disp, mpi_io_p, MPI_IO_DATA%view(i), 'native', mpi_info_int, ierr)
                    call MPI_FILE_WRITE_ALL(ifile, MPI_IO_DATA%var(i)%sf(:,:,:), data_size*mpi_io_type, mpi_io_p, status, ierr)
                end do
                if (qbmm .and. .not. polytropic) then
                    do i = sys_size + 1, sys_size + 2*nb*nnode
                        var_MOK = int(i, MPI_OFFSET_KIND)

                        disp = m_MOK*max(MOK, n_MOK)*max(MOK, p_MOK)*STP_MOK*(var_MOK - 1)

                        call MPI_FILE_SET_VIEW(ifile, disp, mpi_io_p, MPI_IO_DATA%view(i), 'native', mpi_info_int, ierr)
                        call MPI_FILE_WRITE_ALL(ifile, MPI_IO_DATA%var(i)%sf(:,:,:), data_size*mpi_io_type, mpi_io_p, status, ierr)
                    end do
                end if
            else
                do i = 1, sys_size
                    var_MOK = int(i, MPI_OFFSET_KIND)

                    disp = m_MOK*max(MOK, n_MOK)*max(MOK, p_MOK)*STP_MOK*(var_MOK - 1)

                    call MPI_FILE_SET_VIEW(ifile, disp, mpi_io_p, MPI_IO_DATA%view(i), 'native', mpi_info_int, ierr)
                    call MPI_FILE_WRITE_ALL(ifile, MPI_IO_DATA%var(i)%sf(:,:,:), data_size*mpi_io_type, mpi_io_p, status, ierr)
                end do
            end if

            if (present(beta)) then
                var_MOK = int(sys_size + 1, MPI_OFFSET_KIND)

                disp = m_MOK*max(MOK, n_MOK)*max(MOK, p_MOK)*STP_MOK*(var_MOK - 1)

                call MPI_FILE_SET_VIEW(ifile, disp, mpi_io_p, MPI_IO_DATA%view(sys_size + 1), 'native', mpi_info_int, ierr)
                call MPI_FILE_WRITE_ALL(ifile, MPI_IO_DATA%var(sys_size + 1)%sf(:,:,:), data_size*mpi_io_type, mpi_io_p, status, &
                                        & ierr)
            end if

            call MPI_FILE_CLOSE(ifile, ierr)

            if (ib) then
                call s_write_parallel_ib_data(t_step)
            end if
        end if
#endif

    end subroutine s_write_parallel_data_files

    !> Write immersed boundary marker data to a serial (per-processor) unformatted file
    subroutine s_write_serial_ib_data(time_step)

        integer, intent(in)                  :: time_step
        character(LEN=path_len + 2*name_len) :: file_path
        character(LEN=path_len + 2*name_len) :: t_step_dir

        write (t_step_dir, '(A,I0,A,I0)') trim(case_dir) // '/p_all'
        write (t_step_dir, '(a,i0,a,i0)') trim(case_dir) // '/p_all/p', proc_rank, '/', time_step
        write (file_path, '(A,I0,A)') trim(t_step_dir) // '/ib_data.dat'

        open (2, FILE=trim(file_path), form='unformatted', STATUS='new')

        $:GPU_UPDATE(host='[ib_markers%sf]')
        write (2) ib_markers%sf(0:m,0:n,0:p); close (2)

    end subroutine s_write_serial_ib_data

    !> Write immersed boundary marker data in parallel using MPI I/O
    subroutine s_write_parallel_ib_data(time_step)

        integer, intent(in) :: time_step

#ifdef MFC_MPI
        character(LEN=path_len + 2*name_len) :: file_loc
        integer(kind=MPI_OFFSET_kind)        :: disp
        integer(kind=MPI_OFFSET_kind)        :: m_MOK, n_MOK, p_MOK
        integer(kind=MPI_OFFSET_kind)        :: STP_MOK, var_MOK, MOK
        integer                              :: ifile, ierr, data_size
        integer, dimension(MPI_STATUS_SIZE)  :: status
        character(len=10)                    :: t_step_string

        $:GPU_UPDATE(host='[ib_markers%sf]')

        data_size = (m + 1)*(n + 1)*(p + 1)
        m_MOK = int(m_glb + 1, MPI_OFFSET_KIND)
        n_MOK = int(n_glb + 1, MPI_OFFSET_KIND)
        p_MOK = int(p_glb + 1, MPI_OFFSET_KIND)
        STP_MOK = int(storage_size(0._stp)/8, MPI_OFFSET_KIND)
        MOK = int(1._wp, MPI_OFFSET_KIND)

        if (file_per_process) then
            call s_int_to_str(time_step, t_step_string)

            if (proc_rank == 0) then
                file_loc = trim(case_dir) // '/restart_data/lustre_' // trim(t_step_string)
                call s_create_directory(trim(file_loc))
            end if
            call s_mpi_barrier()
            call s_delay_file_access(proc_rank)

            write (file_loc, '(A,I0,A,i7.7,A)') 'ib_markers_', time_step, '_', proc_rank, '.dat'
            file_loc = trim(case_dir) // '/restart_data/lustre_' // trim(t_step_string) // '/' // trim(file_loc)

            call MPI_FILE_OPEN(MPI_COMM_SELF, file_loc, ior(MPI_MODE_WRONLY, MPI_MODE_CREATE), mpi_info_int, ifile, ierr)
            call s_check_mpi_file_open(ierr, file_loc)
            call MPI_FILE_WRITE_ALL(ifile, MPI_IO_IB_DATA%var%sf, data_size, MPI_INTEGER, status, ierr)
            call MPI_FILE_CLOSE(ifile, ierr)
        else
            write (file_loc, '(A)') 'ib.dat'
            file_loc = trim(case_dir) // '/restart_data' // trim(mpiiofs) // trim(file_loc)

            call s_mpi_barrier()
            call s_delay_file_access(proc_rank)

            call MPI_FILE_OPEN(MPI_COMM_WORLD, file_loc, ior(MPI_MODE_WRONLY, MPI_MODE_CREATE), mpi_info_int, ifile, ierr)
            call s_check_mpi_file_open(ierr, file_loc)

            var_MOK = int(sys_size + 1, MPI_OFFSET_KIND)
            disp = m_MOK*max(MOK, n_MOK)*max(MOK, p_MOK)*STP_MOK*(var_MOK - 1 + f_save_index(time_step, cfl_dt, t_step_save))
            if (time_step == 0) disp = 0

            call MPI_FILE_SET_VIEW(ifile, disp, MPI_INTEGER, MPI_IO_IB_DATA%view, 'native', mpi_info_int, ierr)
            call MPI_FILE_WRITE_ALL(ifile, MPI_IO_IB_DATA%var%sf, data_size, MPI_INTEGER, status, ierr)
            call MPI_FILE_CLOSE(ifile, ierr)
        end if
#endif

    end subroutine s_write_parallel_ib_data

    !> Dispatch immersed boundary data output to the serial or parallel writer
    subroutine s_write_ib_data_file(time_step)

        integer, intent(in) :: time_step

        $:GPU_UPDATE(host='[patch_ib(1:num_ibs)]')

        if (parallel_io) then
            call s_write_parallel_ib_data(time_step)
        else
            call s_write_serial_ib_data(time_step)
        end if

    end subroutine s_write_ib_data_file

    !> Writes the IB state information out to file
    subroutine s_write_parallel_ib_state(t_step)

        integer, intent(in) :: t_step

#ifdef MFC_MPI
        character(LEN=path_len + 2*name_len) :: file_loc
        integer(kind=MPI_OFFSET_KIND)        :: disp
        integer(kind=MPI_OFFSET_KIND)        :: WP_MOK
        integer                              :: ifile, ierr
        integer, dimension(MPI_STATUS_SIZE)  :: status
        logical                              :: file_exist, dir_check
        integer                              :: i, ib_idx
        real(wp)                             :: ib_buf(ib_state_nfields)
        integer                              :: file_unit
        character(len=10)                    :: t_step_string

        ! Partition IBs across ranks round-robin style
        integer :: ib_start, ib_end, nibs_per_rank, remainder

        WP_MOK = int(storage_size(0._wp)/8, MPI_OFFSET_KIND)

        if (file_per_process) then
            call s_int_to_str(t_step, t_step_string)

            if (proc_rank == 0) then
                file_loc = trim(case_dir) // '/restart_data/lustre_' // trim(t_step_string)
                call s_create_directory(trim(file_loc))
            end if
            call s_mpi_barrier()
            call s_delay_file_access(proc_rank)

            write (file_loc, '(A,I0,A,i7.7,A)') 'ib_state_', t_step, '_', proc_rank, '.dat'
            file_loc = trim(case_dir) // '/restart_data/lustre_' // trim(t_step_string) // '/' // trim(file_loc)

            inquire (FILE=trim(file_loc), EXIST=file_exist)
            if (file_exist) then
                open (newunit=file_unit, file=trim(file_loc), form='unformatted', access='stream', status='replace')
            else
                open (newunit=file_unit, file=trim(file_loc), form='unformatted', access='stream', status='new')
            end if

            write (file_unit) num_local_ibs
            do i = 1, num_local_ibs
                ib_idx = local_ib_patch_ids(i)
                call s_pack_ib_state(patch_ib(ib_idx), mytime, ib_buf, patch_ib(ib_idx)%mass_bank)

                write (file_unit) patch_ib(ib_idx)%gbl_patch_id
                write (file_unit) ib_buf
            end do

            close (file_unit)
        else
            if (proc_rank == 0) then
                call s_create_directory(trim(case_dir) // '/restart_data')
            end if
            call s_mpi_barrier()

            write (file_loc, '(A,I0,A)') '/restart_data/ib_state_', t_step, '.dat'
            file_loc = trim(case_dir) // trim(file_loc)

            inquire (FILE=trim(file_loc), EXIST=file_exist)
            if (file_exist .and. proc_rank == 0) then
                call MPI_FILE_DELETE(file_loc, mpi_info_int, ierr)
            end if
            call s_mpi_barrier()

            call MPI_FILE_OPEN(MPI_COMM_WORLD, file_loc, ior(MPI_MODE_WRONLY, MPI_MODE_CREATE), mpi_info_int, ifile, ierr)
            call s_check_mpi_file_open(ierr, file_loc)

            do i = 1, num_local_ibs
                ib_idx = local_ib_patch_ids(i)
                call s_pack_ib_state(patch_ib(ib_idx), mytime, ib_buf, patch_ib(ib_idx)%mass_bank)

                ! Global IB index determines position in file
                disp = int(patch_ib(ib_idx)%gbl_patch_id - 1, MPI_OFFSET_KIND)*int(ib_state_nfields, MPI_OFFSET_KIND)*WP_MOK

                call MPI_FILE_WRITE_AT(ifile, disp, ib_buf, ib_state_nfields, mpi_p, status, ierr)
            end do

            call MPI_FILE_CLOSE(ifile, ierr)
        end if
#endif

    end subroutine s_write_parallel_ib_state

    !> Write IB state data to a per-timestep serial (unformatted) file
    subroutine s_write_serial_ib_state(t_step)

        integer, intent(in)                  :: t_step
        character(LEN=path_len + 2*name_len) :: file_loc
        integer                              :: i, r, ios, file_unit, ib_idx
        integer(kind=8)                      :: pos
        real(wp)                             :: ib_buf(ib_state_nfields)

        if (proc_rank == 0) call s_create_directory(trim(case_dir) // '/restart_data')

        write (file_loc, '(A,I0,A)') '/restart_data/ib_state_', t_step, '.dat'
        file_loc = trim(case_dir) // trim(file_loc)

        ! Each body's owner writes its record at the body's global id (the owner holds the ib_mass_relax bank), one rank at a time
        do r = 0, num_procs - 1
            if (r == proc_rank) then
                open (newunit=file_unit, file=trim(file_loc), form='unformatted', access='stream', status=merge('replace', &
                      & 'old    ', r == 0), iostat=ios)
                if (ios /= 0) call s_mpi_abort('Cannot open IB state output file: ' // trim(file_loc))
                do i = 1, num_local_ibs
                    ib_idx = local_ib_patch_ids(i)
                    call s_pack_ib_state(patch_ib(ib_idx), mytime, ib_buf, patch_ib(ib_idx)%mass_bank)
                    pos = int(patch_ib(ib_idx)%gbl_patch_id - 1, 8)*int(ib_state_nfields*storage_size(ib_buf)/8, 8) + 1_8
                    write (file_unit, pos=pos) ib_buf
                end do
                close (file_unit)
            end if
            call s_mpi_barrier()
        end do

    end subroutine s_write_serial_ib_state

    !> Record every immersed body's force, torque and kinematics (D/ib_forces.dat, ib_force_wrt) and its mass and heat exchange
    !! (D/ib_heat.dat, ib_heat_wrt) for this step.
    !!
    !! One shared text file per quantity, opened once for the run. Each rank writes only the
    !! bodies it owns, at a byte offset computed from the step and the global body id, so the file
    !! is byte-identical however the domain is decomposed and needs no merge step. Writing a file
    !! per body instead costs an inquire, open and close per body per rank per step, which is
    !! 3e5 filesystem metadata operations per step at 1000 ranks holding 100 bodies each.
    !!
    !! Layout: row r holds all num_gbl_ibs bodies in global id order, so body g occupies bytes
    !! ((r*num_gbl_ibs) + g - 1)*record length. The files carry no header line, which would shift
    !! every offset after it; the columns are listed in docs/documentation/case.md.
    !!
    !! Rows are numbered from the first step this run records, not from t_step, so that row 0 is
    !! always written. Nothing pre-fills the file -- both open paths create it empty and every
    !! write lands at a computed offset -- so a row no rank ever writes stays a hole, and a hole
    !! reads back as NUL bytes rather than blanks. Counting from t_step would leave exactly such a
    !! hole wherever the run starts: the skip below means step t_step_start is never written, and
    !! on a restart every row beneath it would be missing as well.
    impure subroutine s_write_ib_history(t_step)

        integer, intent(in) :: t_step
        real(wp)            :: ib_buf(ib_state_nfields)
        integer             :: i, ib_idx, n_write, row
        logical             :: wrt_force

        wrt_force = ib_force_wrt
        if (.not. (wrt_force .or. ib_heat_wrt)) return
        if (mod(t_step, max(ib_force_stride, 1)) /= 0) return
        ! This runs at RK stage 1, before the step's force has been computed, so the row for step N carries the
        ! force from the end of step N-1. The first step of a run has no N-1: patch_ib%force is still zero and
        ! the row would record identically zero force. That is not a measurement, and on a run chained across a
        ! queue's walltime limit it lands once per restart -- in a six-wingbeat case, zeros at steps 20649,
        ! 34649 and 48649 sitting among neighbours of -0.134, +0.474 and -0.475, corrupting every per-beat
        ! trough taken over the joined trace.
        if (t_step == t_step_start) return

        n_write = num_local_ibs
        if (num_procs == 1) n_write = num_ibs
        ! Relative to the first recorded step, so the first one written is row 0 and the file is
        ! dense. See the hole discussion above.
        row = t_step/max(ib_force_stride, 1) - t_step_start/max(ib_force_stride, 1) - 1

        $:GPU_UPDATE(host='[patch_ib(1:num_ibs)]')

        if (wrt_force) call s_open_ib_history(ib_hist_file, 'ib_forces', IB_FORCE_NF)
        if (ib_heat_wrt) call s_open_ib_history(ib_heat_file, 'ib_heat', IB_HEAT_NF)

        do i = 1, n_write
            ib_idx = i
            if (num_procs > 1) ib_idx = local_ib_patch_ids(i)
            if (wrt_force) then
                call s_pack_ib_state(patch_ib(ib_idx), mytime, ib_buf)
                call s_write_ib_record(ib_hist_file, row, patch_ib(ib_idx)%gbl_patch_id, ib_buf(1:IB_FORCE_NF))
            end if
            ! Mass and heat exchange of step N-1, and Twall at its end
            if (ib_heat_wrt) call s_write_ib_record(ib_heat_file, row, patch_ib(ib_idx)%gbl_patch_id, [mytime, &
                & patch_ib(ib_idx)%mdot, patch_ib(ib_idx)%mdot_face, patch_ib(ib_idx)%qdot, patch_ib(ib_idx)%Twall])
        end do

    end subroutine s_write_ib_history

    !> Write body gid's record in the given row. The format is fixed width by construction: every ES descriptor right-justifies in
    !! its field, including for negatives, three-digit exponents, NaN and Inf, so a record is always 10 + 18*size(fields) characters
    !! plus its newline. That is what lets a rank write at a computed byte offset, with no gather and no per-rank shards.
    impure subroutine s_write_ib_record(unit, row, gid, fields)

        integer, intent(in)                 :: unit, row, gid
        real(wp), dimension(:), intent(in)  :: fields
        character(len=11 + 18*size(fields)) :: rec

#ifdef MFC_MPI
        integer(kind=MPI_OFFSET_KIND) :: disp
        integer                       :: ierr, status(MPI_STATUS_SIZE)
#endif

        write (rec, f_ib_rec_fmt(size(fields))) gid, fields
        rec(len(rec):len(rec)) = new_line('a')
#ifdef MFC_MPI
        disp = (int(row, MPI_OFFSET_KIND)*int(num_gbl_ibs, MPI_OFFSET_KIND) + int(gid - 1, MPI_OFFSET_KIND))*int(len(rec), &
                & MPI_OFFSET_KIND)
        call MPI_FILE_WRITE_AT(unit, disp, rec, len(rec), MPI_CHARACTER, status, ierr)
#else
        write (unit, rec=row*num_gbl_ibs + gid) rec
#endif

    end subroutine s_write_ib_record

    !> Record format for nf reals after the body id
    pure function f_ib_rec_fmt(nf) result(fmt)

        integer, intent(in) :: nf
        character(len=32)   :: fmt

        write (fmt, '(A,I0,A)') '(I10,', nf, '(1X,ES17.9E3))'

    end function f_ib_rec_fmt

    !> Open the shared history file D/<stem>.dat of nf-real records. Done once for the run.
    impure subroutine s_open_ib_history(unit, stem, nf)

        integer, intent(inout)               :: unit
        character(len=*), intent(in)         :: stem
        integer, intent(in)                  :: nf
        character(LEN=path_len + 2*name_len) :: file_loc
        character(len=11 + 18*nf)            :: probe
        integer                              :: i

#ifdef MFC_MPI
        integer :: ierr
        logical :: file_exist
#endif

        if (unit /= -1) return

        ! Every offset assumes the format emits exactly len(probe) - 1 characters. Measure it once
        ! rather than trusting that the format and the length were edited together: a format one
        ! character wider would shear every record past the first without any other symptom.
        write (probe, f_ib_rec_fmt(nf)) 0, [(0._wp, i=1, nf)]
        @:PROHIBIT(len_trim(probe) /= len(probe) - 1, "IB history record width disagrees with its format")

        ! A resumed run writes its own file rather than overwriting the history of the runs before it
        if (cfl_dt .and. n_start > 0) then
            write (file_loc, '(A,I0,A)') trim(case_dir) // '/D/' // stem // '_n', n_start, '.dat'
        else if (t_step_start > 0) then
            write (file_loc, '(A,I0,A)') trim(case_dir) // '/D/' // stem // '_', t_step_start, '.dat'
        else
            file_loc = trim(case_dir) // '/D/' // stem // '.dat'
        end if
#ifdef MFC_MPI
        ! MPI_MODE_CREATE does not truncate, so a shorter run following a longer one in the same
        ! directory would keep the old tail past its last record. Delete first, as the ib_state
        ! writer does, then barrier so no rank opens before the delete lands.
        inquire (FILE=trim(file_loc), EXIST=file_exist)
        if (file_exist .and. proc_rank == 0) call MPI_FILE_DELETE(file_loc, MPI_INFO_NULL, ierr)

        ! MPI_INFO_NULL, not mpi_info_int: the latter is only created when parallel_io is on
        ! (m_global_parameters_common.fpp returns before MPI_INFO_CREATE otherwise), and the
        ! history is written whatever parallel_io is set to. Passing the uninitialised
        ! handle aborted every IBM case that runs the solver with parallel_io = F, in
        ! MPI_Info_dup, at the first recorded step. The hint it carries only disables ROMIO
        ! write data sieving, which this writer does not depend on.
        ! Collective: every rank opens, including one holding no body this step.
        call s_mpi_barrier()
        call MPI_FILE_OPEN(MPI_COMM_WORLD, file_loc, ior(MPI_MODE_WRONLY, MPI_MODE_CREATE), MPI_INFO_NULL, unit, ierr)
        call s_check_mpi_file_open(ierr, file_loc)
#else
        ! Unformatted: the record is already a formatted string, so this writes its bytes verbatim and
        ! produces the same file the MPI branch does. A formatted direct-access write would need a
        ! format and would pad rather than emit the string as-is.
        open (newunit=unit, file=trim(file_loc), form='unformatted', access='direct', recl=len(probe), status='replace')
#endif

    end subroutine s_open_ib_history

    !> Close the history files. Nothing is buffered, so there is nothing to flush first.
    impure subroutine s_close_ib_history

        call s_close_unit(ib_hist_file)
        call s_close_unit(ib_heat_file)

    contains

        impure subroutine s_close_unit(unit)

            integer, intent(inout) :: unit

#ifdef MFC_MPI
            integer :: ierr
#endif

            if (unit == -1) return
#ifdef MFC_MPI
            call MPI_FILE_CLOSE(unit, ierr)
#else
            close (unit)
#endif
            unit = -1

        end subroutine s_close_unit

    end subroutine s_close_ib_history

    !> @brief Writes IB state records to restart_data/ib_state.dat. Called on every rank.
    impure subroutine s_write_ib_state_file(time_step)

        integer, intent(in) :: time_step

        $:GPU_UPDATE(host='[patch_ib(1:num_ibs)]')

        if (parallel_io) then
            call s_write_parallel_ib_state(time_step)
        else
            call s_write_serial_ib_state(time_step)
        end if
        call s_write_centroid_offsets(time_step)
        if (chemistry .and. chem_params%diffusion) call s_write_ib_conduction_temperature(time_step)

    end subroutine s_write_ib_state_file

    !> Write each global patch's centroid_offset to restart_data/ib_offset_<step>.dat, so a restart continues about the same centre
    !! of mass instead of re-measuring it from the body voxelised at the restart attitude. Collective.
    impure subroutine s_write_centroid_offsets(step)

        integer, intent(in)                   :: step
        character(len=path_len + 2*name_len)  :: file_loc
        real(wp), dimension(:,:), allocatable :: off_loc, off_glb
        integer                               :: gid, i, ib_idx, n_own, file_unit

        if (.not. centroid_offsets_active) return
        ! column 4 flags a patch that has an offset; only the owning rank contributes, so the sum is the value
        allocate (off_loc(num_gbl_ibs, 4), off_glb(num_gbl_ibs, 4))
        off_loc = 0._wp
        n_own = num_local_ibs
        if (num_procs == 1) n_own = num_ibs
        do i = 1, n_own
            ib_idx = i
            if (num_procs > 1) ib_idx = local_ib_patch_ids(i)
            if (.not. f_needs_centroid_offset(patch_ib(ib_idx))) cycle
            off_loc(patch_ib(ib_idx)%gbl_patch_id,:) = [patch_ib(ib_idx)%centroid_offset, 1._wp]
        end do
        call s_mpi_allreduce_vectors_sum(off_loc, off_glb, num_gbl_ibs, 4)
        if (proc_rank == 0) then
            write (file_loc, '(A,I0,A)') trim(case_dir) // '/restart_data/ib_offset_', step, '.dat'
            open (newunit=file_unit, file=trim(file_loc), status='replace', action='write')
            do gid = 1, num_gbl_ibs
                if (off_glb(gid, 4) > 0.5_wp) write (file_unit, '(I0,3(1X,ES24.16))') gid, off_glb(gid,1:3)
            end do
            close (file_unit)
        end if
        deallocate (off_loc, off_glb)

    end subroutine s_write_centroid_offsets

    !> Write flow probe data at the current time step
    impure subroutine s_write_probe_files(t_step, q_cons_vf, accel_mag)

        integer, intent(in)                                 :: t_step
        type(scalar_field), dimension(sys_size), intent(in) :: q_cons_vf
        real(wp), dimension(0:m,0:n,0:p), intent(in)        :: accel_mag
        real(wp), dimension(-1:m)                           :: distx
        real(wp), dimension(-1:n)                           :: disty
        real(wp), dimension(-1:p)                           :: distz

        ! The cell-averaged partial densities, density, velocity, pressure, volume fractions, specific heat ratio function, liquid
        ! stiffness function, and sound speed.
        real(wp)                        :: lit_gamma, nbub
        real(wp)                        :: rho
        real(wp), dimension(num_vels)   :: vel
        real(wp)                        :: pres
        real(wp)                        :: ptilde
        real(wp)                        :: ptot
        real(wp)                        :: alf
        real(wp)                        :: alfgr
        real(wp), dimension(num_fluids) :: alpha, alpha_rho
        real(wp)                        :: gamma
        real(wp)                        :: pi_inf
        real(wp)                        :: qv
        real(wp)                        :: c
        real(wp)                        :: M00, M10, M01, M20, M02
        real(wp)                        :: varR, varV
        real(wp), dimension(Nb)         :: nR, R, nRdot, Rdot
        real(wp)                        :: nR3
        real(wp)                        :: accel
        real(wp)                        :: int_pres
        real(wp)                        :: max_pres
        real(wp), dimension(2)          :: Re
        real(wp), dimension(6)          :: tau_e
        real(wp)                        :: G_undamaged, G_damaged
        real(wp)                        :: dyn_p, T
        real(wp)                        :: damage_state
        real(wp)                        :: solid_partial_density  !< damageable-solid partial density at the probe cell
        integer                         :: i, j, k, l, s, d       !< Generic loop iterator
        real(wp)                        :: nondim_time            !< Non-dimensional time
        real(wp)                        :: tmp                    !< Temporary variable to store quantity for mpi_allreduce
        real(wp)                        :: rhoYks(1:num_species)

        T = dflt_T_guess

        if (time_stepper == 23) then
            nondim_time = mytime
        else
            if (t_step_old /= dflt_int) then
                nondim_time = real(t_step + t_step_old, wp)*dt
            else
                nondim_time = real(t_step, wp)*dt
            end if
        end if

        do i = 1, num_probes
            rho = 0._wp
            do s = 1, num_vels
                vel(s) = 0._wp
            end do
            pres = 0._wp
            gamma = 0._wp
            pi_inf = 0._wp
            qv = 0._wp
            c = 0._wp
            accel = 0._wp
            nR = 0._wp; R = 0._wp
            nRdot = 0._wp; Rdot = 0._wp
            nbub = 0._wp
            M00 = 0._wp
            M10 = 0._wp
            M01 = 0._wp
            M20 = 0._wp
            M02 = 0._wp
            varR = 0._wp; varV = 0._wp
            alf = 0._wp
            do s = 1, (num_dims*(num_dims + 1))/2
                tau_e(s) = 0._wp
            end do
            damage_state = 0._wp
            G_damaged = 0._wp

            if (n == 0) then
                if (f_probe_owned(probe(i)%x, x_cb(-1), x_cb(m), 1)) then
                    do s = -1, m
                        distx(s) = x_cb(s) - probe(i)%x
                        if (distx(s) < 0._wp) distx(s) = 1000._wp
                    end do
                    j = minloc(distx, 1)
                    if (j == 1) j = 2  ! Pick first point if probe is at edge
                    k = 0
                    l = 0

                    if (chemistry) then
                        do d = 1, num_species
                            rhoYks(d) = q_cons_vf(eqn_idx%species%beg + d - 1)%sf(j - 2, k, l)
                        end do
                    end if

                    ! Computing/Sharing necessary state variables
                    if (hypoelasticity) then
                        call s_convert_to_mixture_variables(q_cons_vf, j - 2, k, l, rho, gamma, pi_inf, qv, Re, G_undamaged, &
                                                            & fluid_pp(:)%G)
                    else
                        call s_convert_to_mixture_variables(q_cons_vf, j - 2, k, l, rho, gamma, pi_inf, qv)
                    end if
                    do s = 1, num_vels
                        vel(s) = q_cons_vf(eqn_idx%cont%end + s)%sf(j - 2, k, l)/rho
                    end do
                    do s = 1, num_fluids
                        alpha(s) = q_cons_vf(eqn_idx%adv%beg + s - 1)%sf(j - 2, k, l)
                        alpha_rho(s) = q_cons_vf(eqn_idx%cont%beg + s - 1)%sf(j - 2, k, l)
                    end do

                    dyn_p = 0.5_wp*rho*dot_product(vel, vel)

                    if (hypoelasticity) then
                        if (cont_damage) then
                            ! Recover D = U_D/m_s, clamped to [0, 1]
                            solid_partial_density = 0._wp
                            do s = 1, num_fluids
                                if (fluid_pp(s)%G > verysmall) then
                                    solid_partial_density = solid_partial_density + q_cons_vf(eqn_idx%cont%beg + s - 1)%sf(j - 2, &
                                        & k, l)
                                end if
                            end do
                            damage_state = min(max(q_cons_vf(eqn_idx%damage)%sf(j - 2, k, l)/max(solid_partial_density, &
                                               & verysmall), 0._wp), 1._wp)
                        end if
                        G_damaged = G_undamaged*max(1._wp - damage_state, 0._wp)

                        call s_compute_pressure(q_cons_vf(eqn_idx%E)%sf(j - 2, k, l), q_cons_vf(eqn_idx%alf)%sf(j - 2, k, l), &
                                                & dyn_p, pi_inf, gamma, rho, qv, rhoYks(:), pres, T, &
                                                & f_hypoelastic_energy(q_cons_vf, j - 2, k, l, rho, G_undamaged))
                    else
                        call s_compute_pressure(q_cons_vf(eqn_idx%E)%sf(j - 2, k, l), q_cons_vf(eqn_idx%alf)%sf(j - 2, k, l), &
                                                & dyn_p, pi_inf, gamma, rho, qv, rhoYks, pres, T)
                    end if

                    if (hypoelasticity) then
                        tau_e(1) = q_cons_vf(eqn_idx%stress%end)%sf(j - 2, k, l)/rho
                    end if

                    if (bubbles_euler) then
                        alf = q_cons_vf(eqn_idx%alf)%sf(j - 2, k, l)
                        if (num_fluids == 3) then
                            alfgr = q_cons_vf(eqn_idx%alf - 1)%sf(j - 2, k, l)
                        end if
                        do s = 1, nb
                            nR(s) = q_cons_vf(qbmm_idx%rs(s))%sf(j - 2, k, l)
                            nRdot(s) = q_cons_vf(qbmm_idx%vs(s))%sf(j - 2, k, l)
                        end do

                        if (adv_n) then
                            nbub = q_cons_vf(eqn_idx%n)%sf(j - 2, k, l)
                        else
                            nR3 = 0._wp
                            do s = 1, nb
                                nR3 = nR3 + weight(s)*(nR(s)**3._wp)
                            end do

                            nbub = sqrt((4._wp*pi/3._wp)*nR3/alf)
                        end if
#ifdef MFC_DEBUG
                        print *, 'In probe, nbub: ', nbub
#endif
                        if (qbmm) then
                            M00 = q_cons_vf(qbmm_idx%moms(1, 1))%sf(j - 2, k, l)/nbub
                            M10 = q_cons_vf(qbmm_idx%moms(1, 2))%sf(j - 2, k, l)/nbub
                            M01 = q_cons_vf(qbmm_idx%moms(1, 3))%sf(j - 2, k, l)/nbub
                            M20 = q_cons_vf(qbmm_idx%moms(1, 4))%sf(j - 2, k, l)/nbub
                            M02 = q_cons_vf(qbmm_idx%moms(1, 6))%sf(j - 2, k, l)/nbub

                            M10 = M10/M00
                            M01 = M01/M00
                            M20 = M20/M00
                            M02 = M02/M00

                            varR = M20 - M10**2._wp
                            varV = M02 - M01**2._wp
                        end if
                        R(:) = nR(:)/nbub
                        Rdot(:) = nRdot(:)/nbub

                        ptilde = ptil(j - 2, k, l)
                        ptot = pres - ptilde
                    end if

                    ! Compute mixture sound Speed
                    call s_compute_speed_of_sound(pres, rho, gamma, pi_inf, alpha, c, alpha_rho)
                    if (hypoelasticity) c = sqrt(c*c + (4._wp/3._wp)*G_damaged/rho)

                    accel = accel_mag(j - 2, k, l)
                end if
            else if (p == 0) then
                if (f_probe_owned(probe(i)%x, x_cb(-1), x_cb(m), 1)) then
                    if (f_probe_owned(probe(i)%y, y_cb(-1), y_cb(n), 2)) then
                        do s = -1, m
                            distx(s) = x_cb(s) - probe(i)%x
                            if (distx(s) < 0._wp) distx(s) = 1000._wp
                        end do
                        do s = -1, n
                            disty(s) = y_cb(s) - probe(i)%y
                            if (disty(s) < 0._wp) disty(s) = 1000._wp
                        end do
                        j = minloc(distx, 1)
                        k = minloc(disty, 1)
                        if (j == 1) j = 2  ! Pick first point if probe is at edge
                        if (k == 1) k = 2  ! Pick first point if probe is at edge
                        l = 0

                        ! Computing/Sharing necessary state variables
                        call s_convert_to_mixture_variables(q_cons_vf, j - 2, k - 2, l, rho, gamma, pi_inf, qv, Re, G_undamaged, &
                                                            & fluid_pp(:)%G)
                        do s = 1, num_vels
                            vel(s) = q_cons_vf(eqn_idx%cont%end + s)%sf(j - 2, k - 2, l)/rho
                        end do
                        do s = 1, num_fluids
                            alpha(s) = q_cons_vf(eqn_idx%adv%beg + s - 1)%sf(j - 2, k - 2, l)
                            alpha_rho(s) = q_cons_vf(eqn_idx%cont%beg + s - 1)%sf(j - 2, k - 2, l)
                        end do

                        dyn_p = 0.5_wp*rho*dot_product(vel, vel)

                        if (chemistry) then
                            do d = 1, num_species
                                rhoYks(d) = q_cons_vf(eqn_idx%species%beg + d - 1)%sf(j - 2, k - 2, l)
                            end do
                        end if

                        if (hypoelasticity) then
                            if (cont_damage) then
                                ! Recover D = U_D/m_s, clamped to [0, 1]
                                solid_partial_density = 0._wp
                                do s = 1, num_fluids
                                    if (fluid_pp(s)%G > verysmall) then
                                        solid_partial_density = solid_partial_density + q_cons_vf(eqn_idx%cont%beg + s - 1)%sf(j &
                                            & - 2, k - 2, l)
                                    end if
                                end do
                                damage_state = min(max(q_cons_vf(eqn_idx%damage)%sf(j - 2, k - 2, l)/max(solid_partial_density, &
                                                   & verysmall), 0._wp), 1._wp)
                            end if
                            G_damaged = G_undamaged*max(1._wp - damage_state, 0._wp)

                            call s_compute_pressure(q_cons_vf(eqn_idx%E)%sf(j - 2, k - 2, l), q_cons_vf(eqn_idx%alf)%sf(j - 2, &
                                                    & k - 2, l), dyn_p, pi_inf, gamma, rho, qv, rhoYks, pres, T, &
                                                    & f_hypoelastic_energy(q_cons_vf, j - 2, k - 2, l, rho, G_undamaged))
                        else
                            call s_compute_pressure(q_cons_vf(eqn_idx%E)%sf(j - 2, k - 2, l), q_cons_vf(eqn_idx%alf)%sf(j - 2, &
                                                    & k - 2, l), dyn_p, pi_inf, gamma, rho, qv, rhoYks, pres, T)
                        end if

                        if (hypoelasticity) then
                            do s = 1, 3
                                tau_e(s) = q_cons_vf(eqn_idx%stress%beg + s - 1)%sf(j - 2, k - 2, l)/rho
                            end do
                        end if

                        if (bubbles_euler) then
                            alf = q_cons_vf(eqn_idx%alf)%sf(j - 2, k - 2, l)
                            do s = 1, nb
                                nR(s) = q_cons_vf(qbmm_idx%rs(s))%sf(j - 2, k - 2, l)
                                nRdot(s) = q_cons_vf(qbmm_idx%vs(s))%sf(j - 2, k - 2, l)
                            end do

                            if (adv_n) then
                                nbub = q_cons_vf(eqn_idx%n)%sf(j - 2, k - 2, l)
                            else
                                nR3 = 0._wp
                                do s = 1, nb
                                    nR3 = nR3 + weight(s)*(nR(s)**3._wp)
                                end do

                                nbub = sqrt((4._wp*pi/3._wp)*nR3/alf)
                            end if

                            R(:) = nR(:)/nbub
                            Rdot(:) = nRdot(:)/nbub
                        end if
                        ! Compute mixture sound speed
                        call s_compute_speed_of_sound(pres, rho, gamma, pi_inf, alpha, c, alpha_rho)
                        if (hypoelasticity) c = sqrt(c*c + (4._wp/3._wp)*G_damaged/rho)
                    end if
                end if
            else
                if (f_probe_owned(probe(i)%x, x_cb(-1), x_cb(m), 1)) then
                    if (f_probe_owned(probe(i)%y, y_cb(-1), y_cb(n), 2)) then
                        if (f_probe_owned(probe(i)%z, z_cb(-1), z_cb(p), 3)) then
                            do s = -1, m
                                distx(s) = x_cb(s) - probe(i)%x
                                if (distx(s) < 0._wp) distx(s) = 1000._wp
                            end do
                            do s = -1, n
                                disty(s) = y_cb(s) - probe(i)%y
                                if (disty(s) < 0._wp) disty(s) = 1000._wp
                            end do
                            do s = -1, p
                                distz(s) = z_cb(s) - probe(i)%z
                                if (distz(s) < 0._wp) distz(s) = 1000._wp
                            end do
                            j = minloc(distx, 1)
                            k = minloc(disty, 1)
                            l = minloc(distz, 1)
                            if (j == 1) j = 2  ! Pick first point if probe is at edge
                            if (k == 1) k = 2  ! Pick first point if probe is at edge
                            if (l == 1) l = 2  ! Pick first point if probe is at edge

                            ! Computing/Sharing necessary state variables
                            call s_convert_to_mixture_variables(q_cons_vf, j - 2, k - 2, l - 2, rho, gamma, pi_inf, qv, Re, &
                                                                & G_undamaged, fluid_pp(:)%G)
                            do s = 1, num_vels
                                vel(s) = q_cons_vf(eqn_idx%cont%end + s)%sf(j - 2, k - 2, l - 2)/rho
                            end do
                            do s = 1, num_fluids
                                alpha(s) = q_cons_vf(eqn_idx%adv%beg + s - 1)%sf(j - 2, k - 2, l - 2)
                                alpha_rho(s) = q_cons_vf(eqn_idx%cont%beg + s - 1)%sf(j - 2, k - 2, l - 2)
                            end do

                            dyn_p = 0.5_wp*rho*dot_product(vel, vel)

                            if (chemistry) then
                                do d = 1, num_species
                                    rhoYks(d) = q_cons_vf(eqn_idx%species%beg + d - 1)%sf(j - 2, k - 2, l - 2)
                                end do
                            end if

                            if (hypoelasticity) then
                                if (cont_damage) then
                                    ! Recover D = U_D/m_s, clamped to [0, 1]
                                    solid_partial_density = 0._wp
                                    do s = 1, num_fluids
                                        if (fluid_pp(s)%G > verysmall) then
                                            solid_partial_density = solid_partial_density + q_cons_vf(eqn_idx%cont%beg + s &
                                                & - 1)%sf(j - 2, k - 2, l - 2)
                                        end if
                                    end do
                                    damage_state = min(max(q_cons_vf(eqn_idx%damage)%sf(j - 2, k - 2, &
                                                       & l - 2)/max(solid_partial_density, verysmall), 0._wp), 1._wp)
                                end if
                                G_damaged = G_undamaged*max(1._wp - damage_state, 0._wp)

                                call s_compute_pressure(q_cons_vf(eqn_idx%E)%sf(j - 2, k - 2, l - 2), &
                                                        & q_cons_vf(eqn_idx%alf)%sf(j - 2, k - 2, l - 2), dyn_p, pi_inf, gamma, &
                                                        & rho, qv, rhoYks, pres, T, f_hypoelastic_energy(q_cons_vf, j - 2, k - 2, &
                                                        & l - 2, rho, G_undamaged))
                            else
                                call s_compute_pressure(q_cons_vf(eqn_idx%E)%sf(j - 2, k - 2, l - 2), &
                                                        & q_cons_vf(eqn_idx%alf)%sf(j - 2, k - 2, l - 2), dyn_p, pi_inf, gamma, &
                                                        & rho, qv, rhoYks, pres, T)
                            end if

                            if (hypoelasticity) then
                                do s = 1, 6
                                    tau_e(s) = q_cons_vf(eqn_idx%stress%beg + s - 1)%sf(j - 2, k - 2, l - 2)/rho
                                end do
                            end if

                            ! Compute mixture sound speed
                            call s_compute_speed_of_sound(pres, rho, gamma, pi_inf, alpha, c, alpha_rho)
                            if (hypoelasticity) c = sqrt(c*c + (4._wp/3._wp)*G_damaged/rho)

                            accel = accel_mag(j - 2, k - 2, l - 2)
                        end if
                    end if
                end if
            end if
            if (num_procs > 1) then
                #:for VAR in ['rho','pres','gamma','pi_inf','qv','c','accel']
                    tmp = ${VAR}$
                    call s_mpi_allreduce_sum(tmp, ${VAR}$)
                #:endfor

                do s = 1, num_vels
                    tmp = vel(s)
                    call s_mpi_allreduce_sum(tmp, vel(s))
                end do

                if (bubbles_euler) then
                    #:for VAR in ['alf','alfgr','nbub','nR(1)','nRdot(1)','M00','R(1)','Rdot(1)','ptilde','ptot']
                        tmp = ${VAR}$
                        call s_mpi_allreduce_sum(tmp, ${VAR}$)
                    #:endfor

                    if (qbmm) then
                        #:for VAR in ['varR','varV','M10','M01','M20','M02']
                            tmp = ${VAR}$
                            call s_mpi_allreduce_sum(tmp, ${VAR}$)
                        #:endfor
                    end if
                end if

                if (hypoelasticity) then
                    do s = 1, (num_dims*(num_dims + 1))/2
                        tmp = tau_e(s)
                        call s_mpi_allreduce_sum(tmp, tau_e(s))
                    end do
                end if

                if (cont_damage) then
                    tmp = damage_state
                    call s_mpi_allreduce_sum(tmp, damage_state)
                end if
            end if
            if (proc_rank == 0) then
                if (n == 0) then
                    if (bubbles_euler .and. (num_fluids <= 2)) then
                        if (qbmm) then
                            write (probe_unit(i), '(6x,f12.6,14f28.16)') nondim_time, rho, vel(1), pres, alf, R(1), Rdot(1), &
                                   & nR(1), nRdot(1), varR, varV, M10, M01, M20, M02
                        else
                            write (probe_unit(i), '(6x,f12.6,8f24.8)') nondim_time, rho, vel(1), pres, alf, R(1), Rdot(1), nR(1), &
                                   & nRdot(1)
                            ! ptilde, & ptot
                        end if
                    else if (bubbles_euler .and. (num_fluids == 3)) then
                        write (probe_unit(i), &
                               & '(6x,f12.6,f24.8,f24.8,f24.8,f24.8,f24.8,' // 'f24.8,f24.8,f24.8,f24.8,f24.8, f24.8)') &
                               & nondim_time, rho, vel(1), pres, alf, alfgr, nR(1), nRdot(1), R(1), Rdot(1), ptilde, ptot
                    else if (bubbles_euler .and. num_fluids == 4) then
                        write (probe_unit(i), &
                               & '(6x,f12.6,f24.8,f24.8,f24.8,f24.8,' // 'f24.8,f24.8,f24.8,f24.8,f24.8,f24.8,f24.8,f24.8,f24.8)') &
                               & nondim_time, q_cons_vf(1)%sf(j - 2, 0, 0), q_cons_vf(2)%sf(j - 2, 0, 0), q_cons_vf(3)%sf(j - 2, &
                               & 0, 0), q_cons_vf(4)%sf(j - 2, 0, 0), q_cons_vf(5)%sf(j - 2, 0, 0), q_cons_vf(6)%sf(j - 2, 0, 0), &
                               & q_cons_vf(7)%sf(j - 2, 0, 0), q_cons_vf(8)%sf(j - 2, 0, 0), q_cons_vf(9)%sf(j - 2, 0, 0), &
                               & q_cons_vf(10)%sf(j - 2, 0, 0), nbub, R(1), Rdot(1)
                    else if (hypoelasticity) then
                        write (probe_unit(i), '(6X,F12.6,F24.8,F24.8,F24.8,F24.8)') nondim_time, rho, vel(1), pres, tau_e(1)
                    else
                        write (probe_unit(i), '(6X,F12.6,F24.8,F24.8,F24.8)') nondim_time, rho, vel(1), pres
                    end if
                else if (p == 0) then
                    if (bubbles_euler) then
                        #:if not MFC_CASE_OPTIMIZATION or num_dims > 1
                            write (probe_unit(i), '(6X,10F24.8)') nondim_time, rho, vel(1), vel(2), pres, alf, nR(1), nRdot(1), &
                                   & R(1), Rdot(1)
                        #:endif
                    else if (hypoelasticity) then
                        #:if not MFC_CASE_OPTIMIZATION or num_dims > 1
                            write (probe_unit(i), '(6X,F12.6,F24.8,F24.8,F24.8,F24.8,' // 'F24.8,F24.8,F24.8)') nondim_time, rho, &
                                   & vel(1), vel(2), pres, tau_e(1), tau_e(2), tau_e(3)
                        #:endif
                    else
                        #:if not MFC_CASE_OPTIMIZATION or num_dims > 1
                            write (probe_unit(i), '(6X,F12.6,F24.8,F24.8,F24.8,F24.8)') nondim_time, rho, vel(1), vel(2), pres
                        #:endif
                    end if
                else
                    #:if not MFC_CASE_OPTIMIZATION or num_dims > 2
                        if (hypoelasticity) then
                            write (probe_unit(i), '(6X,F12.6,16F24.8)') nondim_time, rho, vel(1), vel(2), vel(3), pres, gamma, &
                                   & pi_inf, qv, c, accel, tau_e(1), tau_e(2), tau_e(3), tau_e(4), tau_e(5), tau_e(6)
                        else
                            write (probe_unit(i), &
                                   & '(6X,F12.6,F24.8,F24.8,F24.8,F24.8,' // 'F24.8,F24.8,F24.8,F24.8,F24.8,' // 'F24.8)') &
                                   & nondim_time, rho, vel(1), vel(2), vel(3), pres, gamma, pi_inf, qv, c, accel
                        end if
                    #:endif
                end if
            end if
        end do

    end subroutine s_write_probe_files

    !> Write footer with stability criteria extrema and run-time to the information file, then close it
    impure subroutine s_close_run_time_information_file

        real(wp)   :: run_time  !< Wall time since the file was opened (cpu_time overstates GPU runs)
        integer(8) :: c1, rate

        write (run_info_unit, '(A)') '    '
        write (run_info_unit, '(A)') ''

        if (proj_method) then
            write (run_info_unit, '(A,ES10.3)') 'AdvCFL Max: ', icfl_max
            write (run_info_unit, '(A,ES10.3)') 'AcCFL Max: ', acfl_max
            write (run_info_unit, '(A,I0)') 'PCG its Max: ', pcg_iters_max
            write (run_info_unit, '(A,ES10.3)') 'PCG res Max: ', pcg_res_max
        else
            write (run_info_unit, '(A,ES10.3)') 'ICFL Max: ', icfl_max
        end if
        if (surface_tension) write (run_info_unit, '(A,ES10.3)') 'CCFL Max: ', ccfl_max
        if (heat_conduction) write (run_info_unit, '(A,ES10.3)') 'TCFL Max: ', tcfl_max
        if (viscous) write (run_info_unit, '(A,ES10.3)') 'VCFL Max: ', vcfl_max
        if (viscous) write (run_info_unit, '(A,ES10.3)') 'Rc Min: ', Rc_min

        call system_clock(c1, rate)
        run_time = real(c1 - rt_clock0, wp)/real(max(rate, 1_8), wp)

        write (run_info_unit, '(A)') ''
        write (run_info_unit, '(A,I0,A)') 'Run-time: ', int(anint(run_time)), 's'
        write (run_info_unit, '(A)') '    '
        close (run_info_unit)

    end subroutine s_close_run_time_information_file

    !> Closes probe files
    impure subroutine s_close_probe_files

        integer :: i  !< Generic loop iterator

        do i = 1, num_probes
            close (probe_unit(i))
        end do

    end subroutine s_close_probe_files

    !> Initialize the data output module
    impure subroutine s_initialize_data_output_module

        integer :: i, m_ds, n_ds, p_ds

        if (run_time_info) then
            icfl_max = 0._wp
            acfl_max = 0._wp
            pcg_iters_max = 0
            pcg_res_max = 0._wp
            if (surface_tension) then
                ccfl_max = 0._wp
            end if
            if (heat_conduction) then
                tcfl_max = 0._wp
            end if
            if (viscous) then
                vcfl_max = 0._wp
                Rc_min = 1.e12_wp
            end if
        end if

        if (down_sample) then
            m_ds = int((m + 1)/down_sample_factor) - 1
            n_ds = int((n + 1)/down_sample_factor) - 1
            p_ds = int((p + 1)/down_sample_factor) - 1

            allocate (q_cons_temp_ds(1:sys_size))
            do i = 1, sys_size
                allocate (q_cons_temp_ds(i)%sf(-1:m_ds + 1,-1:n_ds + 1,-1:p_ds + 1))
            end do
        end if

    end subroutine s_initialize_data_output_module

    !> Module deallocation and/or disassociation procedures
    impure subroutine s_finalize_data_output_module

        integer :: i

        if (bubbles_lagrange .or. particles_lagrange) call s_close_lag_output()

        if (down_sample) then
            do i = 1, sys_size
                deallocate (q_cons_temp_ds(i)%sf)
            end do
            deallocate (q_cons_temp_ds)
        end if

    end subroutine s_finalize_data_output_module

    !> Create D/, open the Lagrangian output files, and write the initial output, from the restart point (save_count, qtime).
    impure subroutine s_initialize_lag_output(save_count, qtime)

        integer, intent(in)  :: save_count
        real(wp), intent(in) :: qtime

        call s_create_D_dir()

        if (bubbles_lagrange) then
            if (lag_params%write_void_evol) call s_open_void_evol
            if (lag_params%write_bubbles) then
                call s_open_lag_evol('bubble', merge(16, 24, precision == precision_single), [character(len=22)::'currentTime', &
                                     & 'particleID', 'x', 'y', 'z', 'coreVaporMass', 'coreVaporConcentration', 'radius', &
                                     & 'interfaceVelocity', 'corePressure'])
            end if
            if (lag_params%write_bubbles_stats) call s_open_lag_bubble_stats()
            if (save_count == 0) then
                call s_write_restart_lag_bubbles(save_count)  ! Needed for post_processing
                if (lag_params%write_void_evol) call s_write_void_evol(qtime, q_beta(bub_q_idx%alphaf)%sf, lag_params%charwidth)
            end if
            if (lag_params%write_bubbles) call s_write_lag_bubble_evol(qtime)
        else
            ! The evolution file is written every t_save; a restart resumes at the first multiple of t_save not before qtime
            next_write_time = 0._wp
            if (save_count > 0 .and. t_save > 0._wp) next_write_time = t_save*ceiling(qtime/t_save)
            if (particle_params%write_void_evol) call s_open_void_evol
            if (particle_params%write_particles) then
                call s_open_lag_evol('particle', merge(17, 25, precision == 1), [character(len=11)::'currentTime','particleID', &
                                     & 'x', 'y', 'z', 'Vx', 'Vy', 'Vz', 'Fp_x', 'Fp_y', 'Fp_z', 'radius', 'vFx_at_p', 'vFy_at_p', &
                                     & 'vFz_at_p', 'rhoF_at_p'])
            end if
            ! Particles are smeared onto the grid by now
            if (save_count == 0 .and. particle_params%write_void_evol) call s_write_void_evol(qtime, &
                & q_particles(part_q_idx%alphaf)%sf, particle_params%charwidth)
        end if

    end subroutine s_initialize_lag_output

    !> Append to the particle evolution file before an RK stage: at the first stage of t = 0, and at the last stage once mytime
    !! reaches the next t_save multiple.
    impure subroutine s_write_lag_particle_evol_if_due(stage)

        integer, intent(in) :: stage

        if (.not. particle_params%write_particles) return
        if (mytime == 0._wp .and. stage == 1) then
            call s_write_lag_particle_evol(mytime)
            next_write_time = next_write_time + t_save
        end if
        if (mytime >= next_write_time .and. stage == time_stepper) then
            call s_write_lag_particle_evol(mytime)
            next_write_time = next_write_time + t_save
        end if

    end subroutine s_write_lag_particle_evol_if_due

    !> Append the per-step Lagrangian output after the last RK stage commits the step.
    impure subroutine s_write_lag_step_output()

        if (bubbles_lagrange) then
            if (lag_params%write_void_evol) call s_write_void_evol(mytime, q_beta(bub_q_idx%alphaf)%sf, lag_params%charwidth)
            if (lag_params%write_bubbles) call s_write_lag_bubble_evol(mytime)
        else if (particle_params%write_void_evol) then
            call s_write_void_evol(mytime, q_particles(part_q_idx%alphaf)%sf, particle_params%charwidth)
        end if

    end subroutine s_write_lag_step_output

    !> Write the Lagrangian restart file, and the bubble statistics, for save save_count. The caller syncs the state to the host.
    impure subroutine s_write_lag_save_data(save_count)

        integer, intent(in) :: save_count

        if (bubbles_lagrange) then
            call s_write_restart_lag_bubbles(save_count)
            if (lag_params%write_bubbles_stats) call s_write_lag_bubble_stats()
        else
            call s_write_restart_lag_particles(save_count)
        end if

    end subroutine s_write_lag_save_data

    !> Close the Lagrangian output files.
    impure subroutine s_close_lag_output()

        logical :: void_evol, evol

        void_evol = merge(lag_params%write_void_evol, particle_params%write_void_evol, bubbles_lagrange)
        evol = merge(lag_params%write_bubbles, particle_params%write_particles, bubbles_lagrange)
        if (void_evol .and. proc_rank == 0) close (lag_void_unit)
        if (evol) close (lag_evol_unit)
        if (bubbles_lagrange .and. lag_params%write_bubbles_stats) close (lag_stats_unit)

    end subroutine s_close_lag_output

    !> Create case_dir/D on rank 0 if it does not exist.
    impure subroutine s_create_D_dir()

        character(LEN=path_len + 2*name_len) :: path_D_dir
        logical                              :: dir_exist

        if (proc_rank == 0) then
            path_D_dir = trim(case_dir) // '/D'
            call my_inquire(trim(path_D_dir), dir_exist)
            if (.not. dir_exist) call s_create_directory(trim(path_D_dir))
        end if
        call s_mpi_barrier()

    end subroutine s_create_D_dir

    !> Open this rank's evolution file D/lag_<lag_kind>_evol_<rank>.dat: on a fresh start replace it and write the column headers
    !! (first header width 14, the others width), on a restart append to it.
    impure subroutine s_open_lag_evol(lag_kind, width, headers)

        character(len=*), intent(in)               :: lag_kind
        integer, intent(in)                        :: width
        character(len=*), dimension(:), intent(in) :: headers
        character(LEN=path_len + 2*name_len)       :: file_loc
        character(LEN=32)                          :: FMT
        integer                                    :: save_count, i
        real(wp)                                   :: qtime

        write (file_loc, '(A,A,A,I0,A)') 'lag_', lag_kind, '_evol_', proc_rank, '.dat'
        file_loc = trim(case_dir) // '/D/' // trim(file_loc)

        call s_get_lag_restart_point(save_count, qtime)
        if (save_count > 0) then
            open (newunit=lag_evol_unit, FILE=trim(file_loc), form='formatted', position='append')
        else
            open (newunit=lag_evol_unit, FILE=trim(file_loc), form='formatted', position='rewind', status='replace')
            write (FMT, '(A,I0,A,I0,A,I0,A)') '(A', width, ',A14,', size(headers) - 2, 'A', width, ')'
            write (lag_evol_unit, FMT) (trim(headers(i)), i=1, size(headers))
        end if

    end subroutine s_open_lag_evol

    !> Open D/voidfraction.dat on rank 0, appending if it exists.
    impure subroutine s_open_void_evol

        character(LEN=path_len + 2*name_len) :: file_loc
        logical                              :: file_exist

        if (proc_rank == 0) then
            file_loc = trim(case_dir) // '/D/voidfraction.dat'
            call my_inquire(trim(file_loc), file_exist)
            if (.not. file_exist) then
                open (newunit=lag_void_unit, FILE=trim(file_loc), form='formatted', position='rewind')
            else
                open (newunit=lag_void_unit, FILE=trim(file_loc), form='formatted', position='append')
            end if
        end if

    end subroutine s_open_void_evol

    !> Append the cloud's average and maximum Lagrangian volume fraction 1 - alpha_f and its total volume at qtime to
    !! D/voidfraction.dat. The average is over the cells the cloud occupies only.
    impure subroutine s_write_void_evol(qtime, alpha_f, charwidth)

        real(wp), intent(in)                                                              :: qtime, charwidth
        real(stp), dimension(idwbuff(1)%beg:,idwbuff(2)%beg:,idwbuff(3)%beg:), intent(in) :: alpha_f
        real(wp)                                                                          :: volcell, voltot
        real(wp)                                                                          :: lag_void_max, lag_void_avg, lag_vol
        real(wp)                                                                          :: void_max_glb, void_avg_glb, vol_glb
        integer                                                                           :: i, j, k

        lag_void_max = 0._wp
        lag_void_avg = 0._wp
        lag_vol = 0._wp
        $:GPU_PARALLEL_LOOP(private='[volcell]', collapse=3, reduction='[[lag_vol, lag_void_avg], [lag_void_max]]', &
                            & reductionOp='[+, MAX]', copy='[lag_vol, lag_void_avg, lag_void_max]', copyin='[charwidth]')
        do k = 0, p
            do j = 0, n
                do i = 0, m
                    lag_void_max = max(lag_void_max, 1._wp - alpha_f(i, j, k))
                    call s_get_char_vol(i, j, k, charwidth, volcell)
                    if ((1._wp - alpha_f(i, j, k)) > void_stat_min) then
                        lag_void_avg = lag_void_avg + (1._wp - alpha_f(i, j, k))*volcell
                        lag_vol = lag_vol + volcell
                    end if
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

#ifdef MFC_MPI
        if (num_procs > 1) then
            call s_mpi_allreduce_max(lag_void_max, void_max_glb)
            lag_void_max = void_max_glb
            call s_mpi_allreduce_sum(lag_vol, vol_glb)
            lag_vol = vol_glb
            call s_mpi_allreduce_sum(lag_void_avg, void_avg_glb)
            lag_void_avg = void_avg_glb
        end if
#endif
        voltot = lag_void_avg
        if (lag_vol > 0._wp) lag_void_avg = lag_void_avg/lag_vol

        if (proc_rank == 0) then
            write (lag_void_unit, '(6X,4e24.8)') qtime, lag_void_avg, lag_void_max, voltot
        end if

    end subroutine s_write_void_evol

    !> Append each local particle's position, velocity, force, radius and fluid state at the particle to the evolution file.
    impure subroutine s_write_lag_particle_evol(qtime)

        real(wp), intent(in) :: qtime
        integer              :: k
        character(LEN=32)    :: FMT

        if (precision == 1) then
            FMT = "(ES17.8E3,I14,14ES17.8E3)"
        else
            FMT = "(ES25.16E3,I14,14ES25.16E3)"
        end if

        $:GPU_UPDATE(host='[lag_part_id, particle_pos, particle_vel, f_p, particle_rad, fluid_vel_at_particle, density_at_particle]')

        ! Cycle through list
        do k = 1, n_el_particles_loc
            write (lag_evol_unit, FMT) qtime, lag_part_id(k, 1), particle_pos(k, 1, 1), particle_pos(k, 2, 1), particle_pos(k, 3, &
                   & 1), particle_vel(k, 1, 1), particle_vel(k, 2, 1), particle_vel(k, 3, 1), f_p(k, 1), f_p(k, 2), f_p(k, 3), &
                   & particle_rad(k), fluid_vel_at_particle(k, 1), fluid_vel_at_particle(k, 2), fluid_vel_at_particle(k, 3), &
                   & density_at_particle(k)
        end do

    end subroutine s_write_lag_particle_evol

    !> Write on each time step the changes of the lagrangian bubbles.
    impure subroutine s_write_lag_bubble_evol(qtime)

        real(wp), intent(in) :: qtime
        integer              :: k
        character(LEN=25)    :: FMT

        if (precision == precision_single) then
            FMT = "(F16.8,I14,8F16.8)"
        else
            FMT = "(F24.16,I14,8F24.16)"
        end if

        $:GPU_UPDATE(host='[lag_id, mtn_pos, gas_p, gas_mv, gas_mg, intfc_rad, intfc_vel]')

        ! Cycle through list
        do k = 1, n_el_bubs_loc
            write (lag_evol_unit, FMT) qtime, lag_id(k, 1), mtn_pos(k, 1, 1), mtn_pos(k, 2, 1), mtn_pos(k, 3, 1), gas_mv(k, 1), &
                   & gas_mv(k, 1)/(gas_mv(k, 1) + gas_mg(k)), intfc_rad(k, 1), intfc_vel(k, 1), gas_p(k, 1)
        end do

    end subroutine s_write_lag_bubble_evol

    !> Open this rank's bubble statistics file D/stats_lag_bubbles_<rank>.dat, appending if it exists.
    impure subroutine s_open_lag_bubble_stats()

        character(LEN=path_len + 2*name_len) :: file_loc
        logical                              :: file_exist

        write (file_loc, '(A,I0,A)') 'stats_lag_bubbles_', proc_rank, '.dat'
        file_loc = trim(case_dir) // '/D/' // trim(file_loc)
        call my_inquire(trim(file_loc), file_exist)

        if (.not. file_exist) then
            open (newunit=lag_stats_unit, FILE=trim(file_loc), form='formatted', position='rewind')
            write (lag_stats_unit, *) 'proc_rank, particleID, x, y, z, Rmax_glb, Rmin_glb'
        else
            open (newunit=lag_stats_unit, FILE=trim(file_loc), form='formatted', position='append')
        end if

    end subroutine s_open_lag_bubble_stats

    !> Write the maximum and minimum radius of each bubble.
    impure subroutine s_write_lag_bubble_stats()

        integer                              :: k
        character(LEN=path_len + 2*name_len) :: file_loc
        character(LEN=20)                    :: FMT

        $:GPU_UPDATE(host='[Rmax_glb, Rmin_glb]')

        if (precision == precision_single) then
            FMT = "(I10,I14,5F16.8)"
        else
            FMT = "(I10,I14,5F24.16)"
        end if

        do k = 1, n_el_bubs_loc
            write (lag_stats_unit, FMT) proc_rank, lag_id(k, 1), mtn_pos(k, 1, 1), mtn_pos(k, 2, 1), mtn_pos(k, 3, 1), &
                   & Rmax_stats(k), Rmin_stats(k)
        end do

    end subroutine s_write_lag_bubble_stats

    !> Write the particles in this rank's physical domain to restart_data/lustre_lag_particles_<t_step>.dat, in the bubble column
    !! layout so post_process reads both.
    impure subroutine s_write_restart_lag_particles(t_step)

        integer, intent(in)                   :: t_step
        integer                               :: i, k, n_loc
        integer, dimension(3)                 :: cell
        real(wp), dimension(3)                :: s_loc
        real(wp), allocatable, dimension(:,:) :: io_data

        n_loc = count([(f_lag_entity_in_physical_domain(particle_pos(k,1:3,1)), k=1, n_el_particles_loc)])
        allocate (io_data(max(1, n_loc),1:lag_io_vars))
        io_data = 0._wp  ! Unused columns are written as zero

        i = 0
        do k = 1, n_el_particles_loc
            if (.not. f_lag_entity_in_physical_domain(particle_pos(k,1:3,1))) cycle
            i = i + 1
            io_data(i, 1) = real(lag_part_id(k, 1), wp)
            io_data(i,2:4) = particle_pos(k,1:3,1)
            io_data(i,5:7) = particle_posPrev(k,1:3,1)
            io_data(i,8:10) = particle_vel(k,1:3,1)
            io_data(i, 11) = particle_rad(k)
            ! Particle volume fraction in the host cell, located from the current position
            call s_locate_cell(particle_pos(k,1:3,1), cell, s_loc)
            io_data(i, 12) = 1._wp - q_particles(part_q_idx%alphaf)%sf(cell(1), cell(2), cell(3))
            ! Bubble column layout: R0 is the (constant) radius and the radius-ratio extremes are 1
            io_data(i, 13) = particle_rad(k)
            io_data(i,14:15) = 1._wp
            io_data(i,16:18) = fqs_fluct(k,1:3)  ! Drag-fluctuation state
            io_data(i, 19) = particle_mass(k)
            ! Seed as two 16-bit halves, exact in single and double precision
            io_data(i, 20) = real(ibits(particle_seed(k), 0, 16), wp)
            io_data(i, 21) = real(ibits(particle_seed(k), 16, 16), wp)
        end do

        call s_write_lag_restart('particles', t_step, io_data, n_loc)
        deallocate (io_data)

    end subroutine s_write_restart_lag_particles

    !> Write the bubbles in this rank's physical domain to restart_data/lag_bubbles_<t_step>.dat (parallel I/O only).
    impure subroutine s_write_restart_lag_bubbles(t_step)

        integer, intent(in)                   :: t_step
        integer                               :: i, k, n_loc
        real(wp), allocatable, dimension(:,:) :: io_data

        if (.not. parallel_io) return

        n_loc = count([(f_lag_entity_in_physical_domain(mtn_pos(k,1:3,1)), k=1, n_el_bubs_loc)])
        allocate (io_data(max(1, n_loc),1:lag_io_vars))

        i = 0
        do k = 1, n_el_bubs_loc
            if (.not. f_lag_entity_in_physical_domain(mtn_pos(k,1:3,1))) cycle
            i = i + 1
            io_data(i, 1) = real(lag_id(k, 1), wp)
            io_data(i,2:4) = mtn_pos(k,1:3,1)
            io_data(i,5:7) = mtn_posPrev(k,1:3,1)
            io_data(i,8:10) = mtn_vel(k,1:3,1)
            io_data(i, 11) = intfc_rad(k, 1)
            io_data(i, 12) = intfc_vel(k, 1)
            io_data(i, 13) = bub_R0(k)
            io_data(i, 14) = Rmax_stats(k)
            io_data(i, 15) = Rmin_stats(k)
            io_data(i, 16) = bub_dphidt(k)
            io_data(i, 17) = gas_p(k, 1)
            io_data(i, 18) = gas_mv(k, 1)
            io_data(i, 19) = gas_mg(k)
            io_data(i, 20) = gas_betaT(k)
            io_data(i, 21) = gas_betaC(k)
        end do

        call s_write_lag_restart('bubbles', t_step, io_data, n_loc)
        deallocate (io_data)

    end subroutine s_write_restart_lag_bubbles

    !> Write restart_data/lag_<lag_kind>_<t_step>.dat: a header (total count, time, dt, number of ranks, per-rank counts) followed
    !! by the lag_io_vars columns of every rank's entities, which the caller packs into io_data(1:n_loc, :).
    impure subroutine s_write_lag_restart(lag_kind, t_step, io_data, n_loc)

        character(len=*), intent(in)         :: lag_kind
        integer, intent(in)                  :: t_step, n_loc
        real(wp), dimension(:,:), intent(in) :: io_data

#ifdef MFC_MPI
        character(LEN=path_len + 2*name_len)   :: file_loc
        logical                                :: file_exist
        integer                                :: tot_part, ifile, ierr, view
        integer, dimension(MPI_STATUS_SIZE)    :: status
        integer(KIND=MPI_OFFSET_KIND)          :: disp
        integer, dimension(2)                  :: gsizes, lsizes, start_idx_part
        integer, dimension(num_procs)          :: proc_counts
        real(wp), dimension(1:1,1:lag_io_vars) :: dummy

        dummy = 0._wp
        lsizes(1) = n_loc
        lsizes(2) = lag_io_vars

        call MPI_ALLREDUCE(n_loc, tot_part, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
        call MPI_ALLGATHER(n_loc, 1, MPI_INTEGER, proc_counts, 1, MPI_INTEGER, MPI_COMM_WORLD, ierr)

        ! Starting row of this rank's entities
        call MPI_EXSCAN(lsizes(1), start_idx_part(1), 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
        if (proc_rank == 0) start_idx_part(1) = 0
        start_idx_part(2) = 0

        gsizes(1) = tot_part
        gsizes(2) = lag_io_vars

        write (file_loc, '(A,A,A,I0,A)') 'lag_', lag_kind, '_', t_step, '.dat'
        file_loc = trim(case_dir) // '/restart_data' // trim(mpiiofs) // trim(file_loc)

        if (proc_rank == 0) then
            ! Serial-I/O runs do not create restart_data
            call s_create_directory(trim(case_dir) // '/restart_data')
            inquire (FILE=trim(file_loc), EXIST=file_exist)
            if (file_exist) call MPI_FILE_DELETE(file_loc, mpi_info_int, ierr)
        end if
        call MPI_BARRIER(MPI_COMM_WORLD, ierr)

        if (proc_rank == 0) then
            call MPI_FILE_OPEN(MPI_COMM_SELF, file_loc, ior(MPI_MODE_WRONLY, MPI_MODE_CREATE), mpi_info_int, ifile, ierr)
            call s_check_mpi_file_open(ierr, file_loc)
            call MPI_FILE_WRITE(ifile, tot_part, 1, MPI_INTEGER, status, ierr)
            call MPI_FILE_WRITE(ifile, mytime, 1, mpi_p, status, ierr)
            call MPI_FILE_WRITE(ifile, dt, 1, mpi_p, status, ierr)
            call MPI_FILE_WRITE(ifile, num_procs, 1, MPI_INTEGER, status, ierr)
            call MPI_FILE_WRITE(ifile, proc_counts, num_procs, MPI_INTEGER, status, ierr)
            call MPI_FILE_CLOSE(ifile, ierr)
        end if
        call MPI_BARRIER(MPI_COMM_WORLD, ierr)

        if (n_loc > 0) then
            call MPI_TYPE_CREATE_SUBARRAY(2, gsizes, lsizes, start_idx_part, MPI_ORDER_FORTRAN, mpi_p, view, ierr)
        else
            call MPI_TYPE_CONTIGUOUS(0, mpi_p, view, ierr)
        end if
        call MPI_TYPE_COMMIT(view, ierr)

        call MPI_FILE_OPEN(MPI_COMM_WORLD, file_loc, ior(MPI_MODE_WRONLY, MPI_MODE_CREATE), mpi_info_int, ifile, ierr)
        call s_check_mpi_file_open(ierr, file_loc)

        ! Skip the header written by rank 0
        disp = int(sizeof(tot_part) + 2*sizeof(mytime) + sizeof(num_procs) + num_procs*sizeof(proc_counts(1)), MPI_OFFSET_KIND)
        call MPI_FILE_SET_VIEW(ifile, disp, mpi_p, view, 'native', mpi_info_int, ierr)

        if (n_loc > 0) then
            call MPI_FILE_WRITE_ALL(ifile, io_data(1:n_loc,:), lag_io_vars*n_loc, mpi_p, status, ierr)
        else
            call MPI_FILE_WRITE_ALL(ifile, dummy, 0, mpi_p, status, ierr)
        end if

        call MPI_FILE_CLOSE(ifile, ierr)
        call MPI_TYPE_FREE(view, ierr)

        call s_write_rank_cuts(t_step)
#endif

    end subroutine s_write_lag_restart

    !> Write restart_data/rank_cuts_<t_step>.dat, the first cell of each rank along x, y and z, for s_read_rank_cuts.
    impure subroutine s_write_rank_cuts(t_step)

        integer, intent(in) :: t_step

#ifdef MFC_MPI
        character(LEN=path_len + 2*name_len)  :: file_loc
        integer                               :: n_ranks(3), first_cell(3), iunit, i, ierr
        integer, dimension(3,0:num_procs - 1) :: first_cells

        if (amr .or. bc_io .or. file_per_process .or. .not. parallel_io) return

        first_cell = 0
        first_cell(1:num_dims) = start_idx
        call MPI_GATHER(first_cell, 3, MPI_INTEGER, first_cells, 3, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
        if (proc_rank /= 0) return

        n_ranks = 1
        if (num_procs > 1) then
            n_ranks(1:2) = [num_procs_x, num_procs_y]
            if (num_dims == 3) n_ranks(3) = num_procs_z
        end if

        write (file_loc, '(A,I0,A)') trim(case_dir) // '/restart_data' // trim(mpiiofs) // 'rank_cuts_', t_step, '.dat'
        open (newunit=iunit, file=trim(file_loc), status='replace', action='write')
        write (iunit, '(*(I0,1X))') n_ranks
        ! Ranks are numbered with z fastest, then y, then x
        write (iunit, '(*(I0,1X))') (first_cells(1, i*n_ranks(2)*n_ranks(3)), i=0, n_ranks(1) - 1), m_glb + 1
        write (iunit, '(*(I0,1X))') (first_cells(2, i*n_ranks(3)), i=0, n_ranks(2) - 1), n_glb + 1
        write (iunit, '(*(I0,1X))') (first_cells(3, i), i=0, n_ranks(3) - 1), p_glb + 1
        close (iunit)
#endif

    end subroutine s_write_rank_cuts

    !> Half-open ownership lo < v <= hi, so a probe on a rank face is sampled once, by the rank holding the cell the serial code
    !! samples (left of the face); the first rank in a direction also owns its lower face.
    logical function f_probe_owned(v, lo, hi, dir)

        real(wp), intent(in) :: v, lo, hi
        integer, intent(in)  :: dir
        logical              :: first

        first = num_procs == 1
        if (.not. first) first = proc_coords(dir) == 0
        f_probe_owned = v <= hi .and. (v > lo .or. (first .and. v >= lo))

    end function f_probe_owned

end module m_data_output
