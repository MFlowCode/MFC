!>
!! @file
!! @brief Contains program p_main

!> @brief Quasi-conservative, shock- and interface- capturing finite-volume scheme for the multicomponent Navier-Stokes equations.
program p_main

    use m_global_parameters
    use m_start_up
    use m_time_steppers
    use m_data_output, only: s_write_ib_history
    use m_nvtx

    implicit none

    integer                             :: t_step     !< Iterator for the time-stepping loop
    real(wp)                            :: time_avg, time_final
    real(wp)                            :: io_time_avg, io_time_final
    real(wp), allocatable, dimension(:) :: proc_time
    real(wp), allocatable, dimension(:) :: io_proc_time
    logical                             :: file_exists
    logical                             :: recut      !< Stop to restart with new rank cuts
    real(wp)                            :: start, finish
    integer                             :: nt
    integer                             :: last_save  !< Index of the last CFL-mode save

    call system_clock(COUNT=cpu_start, COUNT_RATE=cpu_rate)

    call nvtxStartRange("INIT")

    ! Initialize MPI
    call nvtxStartRange("INIT-MPI")
    call s_initialize_mpi_domain()
    call nvtxEndRange

    ! Initialize Modules
    call nvtxStartRange("INIT-MODULES")
    call s_initialize_modules()
    call nvtxEndRange

    allocate (proc_time(0:num_procs - 1))
    allocate (io_proc_time(0:num_procs - 1))

    call nvtxStartRange("INIT-GPU-VARS")
    call s_initialize_gpu_vars()
    call s_amr_start_fresh_blocks()
    call nvtxEndRange

    ! Setting the time-stepper to the first time-step mytime is set by s_initialize_modules
    if (cfl_dt) then
        t_step = 0
        t_step_start = 0
        last_save = n_start
    else
        t_step = t_step_start
    end if

    call nvtxEndRange  ! INIT

    ! Save the initial state so post_process sees the smeared particle volume fraction at t = 0. Fresh starts only: on a restart
    ! this would rewrite the checkpoint being restarted from. CFL runs restart from n_start, fixed-dt runs from t_step_start.
    if (particles_lagrange .and. merge(n_start, t_step_start, cfl_dt) == 0) then
        call nvtxStartRange("SAVE-INIT-PARTICLES")
        call s_save_data(t_step, start, finish, io_time_avg, nt)
        call nvtxEndRange  ! SAVE-INIT-PARTICLES
    end if

    call nvtxStartRange("SIMULATION-TIME-MARCH")
    ! Time-stepping Loop
    recut = .false.
    do
        if (cfl_dt) then
            if (mytime >= t_stop) then
                call s_save_performance_metrics(time_avg, time_final, io_time_avg, io_time_final, proc_time, io_proc_time, &
                                                & file_exists)
                exit
            end if
        else
            if (t_step == t_step_stop) then
                call s_save_performance_metrics(time_avg, time_final, io_time_avg, io_time_final, proc_time, io_proc_time, &
                                                & file_exists)
                exit
            end if
        end if

        call s_perform_time_step(t_step, time_avg)

        if (cfl_dt) then
            ! Save once per index; a mod(mytime, t_save) < dt test can refire on a restart and overwrite n_start
            if (int(mytime/t_save) > last_save .or. mytime >= t_stop) then
                call s_save_data(t_step, start, finish, io_time_avg, nt)
                last_save = int(mytime/t_save)
                call s_try_recut(t_step, recut)
            end if
        else
            if (mod(t_step - t_step_start, t_step_save) == 0 .or. t_step == t_step_stop) then
                call s_save_data(t_step, start, finish, io_time_avg, nt)
                call s_try_recut(t_step, recut)
            end if
        end if
        if (recut) exit

        call system_clock(cpu_end)
    end do

    ! Step N's IB force and heat records are written at the start of step N, which the loop never reaches for its last step
    call s_write_ib_history(t_step)

    call nvtxEndRange  ! Simulation

    deallocate (proc_time, io_proc_time)

    call nvtxStartRange("FINALIZE-MODULES")
    call s_finalize_modules()
    call nvtxEndRange
end program p_main
