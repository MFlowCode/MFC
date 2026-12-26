!>
!! @file
!! @brief Contains module m_start_up

#:include 'case.fpp'
#:include 'macros.fpp'

!> @brief Reads input files, loads initial conditions and grid data, and orchestrates solver initialization and finalization
module m_start_up

    use m_phase_timing, only: s_phase_tic, s_phase_toc, s_phase_step_tic, s_phase_step_toc, s_phase_report, PH_REGRID
    use m_derived_types
    use m_global_parameters
    use m_mpi_proxy
    use m_mpi_common
    use m_variables_conversion
    use m_eos
    use m_weno
    use m_muscl
    use m_thinc
    use m_riemann_solvers
    use m_cbc
    use m_boundary_common
    use m_boundary_io
    use m_acoustic_src
    use m_rhs
    use m_pressure_relaxation, only: s_report_pressure_relaxation
    use m_chemistry
    use m_data_output
    use m_time_steppers
    use m_qbmm
    use m_derived_variables
    use m_hypoelastic
    use m_phase_change
    use m_viscous
    use m_bubbles_EE
    use m_bubbles_EL
    use m_particles_EL
    use m_euler_lagrange
    use m_load_balance, only: f_load_balance_on, s_balance_rank_cuts, s_record_step_time, f_steps_slowed, s_move_rank_cuts, &
        & f_cuts_path, fastest_step
    use ieee_arithmetic
    use m_helper_basic
    use m_helper

    $:USE_GPU_MODULE()

    use m_nvtx
    use m_ibm
    use m_ib_patches
    use m_model
    use m_collisions
    use m_compile_specific
    use m_checker_common
    use m_checker
    use m_surface_tension
    use m_body_forces
    use m_sim_helpers
    use m_igr
    use m_projection
    use m_amr, only: amr_maxc_fit, s_initialize_amr_module, s_populate_amr_fine, s_finalize_amr_module, s_amr_setup_ib, &
        & s_amr_ib_tcond_restart
    use m_amr_regrid, only: s_amr_regrid
    use m_amr_state, only: amr_q0, s_amr_bind_coarse
    use m_amr_stage, only: s_amr_relax_fine, s_amr_apply_ic_patches, s_amr_acoustic_rows, s_amr_lag_init, s_amr_lag_refresh
    use m_amr_restart, only: s_write_amr_restart, s_read_amr_restart
    use m_amr_registers, only: s_initialize_amr_registers, s_finalize_amr_registers
    use m_constants, only: model_eqns_6eq, time_stepper_rk1, time_stepper_rk2, time_stepper_rk3, recon_type_weno, &
        & recon_type_muscl, ib_state_nfields, coupling_four_way

    implicit none

    private; public :: s_read_input_file, s_check_input_file, s_read_data_files, s_read_serial_data_files, &
        & s_read_parallel_data_files, s_initialize_internal_energy_equations, s_initialize_modules, s_initialize_gpu_vars, &
        & s_amr_start_fresh_blocks, s_initialize_mpi_domain, s_finalize_modules, s_perform_time_step, s_save_data, &
        & s_save_performance_metrics, s_try_recut

    type(scalar_field), allocatable, dimension(:) :: q_cons_temp
    real(wp)                                      :: dt_init

    !> AMR: the fine level was prolonged from level 0 at start-up (no restart file), so the first step regrids onto the initial
    !! features
    logical :: amr_fresh_start = .false.
    logical :: new_rank_cuts = .false.  !< The restart uses other rank cuts than the run that wrote the save

contains

    !> Read data files. Dispatch subroutine that replaces procedure pointer.
    impure subroutine s_read_data_files(q_cons_vf)

        type(scalar_field), dimension(sys_size), intent(inout) :: q_cons_vf

        if (.not. parallel_io) then
            call s_read_serial_data_files(q_cons_vf)
        else
            call s_read_parallel_data_files(q_cons_vf)
        end if

    end subroutine s_read_data_files

    !> Verify the input file exists and read it
    impure subroutine s_read_input_file

        character(LEN=name_len), parameter :: file_path = './simulation.inp'
        logical                            :: file_exist  !< Logical used to check the existence of the input file
        integer                            :: iostatus
        ! Integer to check iostat of file read

        character(len=1000) :: line

        #:include 'generated_namelist.fpp'

        inquire (FILE=trim(file_path), EXIST=file_exist)

        if (file_exist) then
            open (1, FILE=trim(file_path), form='formatted', ACTION='read', STATUS='old')
            read (1, NML=user_inputs, iostat=iostatus)

            if (iostatus /= 0) then
                backspace (1)
                read (1, fmt='(A)') line
                print *, 'Invalid line in namelist: ' // trim(line)
                call s_mpi_abort('Invalid line in simulation.inp. It is ' // 'likely due to a datatype mismatch. Exiting.')
            end if

            close (1)

            if (bf_x .or. bf_y .or. bf_z .or. bf_spatial_support .or. any(mean_dpdx /= 0._wp) &
                & .or. any(.not. f_is_default(mean_mflux)) .or. mean_qdot /= 0._wp .or. .not. f_is_default(mean_temp)) then
                bodyForces = .true.
            end if

            m_glb = m
            n_glb = n
            p_glb = p

            call s_update_cell_bounds(cells_bounds, m, n, p)

            if (cfl_adap_dt .or. cfl_const_dt) cfl_dt = .true.

            if (any((/bc_x%beg, bc_x%end, bc_y%beg, bc_y%end, bc_z%beg, bc_z%end/) == -17) .or. num_bc_patches > 0) then
                bc_io = .true.
            end if

            if (bc_x%beg == BC_PERIODIC .and. bc_x%end == BC_PERIODIC) periodic_bc(1) = .true.
            if (bc_y%beg == BC_PERIODIC .and. bc_y%end == BC_PERIODIC) periodic_bc(2) = .true.
            if (bc_z%beg == BC_PERIODIC .and. bc_z%end == BC_PERIODIC) periodic_bc(3) = .true.
        else
            call s_mpi_abort(trim(file_path) // ' is missing. Exiting.')
        end if

    end subroutine s_read_input_file

    !> Validate that all user-provided inputs form a consistent simulation configuration
    impure subroutine s_check_input_file

        character(LEN=path_len) :: file_path
        logical                 :: file_exist

        file_path = trim(case_dir) // '/.'

        call my_inquire(file_path, file_exist)

        if (file_exist .neqv. .true.) then
            call s_mpi_abort(trim(file_path) // ' is missing. Exiting.')
        end if

        call s_check_inputs_common(check_total_cells=.false., n_global=0_8)
        call s_check_inputs()

    end subroutine s_check_input_file

    !> Read serial initial condition and grid data files and compute cell-width distributions
    impure subroutine s_read_serial_data_files(q_cons_vf)

        type(scalar_field), dimension(sys_size), intent(inout) :: q_cons_vf
        character(LEN=path_len + 2*name_len) :: t_step_dir  !< Relative path to the starting time-step directory
        character(LEN=path_len + 3*name_len) :: file_path   !< Relative path to the grid and conservative variables data files
        logical :: file_exist                               !< Logical used to check the existence of the input file
        integer :: i, r

        if (cfl_dt) then
            write (t_step_dir, '(A,I0,A,I0)') trim(case_dir) // '/p_all/p', proc_rank, '/', n_start
        else
            write (t_step_dir, '(A,I0,A,I0)') trim(case_dir) // '/p_all/p', proc_rank, '/', t_step_start
        end if

        file_path = trim(t_step_dir) // '/.'
        call my_inquire(file_path, file_exist)

        if (file_exist .neqv. .true.) then
            call s_mpi_abort(trim(file_path) // ' is missing. Exiting.')
        end if

        if (bc_io) then
            call s_read_serial_boundary_condition_files(t_step_dir, bc_type)
        else
            call s_assign_default_bc_type(bc_type)
        end if

        file_path = trim(t_step_dir) // '/x_cb.dat'

        inquire (FILE=trim(file_path), EXIST=file_exist)

        if (file_exist) then
            open (2, FILE=trim(file_path), form='unformatted', ACTION='read', STATUS='old')
            read (2) x_cb(-1:m); close (2)
        else
            call s_mpi_abort(trim(file_path) // ' is missing. Exiting.')
        end if

        dx(0:m) = x_cb(0:m) - x_cb(-1:m - 1)
        x_cc(0:m) = x_cb(-1:m - 1) + dx(0:m)/2._wp

        if (n > 0) then
            file_path = trim(t_step_dir) // '/y_cb.dat'

            inquire (FILE=trim(file_path), EXIST=file_exist)

            if (file_exist) then
                open (2, FILE=trim(file_path), form='unformatted', ACTION='read', STATUS='old')
                read (2) y_cb(-1:n); close (2)
            else
                call s_mpi_abort(trim(file_path) // ' is missing. Exiting.')
            end if

            dy(0:n) = y_cb(0:n) - y_cb(-1:n - 1)
            y_cc(0:n) = y_cb(-1:n - 1) + dy(0:n)/2._wp
        end if

        if (p > 0) then
            file_path = trim(t_step_dir) // '/z_cb.dat'

            inquire (FILE=trim(file_path), EXIST=file_exist)

            if (file_exist) then
                open (2, FILE=trim(file_path), form='unformatted', ACTION='read', STATUS='old')
                read (2) z_cb(-1:p); close (2)
            else
                call s_mpi_abort(trim(file_path) // ' is missing. Exiting.')
            end if

            dz(0:p) = z_cb(0:p) - z_cb(-1:p - 1)
            z_cc(0:p) = z_cb(-1:p - 1) + dz(0:p)/2._wp
        end if

        do i = 1, sys_size
            write (file_path, '(A,I0,A)') trim(t_step_dir) // '/q_cons_vf', i, '.dat'
            inquire (FILE=trim(file_path), EXIST=file_exist)
            if (file_exist) then
                open (2, FILE=trim(file_path), form='unformatted', ACTION='read', STATUS='old')
                read (2) q_cons_vf(i)%sf(0:m,0:n,0:p); close (2)
            else
                call s_mpi_abort(trim(file_path) // ' is missing. Exiting.')
            end if
        end do

        if (bubbles_euler .or. hypoelasticity) then
            ! Read pb and mv for non-polytropic qbmm
            if (qbmm .and. .not. polytropic) then
                do i = 1, nb
                    do r = 1, nnode
                        write (file_path, '(A,I0,A)') trim(t_step_dir) // '/pb', sys_size + (i - 1)*nnode + r, '.dat'
                        inquire (FILE=trim(file_path), EXIST=file_exist)
                        if (file_exist) then
                            open (2, FILE=trim(file_path), form='unformatted', ACTION='read', STATUS='old')
                            read (2) pb_ts(1)%sf(0:m,0:n,0:p,r, i); close (2)
                        else
                            call s_mpi_abort(trim(file_path) // ' is missing. Exiting.')
                        end if
                    end do
                end do
                do i = 1, nb
                    do r = 1, nnode
                        write (file_path, '(A,I0,A)') trim(t_step_dir) // '/mv', sys_size + (i - 1)*nnode + r, '.dat'
                        inquire (FILE=trim(file_path), EXIST=file_exist)
                        if (file_exist) then
                            open (2, FILE=trim(file_path), form='unformatted', ACTION='read', STATUS='old')
                            read (2) mv_ts(1)%sf(0:m,0:n,0:p,r, i); close (2)
                        else
                            call s_mpi_abort(trim(file_path) // ' is missing. Exiting.')
                        end if
                    end do
                end do
            end if
        end if

    end subroutine s_read_serial_data_files

    !> Read parallel initial condition and grid data files via MPI I/O
    impure subroutine s_read_parallel_data_files(q_cons_vf)

        type(scalar_field), dimension(sys_size), intent(inout) :: q_cons_vf

#ifdef MFC_MPI
        real(wp), allocatable, dimension(:)  :: x_cb_glb, y_cb_glb, z_cb_glb
        integer                              :: ifile, ierr, data_size
        integer, dimension(MPI_STATUS_SIZE)  :: status
        integer(KIND=MPI_OFFSET_KIND)        :: disp
        integer(KIND=MPI_OFFSET_KIND)        :: m_MOK, n_MOK, p_MOK
        integer(KIND=MPI_OFFSET_KIND)        :: STP_MOK, var_MOK
        integer(KIND=MPI_OFFSET_KIND)        :: MOK
        character(LEN=path_len + 2*name_len) :: file_loc
        logical                              :: file_exist
        character(len=10)                    :: t_step_start_string
        integer                              :: i, j
        integer(KIND=MPI_OFFSET_KIND)        :: nvars_MOK  !< variables read per cell

        ! Downsampled data variables
        integer :: m_ds, n_ds, p_ds
        integer :: m_glb_ds, n_glb_ds, p_glb_ds

        allocate (x_cb_glb(-1:m_glb))
        allocate (y_cb_glb(-1:n_glb))
        allocate (z_cb_glb(-1:p_glb))

        file_loc = trim(case_dir) // '/restart_data' // trim(mpiiofs) // 'x_cb.dat'
        inquire (FILE=trim(file_loc), EXIST=file_exist)

        if (down_sample) then
            m_ds = int((m + 1)/down_sample_factor) - 1
            n_ds = int((n + 1)/down_sample_factor) - 1
            p_ds = int((p + 1)/down_sample_factor) - 1

            m_glb_ds = int((m_glb + 1)/down_sample_factor) - 1
            n_glb_ds = int((n_glb + 1)/down_sample_factor) - 1
            p_glb_ds = int((p_glb + 1)/down_sample_factor) - 1
        end if

        if (file_exist) then
            data_size = m_glb + 2
            call MPI_FILE_OPEN(MPI_COMM_WORLD, file_loc, MPI_MODE_RDONLY, mpi_info_int, ifile, ierr)
            call s_check_mpi_file_open(ierr, file_loc)
            call MPI_FILE_READ(ifile, x_cb_glb, data_size, mpi_p, status, ierr)
            call MPI_FILE_CLOSE(ifile, ierr)
        else
            call s_mpi_abort('File ' // trim(file_loc) // ' is missing. Exiting.')
        end if

        call s_apply_grid_from_global_dim(x_cb_glb, m_glb, m, start_idx(1), bc_x%beg, bc_x%end, buff_size, buff_size, buff_size, &
                                          & buff_size, x_cb, x_cc, dx)

        if (n > 0) then
            file_loc = trim(case_dir) // '/restart_data' // trim(mpiiofs) // 'y_cb.dat'
            inquire (FILE=trim(file_loc), EXIST=file_exist)

            if (file_exist) then
                data_size = n_glb + 2
                call MPI_FILE_OPEN(MPI_COMM_WORLD, file_loc, MPI_MODE_RDONLY, mpi_info_int, ifile, ierr)
                call s_check_mpi_file_open(ierr, file_loc)
                call MPI_FILE_READ(ifile, y_cb_glb, data_size, mpi_p, status, ierr)
                call MPI_FILE_CLOSE(ifile, ierr)
            else
                call s_mpi_abort('File ' // trim(file_loc) // ' is missing. Exiting.')
            end if

            call s_apply_grid_from_global_dim(y_cb_glb, n_glb, n, start_idx(2), bc_y%beg, bc_y%end, buff_size, buff_size, &
                                              & buff_size, buff_size, y_cb, y_cc, dy)

            if (p > 0) then
                file_loc = trim(case_dir) // '/restart_data' // trim(mpiiofs) // 'z_cb.dat'
                inquire (FILE=trim(file_loc), EXIST=file_exist)

                if (file_exist) then
                    data_size = p_glb + 2
                    call MPI_FILE_OPEN(MPI_COMM_WORLD, file_loc, MPI_MODE_RDONLY, mpi_info_int, ifile, ierr)
                    call s_check_mpi_file_open(ierr, file_loc)
                    call MPI_FILE_READ(ifile, z_cb_glb, data_size, mpi_p, status, ierr)
                    call MPI_FILE_CLOSE(ifile, ierr)
                else
                    call s_mpi_abort('File ' // trim(file_loc) // 'is missing. Exiting.')
                end if

                call s_apply_grid_from_global_dim(z_cb_glb, p_glb, p, start_idx(3), bc_z%beg, bc_z%end, buff_size, buff_size, &
                                                  & buff_size, buff_size, z_cb, z_cc, dz)
            end if
        end if

        nvars_MOK = int(sys_size, MPI_OFFSET_KIND)
        if ((bubbles_euler .or. hypoelasticity) .and. qbmm .and. .not. polytropic) nvars_MOK = nvars_MOK + 2*nb*nnode

        if (file_per_process) then
            if (cfl_dt) then
                call s_int_to_str(n_start, t_step_start_string)
                write (file_loc, '(I0,A1,I7.7,A)') n_start, '_', proc_rank, '.dat'
            else
                call s_int_to_str(t_step_start, t_step_start_string)
                write (file_loc, '(I0,A1,I7.7,A)') t_step_start, '_', proc_rank, '.dat'
            end if
            file_loc = trim(case_dir) // '/restart_data/lustre_' // trim(t_step_start_string) // trim(mpiiofs) // trim(file_loc)
            inquire (FILE=trim(file_loc), EXIST=file_exist)

            if (file_exist) then
                call MPI_FILE_OPEN(MPI_COMM_SELF, file_loc, MPI_MODE_RDONLY, mpi_info_int, ifile, ierr)
                call s_check_mpi_file_open(ierr, file_loc)

                if (down_sample) then
                    call s_initialize_mpi_data_ds(m_ds, n_ds, p_ds)
                else
                    if (ib) then
                        call s_initialize_mpi_data(q_cons_vf, ib_markers=ib_markers, ib_mpi_data=MPI_IO_IB_DATA, &
                                                   & qbmm_pb=pb_ts(1), qbmm_mv=mv_ts(1))
                    else
                        call s_initialize_mpi_data(q_cons_vf, qbmm_pb=pb_ts(1), qbmm_mv=mv_ts(1))
                    end if
                end if

                if (down_sample) then
                    data_size = (m_ds + 3)*(n_ds + 3)*(p_ds + 3)
                else
                    data_size = (m + 1)*(n + 1)*(p + 1)
                end if
                call s_check_restart_file_size(ifile, file_loc, int(data_size, MPI_OFFSET_KIND)*int(storage_size(0._stp)/8, &
                                               & MPI_OFFSET_KIND)*nvars_MOK)

                if (bubbles_euler .or. hypoelasticity) then
                    do i = 1, sys_size
                        call MPI_FILE_READ(ifile, MPI_IO_DATA%var(i)%sf(:,:,:), data_size*mpi_io_type, mpi_io_p, status, ierr)
                    end do
                    ! Read pb and mv for non-polytropic qbmm
                    if (qbmm .and. .not. polytropic) then
                        do i = sys_size + 1, sys_size + 2*nb*nnode
                            call MPI_FILE_READ(ifile, MPI_IO_DATA%var(i)%sf(:,:,:), data_size*mpi_io_type, mpi_io_p, status, ierr)
                        end do
                    end if
                else
                    if (down_sample) then
                        do i = 1, sys_size
                            call MPI_FILE_READ(ifile, q_cons_temp(i)%sf, data_size*mpi_io_type, mpi_io_p, status, ierr)
                        end do
                    else
                        do i = 1, sys_size
                            call MPI_FILE_READ(ifile, MPI_IO_DATA%var(i)%sf(:,:,:), data_size*mpi_io_type, mpi_io_p, status, ierr)
                        end do
                    end if
                end if

                call s_mpi_barrier()

                call MPI_FILE_CLOSE(ifile, ierr)
            else
                call s_mpi_abort('File ' // trim(file_loc) // ' is missing. Exiting.')
            end if
        else
            if (cfl_dt) then
                write (file_loc, '(I0,A)') n_start, '.dat'
            else
                write (file_loc, '(I0,A)') t_step_start, '.dat'
            end if
            file_loc = trim(case_dir) // '/restart_data' // trim(mpiiofs) // trim(file_loc)
            inquire (FILE=trim(file_loc), EXIST=file_exist)

            if (file_exist) then
                call MPI_FILE_OPEN(MPI_COMM_WORLD, file_loc, MPI_MODE_RDONLY, mpi_info_int, ifile, ierr)
                call s_check_mpi_file_open(ierr, file_loc)

                if (ib) then
                    call s_initialize_mpi_data(q_cons_vf, ib_markers=ib_markers, ib_mpi_data=MPI_IO_IB_DATA, qbmm_pb=pb_ts(1), &
                                               & qbmm_mv=mv_ts(1))
                else
                    call s_initialize_mpi_data(q_cons_vf, qbmm_pb=pb_ts(1), qbmm_mv=mv_ts(1))
                end if

                data_size = (m + 1)*(n + 1)*(p + 1)

                m_MOK = int(m_glb + 1, MPI_OFFSET_KIND)
                n_MOK = int(n_glb + 1, MPI_OFFSET_KIND)
                p_MOK = int(p_glb + 1, MPI_OFFSET_KIND)
                STP_MOK = int(storage_size(0._stp)/8, MPI_OFFSET_KIND)
                MOK = int(1._wp, MPI_OFFSET_KIND)
                call s_check_restart_file_size(ifile, file_loc, m_MOK*max(MOK, n_MOK)*max(MOK, p_MOK)*STP_MOK*nvars_MOK)

                if (bubbles_euler .or. hypoelasticity) then
                    do i = 1, sys_size
                        var_MOK = int(i, MPI_OFFSET_KIND)
                        disp = m_MOK*max(MOK, n_MOK)*max(MOK, p_MOK)*STP_MOK*(var_MOK - 1)

                        call MPI_FILE_SET_VIEW(ifile, disp, mpi_io_p, MPI_IO_DATA%view(i), 'native', mpi_info_int, ierr)
                        call MPI_FILE_READ(ifile, MPI_IO_DATA%var(i)%sf(:,:,:), data_size*mpi_io_type, mpi_io_p, status, ierr)
                    end do
                    ! Read pb and mv for non-polytropic qbmm
                    if (qbmm .and. .not. polytropic) then
                        do i = sys_size + 1, sys_size + 2*nb*nnode
                            var_MOK = int(i, MPI_OFFSET_KIND)
                            disp = m_MOK*max(MOK, n_MOK)*max(MOK, p_MOK)*STP_MOK*(var_MOK - 1)

                            call MPI_FILE_SET_VIEW(ifile, disp, mpi_io_p, MPI_IO_DATA%view(i), 'native', mpi_info_int, ierr)
                            call MPI_FILE_READ(ifile, MPI_IO_DATA%var(i)%sf(:,:,:), data_size*mpi_io_type, mpi_io_p, status, ierr)
                        end do
                    end if
                else
                    do i = 1, sys_size
                        var_MOK = int(i, MPI_OFFSET_KIND)

                        disp = m_MOK*max(MOK, n_MOK)*max(MOK, p_MOK)*STP_MOK*(var_MOK - 1)

                        call MPI_FILE_SET_VIEW(ifile, disp, mpi_io_p, MPI_IO_DATA%view(i), 'native', mpi_info_int, ierr)
                        call MPI_FILE_READ_ALL(ifile, MPI_IO_DATA%var(i)%sf(:,:,:), data_size*mpi_io_type, mpi_io_p, status, ierr)
                    end do
                end if

                call s_mpi_barrier()

                call MPI_FILE_CLOSE(ifile, ierr)
            else
                call s_mpi_abort('File ' // trim(file_loc) // ' is missing. Exiting.')
            end if
        end if

        deallocate (x_cb_glb, y_cb_glb, z_cb_glb)

        if (bc_io) then
            call s_read_parallel_boundary_condition_files(bc_type)
        else
            call s_assign_default_bc_type(bc_type)
        end if
#endif

    end subroutine s_read_parallel_data_files

#ifdef MFC_MPI
    !> Abort if an open restart file holds fewer bytes than are about to be read from it, as a job killed while writing it leaves.
    !! MPI reads past the end return short without an error, so the missing tail would come back as garbage.
    impure subroutine s_check_restart_file_size(ifile, file_loc, expected_bytes)

        integer, intent(in)                       :: ifile
        character(len=*), intent(in)              :: file_loc
        integer(KIND=MPI_OFFSET_KIND), intent(in) :: expected_bytes
        integer(KIND=MPI_OFFSET_KIND)             :: file_bytes
        integer                                   :: ierr
        character(len=64)                         :: sizes

        call MPI_FILE_GET_SIZE(ifile, file_bytes, ierr)
        if (ierr /= MPI_SUCCESS) call s_mpi_abort('MPI_FILE_GET_SIZE failed on ' // trim(file_loc) // '. Exiting.')
        if (file_bytes < expected_bytes) then
            write (sizes, '(I0," bytes but ",I0)') file_bytes, expected_bytes
            call s_mpi_abort('Restart file ' // trim(file_loc) // ' holds ' // trim(sizes) // ' are expected. It is ' &
                             & // 'truncated, e.g. by a job killed while writing it; restart from an earlier step.')
        end if

    end subroutine s_check_restart_file_size
#endif

    !> Initialize internal-energy equations from phase mass, mixture momentum, and total energy
    subroutine s_initialize_internal_energy_equations(v_vf)

        type(scalar_field), dimension(sys_size), intent(inout) :: v_vf
        real(wp)                                               :: rho
        real(wp)                                               :: dyn_pres
        real(wp)                                               :: gamma
        real(wp)                                               :: pi_inf
        real(wp)                                               :: qv
        real(wp), dimension(2)                                 :: Re
        real(wp)                                               :: pres, T
        real(wp)                                               :: alpha_i, alpha_rho_i, e_i
        integer                                                :: i, j, k, l, c
        real(wp), dimension(num_species)                       :: rhoYks
        real(wp)                                               :: pres_mag

        pres_mag = 0._wp

        T = dflt_T_guess

        do j = 0, m
            do k = 0, n
                do l = 0, p
                    call s_convert_to_mixture_variables(v_vf, j, k, l, rho, gamma, pi_inf, qv, Re)

                    dyn_pres = 0._wp
                    do i = eqn_idx%mom%beg, eqn_idx%mom%end
                        dyn_pres = dyn_pres + 5.e-1_wp*v_vf(i)%sf(j, k, l)*v_vf(i)%sf(j, k, l)/max(rho, sgm_eps)
                    end do

                    if (chemistry) then
                        do c = 1, num_species
                            rhoYks(c) = v_vf(eqn_idx%species%beg + c - 1)%sf(j, k, l)
                        end do
                    end if

                    if (mhd) then
                        if (n == 0) then
                            pres_mag = 0.5_wp*(Bx0**2 + v_vf(eqn_idx%B%beg)%sf(j, k, l)**2 + v_vf(eqn_idx%B%beg + 1)%sf(j, k, l)**2)
                        else
                            pres_mag = 0.5_wp*(v_vf(eqn_idx%B%beg)%sf(j, k, l)**2 + v_vf(eqn_idx%B%beg + 1)%sf(j, k, &
                                               & l)**2 + v_vf(eqn_idx%B%beg + 2)%sf(j, k, l)**2)
                        end if
                    end if

                    call s_compute_pressure(v_vf(eqn_idx%E)%sf(j, k, l), 0._stp, dyn_pres, pi_inf, gamma, rho, qv, rhoYks, pres, &
                                            & T, pres_mag=pres_mag)

                    do i = 1, num_fluids
                        alpha_i = v_vf(i + eqn_idx%adv%beg - 1)%sf(j, k, l)
                        alpha_rho_i = v_vf(i + eqn_idx%cont%beg - 1)%sf(j, k, l)
                        call s_phase_internal_energy(pres, alpha_i, alpha_rho_i, i, e_i)
                        v_vf(i + eqn_idx%int_en%beg - 1)%sf(j, k, l) = e_i
                    end do
                end do
            end do
        end do

    end subroutine s_initialize_internal_energy_equations

    !> Advance the simulation by one time step, handling CFL-based dt and time-stepper dispatch
    impure subroutine s_perform_time_step(t_step, time_avg)

        integer, intent(inout)  :: t_step
        real(wp), intent(inout) :: time_avg
        integer                 :: i, eta_hh, eta_mm, eta_ss
        real(wp)                :: eta_sec
        real(wp)                :: dt_floor
        character(len=8)        :: lim_str  !< Time-step limiter tag, e.g. ' (ICFL)'

        call s_phase_step_tic()
        if (t_step == t_step_start) then
            call s_amr_check_fixed_dt()
            call s_check_fixed_dt_viscous()
            if (amr_regrid_int > 0) call s_amr_check_fixed_dt(reach=.true.)
        end if
        if (cfl_dt) then
            if (cfl_const_dt .and. t_step == 0) call s_compute_dt()

            if (cfl_adap_dt) call s_compute_dt()

            if (t_step == 0) dt_init = dt

            ! the collision restriction deliberately drops dt to collision_time/collision_temporal_resolution, so lower the
            ! runaway-dt abort threshold below that cap when it is enabled
            dt_floor = 1.e-3_wp*dt_init
            if (collision_model > 0 .and. collision_temporal_resolution > 0) then
                dt_floor = min(dt_floor, 1.e-3_wp*collision_time/real(collision_temporal_resolution, wp))
            end if

            if (dt < dt_floor .and. cfl_adap_dt .and. proc_rank == 0) then
                print *, "Delta t = ", dt, " limited by ", dt_limiter
                call s_mpi_abort("Delta t has become too small")
            end if
        end if

        ! Land exactly on t_stop. A fixed dt already lands on t_step_stop by step count; trimming it to t_step_stop*dt - mytime
        ! would only change the run's last dt by round-off, which a run continuing past that step does not see
        if (cfl_dt) then
            if ((mytime + dt) >= t_stop) then
                dt = t_stop - mytime
                $:GPU_UPDATE(device='[dt]')
            end if
        end if

        if (cfl_dt) then
            if (proc_rank == 0 .and. mod(t_step - t_step_start, t_step_print) == 0) then
                eta_sec = wall_time_avg*(t_stop - mytime)/max(dt, tiny(dt))
                eta_hh = int(eta_sec)/3600
                eta_mm = mod(int(eta_sec), 3600)/60
                eta_ss = mod(int(eta_sec), 60)
                lim_str = ''
                if (cfl_adap_dt) lim_str = ' (' // dt_limiter // ')'
                print '(" [", I3, "%] t = ", ES11.4, " dt = ", ES11.4, A, " @ step ", I0, " t/step ", ES9.2, "s (avg ", ES9.2, "s) ETA ", I0, ":", I2.2, ":", I2.2)', &
                    & int(ceiling(100._wp*(mytime/t_stop))), mytime, dt, trim(lim_str), t_step, wall_time, wall_time_avg, eta_hh, &
                    & eta_mm, eta_ss
            end if
        else
            if (proc_rank == 0 .and. mod(t_step - t_step_start, t_step_print) == 0) then
                eta_sec = wall_time_avg*real(t_step_stop - t_step, wp)
                eta_hh = int(eta_sec)/3600
                eta_mm = mod(int(eta_sec), 3600)/60
                eta_ss = mod(int(eta_sec), 60)
                print '(" [", I3, "%] step ", I0, " of ", I0, " (t_step ", I0, ") t/step ", ES9.2, "s (avg ", ES9.2, "s) ETA ", I0, ":", I2.2, ":", I2.2)', &
                    & int(ceiling(100._wp*(real(t_step - t_step_start)/(t_step_stop - t_step_start + 1)))), &
                    & t_step - t_step_start + 1, t_step_stop - t_step_start + 1, t_step, wall_time, wall_time_avg, eta_hh, &
                    & eta_mm, eta_ss
            end if
        end if

        if (probe_wrt) then
            do i = 1, sys_size
                $:GPU_UPDATE(host='[q_cons_ts(1)%vf(i)%sf]')
            end do
            if (bubbles_euler) then
                $:GPU_UPDATE(host='[ptil]')
            end if
        end if

        ! Total-variation-diminishing (TVD) Runge-Kutta (RK) time-steppers
        if (any(time_stepper == (/time_stepper_rk1, time_stepper_rk2, time_stepper_rk3/))) then
            call s_tvd_rk(t_step, time_avg, time_stepper)
        end if

        ! Advance time after RK so source terms see current-step time. With a fixed dt, use the same t_step*dt a restart
        ! starts from (p_main): a running sum drifts from it, so a restarted run would see the
        ! prescribed IB kinematics, inflow ramps and forcing at slightly different times than the run it continues
        if (cfl_dt) then
            mytime = mytime + dt
        else
            mytime = real(t_step + 1, wp)*dt
        end if

        if (relax) then
            call s_infinite_relaxation_k(q_cons_ts(1)%vf)
            if (amr) call s_amr_relax_fine(amr_q0)
        end if

        ! Time-stepping loop controls
        t_step = t_step + 1

        if (amr .and. amr_regrid_int > 0) then
            if (mod(t_step, amr_regrid_int) == 0) then
                call s_phase_tic(PH_REGRID)
                call s_amr_regrid(amr_q0)
                call s_amr_check_fixed_dt()
                call s_amr_lag_refresh(bc_type)
                call s_phase_toc(PH_REGRID)
            end if
        end if

        call s_phase_step_toc()
        call s_record_step_time()

    end subroutine s_perform_time_step

    !> After a save: if steps have become slow, choose new rank cuts. recut is true if the run should stop and restart from the save
    !! to use them.
    impure subroutine s_try_recut(t_step, recut)

        integer, intent(in)    :: t_step
        logical, intent(out)   :: recut
        integer, allocatable   :: cells(:,:)
        integer                :: k, n_own, save_count, cell(3)
        real(wp), dimension(3) :: s_loc

        recut = .false.
        if (merge(mytime >= t_stop, t_step == t_step_stop, cfl_dt)) return
        if (.not. f_steps_slowed()) return

        allocate (cells(3, n_el_particles_loc))
        n_own = 0
        do k = 1, n_el_particles_loc
            if (.not. f_lag_entity_in_physical_domain(particle_pos(k,1:3,1))) cycle
            call s_locate_cell(particle_pos(k,1:3,1), cell, s_loc)
            n_own = n_own + 1
            cells(:,n_own) = 0
            cells(1:num_dims,n_own) = start_idx + cell(1:num_dims)
        end do
        save_count = t_step
        if (cfl_dt) save_count = int(mytime/t_save)
        call s_move_rank_cuts(cells(:,1:n_own), save_count, recut)

    end subroutine s_try_recut

    !> Collect per-process wall-clock times and write aggregate performance metrics to file
    impure subroutine s_save_performance_metrics(time_avg, time_final, io_time_avg, io_time_final, proc_time, io_proc_time, &
        & file_exists)

        real(wp), intent(inout)               :: time_avg, time_final
        real(wp), intent(inout)               :: io_time_avg, io_time_final
        real(wp), dimension(:), intent(inout) :: proc_time
        real(wp), dimension(:), intent(inout) :: io_proc_time
        logical, intent(inout)                :: file_exists
        real(wp)                              :: grind_time

        call s_mpi_barrier()

        if (num_procs > 1) then
            call s_mpi_gather_time_step_values(proc_time, time_avg)

            call s_mpi_gather_time_step_values(io_proc_time, io_time_avg)
        end if

        if (proc_rank == 0) then
            time_final = 0._wp
            io_time_final = 0._wp
            if (num_procs == 1) then
                time_final = time_avg
                io_time_final = io_time_avg
            else
                time_final = maxval(proc_time)
                io_time_final = maxval(io_proc_time)
            end if

            grind_time = time_final*1.0e9_wp/(real(sys_size, wp)*real(maxval((/1, m_glb/)), wp)*real(maxval((/1, n_glb/)), &
                                              & wp)*real(maxval((/1, p_glb/)), wp))

            print *, "Performance:", grind_time, "ns/gp/eq/rhs"
            inquire (FILE='time_data.dat', EXIST=file_exists)
            if (file_exists) then
                open (1, file='time_data.dat', position='append', status='old')
            else
                open (1, file='time_data.dat', status='new')
                ! time_final: max over ranks of each rank's fastest RK stage (one RHS evaluation), not a whole step; see s_tvd_rk
                write (1, '(A10, A15, A15)') "Ranks", "s/rhs", "ns/gp/eq/rhs"
            end if

            write (1, '(I10, 2(F15.8))') num_procs, time_final, grind_time

            close (1)

            inquire (FILE='io_time_data.dat', EXIST=file_exists)
            if (file_exists) then
                open (1, file='io_time_data.dat', position='append', status='old')
            else
                open (1, file='io_time_data.dat', status='new')
                ! io_time_final is the max over ranks of each rank's mean s_save_data time
                write (1, '(A10, A15)') "Ranks", "s/save"
            end if

            write (1, '(I10, F15.8)') num_procs, io_time_final
            close (1)
        end if

    end subroutine s_save_performance_metrics

    !> Save conservative variable data to disk at the current time step
    impure subroutine s_save_data(t_step, start, finish, io_time_avg, nt)

        integer, intent(inout)  :: t_step
        real(wp), intent(inout) :: start, finish, io_time_avg
        integer, intent(inout)  :: nt
        integer(kind=8)         :: i, j, k, l
        integer                 :: stor
        integer                 :: save_count

        if (down_sample) then
            call s_populate_variables_buffers(bc_type, q_cons_ts(1)%vf, pb_ts(1)%sf, mv_ts(1)%sf, q_T_sf)
        end if

        stor = 1

        if (time_stepper /= time_stepper_rk1) then
            $:GPU_PARALLEL_LOOP(collapse=4, copyin='[idwbuff]')
            do i = 1, sys_size
                do l = idwbuff(3)%beg, idwbuff(3)%end
                    do k = idwbuff(2)%beg, idwbuff(2)%end
                        do j = idwbuff(1)%beg, idwbuff(1)%end
                            q_cons_ts(2)%vf(i)%sf(j, k, l) = q_cons_ts(1)%vf(i)%sf(j, k, l)
                        end do
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
            stor = 2
        end if

        call cpu_time(start)
        call nvtxStartRange("SAVE-DATA")
        do i = 1, sys_size
#ifndef FRONTIER_UNIFIED
            $:GPU_UPDATE(host='[q_cons_ts(stor)%vf(i)%sf]')
#endif
            do l = 0, p
                do k = 0, n
                    do j = 0, m
                        if (ieee_is_nan(real(q_cons_ts(stor)%vf(i)%sf(j, k, l), kind=wp))) then
                            print *, "NaN(s) in timestep output.", j, k, l, i, proc_rank, t_step, m, n, p
                            call s_mpi_abort("NaN(s) in timestep output.")
                        end if
                    end do
                end do
            end do
        end do

        if (qbmm .and. .not. polytropic) then
            $:GPU_UPDATE(host='[pb_ts(1)%sf]')
            $:GPU_UPDATE(host='[mv_ts(1)%sf]')
        end if

        if (cfl_dt) then
            save_count = int(mytime/t_save)
        else
            save_count = t_step
        end if

        if (bubbles_lagrange) then
            call s_sync_bubbles_for_save()
            call s_write_data_files(q_cons_ts(stor)%vf, q_T_sf, q_prim_vf, save_count, bc_type, q_beta(bub_q_idx%alphaf))
            call s_write_lag_save_data(save_count)
        else if (particles_lagrange) then
            call s_sync_particles_for_save()
            call s_write_data_files(q_cons_ts(stor)%vf, q_T_sf, q_prim_vf, save_count, bc_type, q_particles(part_q_idx%alphaf))
            call s_write_lag_save_data(save_count)
        else
            call s_write_data_files(q_cons_ts(stor)%vf, q_T_sf, q_prim_vf, save_count, bc_type)
        end if

        if (cfl_dt .and. .not. ib) call s_write_restart_time(save_count)
        ! Write IB kinematic state for restart (its records carry the time)
        if (ib) call s_write_ib_state_file(save_count)
        if (ib) call s_write_inj_port_state(save_count)
        if (ib .and. amr .and. chemistry .and. chem_params%diffusion) call s_amr_ib_tcond_restart(save_count, .true.)
        if (ib .and. ib_surface_wrt) call s_write_ib_surface(save_count)
        ! Fine-level AMR restart file (current box + intersection-local fine state) alongside the level-0 restart
        if (amr) call s_write_amr_restart(save_count)

        call nvtxEndRange
        call cpu_time(finish)
        if (cfl_dt) then
            nt = mytime/t_save
        else
            nt = int((t_step - t_step_start)/(t_step_save))
        end if

        if (nt <= 1) then  ! nt = 0 for the initial save of Lagrangian particle runs
            io_time_avg = abs(finish - start)
        else
            io_time_avg = (abs(finish - start) + io_time_avg*(nt - 1))/nt
        end if

    end subroutine s_save_data

    !> Initialize all simulation sub-modules in the required dependency order
    impure subroutine s_initialize_modules

        integer                               :: m_ds, n_ds, p_ds
        integer                               :: i
        integer                               :: save_count, n_lag_loc
        real(wp)                              :: qtime
        real(wp), allocatable, dimension(:,:) :: lag_rows  !< Lagrangian input-file or restart rows
        integer, allocatable, dimension(:)    :: lag_ids   !< Their global IDs on a fresh start
        logical                               :: amr_restored

        call s_initialize_global_parameters_module()
        @:PROHIBIT((bubbles_lagrange .or. particles_lagrange) .and. num_procs > 1 .and. (minval([m, &
                   & n]) + 1 < buff_size .or. (num_dims == 3 .and. p + 1 < buff_size)), &
                   & "A rank is narrower than the halo: use fewer ranks")
        ! Start time; a CFL-mode restart replaces the nominal t_save*n_start with the saved time (IB runs: s_read_ib_restart_data)
        if (cfl_dt) then
            mytime = t_save*n_start
            if (n_start > 0 .and. .not. ib) call s_read_restart_time()
        else
            mytime = t_step_start*dt
        end if
        #:if FIXED_BOUNDS
            #:for BC in [-5, -6, -7, -8, -9, -10, -11, -12, -13]
                @:PROHIBIT(any((/bc_x%beg, bc_x%end, bc_y%beg, bc_y%end, bc_z%beg, &
                           & bc_z%end/) == ${BC}$) .and. eqn_idx%adv%end > 70 .and. (.not. chemistry), &
                           & "CBC module on this compiler requires eqn_idx%adv%end <= 70 when case optimization is turned off")
                @:PROHIBIT(any((/bc_x%beg, bc_x%end, bc_y%beg, bc_y%end, bc_z%beg, &
                           & bc_z%end/) == ${BC}$) .and. sys_size > 70 .and. (chemistry), &
                           & "CBC module on this compiler with chemistry requires sys_size <= 70 when case optimization is turned off")
            #:endfor
        #:endif
        if (bubbles_euler .or. bubbles_lagrange) then
            call s_initialize_bubbles_model()
        end if
        ! AMR needs the temperature ghost as the cons->prim Newton guess when a fine block's conversion widens over the ghost shell
        call s_initialize_mpi_common_module(exchange_all_chemistry_temperatures_in=amr, use_rdma_transport_in=rdma_mpi, &
                                            & num_beta_vars_in=max(merge(bub_q_idx%num, 0, bubbles_lagrange), &
                                            & merge(part_q_idx%num, 0, particles_lagrange)))
        call s_initialize_mpi_proxy_module()
        call s_initialize_eos_module()
        call s_initialize_variables_conversion_module(enforce_density_floor=.true., preserve_qbmm_number=.true.)
        if (grid_geometry == 3) call s_initialize_fftw_module()

        if (bubbles_euler) call s_initialize_bubbles_EE_module()
        if (ib) then
            call s_initialize_ibm_module()
        end if
        if (collision_model > 0 .and. (ib .or. particle_params%coupling == coupling_four_way)) then
            call s_initialize_collisions_module()
        end if
        if (qbmm) call s_initialize_qbmm_module()

        if (acoustic_source) then
            call s_initialize_acoustic_src()
        end if

        if (viscous .and. (.not. igr)) then
            call s_initialize_viscous_module()
        end if

        call s_initialize_rhs_module()

        if (surface_tension) call s_initialize_surface_tension_module()

        if (relax) call s_initialize_phasechange_module()

        call s_initialize_data_output_module()
        call s_initialize_derived_variables_module()
        call s_initialize_time_steppers_module()

        call s_initialize_boundary_common_module(use_dirichlet_buffers=.true., primitive_ghosts=.true.)

        if (down_sample) then
            m_ds = int((m + 1)/down_sample_factor) - 1
            n_ds = int((n + 1)/down_sample_factor) - 1
            p_ds = int((p + 1)/down_sample_factor) - 1

            allocate (q_cons_temp(1:sys_size))
            do i = 1, sys_size
                allocate (q_cons_temp(i)%sf(-1:m_ds + 1,-1:n_ds + 1,-1:p_ds + 1))
            end do
        end if

        if (down_sample) then
            call s_read_data_files(q_cons_temp)
            call s_upsample_data(q_cons_ts(1)%vf, q_cons_temp)
            do i = 1, sys_size
                $:GPU_UPDATE(device='[q_cons_ts(1)%vf(i)%sf]')
            end do
            do i = 1, sys_size
                deallocate (q_cons_temp(i)%sf)
            end do
            deallocate (q_cons_temp)
        else
            call s_read_data_files(q_cons_ts(1)%vf)
        end if

        block
            type(int_bounds_info), dimension(3) :: grid_offsets

            grid_offsets(:)%beg = buff_size
            grid_offsets(:)%end = buff_size
            if (n == 0) then
                call s_populate_grid_variables_buffers(x_cb, x_cc, dx, grid_offsets(1), grid_offsets(2), grid_offsets(3), &
                                                       & global_bounds=glb_bounds)
            else if (p == 0) then
                call s_populate_grid_variables_buffers(x_cb, x_cc, dx, grid_offsets(1), grid_offsets(2), grid_offsets(3), y_cb, &
                                                       & y_cc, dy, global_bounds=glb_bounds)
            else
                call s_populate_grid_variables_buffers(x_cb, x_cc, dx, grid_offsets(1), grid_offsets(2), grid_offsets(3), y_cb, &
                                                       & y_cc, dy, z_cb, z_cc, dz, glb_bounds)
            end if
        end block
        $:GPU_UPDATE(device='[glb_bounds]')
        ! the grid arrays are allocated to the _alloc extents (a pinned block cap can exceed the subdomain) but filled only over
        ! the buffered range: take the minima there
        dx_min = minval(dx(-buff_size:m + buff_size))
        if (n > 0) dy_min = minval(dy(-buff_size:n + buff_size))
        if (p > 0) dz_min = minval(dz(-buff_size:p + buff_size))

        ! the initial blocks contain each body's box (s_amr_init_first_blocks): an STL box needs the model and its orientation
        if (ib) then
            call s_instantiate_STL_models()
            do i = 1, num_ibs
                call s_update_ib_rotation_matrix(i)
            end do
        end if
        call s_initialize_amr_module()
        if (amr) call s_amr_bind_coarse(q_cons_ts(1)%vf, q_cons_ts(size(q_cons_ts))%vf)
        call s_initialize_amr_registers(amr_maxc_fit)
        ! restarts restore the saved fine state; otherwise prolong from coarse
        call s_read_amr_restart(amr_restored)
        if (amr .and. .not. amr_restored) call s_populate_amr_fine(amr_q0)
        amr_fresh_start = amr .and. .not. amr_restored

        if (model_eqns == model_eqns_6eq) call s_initialize_internal_energy_equations(q_cons_ts(1)%vf)
        if (ib) then
            call s_initialize_ib_airfoils()
            if (cfl_dt .and. n_start > 0) then
                call s_read_ib_restart_data(n_start)
            else if (t_step_start > 0) then
                call s_read_ib_restart_data(t_step_start)
            else
                call s_read_ib_restart_data(0)
            end if
            call s_get_neighbor_bounds()
            call s_build_ib_neighborhood()
            call s_ibm_setup()
            call s_inj_port_restart(merge(n_start, t_step_start, cfl_dt .and. n_start > 0))
            ! the wall conduction temperature of the last stage, which the saved state cannot reproduce
            if (chemistry .and. chem_params%diffusion .and. merge(n_start, t_step_start, &
                & cfl_dt) > 0) call s_read_ib_conduction_temperature(merge(n_start, t_step_start, cfl_dt))
            ! resolve the body on each fine block from the geometry
            if (amr) call s_amr_setup_ib()
            if (amr .and. chemistry .and. chem_params%diffusion .and. merge(n_start, t_step_start, &
                & cfl_dt) > 0) call s_amr_ib_tcond_restart(merge(n_start, t_step_start, cfl_dt), .false.)
            ! a CFL-mode run keeps t_step_start = 0, so only n_start tells a restart apart
            if (merge(n_start, t_step_start, cfl_dt) == 0) call s_write_ib_data_file(0)
        end if
        if (bodyForces .or. synthetic_turbulence) call s_initialize_body_forces_module()
        if (acoustic_source) call s_precalculate_acoustic_spatial_sources()
        if (acoustic_source .and. amr) call s_amr_acoustic_rows()

        ! Initialize the Temperature cache.
        if (chemistry) call s_compute_q_T_sf(q_T_sf, q_cons_ts(1)%vf, idwint)

        ! Computation of parameters, allocation of memory, association of pointers, and/or execution of any other tasks that are
        ! needed to properly configure the modules. The preparations below DO DEPEND on the grid being complete.
        if (igr) then
            call s_initialize_igr_module()
        end if
        if (proj_method) call s_initialize_projection_module()
        if (.not. igr) then
            if (recon_type == recon_type_weno) then
                call s_initialize_weno_module()
            else if (recon_type == recon_type_muscl) then
                call s_initialize_muscl_module()
            end if
            call s_initialize_cbc_module()
            call s_initialize_riemann_solvers_module()
        end if
        if (int_comp > 0) call s_initialize_thinc_module()
        call s_initialize_derived_variables()
        if (bubbles_lagrange .or. particles_lagrange) then
            ! qtime is taken before a restart read resets dt
            call s_get_lag_restart_point(save_count, qtime)
            call s_read_lag_entities(save_count, lag_rows, lag_ids, n_lag_loc)
            if (bubbles_lagrange) call s_initialize_bubbles_EL_module(q_cons_ts(1)%vf, bc_type, lag_rows, lag_ids, n_lag_loc)
            if (particles_lagrange) call s_initialize_particles_EL_module(bc_type, lag_rows, lag_ids, n_lag_loc)
            call s_initialize_lag_output(save_count, qtime)
            call s_amr_lag_init()
        end if

        if (hypoelasticity) call s_initialize_hypoelastic_module()

    end subroutine s_initialize_modules

    !> Set up the MPI execution environment, bind GPUs, and decompose the computational domain
    impure subroutine s_initialize_mpi_domain

        integer              :: ierr
        integer, allocatable :: cuts_x(:), cuts_y(:), cuts_z(:)

#ifdef MFC_GPU
        real(wp) :: starttime, endtime
        integer  :: num_devices, local_size, num_nodes, ppn, my_device_num
        integer  :: dev, devNum, local_rank
#ifdef MFC_MPI
        integer :: local_comm
#endif
#if defined(MFC_OpenACC)
        integer(acc_device_kind) :: devtype
#endif
#endif

        call s_mpi_initialize()

#ifdef MFC_GPU
#ifndef MFC_MPI
        local_size = 1
        local_rank = 0
#else
        call MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, local_comm, ierr)
        call MPI_Comm_size(local_comm, local_size, ierr)
        call MPI_Comm_rank(local_comm, local_rank, ierr)
#endif
#if defined(MFC_OpenACC)
        devtype = acc_get_device_type()
        devNum = acc_get_num_devices(devtype)
        dev = mod(local_rank, devNum)

        call acc_set_device_num(dev, devtype)
#elif defined(MFC_OpenMP)
        devNum = omp_get_num_devices()
        dev = mod(local_rank, devNum)
        call omp_set_default_device(dev)
#endif
#endif

        ! After the device is bound: the update in s_mpi_initialize went to the default device
        $:GPU_UPDATE(device='[num_procs, proc_rank]')

        if (proc_rank == 0) then
            call s_assign_default_values_to_user_inputs()
            call s_read_input_file()
            call s_check_input_file()

            print '(" Simulating a ", A, " ", I0, "x", I0, "x", I0, " case on ", I0, " rank(s) ", A, ".")', &
            #:if not MFC_CASE_OPTIMIZATION
                "regular", &
            #:else
                "case-optimized", &
            #:endif
            m, n, p, num_procs, &
#if defined(MFC_OpenACC)
            "with OpenACC offloading"
#elif defined(MFC_OpenMP)
            "with OpenMP offloading"
#else
            "on CPUs"
#endif
        end if

        call s_mpi_bcast_user_inputs()

        ! Save original BCs before decomposition overwrites them with MPI neighbor ranks
        ib_bc_x = bc_x
        ib_bc_y = bc_y
        ib_bc_z = bc_z

        call s_initialize_parallel_io()

        call s_read_rank_cuts(cuts_x, cuts_y, cuts_z)
        if (f_load_balance_on() .and. .not. allocated(cuts_x) .and. merge(n_start, t_step_start, cfl_dt) == 0) then
            call s_balance_rank_cuts(cuts_x, cuts_y, cuts_z)
        end if
        call s_mpi_decompose_computational_domain(write_silo_ghost_offsets=.false., adjust_local_domains=.false., cuts_x=cuts_x, &
            & cuts_y=cuts_y, cuts_z=cuts_z)

        bc = bc_xyz_info(bc_x, bc_y, bc_z)

    end subroutine s_initialize_mpi_domain

    !> Read the first cell of each rank along x, y and z for a balanced particle run: from rank_cuts.dat on a fresh start, and on a
    !! restart from the new cuts s_move_rank_cuts chose at that save, or else those the save was written with. One line of rank
    !! counts, then one line of cuts per direction, from 0 to the number of cells. The cuts stay unallocated if the file does not
    !! exist.
    impure subroutine s_read_rank_cuts(cuts_x, cuts_y, cuts_z)

        integer, allocatable, dimension(:), intent(out) :: cuts_x, cuts_y, cuts_z
        character(LEN=path_len + 2*name_len)            :: file_loc
        integer                                         :: iunit, save_count, n_ranks(3), n_cells(3), ios
        real(wp)                                        :: qtime, saved_step
        logical                                         :: file_exist

        if (.not. particles_lagrange) return

        call s_get_lag_restart_point(save_count, qtime)
        if (save_count == 0) then
            if (.not. f_load_balance_on()) return
            file_loc = trim(case_dir) // '/rank_cuts.dat'
        else
            file_loc = f_cuts_path('rank_cuts_new_', save_count)
            inquire (FILE=trim(file_loc), EXIST=new_rank_cuts)
            if (.not. new_rank_cuts) file_loc = f_cuts_path('rank_cuts_', save_count)
        end if
        inquire (FILE=trim(file_loc), EXIST=file_exist)
        if (.not. file_exist) return

        @:PROHIBIT(.not. particle_params%load_balance, &
                   & "This save was written with particle_params%load_balance = T: restart with it on")

        open (newunit=iunit, file=trim(file_loc), status='old', action='read')
        read (iunit, *) n_ranks
        @:PROHIBIT(product(n_ranks) /= num_procs, "The rank cuts file is for another number of ranks")
        allocate (cuts_x(0:n_ranks(1)), cuts_y(0:n_ranks(2)), cuts_z(0:n_ranks(3)))
        read (iunit, *) cuts_x
        read (iunit, *) cuts_y
        read (iunit, *) cuts_z
        read (iunit, *, iostat=ios) saved_step
        if (ios == 0) fastest_step = saved_step
        close (iunit)

        n_cells = [m_glb, n_glb, p_glb] + 1
        #:for D, CUTS in [(1, 'cuts_x'), (2, 'cuts_y'), (3, 'cuts_z')]
            @:PROHIBIT(${CUTS}$(0) /= 0 .or. ${CUTS}$(n_ranks(${D}$)) /= n_cells(${D}$), &
                       & "${CUTS}$ must run from 0 to the number of cells")
        #:endfor

    end subroutine s_read_rank_cuts

    !> Transfer initial conservative variable and model parameter data to the GPU device
    subroutine s_initialize_gpu_vars

        integer :: i

        if (.not. down_sample) then
            do i = 1, sys_size
                $:GPU_UPDATE(device='[q_cons_ts(1)%vf(i)%sf]')
            end do
        end if

        if (qbmm .and. .not. polytropic) then
            $:GPU_UPDATE(device='[pb_ts(1)%sf, mv_ts(1)%sf]')
        end if
        if (chemistry) then
            $:GPU_UPDATE(device='[q_T_sf%sf]')
        end if

        $:GPU_UPDATE(device='[chem_params]')

        $:GPU_UPDATE(device='[rburn]')

        $:GPU_UPDATE(device='[R0ref, p0ref, rho0ref, ss, pv, vd, mu_l, mu_v, mu_g, gam_v, gam_g, M_v, M_g, R_v, R_g, Tw, cp_v, &
                     & cp_g, k_vl, k_gl, gam, gam_m, Eu, Ca, Web, Re_inv, Pe_c, phi_vg, phi_gv, omegaN, bubbles_euler, &
                     & polytropic, polydisperse, qbmm, ptil, bubble_model, thermal, poly_sigma, adv_n, adap_dt, adap_dt_tol, &
                     & adap_dt_max_iters, eqn_idx%n, pi_fac, low_Mach]')

        if (bubbles_euler) then
            $:GPU_UPDATE(device='[weight, R0]')
            if (.not. polytropic) then
                $:GPU_UPDATE(device='[pb0, Pe_T, k_g, k_v, mass_g0, mass_v0, Re_trans_T, Re_trans_c, Im_trans_T, Im_trans_c]')
            else if (qbmm) then
                $:GPU_UPDATE(device='[pb0]')
            end if
        end if

        $:GPU_UPDATE(device='[adv_n, adap_dt, adap_dt_tol, adap_dt_max_iters, pi_fac, low_Mach, ib_flux_wall]')

        $:GPU_UPDATE(device='[acoustic_source, num_source]')
        $:GPU_UPDATE(device='[sigma, surface_tension, surface_tension_model, curvature_cap]')

        $:GPU_UPDATE(device='[dx, dy, dz, x_cb, x_cc, y_cb, y_cc, z_cb, z_cc]')
        $:GPU_UPDATE(device='[bc_x%beg, bc_x%end, bc_y%beg, bc_y%end, bc_z%beg, bc_z%end]')
        $:GPU_UPDATE(device='[bc_x%vb1, bc_x%vb2, bc_x%vb3, bc_x%ve1, bc_x%ve2, bc_x%ve3]')
        $:GPU_UPDATE(device='[bc_y%vb1, bc_y%vb2, bc_y%vb3, bc_y%ve1, bc_y%ve2, bc_y%ve3]')
        $:GPU_UPDATE(device='[bc_z%vb1, bc_z%vb2, bc_z%vb3, bc_z%ve1, bc_z%ve2, bc_z%ve3]')

        $:GPU_UPDATE(device='[bc_x%grcbc_in, bc_x%grcbc_out, bc_x%grcbc_vel_out]')
        $:GPU_UPDATE(device='[bc_y%grcbc_in, bc_y%grcbc_out, bc_y%grcbc_vel_out]')
        $:GPU_UPDATE(device='[bc_z%grcbc_in, bc_z%grcbc_out, bc_z%grcbc_vel_out]')

        $:GPU_UPDATE(device='[bc_x%vel_in_ramp, bc_x%vel_in_t0, bc_x%vel_in_frac0]')
        $:GPU_UPDATE(device='[bc_y%vel_in_ramp, bc_y%vel_in_t0, bc_y%vel_in_frac0]')
        $:GPU_UPDATE(device='[bc_z%vel_in_ramp, bc_z%vel_in_t0, bc_z%vel_in_frac0]')

        $:GPU_UPDATE(device='[bc_x%isothermal_in, bc_x%isothermal_out]')
        $:GPU_UPDATE(device='[bc_y%isothermal_in, bc_y%isothermal_out]')
        $:GPU_UPDATE(device='[bc_z%isothermal_in, bc_z%isothermal_out]')
        $:GPU_UPDATE(device='[bc_x%Twall_in, bc_x%Twall_out, bc_y%Twall_in, bc_y%Twall_out, bc_z%Twall_in, bc_z%Twall_out]')

        $:GPU_UPDATE(device='[bc]')

        $:GPU_UPDATE(device='[relax, relax_model]')
        if (relax) then
            $:GPU_UPDATE(device='[palpha_eps, ptgalpha_eps]')
        end if

        if (ib) then
            $:GPU_UPDATE(device='[ib_markers%sf]')
        end if
        #:if not MFC_CASE_OPTIMIZATION
            $:GPU_UPDATE(device='[igr, nb, igr_order]')
        #:endif

    end subroutine s_initialize_gpu_vars

    !> Before the first save. Fresh AMR run: put the initial condition patches on the blocks and, under dynamic regrid, regrid once
    !! per level, so each level is tagged on the one above it. Then project the Lagrangian entities over the blocks.
    impure subroutine s_amr_start_fresh_blocks

        integer :: i

        if (amr_fresh_start) then
            call s_amr_apply_ic_patches(amr_q0)
            if (amr_regrid_int > 0) then
                do i = 1, amr_max_level
                    call s_amr_regrid(amr_q0)
                    call s_amr_apply_ic_patches(amr_q0)
                end do
            end if
        end if
        call s_amr_lag_refresh(bc_type)

    end subroutine s_amr_start_fresh_blocks

    !> Read the Lagrangian bubbles or particles this rank starts with: on a fresh start the rows (and their global IDs) of the
    !! pre_process EL cloud state file, or of the input file without EL clouds; otherwise the restart-file rows, which also reset
    !! mytime and dt.
    impure subroutine s_read_lag_entities(save_count, rows, ids, n_loc)

        integer, intent(in)                                :: save_count
        real(wp), allocatable, dimension(:,:), intent(out) :: rows
        integer, allocatable, dimension(:), intent(out)    :: ids
        integer, intent(out)                               :: n_loc
        character(LEN=pathlen_max)                         :: path
        character(len=9)                                   :: lag_kind
        integer                                            :: ncols, n_glb, n_read

        if (bubbles_lagrange) then
            lag_kind = 'bubbles'; path = lag_params%input_path; ncols = num_lag_bubble_input_vars; n_glb = lag_params%nBubs_glb
        else
            lag_kind = 'particles'; path = particle_params%input_path; ncols = num_lag_particle_input_vars
            n_glb = particle_params%nParticles_glb
        end if

        n_read = 0
        if (save_count == 0 .and. f_num_cloud_particles(merge(PARTICLE_TYPE_EL_BUBBLE, PARTICLE_TYPE_EL_PARTICLE, &
            & bubbles_lagrange)) > 0) then
            if (proc_rank == 0) print *, 'Reading lagrange ' // trim(lag_kind) // ' particle cloud state file.'
            call s_read_el_state_0(trim(lag_kind), ncols, n_glb, rows, ids, n_loc, n_read)
        else if (save_count == 0) then
            if (proc_rank == 0) print *, 'Reading lagrange ' // trim(lag_kind) // ' input file.'
            call s_read_lag_input(path, ncols, n_glb, rows, ids, n_loc, n_read)
        else
            if (proc_rank == 0) print *, 'Restarting lagrange ' // trim(lag_kind) // ' at save_count: ', save_count
            call s_read_lag_restart(trim(lag_kind), save_count, rows, n_loc)
            if (.not. allocated(rows)) allocate (rows(1, lag_io_vars))
            allocate (ids(0))
        end if

        if (bubbles_lagrange) print *, " Lagrange bubbles running, in proc", proc_rank, "number:", n_loc, "/", n_read

    end subroutine s_read_lag_entities

    !> Read the initial Lagrangian entities from path, one per line with ncols values, and return those in this rank's physical
    !! domain: rows(1:n_loc, :) and their global IDs ids(1:n_loc), which are the line numbers among the n_read lines read.
    impure subroutine s_read_lag_input(path, ncols, n_glb, rows, ids, n_loc, n_read)

        character(len=*), intent(in)                       :: path
        integer, intent(in)                                :: ncols, n_glb
        real(wp), allocatable, dimension(:,:), intent(out) :: rows
        integer, allocatable, dimension(:), intent(out)    :: ids
        integer, intent(out)                               :: n_loc, n_read
        real(wp), dimension(ncols)                         :: vals
        character(LEN=1024)                                :: line
        character(LEN=200)                                 :: abort_msg
        integer                                            :: ios, ios_line, iunit
        logical                                            :: file_exist

        call my_inquire(trim(path), file_exist)
        if (.not. file_exist) call s_mpi_abort('Lagrangian input file ' // trim(path) // ' does not exist')

        allocate (rows(max(1, n_glb), ncols), ids(max(1, n_glb)))
        n_loc = 0
        n_read = 0
        open (newunit=iunit, file=trim(path), form='formatted', status='old', iostat=ios)
        if (ios /= 0) call s_mpi_abort('Cannot open the Lagrangian input file ' // trim(path))
        do while (ios == 0)
            ! Read line by line so a line with extra columns cannot shift the lines after it
            read (iunit, '(A)', iostat=ios) line
            if (ios /= 0 .or. len_trim(line) == 0) cycle
            read (line, *, iostat=ios_line) vals
            if (ios_line /= 0) then
                write (abort_msg, '(A,I0,A)') 'Each line of ' // trim(path) // ' needs ', ncols, ' columns'
                call s_mpi_abort(trim(abort_msg))
            end if
            n_read = n_read + 1
            if (n_read > n_glb) call s_mpi_abort('More entries in ' // trim(path) // ' than the global count (nBubs_glb or ' &
                & // 'nParticles_glb)')
            call s_keep_local_lag_entity(vals, n_read, rows, ids, n_loc)
        end do
        close (iunit)

    end subroutine s_read_lag_input

    !> Read restart_data/el_<lag_kind>_0.dat, the EL cloud entities pre_process wrote as raw ncols-value records in generation
    !! order, and return those in this rank's physical domain with their record numbers as global IDs
    impure subroutine s_read_el_state_0(lag_kind, ncols, n_glb, rows, ids, n_loc, n_read)

        character(len=*), intent(in)                       :: lag_kind
        integer, intent(in)                                :: ncols, n_glb
        real(wp), allocatable, dimension(:,:), intent(out) :: rows
        integer, allocatable, dimension(:), intent(out)    :: ids
        integer, intent(out)                               :: n_loc, n_read
        real(wp), dimension(ncols)                         :: vals
        character(LEN=path_len + 2*name_len)               :: file_loc
        integer                                            :: ios, iunit, num_cloud_entities
        logical                                            :: file_exist

        num_cloud_entities = f_num_cloud_particles(merge(PARTICLE_TYPE_EL_BUBBLE, PARTICLE_TYPE_EL_PARTICLE, bubbles_lagrange))
        file_loc = trim(case_dir) // '/restart_data/el_' // lag_kind // '_0.dat'
        call my_inquire(trim(file_loc), file_exist)
        if (.not. file_exist) call s_mpi_abort('EL particle cloud state file ' // trim(file_loc) // ' does not exist. Run ' &
            & // 'pre_process.')
        if (num_cloud_entities > n_glb) call s_mpi_abort('More EL particle cloud entities than the ' &
            & // 'global count (nBubs_glb or nParticles_glb)')

        allocate (rows(max(1, n_glb), ncols), ids(max(1, n_glb)))
        n_loc = 0
        open (newunit=iunit, file=trim(file_loc), form='unformatted', access='stream', status='old', action='read', iostat=ios)
        if (ios /= 0) call s_mpi_abort('Cannot open the EL particle cloud state file ' // trim(file_loc))
        do n_read = 1, num_cloud_entities
            read (iunit, iostat=ios) vals
            if (ios /= 0) call s_mpi_abort('EL particle cloud state file ' // trim(file_loc) // ' is shorter than the cloud ' &
                & // 'particle count. Rerun pre_process.')
            call s_keep_local_lag_entity(vals, n_read, rows, ids, n_loc)
        end do
        n_read = num_cloud_entities
        close (iunit)

    end subroutine s_read_el_state_0

    !> Append an EL entity's input row vals, with global ID glb_id, to rows and ids if it lies in this rank's physical domain
    subroutine s_keep_local_lag_entity(vals, glb_id, rows, ids, n_loc)

        real(wp), dimension(:), intent(in)      :: vals
        integer, intent(in)                     :: glb_id
        real(wp), dimension(:,:), intent(inout) :: rows
        integer, dimension(:), intent(inout)    :: ids
        integer, intent(inout)                  :: n_loc

        if (.not. f_lag_entity_in_physical_domain(vals(1:3))) return
        n_loc = n_loc + 1
        rows(n_loc,:) = vals
        ids(n_loc) = glb_id

    end subroutine s_keep_local_lag_entity

    !> Read restart_data/lag_<lag_kind>_<save_count>.dat written by s_write_lag_restart: set mytime and dt from the header and
    !! return this rank's n_loc rows in io_data(1:n_loc, 1:lag_io_vars). Each rank reads what the same rank wrote, or an equal share
    !! that it then sends to the owners if the rank cuts are new. The run must use the same number of ranks as the one that wrote
    !! the file.
    impure subroutine s_read_lag_restart(lag_kind, save_count, io_data, n_loc)

        character(len=*), intent(in)                       :: lag_kind
        integer, intent(in)                                :: save_count
        real(wp), allocatable, dimension(:,:), intent(out) :: io_data
        integer, intent(out)                               :: n_loc
        character(LEN=path_len + 2*name_len)               :: file_loc
        character(len=200)                                 :: abort_msg
        logical                                            :: file_exist

#ifndef MFC_MPI
        n_loc = 0
        @:PROHIBIT(.true., "Lagrangian restart requires MPI (--mpi)")
#else
        real(wp)                               :: file_time, file_dt
        integer                                :: file_num_procs, file_tot_part, ifile, ierr, view, i
        integer, dimension(MPI_STATUS_SIZE)    :: status
        integer(kind=MPI_OFFSET_KIND)          :: disp
        integer, dimension(2)                  :: gsizes, lsizes, start_idx_part
        integer, dimension(:), allocatable     :: proc_counts
        real(wp), dimension(1:1,1:lag_io_vars) :: dummy

        dummy = 0._wp
        n_loc = 0

        write (file_loc, '(A,A,A,I0,A)') 'lag_', lag_kind, '_', save_count, '.dat'
        file_loc = trim(case_dir) // '/restart_data' // trim(mpiiofs) // trim(file_loc)

        inquire (FILE=trim(file_loc), EXIST=file_exist)
        if (.not. file_exist) call s_mpi_abort('Restart file ' // trim(file_loc) // ' does not exist!')

        if (proc_rank == 0) then
            call MPI_FILE_OPEN(MPI_COMM_SELF, file_loc, MPI_MODE_RDONLY, mpi_info_int, ifile, ierr)
            call s_check_mpi_file_open(ierr, file_loc)
            call MPI_FILE_READ(ifile, file_tot_part, 1, MPI_INTEGER, status, ierr)
            call MPI_FILE_READ(ifile, file_time, 1, mpi_p, status, ierr)
            call MPI_FILE_READ(ifile, file_dt, 1, mpi_p, status, ierr)
            call MPI_FILE_READ(ifile, file_num_procs, 1, MPI_INTEGER, status, ierr)
            call MPI_FILE_CLOSE(ifile, ierr)
        end if

        call MPI_BCAST(file_tot_part, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
        call MPI_BCAST(file_time, 1, mpi_p, 0, MPI_COMM_WORLD, ierr)
        call MPI_BCAST(file_dt, 1, mpi_p, 0, MPI_COMM_WORLD, ierr)
        call MPI_BCAST(file_num_procs, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)

        if (file_num_procs /= num_procs) then
            write (abort_msg, &
                   & '(A,I0,A,I0)') 'Lagrangian restart needs the same number of ranks as the run that wrote the ' &
                   & // 'restart file. Ranks in the file: ', file_num_procs, ', ranks in this run: ', num_procs
            call s_mpi_abort(trim(abort_msg))
        end if

        allocate (proc_counts(file_num_procs))
        if (proc_rank == 0) then
            call MPI_FILE_OPEN(MPI_COMM_SELF, file_loc, MPI_MODE_RDONLY, mpi_info_int, ifile, ierr)
            call s_check_mpi_file_open(ierr, file_loc)
            disp = int(sizeof(file_tot_part) + 2*sizeof(file_time) + sizeof(file_num_procs), MPI_OFFSET_KIND)
            call MPI_FILE_SEEK(ifile, disp, MPI_SEEK_SET, ierr)
            call MPI_FILE_READ(ifile, proc_counts, file_num_procs, MPI_INTEGER, status, ierr)
            call MPI_FILE_CLOSE(ifile, ierr)
        end if
        call MPI_BCAST(proc_counts, file_num_procs, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)

        mytime = file_time
        dt = file_dt

        n_loc = proc_counts(proc_rank + 1)
        start_idx_part(1) = 0
        do i = 1, proc_rank
            start_idx_part(1) = start_idx_part(1) + proc_counts(i)
        end do
        if (new_rank_cuts) then
            start_idx_part(1) = int(int(file_tot_part, 8)*proc_rank/num_procs)
            n_loc = int(int(file_tot_part, 8)*(proc_rank + 1)/num_procs) - start_idx_part(1)
        end if
        start_idx_part(2) = 0
        lsizes(1) = n_loc
        lsizes(2) = lag_io_vars
        gsizes(1) = file_tot_part
        gsizes(2) = lag_io_vars

        allocate (io_data(max(1, n_loc),1:lag_io_vars))

        if (n_loc > 0) then
            call MPI_TYPE_CREATE_SUBARRAY(2, gsizes, lsizes, start_idx_part, MPI_ORDER_FORTRAN, mpi_p, view, ierr)
        else
            call MPI_TYPE_CONTIGUOUS(0, mpi_p, view, ierr)
        end if
        call MPI_TYPE_COMMIT(view, ierr)

        call MPI_FILE_OPEN(MPI_COMM_WORLD, file_loc, MPI_MODE_RDONLY, mpi_info_int, ifile, ierr)
        call s_check_mpi_file_open(ierr, file_loc)

        ! Skip the header
        disp = int(sizeof(file_tot_part) + 2*sizeof(file_time) + sizeof(file_num_procs) + file_num_procs*sizeof(proc_counts(1)), &
                   & MPI_OFFSET_KIND)
        call MPI_FILE_SET_VIEW(ifile, disp, mpi_p, view, 'native', mpi_info_int, ierr)

        if (n_loc > 0) then
            call MPI_FILE_READ_ALL(ifile, io_data, lag_io_vars*n_loc, mpi_p, status, ierr)
        else
            call MPI_FILE_READ_ALL(ifile, dummy, 0, mpi_p, status, ierr)
        end if

        call MPI_FILE_CLOSE(ifile, ierr)
        call MPI_TYPE_FREE(view, ierr)
        deallocate (proc_counts)
        if (new_rank_cuts) call s_send_lag_to_owners(io_data, n_loc)

        if (proc_rank == 0) then
            write (*, '(A,I0,A,A,A,I0)') 'Read ', file_tot_part, ' Lagrangian ', lag_kind, ' from restart file at t_step = ', &
                   & save_count
            write (*, '(A,E15.7,A,E15.7)') 'Restart time = ', mytime, ', dt = ', dt
        end if
#endif

    end subroutine s_read_lag_restart

#ifdef MFC_MPI
    !> Send each of the n_loc restart rows to the rank whose physical domain holds its position, columns 2 to 4
    impure subroutine s_send_lag_to_owners(io_data, n_loc)

        real(wp), allocatable, intent(inout) :: io_data(:,:)
        integer, intent(inout)               :: n_loc
        real(wp), allocatable                :: send_rows(:,:), recv_rows(:,:)
        real(wp)                             :: first_edge(3), first_edges(3,0:num_procs - 1)
        integer, dimension(0:num_procs - 1)  :: n_send, n_recv, send_start, recv_start, n_packed
        integer                              :: stride(3), row_type, i, d, r, ierr
        integer, allocatable                 :: owner(:)

        first_edge = 0._wp
        first_edge(1:2) = [x_cb(-1), y_cb(-1)]
        stride = [num_procs_y, 1, 0]
        if (num_dims == 3) then
            first_edge(3) = z_cb(-1)
            stride = [num_procs_y*num_procs_z, num_procs_z, 1]
        end if
        call MPI_ALLGATHER(first_edge, 3, mpi_p, first_edges, 3, mpi_p, MPI_COMM_WORLD, ierr)

        allocate (owner(n_loc))
        owner = 0
        n_send = 0
        do i = 1, n_loc
            ! Along each direction, the last rank that starts at or before the position
            do d = 1, num_dims
                r = merge(num_procs_x, merge(num_procs_y, num_procs_z, d == 2), d == 1)
                owner(i) = owner(i) + stride(d)*(count(first_edges(d,0:(r - 1)*stride(d):stride(d)) <= io_data(i, d + 1)) - 1)
            end do
            n_send(owner(i)) = n_send(owner(i)) + 1
        end do

        call MPI_ALLTOALL(n_send, 1, MPI_INTEGER, n_recv, 1, MPI_INTEGER, MPI_COMM_WORLD, ierr)
        send_start(0) = 0
        recv_start(0) = 0
        do r = 1, num_procs - 1
            send_start(r) = send_start(r - 1) + n_send(r - 1)
            recv_start(r) = recv_start(r - 1) + n_recv(r - 1)
        end do

        allocate (send_rows(lag_io_vars, n_loc))
        n_packed = 0
        do i = 1, n_loc
            n_packed(owner(i)) = n_packed(owner(i)) + 1
            send_rows(:,send_start(owner(i)) + n_packed(owner(i))) = io_data(i,:)
        end do
        deallocate (io_data)

        n_loc = sum(n_recv)
        allocate (recv_rows(lag_io_vars, n_loc))
        call MPI_TYPE_CONTIGUOUS(lag_io_vars, mpi_p, row_type, ierr)
        call MPI_TYPE_COMMIT(row_type, ierr)
        call MPI_ALLTOALLV(send_rows, n_send, send_start, row_type, recv_rows, n_recv, recv_start, row_type, MPI_COMM_WORLD, ierr)
        call MPI_TYPE_FREE(row_type, ierr)
        deallocate (send_rows)

        allocate (io_data(max(1, n_loc), lag_io_vars))
        do i = 1, n_loc
            io_data(i,:) = recv_rows(:,i)
        end do

    end subroutine s_send_lag_to_owners
#endif

    !> Finalize and deallocate all simulation sub-modules in reverse initialization order
    impure subroutine s_finalize_modules

        if (ib) call s_close_ib_history()

        if (model_eqns == model_eqns_6eq) call s_report_pressure_relaxation()
        if (ib .and. (chemistry .or. ib_wall_order == 2)) call s_report_ibm_surface()

        if (ib) call s_ibm_note_fine_memory()
        call s_finalize_amr_registers()
        call s_finalize_amr_module()
        call s_phase_report()
        call s_finalize_time_steppers_module()
        if (hypoelasticity) call s_finalize_hypoelastic_module()
        call s_finalize_derived_variables_module()
        call s_finalize_data_output_module()
        call s_finalize_rhs_module()
        if (proj_method) call s_finalize_projection_module()
        if (igr) then
            call s_finalize_igr_module()
        else
            call s_finalize_cbc_module()
            call s_finalize_riemann_solvers_module()
            if (recon_type == recon_type_weno) then
                call s_finalize_weno_module()
            else if (recon_type == recon_type_muscl) then
                call s_finalize_muscl_module()
            end if
        end if
        if (int_comp > 0) call s_finalize_thinc_module()
        call s_finalize_variables_conversion_module()
        call s_finalize_eos_module()
        if (grid_geometry == 3) call s_finalize_fftw_module
        call s_finalize_mpi_common_module()
        call s_finalize_global_parameters_module()
        call s_finalize_boundary_common_module()
        if (relax) call s_finalize_relaxation_solver_module()
        if (bubbles_lagrange) call s_finalize_lagrangian_solver()
        if (particles_lagrange) call s_finalize_particles_EL_module()
        if (viscous .and. (.not. igr)) then
            call s_finalize_viscous_module()
        end if
        call s_finalize_mpi_proxy_module()

        if (surface_tension) call s_finalize_surface_tension_module()
        if (bodyForces .or. synthetic_turbulence) call s_finalize_body_forces_module()
        if (ib) call s_finalize_ibm_module()
        if (collision_model > 0 .and. (ib .or. particle_params%coupling == coupling_four_way)) then
            call s_finalize_collisions_module()
        end if

        call s_mpi_finalize()

    end subroutine s_finalize_modules

    !> @brief Sets the cloud IB properties the IB state file lacks; cloud_ib_idx counts IB-cloud particles in generation order
    subroutine s_assign_particle_cloud_ib_defaults(cloud_ib_idx, radius, ib_patch)

        integer, intent(in)                      :: cloud_ib_idx
        real(wp), intent(in)                     :: radius
        type(ib_patch_parameters), intent(inout) :: ib_patch
        integer                                  :: cloud_idx

        cloud_idx = f_particle_cloud_index(cloud_ib_idx, PARTICLE_TYPE_IB)

        ib_patch%geometry = merge(ib_circle, ib_sphere, num_dims < 3)
        ib_patch%step_x_centroid = 0._wp
        ib_patch%step_y_centroid = 0._wp
        ib_patch%step_z_centroid = 0._wp
        ib_patch%step_angles(:) = 0._wp
        ib_patch%step_vel(:) = 0._wp
        ib_patch%step_angular_vel(:) = 0._wp
        ib_patch%accel(:) = 0._wp
        ib_patch%angular_accel(:) = 0._wp
        ib_patch%force(:) = 0._wp
        ib_patch%torque(:) = 0._wp
        ib_patch%centroid_offset(:) = 0._wp
        ib_patch%rotation_matrix = 0._wp
        ib_patch%rotation_matrix(1, 1) = 1._wp
        ib_patch%rotation_matrix(2, 2) = 1._wp
        ib_patch%rotation_matrix(3, 3) = 1._wp
        ib_patch%rotation_matrix_inverse = ib_patch%rotation_matrix
        if (f_is_default(particle_cloud(cloud_idx)%density)) then
            ib_patch%mass = particle_cloud(cloud_idx)%mass
        else
            ! per unit depth in 2D, as 2D IB forces are
            ib_patch%mass = particle_cloud(cloud_idx)%density*merge(pi*radius**2, 4._wp/3._wp*pi*radius**3, num_dims < 3)
        end if
        ib_patch%moment = dflt_real
        ib_patch%moving_ibm = particle_cloud(cloud_idx)%moving_ibm
        ib_patch%slip = .false.
        ! Particles are inert surfaces: a cloud IB carries no case-file surface condition, so the thermal,
        ! reaction and blowing fields must be set here rather than left as whatever patch_ib held.
        ib_patch%thermal_bc = 0
        ib_patch%Twall = 0._wp
        ib_patch%thermal_layer = 0._wp
        ib_patch%rho_solid = 0._wp
        ib_patch%cp_solid = 0._wp
        ib_patch%emissivity = 0._wp
        ib_patch%T_rad = 0._wp
        ib_patch%heat_power = 0._wp
        ib_patch%wall_column = .false.
        ib_patch%wall_column_len = 0._wp
        ib_patch%surface_reaction = 0
        ib_patch%v_blow = 0._wp
        ib_patch%inj_species = 0
        ib_patch%burn_rate_exp = 0._wp
        ib_patch%mass_bank = 0._wp
        ib_patch%burn_rate_pref = 0._wp
        ib_patch%inj_fluid = 0
        ib_patch%inj_rho = 0._wp
        ib_patch%inj_radius = 0._wp
        ib_patch%inj_center = 0._wp
        ib_patch%inj_profile = 0
        ib_patch%inj_swirl = 0._wp
        ib_patch%inj_tau = 0._wp
        ! Selector for the prescribed-kinematics block; zero leaves the eleven kin_* reals unread.
        ib_patch%kin_model = 0

    end subroutine s_assign_particle_cloud_ib_defaults

    !> @brief Loads the IBs this rank owns from the IB state file for t_step into patch_ib(1:num_ibs), all of which are local. Under
    !! file_per_process the rank reads only its own restart_data/lustre_<t_step>/ib_state_<t_step>_<rank>.dat, which holds exactly
    !! its IBs; otherwise every rank reads every record of restart_data/ib_state_<t_step>.dat and keeps the ones
    !! f_local_rank_owns_location assigns it. Records carry kinematics, position, radius and the lumped wall temperature (read for
    !! thermal_bc = 3 only); every other property comes from the namelist patch (global id <= num_ibs) or the particle cloud the IB
    !! was generated from. Written by pre_process at t_step = 0 (src/pre_process/m_data_output.fpp:s_write_ib_state_0_file) and by
    !! s_write_ib_state_file on later steps.
    impure subroutine s_read_ib_restart_data(t_step)

        integer, intent(in)                                  :: t_step
        type(ib_patch_parameters), allocatable, dimension(:) :: namelist_ibs
        character(len=path_len + 2*name_len)                 :: file_loc
        integer                                              :: i, ios, file_unit, gbl_id, n_records, rec_bytes
        integer(kind=8)                                      :: file_size
        real(wp)                                             :: ib_buf(ib_state_nfields), t_rst
        character(len=10)                                    :: t_step_string

        moving_immersed_boundary_flag = any(patch_ib(1:num_ibs)%moving_ibm /= 0) &
                                            & .or. any(particle_cloud(1:num_particle_clouds)%moving_ibm /= 0 &
                                            & .and. particle_cloud(1:num_particle_clouds)%particle_type == PARTICLE_TYPE_IB)

        call s_resolve_ib_mass_relax()

        allocate (namelist_ibs(num_ibs))
        namelist_ibs(:) = patch_ib(1:num_ibs)
        num_gbl_ibs = num_ibs + f_num_cloud_particles(PARTICLE_TYPE_IB)

        if (file_per_process) then
            call s_int_to_str(t_step, t_step_string)
            write (file_loc, '(A,I0,A,i7.7,A)') 'ib_state_', t_step, '_', proc_rank, '.dat'
            file_loc = trim(case_dir) // '/restart_data/lustre_' // trim(t_step_string) // '/' // trim(file_loc)
        else
            write (file_loc, '(A,I0,A)') '/restart_data/ib_state_', t_step, '.dat'
            file_loc = trim(case_dir) // trim(file_loc)
        end if

        open (newunit=file_unit, file=trim(file_loc), form='unformatted', access='stream', status='old', action='read', iostat=ios)
        if (ios /= 0) call s_mpi_abort('Error opening IB state file: ' // trim(file_loc))

        n_records = num_gbl_ibs
        if (file_per_process) then
            read (file_unit, iostat=ios) n_records
            if (ios /= 0) call s_mpi_abort('Error reading IB state file header: ' // trim(file_loc))
        end if

        ! A file from before the ib_mass_relax bank joined the record has one real fewer per body, and its records would shift
        inquire (unit=file_unit, size=file_size)
        rec_bytes = (ib_state_nfields - 1)*storage_size(0._wp)/8
        if (file_per_process) rec_bytes = rec_bytes + storage_size(0)/8
        if (file_size == int(n_records, 8)*rec_bytes + merge(int(storage_size(0)/8, 8), 0_8, file_per_process)) then
            call s_mpi_abort('IB state file ' // trim(file_loc) // ' predates the ib_mass_relax bank (one real per body ' &
                             & // 'fewer) and cannot be restarted; rerun from t_step_start = 0')
        end if

        num_ibs = 0
        t_rst = -huge(1._wp)
        do i = 1, n_records
            gbl_id = i
            if (file_per_process) read (file_unit, iostat=ios) gbl_id
            if (ios == 0) read (file_unit, iostat=ios) ib_buf
            if (ios /= 0) call s_mpi_abort('Error reading IB state file: ' // trim(file_loc))
            t_rst = max(t_rst, ib_buf(1))

            if (.not. file_per_process) then
                if (.not. f_local_rank_owns_location(ib_buf(17:19), glb_bounds)) cycle
            end if

            num_ibs = num_ibs + 1
            @:PROHIBIT(num_ibs > num_local_ibs_max, &
                       & "Too many IBs on a single processor rank. Modify case file or increase num_local_ibs_max to resolve.")
            if (gbl_id <= size(namelist_ibs)) then
                patch_ib(num_ibs) = namelist_ibs(gbl_id)
            else
                call s_assign_particle_cloud_ib_defaults(gbl_id - size(namelist_ibs), ib_buf(20), patch_ib(num_ibs))
            end if
            patch_ib(num_ibs)%gbl_patch_id = gbl_id
            patch_ib(num_ibs)%force = ib_buf(2:4)
            patch_ib(num_ibs)%torque = ib_buf(5:7)
            patch_ib(num_ibs)%vel = ib_buf(8:10)
            patch_ib(num_ibs)%angular_vel = ib_buf(11:13)
            patch_ib(num_ibs)%angles = ib_buf(14:16)
            patch_ib(num_ibs)%x_centroid = ib_buf(17)
            patch_ib(num_ibs)%y_centroid = ib_buf(18)
            patch_ib(num_ibs)%z_centroid = ib_buf(19)
            patch_ib(num_ibs)%radius = ib_buf(20)
            if (patch_ib(num_ibs)%thermal_bc == 3) patch_ib(num_ibs)%Twall = ib_buf(21)
            patch_ib(num_ibs)%mass_bank = ib_buf(22)
            local_ib_patch_ids(num_ibs) = num_ibs
        end do

        close (file_unit)
        deallocate (namelist_ibs)

        num_local_ibs = num_ibs

        ! A CFL-mode save lands past t_save*n_start; resume from the time it was written at (ranks may hold no record)
        if (cfl_dt .and. t_step > 0) call s_set_restart_time(t_rst)

    end subroutine s_read_ib_restart_data

    !> CFL mode: rank 0 records the time a save was written at, which lands past t_save*save_count
    impure subroutine s_write_restart_time(save_count)

        integer, intent(in)     :: save_count
        character(len=path_len) :: file_loc
        integer                 :: file_unit

        if (proc_rank /= 0) return
        call s_create_directory(trim(case_dir) // '/restart_data')
        write (file_loc, '(A,I0,A)') trim(case_dir) // '/restart_data/time_', save_count, '.dat'
        open (newunit=file_unit, file=trim(file_loc), form='unformatted', access='stream', status='replace')
        write (file_unit) mytime
        close (file_unit)

    end subroutine s_write_restart_time

    !> CFL mode: resume from the time save n_start was written at (s_write_restart_time)
    impure subroutine s_read_restart_time()

        character(len=path_len) :: file_loc
        integer                 :: file_unit, ios
        real(wp)                :: t_rst

        t_rst = -huge(1._wp)
        if (proc_rank == 0) then
            write (file_loc, '(A,I0,A)') trim(case_dir) // '/restart_data/time_', n_start, '.dat'
            open (newunit=file_unit, file=trim(file_loc), form='unformatted', access='stream', status='old', action='read', &
                  & iostat=ios)
            if (ios == 0) then
                read (file_unit, iostat=ios) t_rst
                close (file_unit)
            end if
            if (ios /= 0) then
                t_rst = -huge(1._wp)
                print '(A)', 'WARNING: ' // trim(file_loc) // ' not found; restarting from t = t_save*n_start'
            end if
        end if
        call s_set_restart_time(t_rst)

    end subroutine s_read_restart_time

    !> Set mytime to the largest saved time over ranks (-huge on a rank holding no record); none keeps t_save*n_start
    impure subroutine s_set_restart_time(t_rst)

        real(wp), intent(in) :: t_rst
        real(wp)             :: t_glb

        t_glb = t_rst
#ifdef MFC_MPI
        call s_mpi_allreduce_max(t_rst, t_glb)
#endif
        if (t_glb > 0._wp) mytime = t_glb

    end subroutine s_set_restart_time

    !> ib_mass_relax = -1 (default): N = 30 for a moving body, else 0 (a fixed body leaks little, and the slip-wall N = 1 costs too
    !! much on some GPUs to be a default). It is 0 wherever an explicit value is refused (cyl_coord, igr, bubbles, model_eqns /= 2,
    !! a blowing body), with a surface reaction (ib_flux_wall conserves there), and with hypoelasticity or mhd (their extra
    !! variables are not scaled), so the default never invalidates a case. Explicit values are unchanged. Called while patch_ib
    !! still holds the case-file patches (particle-cloud bodies carry no blowing or reaction), so every rank resolves alike.
    impure subroutine s_resolve_ib_mass_relax()

        if (ib_mass_relax >= 0) return
        ib_mass_relax = 0
        if (cyl_coord .or. igr .or. bubbles_euler .or. model_eqns /= 2 .or. hypoelasticity .or. mhd) return
        if (any(patch_ib(1:num_ibs)%v_blow > 0._wp) .or. any(patch_ib(1:num_ibs)%inj_species > 0)) return
        if (any(patch_ib(1:num_ibs)%surface_reaction /= 0)) return
        if (moving_immersed_boundary_flag) ib_mass_relax = 30

    end subroutine s_resolve_ib_mass_relax

    !> @brief Completes this rank's IB neighborhood once s_read_ib_restart_data has loaded only the IBs it owns: every rank sends
    !! its own IBs to, and receives the owned IBs of, each distinct rank in ib_neighbor_ranks, appending them to patch_ib after its
    !! own.
    subroutine s_build_ib_neighborhood()

#ifdef MFC_MPI
        integer, allocatable, dimension(:)                     :: nbr_ranks, recv_counts, requests
        type(ib_patch_parameters), allocatable, dimension(:,:) :: recv_ibs
        integer                                                :: i, n_nbrs, nreqs, patch_bytes, ierr
#endif

        call s_compute_ib_neighbor_ranks()

#ifdef MFC_MPI
        if (num_procs > 1) then
            ! A rank can fill several table slots (periodicity, few ranks) or be its own neighbor; exchange once per distinct rank
            allocate (nbr_ranks(size(ib_neighbor_ranks)))
            nbr_ranks = reshape(ib_neighbor_ranks, [size(ib_neighbor_ranks)])
            n_nbrs = 0
            do i = 1, size(nbr_ranks)
                if (nbr_ranks(i) < 0 .or. nbr_ranks(i) == proc_rank) cycle
                if (any(nbr_ranks(1:n_nbrs) == nbr_ranks(i))) cycle
                n_nbrs = n_nbrs + 1
                nbr_ranks(n_nbrs) = nbr_ranks(i)
            end do

            ! the IBs loaded from restart are this rank's own; neighbors learn their owner from the sender below
            patch_ib(1:num_local_ibs)%owner_rank = proc_rank

            allocate (recv_counts(n_nbrs), requests(2*n_nbrs))
            do i = 1, n_nbrs
                call MPI_IRECV(recv_counts(i), 1, MPI_INTEGER, nbr_ranks(i), 500, MPI_COMM_WORLD, requests(2*i - 1), ierr)
                call MPI_ISEND(num_local_ibs, 1, MPI_INTEGER, nbr_ranks(i), 500, MPI_COMM_WORLD, requests(2*i), ierr)
            end do
            call MPI_WAITALL(2*n_nbrs, requests, MPI_STATUSES_IGNORE, ierr)

            patch_bytes = storage_size(patch_ib(1))/8
            allocate (recv_ibs(max(1, maxval(recv_counts)), n_nbrs))
            nreqs = 0
            do i = 1, n_nbrs
                if (recv_counts(i) > 0) then
                    nreqs = nreqs + 1
                    call MPI_IRECV(recv_ibs(:,i), recv_counts(i)*patch_bytes, MPI_BYTE, nbr_ranks(i), 501, MPI_COMM_WORLD, &
                                   & requests(nreqs), ierr)
                end if
                if (num_local_ibs > 0) then
                    nreqs = nreqs + 1
                    call MPI_ISEND(patch_ib, num_local_ibs*patch_bytes, MPI_BYTE, nbr_ranks(i), 501, MPI_COMM_WORLD, &
                                   & requests(nreqs), ierr)
                end if
            end do
            call MPI_WAITALL(nreqs, requests, MPI_STATUSES_IGNORE, ierr)

            do i = 1, n_nbrs
                @:PROHIBIT(num_ibs + recv_counts(i) > num_ib_patches_max_namelist, &
                           & "IB neighborhood exceeds patch_ib capacity. Increase num_ib_patches_max_namelist.")
                @:PROHIBIT(num_ibs + recv_counts(i) > num_local_ibs_max, &
                           & "Owned plus neighboring IBs on a rank exceed num_local_ibs_max, which sizes ib_box and ib_face_ft. Use more ranks or increase num_local_ibs_max.")
                patch_ib(num_ibs + 1:num_ibs + recv_counts(i)) = recv_ibs(1:recv_counts(i),i)
                patch_ib(num_ibs + 1:num_ibs + recv_counts(i))%owner_rank = nbr_ranks(i)
                num_ibs = num_ibs + recv_counts(i)
            end do

            deallocate (nbr_ranks, recv_counts, requests, recv_ibs)
        end if
#endif

    end subroutine s_build_ib_neighborhood

    !> Build ib_neighbor_ranks(-1:1,-1:1,-1:1): MPI ranks of all neighbor domains. Uses two rounds of MPI_SENDRECV cascades - face
    !! neighbors are known from bc_*, edge neighbors are obtained in round 1, and (3D) corner neighbors in round 2.
    subroutine s_compute_ib_neighbor_ranks()

        integer                :: ax, k, nbr_idx, nreqs, sx, sy, sz, dx, dy, dz
        integer, allocatable   :: send_table(:,:,:), recv_tables(:,:,:,:)
        integer, dimension(52) :: requests

#ifdef MFC_MPI
        integer               :: ierr
        integer, dimension(4) :: buf4, rbuf4
        integer, dimension(2) :: buf2, rbuf2

        ax = ib_neighborhood_radius

        if (allocated(ib_neighbor_ranks)) deallocate (ib_neighbor_ranks)
        allocate (ib_neighbor_ranks(-ax:ax,-ax:ax,-ax:ax))
        ib_neighbor_ranks = MPI_PROC_NULL
        ib_neighbor_ranks(0, 0, 0) = proc_rank

        ! Fill radius-1 entries: face neighbors are known from domain decomposition
        ib_neighbor_ranks(-1, 0, 0) = bc_x%beg
        ib_neighbor_ranks(+1, 0, 0) = bc_x%end
        if (num_dims >= 2) then
            ib_neighbor_ranks(0, -1, 0) = bc_y%beg
            ib_neighbor_ranks(0, +1, 0) = bc_y%end
        end if
        if (num_dims == 3) then
            ib_neighbor_ranks(0, 0, -1) = bc_z%beg
            ib_neighbor_ranks(0, 0, +1) = bc_z%end
        end if

        if (num_dims >= 2) then
            ! Round 1a: exchange y/z face ranks with +/-x face neighbors -> xy and xz edge ranks
            buf4 = [bc_y%beg, bc_y%end, bc_z%beg, bc_z%end]

            ! Send to -x, receive from +x -> edges (+1,+/-1,0) and (+1,0,+/-1)
            call MPI_SENDRECV(buf4, 4, MPI_INTEGER, merge(bc_x%beg, MPI_PROC_NULL, bc_x%beg >= 0), 310, rbuf4, 4, MPI_INTEGER, &
                              & merge(bc_x%end, MPI_PROC_NULL, bc_x%end >= 0), 310, MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierr)
            if (bc_x%end >= 0) then
                ib_neighbor_ranks(+1, -1, 0) = rbuf4(1)
                ib_neighbor_ranks(+1, +1, 0) = rbuf4(2)
                ib_neighbor_ranks(+1, 0, -1) = rbuf4(3)
                ib_neighbor_ranks(+1, 0, +1) = rbuf4(4)
            end if

            call MPI_SENDRECV(buf4, 4, MPI_INTEGER, merge(bc_x%end, MPI_PROC_NULL, bc_x%end >= 0), 311, rbuf4, 4, MPI_INTEGER, &
                              & merge(bc_x%beg, MPI_PROC_NULL, bc_x%beg >= 0), 311, MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierr)
            if (bc_x%beg >= 0) then
                ib_neighbor_ranks(-1, -1, 0) = rbuf4(1)
                ib_neighbor_ranks(-1, +1, 0) = rbuf4(2)
                ib_neighbor_ranks(-1, 0, -1) = rbuf4(3)
                ib_neighbor_ranks(-1, 0, +1) = rbuf4(4)
            end if
        end if

        if (num_dims == 3) then
            ! Round 1b: exchange z face ranks with +/-y face neighbors -> yz edge ranks
            buf2 = [bc_z%beg, bc_z%end]

            call MPI_SENDRECV(buf2, 2, MPI_INTEGER, merge(bc_y%beg, MPI_PROC_NULL, bc_y%beg >= 0), 312, rbuf2, 2, MPI_INTEGER, &
                              & merge(bc_y%end, MPI_PROC_NULL, bc_y%end >= 0), 312, MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierr)
            if (bc_y%end >= 0) then
                ib_neighbor_ranks(0, +1, -1) = rbuf2(1)
                ib_neighbor_ranks(0, +1, +1) = rbuf2(2)
            end if

            call MPI_SENDRECV(buf2, 2, MPI_INTEGER, merge(bc_y%end, MPI_PROC_NULL, bc_y%end >= 0), 313, rbuf2, 2, MPI_INTEGER, &
                              & merge(bc_y%beg, MPI_PROC_NULL, bc_y%beg >= 0), 313, MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierr)
            if (bc_y%beg >= 0) then
                ib_neighbor_ranks(0, -1, -1) = rbuf2(1)
                ib_neighbor_ranks(0, -1, +1) = rbuf2(2)
            end if

            ! Round 2: exchange z face ranks with xy-diagonal edge neighbors -> corner ranks. Each of the 4 xy diagonals gives 2
            ! corners (the +/-z variants). Pattern: send buf2 to mirror diagonal, receive from this diagonal -> that edge's z face
            ! ranks.
            #:for DX, DY, MDX, MDY, TAG in [(1,1,-1,-1,320), (1,-1,-1,1,321), (-1,1,1,-1,322), (-1,-1,1,1,323)]
                call MPI_SENDRECV(buf2, 2, MPI_INTEGER, merge(ib_neighbor_ranks(${MDX}$, ${MDY}$, 0), MPI_PROC_NULL, &
                                  & ib_neighbor_ranks(${MDX}$, ${MDY}$, 0) >= 0), ${TAG}$, rbuf2, 2, MPI_INTEGER, &
                                  & merge(ib_neighbor_ranks(${DX}$, ${DY}$, 0), MPI_PROC_NULL, ib_neighbor_ranks(${DX}$, ${DY}$, &
                                  & 0) >= 0), ${TAG}$, MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierr)
                if (ib_neighbor_ranks(${DX}$, ${DY}$, 0) >= 0) then
                    ib_neighbor_ranks(${DX}$, ${DY}$, -1) = rbuf2(1)
                    ib_neighbor_ranks(${DX}$, ${DY}$, +1) = rbuf2(2)
                end if
            #:endfor
        end if

        ! For radius > 1: extend the table by iterative 26-neighbor full-table exchanges. In each round, every rank broadcasts its
        ! current table to all 26 immediate neighbors. Their entry at offset (dx,dy,dz) from them = our entry at
        ! (dx+sx,dy+sy,dz+sz). One extension round fills the entire next shell, so ax-1 rounds suffice.
        if (ax > 1) then
            allocate (send_table(-ax:ax,-ax:ax,-ax:ax))
            allocate (recv_tables(-ax:ax,-ax:ax,-ax:ax,1:26))

            do k = 2, ax
                send_table = ib_neighbor_ranks

                nreqs = 0
                nbr_idx = 0
                do sz = -1, 1
                    do sy = -1, 1
                        do sx = -1, 1
                            if (sx == 0 .and. sy == 0 .and. sz == 0) cycle
                            nbr_idx = nbr_idx + 1
                            if (ib_neighbor_ranks(sx, sy, sz) < 0) cycle
                            nreqs = nreqs + 1
                            call MPI_IRECV(recv_tables(:,:,:,nbr_idx), (2*ax + 1)**3, MPI_INTEGER, ib_neighbor_ranks(sx, sy, sz), &
                                           & 400, MPI_COMM_WORLD, requests(nreqs), ierr)
                        end do
                    end do
                end do

                do sz = -1, 1
                    do sy = -1, 1
                        do sx = -1, 1
                            if (sx == 0 .and. sy == 0 .and. sz == 0) cycle
                            if (ib_neighbor_ranks(sx, sy, sz) < 0) cycle
                            nreqs = nreqs + 1
                            call MPI_ISEND(send_table, (2*ax + 1)**3, MPI_INTEGER, ib_neighbor_ranks(sx, sy, sz), 400, &
                                           & MPI_COMM_WORLD, requests(nreqs), ierr)
                        end do
                    end do
                end do

                call MPI_WAITALL(nreqs, requests, MPI_STATUSES_IGNORE, ierr)

                nbr_idx = 0
                do sz = -1, 1
                    do sy = -1, 1
                        do sx = -1, 1
                            if (sx == 0 .and. sy == 0 .and. sz == 0) cycle
                            nbr_idx = nbr_idx + 1
                            if (ib_neighbor_ranks(sx, sy, sz) < 0) cycle
                            do dz = -ax, ax
                                do dy = -ax, ax
                                    do dx = -ax, ax
                                        if (recv_tables(dx, dy, dz, nbr_idx) == MPI_PROC_NULL) cycle
                                        if (dx + sx < -ax .or. dx + sx > ax) cycle
                                        if (dy + sy < -ax .or. dy + sy > ax) cycle
                                        if (dz + sz < -ax .or. dz + sz > ax) cycle
                                        if (ib_neighbor_ranks(dx + sx, dy + sy, dz + sz) /= MPI_PROC_NULL) cycle
                                        ib_neighbor_ranks(dx + sx, dy + sy, dz + sz) = recv_tables(dx, dy, dz, nbr_idx)
                                    end do
                                end do
                            end do
                        end do
                    end do
                end do
            end do

            deallocate (send_table, recv_tables)
        end if
#endif

    end subroutine s_compute_ib_neighbor_ranks

    subroutine s_get_neighbor_bounds()

        real(wp)           :: beg_val, end_val, recv_val, bound, local_max_ib_bound, max_ib_bound, min_rank_width
        integer            :: k, send_neighbor, recv_neighbor, ierr, hops_auto, hops_min
        character(len=256) :: radius_msg

        ! Default: unbounded in all directions (covers single-rank and no-MPI cases)

        neighbor_domain_x%beg = -huge(0._wp)
        neighbor_domain_x%end = huge(0._wp)
        neighbor_domain_y%beg = -huge(0._wp)
        neighbor_domain_y%end = huge(0._wp)
        neighbor_domain_z%beg = -huge(0._wp)
        neighbor_domain_z%end = huge(0._wp)

#ifdef MFC_MPI
        ! Hops the largest body needs in each decomposed direction: its half-extent over that direction's thinnest rank (a
        ! direction with one rank never hops). The radius is a count of rank hops, so the hop that needs the most is the one
        ! across the thinnest rank. The automatic choice adds a 1.1 margin; a radius from the case file must reach the bare count,
        ! or a rank the body covers drops it and silently runs without it.
        local_max_ib_bound = -1._wp
        do k = 1, num_ibs
            call s_get_ib_bound(patch_ib(k), bound)
            local_max_ib_bound = max(local_max_ib_bound, bound)
        end do
        do k = 1, num_particle_clouds
            if (particle_cloud(k)%particle_type /= PARTICLE_TYPE_IB) cycle
            local_max_ib_bound = max(local_max_ib_bound, particle_cloud(k)%radius)
        end do
        ! patch_ib holds only this rank's bodies, so reduce over every rank
        call s_mpi_allreduce_max(local_max_ib_bound, max_ib_bound)

        hops_auto = 1
        hops_min = 1
        #:for X, ID, DIM in [('x', 1, 'm'), ('y', 2, 'n'), ('z', 3, 'p')]
            if (num_dims >= ${ID}$) then
                call s_mpi_allreduce_min(abs(${X}$_cb(${DIM}$) - ${X}$_cb(-1)), min_rank_width)
                if (num_procs_${X}$ > 1 .and. max_ib_bound > 0._wp) then
                    hops_auto = max(hops_auto, ceiling(1.1_wp*max_ib_bound/min_rank_width))
                    hops_min = max(hops_min, ceiling(max_ib_bound/min_rank_width))
                end if
            end if
        #:endfor

        if (ib_neighborhood_radius < 1) then
            ib_neighborhood_radius = hops_auto
            if (proc_rank == 0) print *, "Automatic choice of ib_neighborhood_radius selected: ", ib_neighborhood_radius
        else if (ib_neighborhood_radius < hops_min) then
            write (radius_msg, '(A,I0,A,I0,A)') 'ib_neighborhood_radius = ', ib_neighborhood_radius, &
                   & ' is too small: the largest immersed body spans ', hops_min, &
                   & ' rank hops in a decomposed direction. Raise it, or leave it at 0 to choose it automatically.'
            call s_mpi_abort(trim(radius_msg))
        end if

        ! For each direction, propagate the left/right boundary edges outward ib_neighborhood_radius hops. After k rounds: beg_val =
        ! left edge of the rank k hops to the left; end_val = right edge of the rank k hops to the right.
        #:for X, ID, TAG, DIM in [('x', 1, 100, 'm'), ('y', 2, 102, 'n'), ('z', 3, 104, 'p')]
            if (num_dims >= ${ID}$) then
                beg_val = ${X}$_cb(-1)
                end_val = ${X}$_cb(${DIM}$)
                do k = 1, ib_neighborhood_radius
                    send_neighbor = merge(bc_${X}$%end, MPI_PROC_NULL, bc_${X}$%end >= 0)
                    recv_neighbor = merge(bc_${X}$%beg, MPI_PROC_NULL, bc_${X}$%beg >= 0)
                    recv_val = -huge(0._wp)
                    call MPI_SENDRECV(beg_val, 1, mpi_p, send_neighbor, ${TAG}$, recv_val, 1, mpi_p, recv_neighbor, ${TAG}$, &
                                      & MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierr)
                    beg_val = recv_val

                    send_neighbor = merge(bc_${X}$%beg, MPI_PROC_NULL, bc_${X}$%beg >= 0)
                    recv_neighbor = merge(bc_${X}$%end, MPI_PROC_NULL, bc_${X}$%end >= 0)
                    recv_val = huge(0._wp)
                    call MPI_SENDRECV(end_val, 1, mpi_p, send_neighbor, ${TAG + 1}$, recv_val, 1, mpi_p, recv_neighbor, &
                                      & ${TAG + 1}$, MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierr)
                    end_val = recv_val

                    ! protect from looping back around on yourself multiple times
                    if (f_approx_equal(beg_val, ${X}$_cb(${DIM}$)) .or. f_approx_equal(end_val, ${X}$_cb(-1))) then
                        beg_val = -huge(0._wp)
                        end_val = huge(0._wp)
                        exit
                    end if
                end do
                neighbor_domain_${X}$%beg = beg_val
                neighbor_domain_${X}$%end = end_val
            end if
        #:endfor
#endif

    end subroutine s_get_neighbor_bounds

end module m_start_up
