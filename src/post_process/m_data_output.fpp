!>
!! @file
!! @brief Contains module m_data_output

!> @brief Writes post-processed grid and flow-variable data to Silo-HDF5 or binary database files
module m_data_output

#ifdef MFC_MPI
    use mpi
#endif

    use m_derived_types
    use m_global_parameters
    use m_derived_variables
    use m_mpi_proxy
    use m_compile_specific
    use m_helper
    use m_variables_conversion
    use m_chemistry, only: s_compute_q_T_sf
    use m_data_input, only: amr_fine, amr_num_fine
    use m_eos
    use m_constants, only: format_silo, format_binary, precision_single, ib_state_nfields

    implicit none

    private; public :: s_initialize_data_output_module, s_define_output_region, s_open_formatted_database_file, &
        & s_open_intf_data_file, s_open_energy_data_file, s_write_grid_to_formatted_database_file, &
        & s_write_variable_to_formatted_database_file, s_write_lag_bubbles_results_to_text, &
        & s_write_lag_bubbles_to_formatted_database_file, s_write_ib_state_files, s_write_intf_data_file, &
        & s_write_energy_data_file, s_write_ib_bodies_to_formatted_database_file, s_write_amr_to_formatted_database_file, &
        & s_close_formatted_database_file, s_close_intf_data_file, s_close_energy_data_file, s_finalize_data_output_module, out

    ! Include Silo-HDF5 interface library
    include 'silo_f9x.inc'

    !> Silo datatype of a real(wp) array (grid coordinates, point meshes and point variables). A --single build must not declare
    !! DB_DOUBLE for wp data: Silo then reads two floats per coordinate and the second half of every array from past its end
    !! (garbage, sometimes NaN).
    integer, parameter :: db_real = merge(DB_DOUBLE, DB_FLOAT, wp == dp)

    !> Output workspace: flow variable buffers, VisIt extents/offsets, directory paths, file handles, and variable count.
    type(output_context) :: out

    ! Generic error flag for Silo-HDF5 and Binary I/O operations
    integer, private :: err

    !> Name of the Lagrangian output files and Silo point mesh: lag_bubbles or lag_particles
    character(len=13), private :: lag_name = 'lag_bubbles'
    integer, private           :: intf_unit = -1    !< File unit of intf_data.dat
    integer, private           :: energy_unit = -1  !< File unit of eng_data.dat

contains

    !> Allocate storage arrays, configure output directories, and count flow variables for formatted database output.
    impure subroutine s_initialize_data_output_module()

        character(LEN=len_trim(case_dir) + 2*name_len) :: file_loc
        logical                                        :: dir_check

        allocate (out%q_sf(-offset_x%beg:m + offset_x%end,-offset_y%beg:n + offset_y%end,-offset_z%beg:p + offset_z%end))
        if (grid_geometry == 3) then
            allocate (out%cyl_q_sf(-offset_y%beg:n + offset_y%end,-offset_z%beg:p + offset_z%end,-offset_x%beg:m + offset_x%end))
        end if

        if (precision == precision_single) then
            allocate (out%q_sf_s(-offset_x%beg:m + offset_x%end,-offset_y%beg:n + offset_y%end,-offset_z%beg:p + offset_z%end))
            if (grid_geometry == 3) then
                allocate (out%cyl_q_sf_s(-offset_y%beg:n + offset_y%end,-offset_z%beg:p + offset_z%end, &
                          & -offset_x%beg:m + offset_x%end))
            end if
        end if

        if (n == 0) then
            allocate (out%q_root_sf(0:m_root,0:0,0:0))
            if (precision == precision_single) then
                allocate (out%q_root_sf_s(0:m_root,0:0,0:0))
            end if
        end if

        ! Allocating the spatial and data extents and also the variables for the offsets and the one bookkeeping the number of
        ! cell-boundaries in each active coordinate direction. Note that all these variables are only needed by the Silo-HDF5 format
        ! for multidimensional data.
        if (format == format_silo) then
            allocate (out%data_extents(1:2,0:num_procs - 1))

            if (p > 0) then
                allocate (out%spatial_extents(1:6,0:num_procs - 1))
                allocate (out%lo_offset(1:3))
                allocate (out%hi_offset(1:3))
                allocate (out%dims(1:3))
            else if (n > 0) then
                allocate (out%spatial_extents(1:4,0:num_procs - 1))
                allocate (out%lo_offset(1:2))
                allocate (out%hi_offset(1:2))
                allocate (out%dims(1:2))
            else
                allocate (out%spatial_extents(1:2,0:num_procs - 1))
                allocate (out%lo_offset(1:1))
                allocate (out%hi_offset(1:1))
                allocate (out%dims(1:1))
            end if
        end if

        ! The size of the ghost zone layer in each of the active coordinate directions was set in the module m_mpi_proxy.f90. The
        ! results are now transferred to the local variables of this module when they are required by the Silo-HDF5 format, for
        ! multidimensional data sets. With the same, latter, requirements, the variables bookkeeping the number of cell-boundaries
        ! in each active coordinate direction are also set here.
        if (format == format_silo) then
            if (p > 0) then
                if (grid_geometry == 3) then
                    out%lo_offset(:) = (/offset_y%beg, offset_z%beg, offset_x%beg/)
                    out%hi_offset(:) = (/offset_y%end, offset_z%end, offset_x%end/)
                else
                    out%lo_offset(:) = (/offset_x%beg, offset_y%beg, offset_z%beg/)
                    out%hi_offset(:) = (/offset_x%end, offset_y%end, offset_z%end/)
                end if

                if (grid_geometry == 3) then
                    out%dims(:) = (/n + offset_y%beg + offset_y%end + 2, p + offset_z%beg + offset_z%end + 2, &
                             & m + offset_x%beg + offset_x%end + 2/)
                else
                    out%dims(:) = (/m + offset_x%beg + offset_x%end + 2, n + offset_y%beg + offset_y%end + 2, &
                             & p + offset_z%beg + offset_z%end + 2/)
                end if
            else if (n > 0) then
                out%lo_offset(:) = (/offset_x%beg, offset_y%beg/)
                out%hi_offset(:) = (/offset_x%end, offset_y%end/)

                out%dims(:) = (/m + offset_x%beg + offset_x%end + 2, n + offset_y%beg + offset_y%end + 2/)
            else
                out%lo_offset(:) = (/offset_x%beg/)
                out%hi_offset(:) = (/offset_x%end/)
                out%dims(:) = (/m + offset_x%beg + offset_x%end + 2/)
            end if
        end if

        if (format == format_silo) then
            out%dbdir = trim(case_dir) // '/silo_hdf5'

            write (out%proc_rank_dir, '(A,I0)') '/p', proc_rank

            out%proc_rank_dir = trim(out%dbdir) // trim(out%proc_rank_dir)

            file_loc = trim(out%proc_rank_dir) // '/.'

            call my_inquire(file_loc, dir_check)
            if (dir_check .neqv. .true.) then
                call s_create_directory(trim(out%proc_rank_dir))
            end if

            if (proc_rank == 0) then
                out%rootdir = trim(out%dbdir) // '/root'

                file_loc = trim(out%rootdir) // '/.'

                call my_inquire(file_loc, dir_check)
                if (dir_check .neqv. .true.) then
                    call s_create_directory(trim(out%rootdir))
                end if
            end if
        else
            out%dbdir = trim(case_dir) // '/binary'

            write (out%proc_rank_dir, '(A,I0)') '/p', proc_rank

            out%proc_rank_dir = trim(out%dbdir) // trim(out%proc_rank_dir)

            file_loc = trim(out%proc_rank_dir) // '/.'

            call my_inquire(file_loc, dir_check)

            if (dir_check .neqv. .true.) then
                call s_create_directory(trim(out%proc_rank_dir))
            end if

            if (n == 0 .and. proc_rank == 0) then
                out%rootdir = trim(out%dbdir) // '/root'

                file_loc = trim(out%rootdir) // '/.'

                call my_inquire(file_loc, dir_check)

                if (dir_check .neqv. .true.) then
                    call s_create_directory(trim(out%rootdir))
                end if
            end if
        end if

        if (particles_lagrange) lag_name = 'lag_particles'
        if (euler_lagrange) then  ! Lagrangian solver
            if (lag_txt_wrt) then
                out%dbdir = trim(case_dir) // '/' // trim(lag_name) // '_post_process'
                file_loc = trim(out%dbdir) // '/.'
                call my_inquire(file_loc, dir_check)

                if (dir_check .neqv. .true.) then
                    call s_create_directory(trim(out%dbdir))
                end if
            end if
        end if

        ! Contrary to the Silo-HDF5 database format, handles of the Binary database master/root and slave/local process files are
        ! perfectly static throughout post-process. Hence, they are set here so that they do not have to be repetitively computed in
        ! later procedures.
        if (format == format_binary) then
            if (n == 0 .and. proc_rank == 0) out%dbroot = 2
            out%dbfile = 1
        end if

    end subroutine s_initialize_data_output_module

    !> Compute the cell-index bounds for the user-specified partial output domain in each coordinate direction.
    impure subroutine s_define_output_region

        integer :: i
        integer :: lower_bound, upper_bound

        #:for X, M in [('x', 'm'), ('y', 'n'), ('z', 'p')]
            if (${M}$ == 0) return  ! Early return for y or z if simulation is 1D or 2D

            lower_bound = -offset_${X}$%beg
            upper_bound = ${M}$ + offset_${X}$%end

            do i = lower_bound, upper_bound
                if (${X}$_cc(i) > ${X}$_output%beg) then
                    ${X}$_output_idx%beg = i + offset_${X}$%beg
                    exit
                end if
            end do

            do i = upper_bound, lower_bound, -1
                if (${X}$_cc(i) < ${X}$_output%end) then
                    ${X}$_output_idx%end = i + offset_${X}$%beg
                    exit
                end if
            end do

            ! If no grid points are within the output region
            if ((${X}$_cc(lower_bound) > ${X}$_output%end) .or. (${X}$_cc(upper_bound) < ${X}$_output%beg)) then
                ${X}$_output_idx%beg = 0
                ${X}$_output_idx%end = 0
            end if
        #:endfor

    end subroutine s_define_output_region

    !> Open (or create) the Silo-HDF5 or Binary formatted database slave and master files for a given time step.
    impure subroutine s_open_formatted_database_file(t_step)

        integer, intent(in)                            :: t_step
        character(LEN=len_trim(case_dir) + 3*name_len) :: file_loc
        integer                                        :: ierr

        if (format == format_silo) then
            write (file_loc, '(A,I0,A)') '/', t_step, '.silo'
            file_loc = trim(out%proc_rank_dir) // trim(file_loc)

            ierr = DBCREATE(trim(file_loc), len_trim(file_loc), DB_CLOBBER, DB_LOCAL, 'MFC v3.0', 8, DB_HDF5, out%dbfile)

            if (out%dbfile == -1) then
                call s_mpi_abort('Unable to create Silo-HDF5 database ' // 'slave file ' // trim(file_loc) // '. ' // 'Exiting.')
            end if

            if (proc_rank == 0) then
                write (file_loc, '(A,I0,A)') '/collection_', t_step, '.silo'
                file_loc = trim(out%rootdir) // trim(file_loc)

                ierr = DBCREATE(trim(file_loc), len_trim(file_loc), DB_CLOBBER, DB_LOCAL, 'MFC v3.0', 8, DB_HDF5, out%dbroot)

                if (out%dbroot == -1) then
                    call s_mpi_abort('Unable to create Silo-HDF5 database ' // 'master file ' // trim(file_loc) // '. ' &
                                     & // 'Exiting.')
                end if
            end if
        else
            write (file_loc, '(A,I0,A)') '/', t_step, '.dat'
            file_loc = trim(out%proc_rank_dir) // trim(file_loc)

            open (out%dbfile, IOSTAT=err, FILE=trim(file_loc), form='unformatted', STATUS='replace')

            if (err /= 0) then
                call s_mpi_abort('Unable to create Binary database slave ' // 'file ' // trim(file_loc) // '. Exiting.')
            end if

            ! Counted as variables are written and backfilled on close
            out%dbvars = 0

            if (output_partial_domain) then
                write (out%dbfile) x_output_idx%end - x_output_idx%beg, y_output_idx%end - y_output_idx%beg, &
                       & z_output_idx%end - z_output_idx%beg, out%dbvars
            else
                write (out%dbfile) m, n, p, out%dbvars
            end if

            if (n == 0 .and. proc_rank == 0) then
                write (file_loc, '(A,I0,A)') '/', t_step, '.dat'
                file_loc = trim(out%rootdir) // trim(file_loc)

                open (out%dbroot, IOSTAT=err, FILE=trim(file_loc), form='unformatted', STATUS='replace')

                if (err /= 0) then
                    call s_mpi_abort('Unable to create Binary database ' // 'master file ' // trim(file_loc) // '. Exiting.')
                end if

                if (output_partial_domain) then
                    write (out%dbroot) x_output_idx%end - x_output_idx%beg, 0, 0, out%dbvars
                else
                    write (out%dbroot) m_root, 0, 0, out%dbvars
                end if
            end if
        end if

    end subroutine s_open_formatted_database_file

    !> Open the interface data file for appending extracted interface coordinates.
    impure subroutine s_open_intf_data_file()

        character(LEN=path_len + 3*name_len) :: file_path

        write (file_path, '(A)') '/intf_data.dat'
        file_path = trim(case_dir) // trim(file_path)

        open (newunit=intf_unit, FILE=trim(file_path), form='formatted', POSITION='append', STATUS='unknown')

    end subroutine s_open_intf_data_file

    !> Open the energy data file for appending volume-integrated energy budget quantities.
    impure subroutine s_open_energy_data_file()

        character(LEN=path_len + 3*name_len) :: file_path

        write (file_path, '(A)') '/eng_data.dat'
        file_path = trim(case_dir) // trim(file_path)

        open (newunit=energy_unit, FILE=trim(file_path), form='formatted', POSITION='append', STATUS='unknown')

    end subroutine s_open_energy_data_file

    !> Write the computational grid (cell-boundary coordinates) to the formatted database slave and master files.
    impure subroutine s_write_grid_to_formatted_database_file(t_step)

        integer, intent(in) :: t_step

        ! NAG compiler requires these to be statically sized
        character(LEN=4*name_len), dimension(num_procs) :: meshnames
        integer, dimension(num_procs)                   :: meshtypes
        integer                                         :: i
        integer                                         :: ierr
        !> DBADDDOPT takes doubles whatever wp is. Allocated explicitly, never by assignment: ifx/ifort default to -assume
        !! norealloc_lhs, where assigning to an unallocated allocatable is an error, not an allocation.
        real(dp), allocatable :: extents_dp(:,:)
        integer               :: extents_size

        if (format == format_silo) then
            ! For multidimensional data sets, the spatial extents of all of the grid(s) handled by the local processor(s) are
            ! recorded so that they may be written, by root processor, to the formatted database master file.
            if (num_procs > 1) then
                call s_mpi_gather_spatial_extents(out%spatial_extents)
            else if (p > 0) then
                if (grid_geometry == 3) then
                    out%spatial_extents(:,0) = (/minval(y_cb), minval(z_cb), minval(x_cb), maxval(y_cb), maxval(z_cb), &
                                        & maxval(x_cb)/)
                else
                    out%spatial_extents(:,0) = (/minval(x_cb), minval(y_cb), minval(z_cb), maxval(x_cb), maxval(y_cb), &
                                        & maxval(z_cb)/)
                end if
            else if (n > 0) then
                out%spatial_extents(:,0) = (/minval(x_cb), minval(y_cb), maxval(x_cb), maxval(y_cb)/)
            else
                out%spatial_extents(:,0) = (/minval(x_cb), maxval(x_cb)/)
            end if

            ! Next, the root processor proceeds to record all of the spatial extents in the formatted database master file. In
            ! addition, it also records a sub-domain connectivity map so that the entire grid may be reassembled by looking at the
            ! master file.
            if (proc_rank == 0) then
                do i = 1, num_procs
                    write (meshnames(i), '(A,I0,A,I0,A)') '../p', i - 1, '/', t_step, '.silo:rectilinear_grid'
                end do

                meshtypes = DB_QUAD_RECT

                err = DBSET2DSTRLEN(len(meshnames(1)))
                err = DBMKOPTLIST(2, out%optlist)
                extents_size = size(out%spatial_extents, 1)
                err = DBADDIOPT(out%optlist, DBOPT_EXTENTS_SIZE, extents_size)
                allocate (extents_dp(size(out%spatial_extents, 1), size(out%spatial_extents, 2)))
                extents_dp = real(out%spatial_extents, dp)
                err = DBADDDOPT(out%optlist, DBOPT_EXTENTS, extents_dp)
                err = DBPUTMMESH(out%dbroot, 'rectilinear_grid', 16, num_procs, meshnames, len_trim(meshnames), meshtypes, &
                                 & out%optlist, ierr)
                err = DBFREEOPTLIST(out%optlist)
                deallocate (extents_dp)
            end if

            ! Finally, the local quadrilateral mesh, either 2D or 3D, along with its offsets that indicate the presence and size of
            ! ghost zone layer(s), are put in the formatted database slave file.

            ! Silo carries the mesh coordinates in their own datatype, separate from the flow variables, so the cell boundaries
            ! are copied down to single precision here when that is what was asked for. Without this the mesh is always written as
            ! DB_DOUBLE, which keeps downstream readers on a double-precision path regardless of `precision`.
            if (precision == precision_single) then
                x_cb_s = real(x_cb, sp)
                if (n > 0) then
                    y_cb_s = real(y_cb, sp)
                    if (p > 0) z_cb_s = real(z_cb, sp)
                end if
            end if

            if (p > 0) then
                err = DBMKOPTLIST(2, out%optlist)
                err = DBADDIAOPT(out%optlist, DBOPT_LO_OFFSET, size(out%lo_offset), out%lo_offset)
                err = DBADDIAOPT(out%optlist, DBOPT_HI_OFFSET, size(out%hi_offset), out%hi_offset)
                #:for PRECISION, SFX, DBT in [(1,'_s','DB_FLOAT'),(2,'','db_real')]
                    if (precision == ${PRECISION}$) then
                        if (grid_geometry == 3) then
                            err = DBPUTQM(out%dbfile, 'rectilinear_grid', 16, 'x', 1, 'y', 1, 'z', 1, y_cb${SFX}$, z_cb${SFX}$, &
                                          & x_cb${SFX}$, out%dims, 3, ${DBT}$, DB_COLLINEAR, out%optlist, ierr)
                        else
                            err = DBPUTQM(out%dbfile, 'rectilinear_grid', 16, 'x', 1, 'y', 1, 'z', 1, x_cb${SFX}$, y_cb${SFX}$, &
                                          & z_cb${SFX}$, out%dims, 3, ${DBT}$, DB_COLLINEAR, out%optlist, ierr)
                        end if
                    end if
                #:endfor
                err = DBFREEOPTLIST(out%optlist)
            else if (n > 0) then
                err = DBMKOPTLIST(2, out%optlist)
                err = DBADDIAOPT(out%optlist, DBOPT_LO_OFFSET, size(out%lo_offset), out%lo_offset)
                err = DBADDIAOPT(out%optlist, DBOPT_HI_OFFSET, size(out%hi_offset), out%hi_offset)
                #:for PRECISION, SFX, DBT in [(1,'_s','DB_FLOAT'),(2,'','db_real')]
                    if (precision == ${PRECISION}$) then
                        err = DBPUTQM(out%dbfile, 'rectilinear_grid', 16, 'x', 1, 'y', 1, 'z', 1, x_cb${SFX}$, y_cb${SFX}$, &
                                      & DB_F77NULL, out%dims, 2, ${DBT}$, DB_COLLINEAR, out%optlist, ierr)
                    end if
                #:endfor
                err = DBFREEOPTLIST(out%optlist)
            else
                err = DBMKOPTLIST(2, out%optlist)
                err = DBADDIAOPT(out%optlist, DBOPT_LO_OFFSET, size(out%lo_offset), out%lo_offset)
                err = DBADDIAOPT(out%optlist, DBOPT_HI_OFFSET, size(out%hi_offset), out%hi_offset)
                #:for PRECISION, SFX, DBT in [(1,'_s','DB_FLOAT'),(2,'','db_real')]
                    if (precision == ${PRECISION}$) then
                        err = DBPUTQM(out%dbfile, 'rectilinear_grid', 16, 'x', 1, 'y', 1, 'z', 1, x_cb${SFX}$, DB_F77NULL, &
                                      & DB_F77NULL, out%dims, 1, ${DBT}$, DB_COLLINEAR, out%optlist, ierr)
                    end if
                #:endfor
                err = DBFREEOPTLIST(out%optlist)
            end if
        else if (format == format_binary) then
            ! Multidimensional local grid data is written to the formatted database slave file. Recall that no master file to
            ! maintained in multidimensions.
            if (p > 0) then
                if (precision == precision_single) then
                    write (out%dbfile) real(x_cb, sp), real(y_cb, sp), real(z_cb, sp)
                else
                    if (output_partial_domain) then
                        write (out%dbfile) x_cb(x_output_idx%beg - 1:x_output_idx%end), &
                               & y_cb(y_output_idx%beg - 1:y_output_idx%end), z_cb(z_output_idx%beg - 1:z_output_idx%end)
                    else
                        write (out%dbfile) x_cb, y_cb, z_cb
                    end if
                end if
            else if (n > 0) then
                if (precision == precision_single) then
                    write (out%dbfile) real(x_cb, sp), real(y_cb, sp)
                else
                    if (output_partial_domain) then
                        write (out%dbfile) x_cb(x_output_idx%beg - 1:x_output_idx%end), y_cb(y_output_idx%beg - 1:y_output_idx%end)
                    else
                        write (out%dbfile) x_cb, y_cb
                    end if
                end if

                ! One-dimensional local grid data is written to the formatted database slave file. In addition, the local grid data
                ! is put together by the root process and written to the master file.
            else
                if (precision == precision_single) then
                    write (out%dbfile) real(x_cb, sp)
                else
                    if (output_partial_domain) then
                        write (out%dbfile) x_cb(x_output_idx%beg - 1:x_output_idx%end)
                    else
                        write (out%dbfile) x_cb
                    end if
                end if

                if (num_procs > 1) then
                    call s_mpi_defragment_1d_grid_variable()
                else
                    x_root_cb(:) = x_cb(:)
                end if

                if (proc_rank == 0) then
                    if (precision == precision_single) then
                        write (out%dbroot) real(x_root_cb, wp)
                    else
                        if (output_partial_domain) then
                            write (out%dbroot) x_root_cb(x_output_idx%beg - 1:x_output_idx%end)
                        else
                            write (out%dbroot) x_root_cb
                        end if
                    end if
                end if
            end if
        end if

    end subroutine s_write_grid_to_formatted_database_file

    !> Write a single flow variable field to the formatted database slave and master files for a given time step.
    impure subroutine s_write_variable_to_formatted_database_file(varname, t_step)

        character(LEN=*), intent(in) :: varname
        integer, intent(in)          :: t_step
        !> see s_open_formatted_database_file: allocated explicitly for -assume norealloc_lhs
        real(dp), allocatable :: extents_dp(:,:)

        ! NAG compiler requires these to be statically sized
        character(LEN=4*name_len), dimension(num_procs) :: varnames
        integer, dimension(num_procs)                   :: vartypes
        integer                                         :: i, j, k
        integer                                         :: ierr
        integer                                         :: extents_size

        if (format == format_silo) then
            ! Determining the extents of the flow variable on each local process and gathering all this information on root process
            if (num_procs > 1) then
                call s_mpi_gather_data_extents(out%q_sf, out%data_extents)
            else
                out%data_extents(:,0) = (/minval(out%q_sf), maxval(out%q_sf)/)
            end if

            if (proc_rank == 0) then
                do i = 1, num_procs
                    write (varnames(i), '(A,I0,A,I0,A)') '../p', i - 1, '/', t_step, '.silo:' // trim(varname)
                end do

                vartypes = DB_QUADVAR

                err = DBSET2DSTRLEN(len(varnames(1)))
                err = DBMKOPTLIST(2, out%optlist)
                extents_size = size(out%data_extents, 1)
                err = DBADDIOPT(out%optlist, DBOPT_EXTENTS_SIZE, extents_size)
                allocate (extents_dp(size(out%data_extents, 1), size(out%data_extents, 2)))
                extents_dp = real(out%data_extents, dp)
                err = DBADDDOPT(out%optlist, DBOPT_EXTENTS, extents_dp)
                err = DBPUTMVAR(out%dbroot, trim(varname), len_trim(varname), num_procs, varnames, len_trim(varnames), vartypes, &
                                & out%optlist, ierr)
                err = DBFREEOPTLIST(out%optlist)
                deallocate (extents_dp)
            end if

            if (wp == dp) then
                if (precision == precision_single) then
                    do i = -offset_x%beg, m + offset_x%end
                        do j = -offset_y%beg, n + offset_y%end
                            do k = -offset_z%beg, p + offset_z%end
                                out%q_sf_s(i, j, k) = real(out%q_sf(i, j, k), sp)
                            end do
                        end do
                    end do
                    if (grid_geometry == 3) then
                        do i = -offset_x%beg, m + offset_x%end
                            do j = -offset_y%beg, n + offset_y%end
                                do k = -offset_z%beg, p + offset_z%end
                                    out%cyl_q_sf_s(j, k, i) = out%q_sf_s(i, j, k)
                                end do
                            end do
                        end do
                    end if
                else
                    if (grid_geometry == 3) then
                        do i = -offset_x%beg, m + offset_x%end
                            do j = -offset_y%beg, n + offset_y%end
                                do k = -offset_z%beg, p + offset_z%end
                                    out%cyl_q_sf(j, k, i) = out%q_sf(i, j, k)
                                end do
                            end do
                        end do
                    end if
                end if
            else if (wp == sp) then
                do i = -offset_x%beg, m + offset_x%end
                    do j = -offset_y%beg, n + offset_y%end
                        do k = -offset_z%beg, p + offset_z%end
                            out%q_sf_s(i, j, k) = out%q_sf(i, j, k)
                        end do
                    end do
                end do
                if (grid_geometry == 3) then
                    do i = -offset_x%beg, m + offset_x%end
                        do j = -offset_y%beg, n + offset_y%end
                            do k = -offset_z%beg, p + offset_z%end
                                out%cyl_q_sf_s(j, k, i) = out%q_sf_s(i, j, k)
                            end do
                        end do
                    end do
                end if
            end if

            #:for PRECISION, SFX, DBT in [(1,'_s','DB_FLOAT'),(2,'',"DB_DOUBLE")]
                if (precision == ${PRECISION}$) then
                    if (p > 0) then
                        if (grid_geometry == 3) then
                            err = DBPUTQV1(out%dbfile, trim(varname), len_trim(varname), 'rectilinear_grid', 16, &
                                           & out%cyl_q_sf${SFX}$, out%dims - 1, 3, DB_F77NULL, 0, ${DBT}$, DB_ZONECENT, &
                                           & DB_F77NULL, ierr)
                        else
                            err = DBPUTQV1(out%dbfile, trim(varname), len_trim(varname), 'rectilinear_grid', 16, out%q_sf${SFX}$, &
                                           & out%dims - 1, 3, DB_F77NULL, 0, ${DBT}$, DB_ZONECENT, DB_F77NULL, ierr)
                        end if
                    else if (n > 0) then
                        err = DBPUTQV1(out%dbfile, trim(varname), len_trim(varname), 'rectilinear_grid', 16, out%q_sf${SFX}$, &
                                       & out%dims - 1, 2, DB_F77NULL, 0, ${DBT}$, DB_ZONECENT, DB_F77NULL, ierr)
                    else
                        err = DBPUTQV1(out%dbfile, trim(varname), len_trim(varname), 'rectilinear_grid', 16, out%q_sf${SFX}$, &
                                       & out%dims - 1, 1, DB_F77NULL, 0, ${DBT}$, DB_ZONECENT, DB_F77NULL, ierr)
                    end if
                end if
            #:endfor
        else
            ! Writing the name of the flow variable and its data, associated with the local processor, to the formatted database
            ! slave file
            out%dbvars = out%dbvars + 1
            if (precision == precision_single) then
                write (out%dbfile) varname, real(out%q_sf, wp)
            else
                write (out%dbfile) varname, out%q_sf
            end if

            ! In 1D, the root process also takes care of gathering the flow variable data from all of the local processor(s) and
            ! writes it to the formatted database master file.
            if (n == 0) then
                if (num_procs > 1) then
                    call s_mpi_defragment_1d_flow_variable(out%q_sf, out%q_root_sf)
                else
                    out%q_root_sf(:,:,:) = out%q_sf(:,:,:)
                end if

                if (proc_rank == 0) then
                    if (precision == precision_single) then
                        write (out%dbroot) varname, real(out%q_root_sf, wp)
                    else
                        write (out%dbroot) varname, out%q_root_sf
                    end if
                end if
            end if
        end if

    end subroutine s_write_variable_to_formatted_database_file

    !> Overlay the AMR refined solution. Each owned fine block is written as an extra rectilinear quadmesh (Silo) or an appended
    !! block record (binary), carrying the primitive fields (mixture density, velocities, pressure, volume fractions) at true fine
    !! resolution. On rank 0 the Silo block meshes/vars are registered into the /root 'amr_blocks' multimesh and 'amr_<var>'
    !! multivars so VisIt/ParaView overlays them on the coarse 'rectilinear_grid'. Guarded by `amr` at the caller; a no-op when no
    !! fine blocks are present. Binary layout per rank: an integer block count, then per block a header [lo(3), hi(3), m, n, p,
    !! nvars], the fine cell boundaries (x_cb, then y_cb/z_cb if active), then per variable a [name, field] record (same convention
    !! as the coarse binary variables).
    impure subroutine s_write_amr_to_formatted_database_file(t_step)

        integer, intent(in)                           :: t_step
        character(LEN=name_len), allocatable          :: vnames(:)
        real(wp), allocatable, dimension(:,:,:)       :: vbuf
        type(scalar_field), allocatable, dimension(:) :: q_prim_blk
        type(scalar_field)                            :: q_T_blk
        type(int_bounds_info)                         :: ibnd(3)
        character(LEN=4*name_len), allocatable        :: entry(:)
        integer, allocatable                          :: etypes(:), counts(:)
        character(LEN=4*name_len)                     :: mname, mvar
        integer                                       :: ndims, dims(3), vdims(3), nvars, nadv
        integer                                       :: k, i, ii, d, fm, fn, fp, ierr, r, kk, tot, e

        ! Variable list (same order used both for writing and for the /root multivar registration).

        nadv = eqn_idx%adv%end - eqn_idx%adv%beg + 1
        nvars = 2 + num_dims + nadv
        allocate (vnames(nvars))
        vnames(1) = 'rho'; vnames(2) = 'pres'
        do d = 1, num_dims
            write (vnames(2 + d), '(A,I0)') 'vel', d
        end do
        do i = 1, nadv
            write (vnames(2 + num_dims + i), '(A,I0)') 'alpha', i
        end do

        if (format == format_binary) write (out%dbfile) amr_num_fine

        do k = 1, amr_num_fine
            fm = amr_fine(k)%m; fn = amr_fine(k)%n; fp = amr_fine(k)%p

            ! Convert this block's fine conservative state to primitives (same routine as the coarse path).
            allocate (q_prim_blk(1:sys_size))
            do i = 1, sys_size
                allocate (q_prim_blk(i)%sf(0:fm,0:fn,0:fp))
            end do
            allocate (q_T_blk%sf(0:fm,0:fn,0:fp))
            ibnd(1)%beg = 0; ibnd(1)%end = fm
            ibnd(2)%beg = 0; ibnd(2)%end = fn
            ibnd(3)%beg = 0; ibnd(3)%end = fp
            ! seed the temperature guess from the fine conservative state (the reacting-EOS cons->prim
            ! uses q_T as its Newton initial guess); without this q_T_blk is uninitialized -> NaN under
            ! bounds-checked/NaN-init builds, mirroring the coarse path (m_start_up: s_compute_q_T_sf)
            if (chemistry) call s_compute_q_T_sf(q_T_blk, amr_fine(k)%q_cons, ibnd)
            ! block-local indices exceed the coarse-grid mixture caches (rho_sf etc.) when a pinned block cap is larger
            ! than the rank subdomain: do not store them (out-of-bounds writes corrupt the heap)
            skip_mixture_store = .true.
            call s_convert_conservative_to_primitive_variables(amr_fine(k)%q_cons, q_T_blk, q_prim_blk, ibnd)
            skip_mixture_store = .false.

            if (fp > 0) then
                ndims = 3
            else if (fn > 0) then
                ndims = 2
            else
                ndims = 1
            end if
            dims = (/fm + 2, fn + 2, fp + 2/)  ! cell-boundary counts per active dim
            vdims = (/fm + 1, fn + 1, fp + 1/)  ! zone counts per active dim

            write (mname, '(A,I0,A,I0)') 'amr_blk', proc_rank, '_', k

            if (format == format_silo) then
                if (ndims == 3) then
                    err = DBPUTQM(out%dbfile, trim(mname), len_trim(mname), 'x', 1, 'y', 1, 'z', 1, amr_fine(k)%x_cb, &
                                  & amr_fine(k)%y_cb, amr_fine(k)%z_cb, dims, 3, db_real, DB_COLLINEAR, DB_F77NULL, ierr)
                else if (ndims == 2) then
                    err = DBPUTQM(out%dbfile, trim(mname), len_trim(mname), 'x', 1, 'y', 1, 'z', 1, amr_fine(k)%x_cb, &
                                  & amr_fine(k)%y_cb, DB_F77NULL, dims, 2, db_real, DB_COLLINEAR, DB_F77NULL, ierr)
                else
                    err = DBPUTQM(out%dbfile, trim(mname), len_trim(mname), 'x', 1, 'y', 1, 'z', 1, amr_fine(k)%x_cb, DB_F77NULL, &
                                  & DB_F77NULL, dims, 1, db_real, DB_COLLINEAR, DB_F77NULL, ierr)
                end if
            else
                write (out%dbfile) amr_fine(k)%lo, amr_fine(k)%hi, fm, fn, fp, nvars
                write (out%dbfile) amr_fine(k)%x_cb
                if (fn > 0) write (out%dbfile) amr_fine(k)%y_cb
                if (fp > 0) write (out%dbfile) amr_fine(k)%z_cb
            end if

            allocate (vbuf(0:fm,0:fn,0:fp))
            do ii = 1, nvars
                if (ii == 1) then
                    vbuf = 0._wp
                    do i = eqn_idx%cont%beg, eqn_idx%cont%end
                        vbuf = vbuf + real(amr_fine(k)%q_cons(i)%sf(0:fm,0:fn,0:fp), wp)
                    end do
                else if (ii == 2) then
                    vbuf = real(q_prim_blk(eqn_idx%E)%sf, wp)
                else if (ii <= 2 + num_dims) then
                    vbuf = real(q_prim_blk(eqn_idx%mom%beg + (ii - 3))%sf, wp)
                else
                    vbuf = real(q_prim_blk(eqn_idx%adv%beg + (ii - 3 - num_dims))%sf, wp)
                end if
                call s_put_amr_block_variable(trim(vnames(ii)))
            end do
            deallocate (vbuf)

            do i = 1, sys_size
                deallocate (q_prim_blk(i)%sf)
            end do
            deallocate (q_prim_blk, q_T_blk%sf)
        end do

        ! Register the block meshes/vars in the /root collection so they appear alongside the coarse multimesh (Silo only).
        if (format == format_silo) then
            allocate (counts(0:num_procs - 1))
#ifdef MFC_MPI
            call MPI_GATHER(amr_num_fine, 1, MPI_INTEGER, counts, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
#else
            counts(0) = amr_num_fine
#endif
            if (proc_rank == 0) then
                tot = sum(counts)
                if (tot > 0) then
                    allocate (entry(tot), etypes(tot))
                    e = 0
                    do r = 0, num_procs - 1
                        do kk = 1, counts(r)
                            e = e + 1
                            write (entry(e), '(A,I0,A,I0,A,I0,A,I0)') '../p', r, '/', t_step, '.silo:amr_blk', r, '_', kk
                        end do
                    end do
                    etypes = DB_QUAD_RECT
                    err = DBSET2DSTRLEN(len(entry(1)))
                    err = DBPUTMMESH(out%dbroot, 'amr_blocks', 10, tot, entry, len_trim(entry), etypes, DB_F77NULL, ierr)
                    etypes = DB_QUADVAR
                    do ii = 1, nvars
                        e = 0
                        do r = 0, num_procs - 1
                            do kk = 1, counts(r)
                                e = e + 1
                                write (entry(e), '(A,I0,A,I0,A,A,A,I0,A,I0)') '../p', r, '/', t_step, '.silo:', trim(vnames(ii)), &
                                       & '_amr', r, '_', kk
                            end do
                        end do
                        write (mvar, '(A,A)') 'amr_', trim(vnames(ii))
                        err = DBSET2DSTRLEN(len(entry(1)))
                        err = DBPUTMVAR(out%dbroot, trim(mvar), len_trim(mvar), tot, entry, len_trim(entry), etypes, DB_F77NULL, &
                                        & ierr)
                    end do
                    deallocate (entry, etypes)
                end if
            end if
            deallocate (counts)
        end if

        deallocate (vnames)

    contains

        !> Write the already-filled `vbuf` for the current block `k` as variable `nm`: a Silo quadvar on the block mesh, or a [name,
        !! field] binary record. Object names are unique per rank+block (`<nm>_amr<rank>_<k>`).
        impure subroutine s_put_amr_block_variable(nm)

            character(LEN=*), intent(in) :: nm
            character(LEN=4*name_len)    :: vn
            integer                      :: ie

            write (vn, '(A,A,I0,A,I0)') nm, '_amr', proc_rank, '_', k
            if (format == format_silo) then
                ie = DBPUTQV1(out%dbfile, trim(vn), len_trim(vn), trim(mname), len_trim(mname), vbuf, vdims, ndims, DB_F77NULL, &
                              & 0, db_real, DB_ZONECENT, DB_F77NULL, ierr)
            else
                write (out%dbfile) vn, vbuf
            end if

        end subroutine s_put_amr_block_variable

    end subroutine s_write_amr_to_formatted_database_file

#ifdef MFC_MPI
    !> Byte offset of the per-bubble data in a Lagrangian restart file: the header holds the total particle count, time, dt, the
    !! rank count, and one particle count per rank.
    impure function f_lag_restart_data_offset(file_num_procs) result(disp)

        integer, intent(in)           :: file_num_procs
        integer(KIND=MPI_OFFSET_KIND) :: disp
        integer                       :: tot_part, proc_count  !< Mold variables for the header integer sizes
        real(wp)                      :: header_time

        disp = int(sizeof(tot_part) + 2*sizeof(header_time) + sizeof(file_num_procs) + file_num_procs*sizeof(proc_count), &
                   & MPI_OFFSET_KIND)

    end function f_lag_restart_data_offset

    !> Read the Lagrangian restart header (total particle count, time, dt, rank count, per-rank particle counts) on rank 0 and
    !! broadcast it. The dt entry is read to advance past it and is not returned.
    impure subroutine s_read_lag_restart_header(file_loc, file_tot_part, file_time, file_num_procs, proc_bubble_counts)

        character(len=*), intent(in)                    :: file_loc
        integer, intent(out)                            :: file_tot_part, file_num_procs
        real(wp), intent(out)                           :: file_time
        integer, dimension(:), allocatable, intent(out) :: proc_bubble_counts
        integer, dimension(MPI_STATUS_SIZE)             :: status
        integer(KIND=MPI_OFFSET_KIND)                   :: disp
        integer                                         :: ifile, ierr
        real(wp)                                        :: file_dt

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

        allocate (proc_bubble_counts(file_num_procs))

        if (proc_rank == 0) then
            call MPI_FILE_OPEN(MPI_COMM_SELF, file_loc, MPI_MODE_RDONLY, mpi_info_int, ifile, ierr)
            call s_check_mpi_file_open(ierr, file_loc)

            ! Skip to processor counts position
            disp = int(sizeof(file_tot_part) + 2*sizeof(file_time) + sizeof(file_num_procs), MPI_OFFSET_KIND)
            call MPI_FILE_SEEK(ifile, disp, MPI_SEEK_SET, ierr)
            call MPI_FILE_READ(ifile, proc_bubble_counts, file_num_procs, MPI_INTEGER, status, ierr)

            call MPI_FILE_CLOSE(ifile, ierr)
        end if

        call MPI_BCAST(proc_bubble_counts, file_num_procs, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)

    end subroutine s_read_lag_restart_header
#endif

    !> Write the post-processed results in the folder 'lag_bubbles_data'
    impure subroutine s_write_lag_bubbles_results_to_text(t_step)

        integer, intent(in)                            :: t_step
        character(len=len_trim(case_dir) + 3*name_len) :: file_loc
        integer                                        :: id

#ifdef MFC_MPI
        real(wp), dimension(20)                :: inputvals
        real(wp)                               :: time_real
        integer, dimension(MPI_STATUS_SIZE)    :: status
        integer(KIND=MPI_OFFSET_KIND)          :: disp
        integer                                :: view
        logical                                :: file_exist
        integer, dimension(2)                  :: gsizes, lsizes, start_idx_part
        integer                                :: ifile
        integer                                :: lag_unit  !< File unit of the lag_* text output
        integer                                :: ierr
        real(wp)                               :: file_time
        integer                                :: file_num_procs, file_tot_part
        integer                                :: i
        integer, dimension(:), allocatable     :: proc_bubble_counts
        real(wp), dimension(1:1,1:lag_io_vars) :: lag_io_null

        lag_io_null = 0._wp

        ! Construct file path
        write (file_loc, '(A,I0,A)') trim(lag_name) // '_', t_step, '.dat'
        file_loc = trim(case_dir) // '/restart_data' // trim(mpiiofs) // trim(file_loc)

        ! Check if file exists
        inquire (FILE=trim(file_loc), EXIST=file_exist)
        if (.not. file_exist) then
            call s_mpi_abort('Restart file ' // trim(file_loc) // ' does not exist!')
        end if

        if (.not. parallel_io) return

        call s_read_lag_restart_header(file_loc, file_tot_part, file_time, file_num_procs, proc_bubble_counts)
        time_real = file_time

        if (file_tot_part > 0) then
            gsizes(1) = file_tot_part
            gsizes(2) = lag_io_vars
            lsizes(1) = file_tot_part
            lsizes(2) = lag_io_vars
            start_idx_part(1) = 0
            start_idx_part(2) = 0

            call MPI_TYPE_CREATE_SUBARRAY(2, gsizes, lsizes, start_idx_part, MPI_ORDER_FORTRAN, mpi_p, view, ierr)
            call MPI_TYPE_COMMIT(view, ierr)

            call MPI_FILE_OPEN(MPI_COMM_WORLD, file_loc, MPI_MODE_RDONLY, mpi_info_int, ifile, ierr)
            call s_check_mpi_file_open(ierr, file_loc)

            disp = f_lag_restart_data_offset(file_num_procs)
            call MPI_FILE_SET_VIEW(ifile, disp, mpi_p, view, 'native', mpi_info_null, ierr)

            allocate (MPI_IO_DATA_lg_bubbles(file_tot_part,1:lag_io_vars))

            call MPI_FILE_READ_ALL(ifile, MPI_IO_DATA_lg_bubbles, lag_io_vars*file_tot_part, mpi_p, status, ierr)

            if (lag_temp_wrt) then
                if (any(MPI_IO_DATA_lg_bubbles(:,15) /= -1._wp)) call s_mpi_abort('Particle restart has no temperature')
            end if

            write (file_loc, '(A,I0,A)') trim(lag_name) // '_post_process_', t_step, '.dat'
            file_loc = trim(case_dir) // '/' // trim(lag_name) // '_post_process/' // trim(file_loc)

            if (proc_rank == 0) then
                open (newunit=lag_unit, file=file_loc, form='formatted', position='rewind')

                if (lag_header) then
                    write (lag_unit, '(A)', advance='no')
                    if (lag_id_wrt) write (lag_unit, '(A8)', advance='no') 'id, '
                    if (lag_pos_wrt) write (lag_unit, '(3(A17))', advance='no') 'px, ', 'py, ', 'pz, '
                    if (lag_pos_prev_wrt) write (lag_unit, '(3(A17))', advance='no') 'pvx, ', 'pvy, ', 'pvz, '
                    if (lag_vel_wrt) write (lag_unit, '(3(A17))', advance='no') 'vx, ', 'vy, ', 'vz, '
                    if (lag_rad_wrt) write (lag_unit, '(A17)', advance='no') 'radius, '
                    if (lag_rvel_wrt) write (lag_unit, '(A17)', advance='no') 'rvel, '
                    if (lag_r0_wrt) write (lag_unit, '(A17)', advance='no') 'r0, '
                    if (lag_rmax_wrt) write (lag_unit, '(A17)', advance='no') 'rmax, '
                    if (lag_rmin_wrt) write (lag_unit, '(A17)', advance='no') 'rmin, '
                    if (lag_dphidt_wrt) write (lag_unit, '(A17)', advance='no') 'dphidt, '
                    if (lag_pres_wrt) write (lag_unit, '(A17)', advance='no') 'pressure, '
                    if (lag_mv_wrt) write (lag_unit, '(A17)', advance='no') 'mv, '
                    if (lag_mg_wrt) write (lag_unit, '(A17)', advance='no') 'mg, '
                    if (lag_betaT_wrt) write (lag_unit, '(A17)', advance='no') 'betaT, '
                    if (lag_betaC_wrt) write (lag_unit, '(A17)', advance='no') 'betaC, '
                    if (lag_voidfrac_wrt) write (lag_unit, '(A17)', advance='no') 'voidFraction, '
                    if (lag_temp_wrt) write (lag_unit, '(A17)', advance='no') 'temperature, '
                    write (lag_unit, '(A15)') 'time'
                end if

                do i = 1, file_tot_part
                    id = int(MPI_IO_DATA_lg_bubbles(i, 1))
                    inputvals(1:20) = MPI_IO_DATA_lg_bubbles(i,2:21)
                    if (id > 0) then
                        write (lag_unit, '(100(A))', advance='no') ''
                        if (lag_id_wrt) write (lag_unit, '(I6, A)', advance='no') id, ', '
                        if (lag_pos_wrt) write (lag_unit, '(3(E15.7, A))', advance='no') inputvals(1), ', ', inputvals(2), ', ', &
                            & inputvals(3), ', '
                        if (lag_pos_prev_wrt) write (lag_unit, '(3(E15.7, A))', advance='no') inputvals(4), ', ', inputvals(5), &
                            & ', ', inputvals(6), ', '
                        if (lag_vel_wrt) write (lag_unit, '(3(E15.7, A))', advance='no') inputvals(7), ', ', inputvals(8), ', ', &
                            & inputvals(9), ', '
                        if (lag_rad_wrt) write (lag_unit, '(E15.7, A)', advance='no') inputvals(10), ', '
                        if (lag_rvel_wrt) write (lag_unit, '(E15.7, A)', advance='no') inputvals(11), ', '
                        if (lag_r0_wrt) write (lag_unit, '(E15.7, A)', advance='no') inputvals(12), ', '
                        if (lag_rmax_wrt) write (lag_unit, '(E15.7, A)', advance='no') inputvals(13), ', '
                        if (lag_rmin_wrt) write (lag_unit, '(E15.7, A)', advance='no') inputvals(14), ', '
                        if (lag_dphidt_wrt) write (lag_unit, '(E15.7, A)', advance='no') inputvals(15), ', '
                        if (lag_pres_wrt) write (lag_unit, '(E15.7, A)', advance='no') inputvals(16), ', '
                        if (lag_mv_wrt) write (lag_unit, '(E15.7, A)', advance='no') inputvals(17), ', '
                        if (lag_mg_wrt) write (lag_unit, '(E15.7, A)', advance='no') inputvals(18), ', '
                        if (lag_betaT_wrt) write (lag_unit, '(E15.7, A)', advance='no') inputvals(19), ', '
                        if (lag_betaC_wrt) write (lag_unit, '(E15.7, A)', advance='no') inputvals(20), ', '
                        ! Column 12: bubble radial velocity, or particle volume fraction for particles
                        if (lag_voidfrac_wrt) write (lag_unit, '(E15.7, A)', advance='no') inputvals(11), ', '
                        if (lag_temp_wrt) write (lag_unit, '(E15.7, A)', advance='no') inputvals(13), ', '
                        write (lag_unit, '(E15.7)') time_real
                    end if
                end do
                close (lag_unit)
            end if

            deallocate (MPI_IO_DATA_lg_bubbles)

            call s_mpi_barrier()

            call MPI_FILE_CLOSE(ifile, ierr)
        else
            call MPI_TYPE_CONTIGUOUS(0, mpi_p, view, ierr)
            call MPI_TYPE_COMMIT(view, ierr)

            call MPI_FILE_OPEN(MPI_COMM_WORLD, file_loc, MPI_MODE_RDONLY, mpi_info_int, ifile, ierr)
            call s_check_mpi_file_open(ierr, file_loc)

            disp = f_lag_restart_data_offset(file_num_procs)
            call MPI_FILE_SET_VIEW(ifile, disp, mpi_p, view, 'native', mpi_info_null, ierr)

            call MPI_FILE_READ_ALL(ifile, lag_io_null, 0, mpi_p, status, ierr)

            call MPI_FILE_CLOSE(ifile, ierr)
            call MPI_TYPE_FREE(view, ierr)
        end if
#endif

    end subroutine s_write_lag_bubbles_results_to_text

    !> Read Lagrangian bubble restart data and write bubble positions and scalar fields to the Silo database.
    impure subroutine s_write_lag_bubbles_to_formatted_database_file(t_step)

        integer, intent(in)                            :: t_step
        character(len=len_trim(case_dir) + 3*name_len) :: file_loc
        integer                                        :: id

#ifdef MFC_MPI
        real(wp)                                        :: time_real
        integer, dimension(MPI_STATUS_SIZE)             :: status
        integer(KIND=MPI_OFFSET_KIND)                   :: disp
        integer                                         :: view
        logical                                         :: file_exist
        integer, dimension(2)                           :: gsizes, lsizes, start_idx_part
        integer                                         :: ifile, ierr, nBub
        real(wp)                                        :: file_time
        integer                                         :: file_num_procs, file_tot_part
        integer, dimension(:), allocatable              :: proc_bubble_counts
        real(wp), dimension(1:1,1:lag_io_vars)          :: dummy
        character(LEN=4*name_len), dimension(num_procs) :: meshnames
        integer, dimension(num_procs)                   :: meshtypes
        real(wp)                                        :: dummy_data
        integer                                         :: i
        real(wp), dimension(:), allocatable             :: bub_id
        real(wp), dimension(:), allocatable             :: px, py, pz, ppx, ppy, ppz, vx, vy, vz
        real(wp), dimension(:), allocatable             :: radius, rvel, rnot, rmax, rmin, dphidt
        real(wp), dimension(:), allocatable             :: pressure, mv, mg, betaT, betaC

        dummy = 0._wp
        dummy_data = 0._wp

        ! Construct file path
        write (file_loc, '(A,I0,A)') trim(lag_name) // '_', t_step, '.dat'
        file_loc = trim(case_dir) // '/restart_data' // trim(mpiiofs) // trim(file_loc)

        ! Check if file exists
        inquire (FILE=trim(file_loc), EXIST=file_exist)
        if (.not. file_exist) then
            call s_mpi_abort('Restart file ' // trim(file_loc) // ' does not exist!')
        end if

        if (.not. parallel_io) return

        call s_read_lag_restart_header(file_loc, file_tot_part, file_time, file_num_procs, proc_bubble_counts)
        time_real = file_time

        ! Set time variables from file

        ! Split the file's particles evenly over the post-process ranks, which need not match the simulation's rank count
        nBub = file_tot_part/num_procs
        start_idx_part(1) = proc_rank*nBub + min(proc_rank, mod(file_tot_part, num_procs))
        if (proc_rank < mod(file_tot_part, num_procs)) nBub = nBub + 1

        start_idx_part(2) = 0
        lsizes(1) = nBub
        lsizes(2) = lag_io_vars

        gsizes(1) = file_tot_part
        gsizes(2) = lag_io_vars

        if (nBub > 0) then
            #:for VAR in ['bub_id', 'px', 'py', 'pz', 'ppx', 'ppy', 'ppz', 'vx', 'vy', 'vz', &
                'radius', 'rvel', 'rnot', 'rmax', 'rmin', 'dphidt', &
                'pressure', 'mv', 'mg', 'betaT', 'betaC']
                allocate (${VAR}$ (nBub))
            #:endfor
            allocate (MPI_IO_DATA_lg_bubbles(nBub,1:lag_io_vars))

            call MPI_TYPE_CREATE_SUBARRAY(2, gsizes, lsizes, start_idx_part, MPI_ORDER_FORTRAN, mpi_p, view, ierr)
            call MPI_TYPE_COMMIT(view, ierr)

            call MPI_FILE_OPEN(MPI_COMM_WORLD, file_loc, MPI_MODE_RDONLY, mpi_info_int, ifile, ierr)
            call s_check_mpi_file_open(ierr, file_loc)

            ! Skip extended header
            disp = f_lag_restart_data_offset(file_num_procs)
            call MPI_FILE_SET_VIEW(ifile, disp, mpi_p, view, 'native', mpi_info_int, ierr)

            call MPI_FILE_READ_ALL(ifile, MPI_IO_DATA_lg_bubbles, lag_io_vars*nBub, mpi_p, status, ierr)

            if (lag_temp_wrt) then
                if (any(MPI_IO_DATA_lg_bubbles(:,15) /= -1._wp)) call s_mpi_abort('Particle restart has no temperature')
            end if

            call MPI_FILE_CLOSE(ifile, ierr)
            call MPI_TYPE_FREE(view, ierr)

            ! Extract data from MPI_IO_DATA_lg_bubbles array Adjust these indices based on your actual data layout
            #:for VAR, IDX in [('bub_id', 1), ('px', 2), ('py',3), ('pz',4), ('ppx',5), ('ppy',6), ('ppz',7), &
                ('vx',8), ('vy',9), ('vz',10), ('radius',11), ('rvel',12), &
                ('rnot',13), ('rmax',14), ('rmin',15), ('dphidt',16), &
                ('pressure',17), ('mv',18), ('mg',19), ('betaT',20), ('betaC',21)]
                ${VAR}$ (:) = MPI_IO_DATA_lg_bubbles(:,${IDX}$)
            #:endfor

            ! Next, the root processor proceeds to record all of the spatial extents in the formatted database master file. In
            ! addition, it also records a sub-domain connectivity map so that the entire grid may be reassembled by looking at the
            ! master file.
            if (proc_rank == 0) then
                do i = 1, num_procs
                    write (meshnames(i), '(A,I0,A,I0,A)') '../p', i - 1, '/', t_step, '.silo:' // trim(lag_name)
                    meshtypes(i) = DB_POINTMESH
                end do
                err = DBSET2DSTRLEN(len(meshnames(1)))
                err = DBPUTMMESH(out%dbroot, trim(lag_name), len_trim(lag_name), num_procs, meshnames, len_trim(meshnames), &
                                 & meshtypes, DB_F77NULL, ierr)
            end if

            err = DBPUTPM(out%dbfile, trim(lag_name), len_trim(lag_name), 3, px, py, pz, nBub, db_real, DB_F77NULL, ierr)

            if (lag_id_wrt) call s_write_lag_variable_to_formatted_database_file('part_id', t_step, bub_id, nBub)
            if (lag_vel_wrt) then
                call s_write_lag_variable_to_formatted_database_file('part_vel1', t_step, vx, nBub)
                call s_write_lag_variable_to_formatted_database_file('part_vel2', t_step, vy, nBub)
                if (p > 0) call s_write_lag_variable_to_formatted_database_file('part_vel3', t_step, vz, nBub)
            end if
            if (lag_rad_wrt) call s_write_lag_variable_to_formatted_database_file('part_radius', t_step, radius, nBub)
            if (lag_rvel_wrt) call s_write_lag_variable_to_formatted_database_file('part_rdot', t_step, rvel, nBub)
            if (lag_r0_wrt) call s_write_lag_variable_to_formatted_database_file('part_r0', t_step, rnot, nBub)
            if (lag_rmax_wrt) call s_write_lag_variable_to_formatted_database_file('part_rmax', t_step, rmax, nBub)
            if (lag_rmin_wrt) call s_write_lag_variable_to_formatted_database_file('part_rmin', t_step, rmin, nBub)
            if (lag_dphidt_wrt) call s_write_lag_variable_to_formatted_database_file('part_dphidt', t_step, dphidt, nBub)
            if (lag_pres_wrt) call s_write_lag_variable_to_formatted_database_file('part_pressure', t_step, pressure, nBub)
            if (lag_mv_wrt) call s_write_lag_variable_to_formatted_database_file('part_mv', t_step, mv, nBub)
            if (lag_mg_wrt) call s_write_lag_variable_to_formatted_database_file('part_mg', t_step, mg, nBub)
            if (lag_betaT_wrt) call s_write_lag_variable_to_formatted_database_file('part_betaT', t_step, betaT, nBub)
            if (lag_betaC_wrt) call s_write_lag_variable_to_formatted_database_file('part_betaC', t_step, betaC, nBub)
            ! Column 12 (rvel) holds the particle volume fraction for Lagrangian particles
            if (lag_voidfrac_wrt) call s_write_lag_variable_to_formatted_database_file('part_voidFraction', t_step, rvel, nBub)
            if (lag_temp_wrt) call s_write_lag_variable_to_formatted_database_file('part_temperature', t_step, rmax, nBub)

            deallocate (bub_id, px, py, pz, ppx, ppy, ppz, vx, vy, vz, radius, rvel, rnot, rmax, rmin, dphidt, pressure, mv, mg, &
                        & betaT, betaC)
            deallocate (MPI_IO_DATA_lg_bubbles)
        else
            call MPI_TYPE_CONTIGUOUS(0, mpi_p, view, ierr)
            call MPI_TYPE_COMMIT(view, ierr)

            call MPI_FILE_OPEN(MPI_COMM_WORLD, file_loc, MPI_MODE_RDONLY, mpi_info_int, ifile, ierr)
            call s_check_mpi_file_open(ierr, file_loc)

            ! Skip extended header
            disp = f_lag_restart_data_offset(file_num_procs)
            call MPI_FILE_SET_VIEW(ifile, disp, mpi_p, view, 'native', mpi_info_int, ierr)

            call MPI_FILE_READ_ALL(ifile, dummy, 0, mpi_p, status, ierr)

            call MPI_FILE_CLOSE(ifile, ierr)
            call MPI_TYPE_FREE(view, ierr)

            if (proc_rank == 0) then
                do i = 1, num_procs
                    write (meshnames(i), '(A,I0,A,I0,A)') '../p', i - 1, '/', t_step, '.silo:' // trim(lag_name)
                    meshtypes(i) = DB_POINTMESH
                end do
                err = DBSET2DSTRLEN(len(meshnames(1)))
                err = DBPUTMMESH(out%dbroot, trim(lag_name), len_trim(lag_name), num_procs, meshnames, len_trim(meshnames), &
                                 & meshtypes, DB_F77NULL, ierr)
            end if

            err = DBSETEMPTYOK(1)
            err = DBPUTPM(out%dbfile, trim(lag_name), len_trim(lag_name), 3, dummy_data, dummy_data, dummy_data, 0, db_real, &
                          & DB_F77NULL, ierr)

            if (lag_id_wrt) call s_write_lag_variable_to_formatted_database_file('part_id', t_step)
            if (lag_vel_wrt) then
                call s_write_lag_variable_to_formatted_database_file('part_vel1', t_step)
                call s_write_lag_variable_to_formatted_database_file('part_vel2', t_step)
                if (p > 0) call s_write_lag_variable_to_formatted_database_file('part_vel3', t_step)
            end if
            if (lag_rad_wrt) call s_write_lag_variable_to_formatted_database_file('part_radius', t_step)
            if (lag_rvel_wrt) call s_write_lag_variable_to_formatted_database_file('part_rdot', t_step)
            if (lag_r0_wrt) call s_write_lag_variable_to_formatted_database_file('part_r0', t_step)
            if (lag_rmax_wrt) call s_write_lag_variable_to_formatted_database_file('part_rmax', t_step)
            if (lag_rmin_wrt) call s_write_lag_variable_to_formatted_database_file('part_rmin', t_step)
            if (lag_dphidt_wrt) call s_write_lag_variable_to_formatted_database_file('part_dphidt', t_step)
            if (lag_pres_wrt) call s_write_lag_variable_to_formatted_database_file('part_pressure', t_step)
            if (lag_mv_wrt) call s_write_lag_variable_to_formatted_database_file('part_mv', t_step)
            if (lag_mg_wrt) call s_write_lag_variable_to_formatted_database_file('part_mg', t_step)
            if (lag_betaT_wrt) call s_write_lag_variable_to_formatted_database_file('part_betaT', t_step)
            if (lag_betaC_wrt) call s_write_lag_variable_to_formatted_database_file('part_betaC', t_step)
            if (lag_voidfrac_wrt) call s_write_lag_variable_to_formatted_database_file('part_voidFraction', t_step)
            if (lag_temp_wrt) call s_write_lag_variable_to_formatted_database_file('part_temperature', t_step)
        end if
#endif

    end subroutine s_write_lag_bubbles_to_formatted_database_file

    !> Write a single Lagrangian bubble point-variable to the Silo database slave and master files.
    subroutine s_write_lag_variable_to_formatted_database_file(varname, t_step, data, nBubs)

        character(len=*), intent(in)                  :: varname
        integer, intent(in)                           :: t_step
        real(wp), dimension(1:), intent(in), optional :: data
        integer, intent(in), optional                 :: nBubs
        character(len=64), dimension(num_procs)       :: var_names
        integer, dimension(num_procs)                 :: var_types
        real(wp)                                      :: dummy_data
        integer                                       :: ierr
        integer                                       :: i

        dummy_data = 0._wp

        if (present(nBubs) .and. present(data)) then
            if (proc_rank == 0) then
                do i = 1, num_procs
                    write (var_names(i), '(A,I0,A,I0,A)') '../p', i - 1, '/', t_step, '.silo:' // trim(varname)
                    var_types(i) = DB_POINTVAR
                end do
                err = DBSET2DSTRLEN(len(var_names(1)))
                err = DBPUTMVAR(out%dbroot, trim(varname), len_trim(varname), num_procs, var_names, len_trim(var_names), &
                                & var_types, DB_F77NULL, ierr)
            end if

            err = DBPUTPV1(out%dbfile, trim(varname), len_trim(varname), trim(lag_name), len_trim(lag_name), data, nBubs, &
                           & db_real, DB_F77NULL, ierr)
        else
            if (proc_rank == 0) then
                do i = 1, num_procs
                    write (var_names(i), '(A,I0,A,I0,A)') '../p', i - 1, '/', t_step, '.silo:' // trim(varname)
                    var_types(i) = DB_POINTVAR
                end do
                err = DBSET2DSTRLEN(len(var_names(1)))
                err = DBSETEMPTYOK(1)
                err = DBPUTMVAR(out%dbroot, trim(varname), len_trim(varname), num_procs, var_names, len_trim(var_names), &
                                & var_types, DB_F77NULL, ierr)
            end if

            err = DBSETEMPTYOK(1)
            err = DBPUTPV1(out%dbfile, trim(varname), len_trim(varname), trim(lag_name), len_trim(lag_name), dummy_data, 0, &
                           & db_real, DB_F77NULL, ierr)
        end if

    end subroutine s_write_lag_variable_to_formatted_database_file

    !> Convert the binary immersed-boundary state file to per-body formatted text files
    impure subroutine s_write_ib_state_files()

        character(len=len_trim(case_dir) + 4*name_len) :: in_file, out_file, file_loc
        integer                                        :: iu_in, ios, i, rec_id
        integer, allocatable, dimension(:)             :: iu_out
        real(wp)                                       :: rec_time
        real(wp), dimension(3)                         :: rec_force, rec_torque
        real(wp), dimension(3)                         :: rec_vel, rec_angular_vel
        real(wp), dimension(3)                         :: rec_angles, rec_centroid

        file_loc = trim(case_dir) // '/D'

        in_file = trim(file_loc) // '/ib_state.dat'
        open (newunit=iu_in, file=trim(in_file), form='unformatted', access='stream', status='old', action='read', iostat=ios)
        if (ios /= 0) then
            call s_mpi_abort('Cannot open IB state input file: ' // trim(in_file))
        end if

        allocate (iu_out(num_ibs))
        do i = 1, num_ibs
            write (out_file, '(A,I0,A)') trim(file_loc) // '/ib_', i, '.txt'
            open (newunit=iu_out(i), file=trim(out_file), form='formatted', status='replace', action='write', iostat=ios)
            if (ios /= 0) then
                call s_mpi_abort('Cannot open IB state output file: ' // trim(out_file))
            end if
            write (iu_out(i), &
                   & '(A)') 'mytime fx fy fz Tau_x Tau_y Tau_z vx vy vz omega_x omega_y omega_z angle_x angle_y angle_z x_c y_c z_c'
        end do

        do
            read (iu_in, iostat=ios) rec_time, rec_id, rec_force, rec_torque, rec_vel, rec_angular_vel, rec_angles, &
                  & rec_centroid(1), rec_centroid(2), rec_centroid(3)
            if (ios /= 0) exit

            if (rec_id >= 1 .and. rec_id <= num_ibs) then
                write (iu_out(rec_id), '(19(ES24.16E3,1X))') rec_time, rec_force(1), rec_force(2), rec_force(3), rec_torque(1), &
                       & rec_torque(2), rec_torque(3), rec_vel(1), rec_vel(2), rec_vel(3), rec_angular_vel(1), &
                       & rec_angular_vel(2), rec_angular_vel(3), rec_angles(1), rec_angles(2), rec_angles(3), rec_centroid(1), &
                       & rec_centroid(2), rec_centroid(3)
            end if
        end do

        close (iu_in)
        do i = 1, num_ibs
            close (iu_out(i))
        end do
        deallocate (iu_out)

    end subroutine s_write_ib_state_files

    !> Extract the volume-fraction interface contour from primitive fields and write the coordinates to the interface data file.
    impure subroutine s_write_intf_data_file(q_prim_vf)

        type(scalar_field), dimension(sys_size), intent(in) :: q_prim_vf
        integer :: i, j, k, l, cent
        integer :: counter, root  !< number of data points extracted to fit shape to SH perturbations
        real(wp), allocatable :: x_td(:), y_td(:), x_d1(:), y_d1(:), y_d(:), x_d(:)
        real(wp) :: axp, axm, ayp, aym, tgp, euc_d, thres, maxalph_loc, maxalph_glb

        allocate (x_d1(m*n))
        allocate (y_d1(m*n))
        counter = 0
        maxalph_loc = 0._wp
        do k = 0, p
            do j = 0, n
                do i = 0, m
                    if (q_prim_vf(eqn_idx%E + 2)%sf(i, j, k) > maxalph_loc) then
                        maxalph_loc = q_prim_vf(eqn_idx%E + 2)%sf(i, j, k)
                    end if
                end do
            end do
        end do

        call s_mpi_allreduce_max(maxalph_loc, maxalph_glb)
        if (p > 0) then
            do l = 0, p
                if (z_cc(l) < dz(l) .and. z_cc(l) > 0) then
                    cent = l
                end if
            end do
        else
            cent = 0
        end if

        thres = 0.9_wp*maxalph_glb
        do k = 0, n
            do j = 0, m
                axp = q_prim_vf(eqn_idx%E + 2)%sf(j + 1, k, cent)
                axm = q_prim_vf(eqn_idx%E + 2)%sf(j, k, cent)
                ayp = q_prim_vf(eqn_idx%E + 2)%sf(j, k + 1, cent)
                aym = q_prim_vf(eqn_idx%E + 2)%sf(j, k, cent)
                if ((axp > thres .and. axm < thres) .or. (axp < thres .and. axm > thres) .or. (ayp > thres .and. aym < thres) &
                    & .or. (ayp < thres .and. aym > thres)) then
                    if (counter == 0) then
                        counter = counter + 1
                        x_d1(counter) = x_cc(j)
                        y_d1(counter) = y_cc(k)
                    else
                        tgp = sqrt(dx(j)**2 + dy(k)**2)
                        do i = 1, counter
                            euc_d = sqrt((x_cc(j) - x_d1(i))**2 + (y_cc(k) - y_d1(i))**2)
                            if (euc_d < tgp) then
                                exit
                            else if (i == counter) then
                                counter = counter + 1
                                x_d1(counter) = x_cc(j)
                                y_d1(counter) = y_cc(k)
                            end if
                        end do
                    end if
                end if
            end do
        end do

        allocate (x_d(counter), y_d(counter))

        do i = 1, counter
            y_d(i) = y_d1(i)
            x_d(i) = x_d1(i)
        end do
        root = 0

        call s_mpi_gather_data(x_d, counter, x_td, root)
        call s_mpi_gather_data(y_d, counter, y_td, root)
        if (proc_rank == 0) then
            do i = 1, size(x_td)
                if (i == size(x_td)) then
                    write (intf_unit, '(F12.9,1X,F12.9,1X,I4)') x_td(i), y_td(i), size(x_td)
                else
                    write (intf_unit, '(F12.9,1X,F12.9,1X,F3.1)') x_td(i), y_td(i), 0._wp
                end if
            end do
        end if

    end subroutine s_write_intf_data_file

    !> Compute volume-integrated kinetic, potential, and internal energies and write the energy budget to the energy data file.
    impure subroutine s_write_energy_data_file(q_prim_vf, q_cons_vf)

        type(scalar_field), dimension(sys_size), intent(in) :: q_prim_vf, q_cons_vf
        real(wp) :: Elk, Egk, Elp, Egint, Eg_phase, Vb, Vl, pres_av, Et
        real(wp) :: rho, pres, dV, tmp, gamma, pi_inf, qv, MaxMa, MaxMa_glb, maxvel, c, Ma
        real(wp), dimension(num_vels) :: vel
        real(wp), dimension(num_fluids) :: adv, alpha_rho
        integer :: i, j, k, l, s  !< looping indices

        Egk = 0._wp
        Elp = 0._wp
        Egint = 0._wp
        Vb = 0._wp
        maxvel = 0._wp
        MaxMa = 0._wp
        Vl = 0._wp
        Elk = 0._wp
        Et = 0._wp
        Vb = 0._wp
        dV = 0._wp
        pres_av = 0._wp
        pres = 0._wp
        c = 0._wp

        do k = 0, p
            do j = 0, n
                do i = 0, m
                    dV = dx(i)*dy(j)*dz(k)
                    pres = q_prim_vf(eqn_idx%E)%sf(i, j, k)
                    do s = 1, num_vels
                        vel(s) = q_prim_vf(num_fluids + s)%sf(i, j, k)
                        Egk = Egk + 0.5_wp*q_prim_vf(eqn_idx%E + 2)%sf(i, j, k)*q_prim_vf(2)%sf(i, j, k)*vel(s)*vel(s)*dV
                        Elk = Elk + 0.5_wp*q_prim_vf(eqn_idx%E + 1)%sf(i, j, k)*q_prim_vf(1)%sf(i, j, k)*vel(s)*vel(s)*dV
                        if (abs(vel(s)) > maxvel) then
                            maxvel = abs(vel(s))
                        end if
                    end do
                    do l = 1, num_fluids
                        adv(l) = q_prim_vf(eqn_idx%E + l)%sf(i, j, k)
                        alpha_rho(l) = q_prim_vf(l)%sf(i, j, k)
                    end do

                    call s_phase_internal_energy(pres, adv(2), alpha_rho(2), 2, Eg_phase)
                    Egint = Egint + Eg_phase*dV

                    call s_compute_mixture_coefficients(alpha_rho, adv, rho, gamma, pi_inf, qv)

                    call s_compute_speed_of_sound(pres, rho, gamma, pi_inf, adv, c, alpha_rho)

                    Ma = maxvel/c
                    if (Ma > MaxMa .and. (adv(1) > (1.0_wp - 1.0e-10_wp))) then
                        MaxMa = Ma
                    end if
                    Vl = Vl + adv(1)*dV
                    Vb = Vb + adv(2)*dV
                    pres_av = pres_av + adv(1)*pres*dV
                    Et = Et + q_cons_vf(eqn_idx%E)%sf(i, j, k)*dV
                end do
            end do
        end do

        tmp = pres_av
        call s_mpi_allreduce_sum(tmp, pres_av)
        tmp = Vl
        call s_mpi_allreduce_sum(tmp, Vl)

        call s_mpi_allreduce_max(MaxMa, MaxMa_glb)
        tmp = Elk
        call s_mpi_allreduce_sum(tmp, Elk)
        tmp = Egint
        call s_mpi_allreduce_sum(tmp, Egint)
        tmp = Egk
        call s_mpi_allreduce_sum(tmp, Egk)
        tmp = Vb
        call s_mpi_allreduce_sum(tmp, Vb)
        tmp = Et
        call s_mpi_allreduce_sum(tmp, Et)

        Elp = pres_av/Vl*Vb
        if (proc_rank == 0) then
            write (energy_unit, '(10X, 8F24.8)') Elp, Egint, Elk, Egk, Et, Vb, Vl, MaxMa_glb
        end if

    end subroutine s_write_energy_data_file

    !> Read IB state and write a Silo point mesh with per-body scalar fields.
    impure subroutine s_write_ib_bodies_to_formatted_database_file(t_step)

        integer, intent(in)                            :: t_step
        character(len=len_trim(case_dir) + 3*name_len) :: file_loc

#ifdef MFC_MPI
        real(wp)                                        :: ib_buf(ib_state_nfields)
        real(wp), dimension(:,:), allocatable           :: ib_data
        logical                                         :: file_exist
        character(LEN=4*name_len), dimension(num_procs) :: meshnames
        integer, dimension(num_procs)                   :: meshtypes
        integer                                         :: i, ios, file_unit
        integer                                         :: ierr, nBodies
        integer                                         :: r, nlocal, gbl_id
        character(len=10)                               :: t_step_string
        real(wp), dimension(:), allocatable             :: px, py, pz
        real(wp), dimension(:), allocatable             :: force_x, force_y, force_z
        real(wp), dimension(:), allocatable             :: torque_x, torque_y, torque_z
        real(wp), dimension(:), allocatable             :: vel_x, vel_y, vel_z
        real(wp), dimension(:), allocatable             :: omega_x, omega_y, omega_z
        real(wp), dimension(:), allocatable             :: angle_x, angle_y, angle_z
        real(wp), dimension(:), allocatable             :: ib_diameter
        real(sp), dimension(:), allocatable             :: px_s, py_s, pz_s
        logical, dimension(:), allocatable              :: keep
        integer                                         :: nKept
        real(wp)                                        :: r_ib

        if (proc_rank == 0) then
            nBodies = num_ibs

            if (nBodies > 0) then
                allocate (ib_data(nBodies, ib_state_nfields))
                allocate (px(nBodies), py(nBodies), pz(nBodies))
                allocate (force_x(nBodies), force_y(nBodies), force_z(nBodies))
                allocate (torque_x(nBodies), torque_y(nBodies), torque_z(nBodies))
                allocate (vel_x(nBodies), vel_y(nBodies), vel_z(nBodies))
                allocate (omega_x(nBodies), omega_y(nBodies), omega_z(nBodies))
                allocate (angle_x(nBodies), angle_y(nBodies), angle_z(nBodies))
                allocate (ib_diameter(nBodies))

                if (file_per_process) then
                    call s_int_to_str(t_step, t_step_string)
                    ib_data = 0._wp
                    do r = 0, num_procs - 1
                        write (file_loc, '(A,I0,A,i7.7,A)') 'ib_state_', t_step, '_', r, '.dat'
                        file_loc = trim(case_dir) // '/restart_data/lustre_' // trim(t_step_string) // '/' // trim(file_loc)

                        inquire (FILE=trim(file_loc), EXIST=file_exist)
                        if (.not. file_exist) call s_mpi_abort('Restart file ' // trim(file_loc) // ' does not exist!')

                        open (newunit=file_unit, file=trim(file_loc), form='unformatted', access='stream', status='old', iostat=ios)
                        if (ios /= 0) call s_mpi_abort('Cannot open IB state file: ' // trim(file_loc))

                        read (file_unit, iostat=ios) nlocal
                        if (ios /= 0) call s_mpi_abort('Error reading IB state file header: ' // trim(file_loc))

                        do i = 1, nlocal
                            read (file_unit, iostat=ios) gbl_id
                            if (ios /= 0) call s_mpi_abort('Error reading IB patch ID: ' // trim(file_loc))
                            read (file_unit, iostat=ios) ib_buf
                            if (ios /= 0) call s_mpi_abort('Error reading IB state data: ' // trim(file_loc))
                            ib_data(gbl_id,:) = ib_buf(:)
                        end do

                        close (file_unit)
                    end do
                else
                    ! Build path to per-timestep IB state file
                    write (file_loc, '(A,I0,A)') '/restart_data/ib_state_', t_step, '.dat'
                    file_loc = trim(case_dir) // trim(file_loc)

                    inquire (FILE=trim(file_loc), EXIST=file_exist)
                    if (.not. file_exist) call s_mpi_abort('Restart file ' // trim(file_loc) // ' does not exist!')

                    open (newunit=file_unit, file=trim(file_loc), form='unformatted', access='stream', status='old', iostat=ios)
                    if (ios /= 0) call s_mpi_abort('Cannot open IB state file: ' // trim(file_loc))

                    do i = 1, nBodies
                        read (file_unit, iostat=ios) ib_buf
                        if (ios /= 0) call s_mpi_abort('Error reading IB state file')
                        ib_data(i,:) = ib_buf(:)
                    end do

                    close (file_unit)
                end if

                do i = 1, nBodies
                    force_x(i) = ib_data(i, 2); force_y(i) = ib_data(i, 3); force_z(i) = ib_data(i, 4)
                    torque_x(i) = ib_data(i, 5); torque_y(i) = ib_data(i, 6); torque_z(i) = ib_data(i, 7)
                    vel_x(i) = ib_data(i, 8); vel_y(i) = ib_data(i, 9); vel_z(i) = ib_data(i, 10)
                    omega_x(i) = ib_data(i, 11); omega_y(i) = ib_data(i, 12); omega_z(i) = ib_data(i, 13)
                    angle_x(i) = ib_data(i, 14); angle_y(i) = ib_data(i, 15); angle_z(i) = ib_data(i, 16)
                    px(i) = ib_data(i, 17); py(i) = ib_data(i, 18); pz(i) = ib_data(i, 19)
                    ib_diameter(i) = ib_data(i, 20)*2.0_wp
                end do

                ! When only part of the domain is written, the bodies outside that window are dropped so the point mesh matches
                ! the cropped grid. A body is kept when its bounding sphere overlaps the window rather than when its centroid is
                ! inside it, so one straddling the boundary still appears instead of vanishing at the edge.
                if (output_partial_domain) then
                    allocate (keep(nBodies))

                    do i = 1, nBodies
                        r_ib = 0.5_wp*ib_diameter(i)
                        keep(i) = (px(i) + r_ib >= x_output%beg) .and. (px(i) - r_ib <= x_output%end)
                        if (n > 0) keep(i) = keep(i) .and. (py(i) + r_ib >= y_output%beg) .and. (py(i) - r_ib <= y_output%end)
                        if (p > 0) keep(i) = keep(i) .and. (pz(i) + r_ib >= z_output%beg) .and. (pz(i) - r_ib <= z_output%end)
                    end do

                    nKept = count(keep)

                    if (nKept < nBodies) then
                        #:for A in ['px','py','pz','ib_diameter','force_x','force_y','force_z','torque_x','torque_y','torque_z']
                            ${A}$(1:nKept) = pack(${A}$(1:nBodies), keep)
                        #:endfor
                        #:for A in ['vel_x','vel_y','vel_z','omega_x','omega_y','omega_z','angle_x','angle_y','angle_z']
                            ${A}$(1:nKept) = pack(${A}$(1:nBodies), keep)
                        #:endfor
                    end if

                    nBodies = nKept
                    deallocate (keep)
                end if

                write (meshnames(1), '(A,I0,A)') '../p0/', t_step, '.silo:ib_bodies'
                meshtypes(1) = DB_POINTMESH
                err = DBSET2DSTRLEN(len(meshnames(1)))
                err = DBPUTMMESH(out%dbroot, 'ib_bodies', 16, 1, meshnames, len_trim(meshnames), meshtypes, DB_F77NULL, ierr)

                ! Silo carries the point-mesh coordinates in their own datatype, so they need the same single-precision
                ! treatment as the rectilinear mesh.
                if (precision == precision_single) then
                    allocate (px_s(nBodies), py_s(nBodies), pz_s(nBodies))
                    px_s(1:nBodies) = real(px(1:nBodies), sp)
                    py_s(1:nBodies) = real(py(1:nBodies), sp)
                    pz_s(1:nBodies) = real(pz(1:nBodies), sp)
                    err = DBPUTPM(out%dbfile, 'ib_bodies', 9, 3, px_s, py_s, pz_s, nBodies, DB_FLOAT, DB_F77NULL, ierr)
                    deallocate (px_s, py_s, pz_s)
                else
                    err = DBPUTPM(out%dbfile, 'ib_bodies', 9, 3, px, py, pz, nBodies, db_real, DB_F77NULL, ierr)
                end if

                call s_write_ib_variable('ib_force_x', t_step, force_x, nBodies)
                call s_write_ib_variable('ib_force_y', t_step, force_y, nBodies)
                call s_write_ib_variable('ib_force_z', t_step, force_z, nBodies)
                call s_write_ib_variable('ib_torque_x', t_step, torque_x, nBodies)
                call s_write_ib_variable('ib_torque_y', t_step, torque_y, nBodies)
                call s_write_ib_variable('ib_torque_z', t_step, torque_z, nBodies)
                call s_write_ib_variable('ib_vel_x', t_step, vel_x, nBodies)
                call s_write_ib_variable('ib_vel_y', t_step, vel_y, nBodies)
                call s_write_ib_variable('ib_vel_z', t_step, vel_z, nBodies)
                call s_write_ib_variable('ib_omega_x', t_step, omega_x, nBodies)
                call s_write_ib_variable('ib_omega_y', t_step, omega_y, nBodies)
                call s_write_ib_variable('ib_omega_z', t_step, omega_z, nBodies)
                call s_write_ib_variable('ib_angle_x', t_step, angle_x, nBodies)
                call s_write_ib_variable('ib_angle_y', t_step, angle_y, nBodies)
                call s_write_ib_variable('ib_angle_z', t_step, angle_z, nBodies)
                call s_write_ib_variable('ib_diameter', t_step, ib_diameter, nBodies)

                deallocate (ib_data, px, py, pz, force_x, force_y, force_z)
                deallocate (torque_x, torque_y, torque_z, vel_x, vel_y, vel_z)
                deallocate (omega_x, omega_y, omega_z, angle_x, angle_y, angle_z)
                deallocate (ib_diameter)
            end if
        end if
#endif

    end subroutine s_write_ib_bodies_to_formatted_database_file

    !> Write a single IB point-variable to the Silo database slave and master files.
    subroutine s_write_ib_variable(varname, t_step, data, nBodies)

        character(len=*), intent(in)        :: varname
        integer, intent(in)                 :: t_step
        real(wp), dimension(:), intent(in)  :: data
        integer, intent(in)                 :: nBodies
        character(len=4*name_len)           :: var_name_entry
        integer                             :: var_type_entry, ierr
        real(sp), dimension(:), allocatable :: data_s

        write (var_name_entry, '(A,I0,A)') '../p0/', t_step, '.silo:' // trim(varname)
        var_type_entry = DB_POINTVAR
        err = DBSET2DSTRLEN(len(var_name_entry))
        err = DBPUTMVAR(out%dbroot, trim(varname), len_trim(varname), 1, var_name_entry, len_trim(var_name_entry), &
                        & var_type_entry, DB_F77NULL, ierr)

        if (precision == precision_single) then
            allocate (data_s(nBodies))
            data_s(1:nBodies) = real(data(1:nBodies), sp)
            err = DBPUTPV1(out%dbfile, trim(varname), len_trim(varname), 'ib_bodies', 9, data_s, nBodies, DB_FLOAT, DB_F77NULL, &
                           & ierr)
            deallocate (data_s)
        else
            err = DBPUTPV1(out%dbfile, trim(varname), len_trim(varname), 'ib_bodies', 9, data, nBodies, db_real, DB_F77NULL, ierr)
        end if

    end subroutine s_write_ib_variable

    !> Close the formatted database slave file and, for the root process, the master file.
    impure subroutine s_close_formatted_database_file()

        integer :: ierr

        if (format == format_silo) then
            ierr = DBCLOSE(out%dbfile)
            if (proc_rank == 0) ierr = DBCLOSE(out%dbroot)
        else
            call s_close_binary_database_file(out%dbfile)
            if (n == 0 .and. proc_rank == 0) call s_close_binary_database_file(out%dbroot)
        end if

    end subroutine s_close_formatted_database_file

    !> Close a Binary database file and backfill the variable count into its header record (m, n, p, dbvars).
    impure subroutine s_close_binary_database_file(unit)

        integer, intent(in)                  :: unit
        character(LEN=path_len + 3*name_len) :: file_loc
        integer                              :: rec_len, int_bytes

        inquire (unit=unit, name=file_loc)
        close (unit)

        int_bytes = storage_size(rec_len)/8
        open (unit, file=trim(file_loc), form='unformatted', access='stream', status='old', action='readwrite')
        read (unit, pos=1) rec_len
        if (rec_len /= 4*int_bytes) call s_mpi_abort('Unexpected Binary database header in ' // trim(file_loc) // '. Exiting.')
        ! Skip the 4-byte record marker and m, n, p
        write (unit, pos=1 + 4 + 3*int_bytes) out%dbvars
        close (unit)

    end subroutine s_close_binary_database_file

    !> Close the interface data file.
    impure subroutine s_close_intf_data_file()

        close (intf_unit)

    end subroutine s_close_intf_data_file

    !> Close the energy data file.
    impure subroutine s_close_energy_data_file()

        close (energy_unit)

    end subroutine s_close_energy_data_file

    !> Deallocate module arrays and release all data-output resources.
    impure subroutine s_finalize_data_output_module()

        deallocate (out%q_sf)
        if (n == 0) deallocate (out%q_root_sf)
        if (grid_geometry == 3) then
            deallocate (out%cyl_q_sf)
        end if

        if (precision == precision_single) then
            deallocate (out%q_sf_s)
            if (n == 0) deallocate (out%q_root_sf_s)
            if (grid_geometry == 3) deallocate (out%cyl_q_sf_s)
        end if

        ! Deallocating spatial and data extents and also the variables for the offsets and the one bookkeeping the number of
        ! cell-boundaries in each active coordinate direction. Note that all these variables were only needed by Silo-HDF5 format
        ! for multidimensional data.
        if (format == format_silo) then
            deallocate (out%spatial_extents)
            deallocate (out%data_extents)
            deallocate (out%lo_offset)
            deallocate (out%hi_offset)
            deallocate (out%dims)
        end if

    end subroutine s_finalize_data_output_module

end module m_data_output
