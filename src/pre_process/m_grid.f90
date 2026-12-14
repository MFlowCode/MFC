!>
!! @file
!! @brief Contains module m_grid

!> @brief Generates uniform or stretched rectilinear grids with hyperbolic-tangent spacing
module m_grid

    use m_derived_types  ! Definitions of the derived types
    use m_global_parameters  ! Global parameters for the code
    use m_mpi_proxy  ! Message passing interface (MPI) module proxy
    use m_helper_basic
#ifdef MFC_MPI
    use mpi  ! Message passing interface (MPI) module
#endif

    implicit none

    private
    public :: s_initialize_grid_module, s_generate_grid, s_generate_serial_grid, s_generate_parallel_grid, s_finalize_grid_module

    abstract interface

        !> Abstract interface for generating a rectilinear computational grid.
        impure subroutine s_generate_abstract_grid

        end subroutine s_generate_abstract_grid
    end interface

    procedure(s_generate_abstract_grid), pointer :: s_generate_grid => null()

contains

    !> Generate a uniform or stretched rectilinear grid in serial from user parameters.
    impure subroutine s_generate_serial_grid

        ! Generic loop iterator
        integer  :: i, j    !< generic loop operators
        real(wp) :: length  !< domain lengths
        ! Uniform grid: dx_min = (x_end - x_beg) / (m + 1)

        dx_min = (x_domain%end - x_domain%beg)/real(m + 1, wp)

        do i = 0, m
            x_cc(i) = x_domain%beg + 5.e-1_wp*dx_min*real(2*i + 1, wp)
            x_cb(i - 1) = x_domain%beg + dx_min*real(i, wp)
        end do

        x_cb(m) = x_domain%end

        ! Hyperbolic tangent grid stretching
        if (stretch_x) then
            length = abs(x_domain_glb%end - x_domain_glb%beg)
            x_cb = x_cb/length
            x_a = x_a/length
            x_b = x_b/length

            do j = 1, loops_x
                do i = -1, m
                    x_cb(i) = x_cb(i)/a_x*(a_x + log(cosh(a_x*(x_cb(i) - x_a))) + log(cosh(a_x*(x_cb(i) - x_b))) &
                         & - 2._wp*log(cosh(a_x*(x_b - x_a)/2._wp)))
                end do
            end do
            x_cb = x_cb*length

            x_cc(0:m) = (x_cb(0:m) + x_cb(-1:m - 1))/2._wp

            dx_min = minval(x_cb(0:m) - x_cb(-1:m - 1))
            print *, 'Stretched grid: min/max x grid: ', minval(x_cc(:)), maxval(x_cc(:))
            if (num_procs > 1) call s_mpi_reduce_min(dx_min)
        end if

        ! Grid Generation in the y-direction
        if (n == 0) return

        ! Axisymmetric cylindrical grid (r, z): half-cell offset at the r=0 axis. The layout is global, so each rank takes its
        ! cells of it (global index start_idx(2) + i), and its local domain becomes their span.
        if (grid_geometry == 2 .and. f_approx_equal(y_domain_glb%beg, 0.0_wp)) then
            dy_min = (y_domain_glb%end - y_domain_glb%beg)/real(2*n_glb + 1, wp)

            do i = 0, n
                j = start_idx(2) + i
                if (j == 0) then
                    y_cc(i) = y_domain_glb%beg + 5.e-1_wp*dy_min
                    y_cb(i - 1) = y_domain_glb%beg
                else
                    y_cc(i) = y_domain_glb%beg + 2._wp*dy_min*real(j, wp)
                    y_cb(i - 1) = y_domain_glb%beg + dy_min*real(2*j - 1, wp)
                end if
            end do
            if (start_idx(2) + n == n_glb) then
                y_cb(n) = y_domain_glb%end
            else
                y_cb(n) = y_domain_glb%beg + dy_min*real(2*(start_idx(2) + n) + 1, wp)
            end if
            y_domain%beg = y_cb(-1)
            y_domain%end = y_cb(n)
        else
            dy_min = (y_domain%end - y_domain%beg)/real(n + 1, wp)

            do i = 0, n
                y_cc(i) = y_domain%beg + 5.e-1_wp*dy_min*real(2*i + 1, wp)
                y_cb(i - 1) = y_domain%beg + dy_min*real(i, wp)
            end do

            y_cb(n) = y_domain%end
        end if

        ! Hyperbolic tangent grid stretching in y-direction
        if (stretch_y) then
            length = abs(y_domain_glb%end - y_domain_glb%beg)
            y_cb = y_cb/length
            y_a = y_a/length
            y_b = y_b/length

            do j = 1, loops_y
                do i = -1, n
                    y_cb(i) = y_cb(i)/a_y*(a_y + log(cosh(a_y*(y_cb(i) - y_a))) + log(cosh(a_y*(y_cb(i) - y_b))) &
                         & - 2._wp*log(cosh(a_y*(y_b - y_a)/2._wp)))
                end do
            end do

            y_cb = y_cb*length
            y_cc(0:n) = (y_cb(0:n) + y_cb(-1:n - 1))/2._wp

            dy_min = minval(y_cb(0:n) - y_cb(-1:n - 1))

            if (num_procs > 1) call s_mpi_reduce_min(dy_min)
        end if

        ! Grid Generation in the z-direction
        if (p == 0) return

        dz_min = (z_domain%end - z_domain%beg)/real(p + 1, wp)

        do i = 0, p
            z_cc(i) = z_domain%beg + 5.e-1_wp*dz_min*real(2*i + 1, wp)
            z_cb(i - 1) = z_domain%beg + dz_min*real(i, wp)
        end do

        z_cb(p) = z_domain%end

        ! Hyperbolic tangent grid stretching in z-direction
        if (stretch_z) then
            length = abs(z_domain_glb%end - z_domain_glb%beg)
            z_cb = z_cb/length
            z_a = z_a/length
            z_b = z_b/length

            do j = 1, loops_z
                do i = -1, p
                    z_cb(i) = z_cb(i)/a_z*(a_z + log(cosh(a_z*(z_cb(i) - z_a))) + log(cosh(a_z*(z_cb(i) - z_b))) &
                         & - 2._wp*log(cosh(a_z*(z_b - z_a)/2._wp)))
                end do
            end do

            z_cb = z_cb*length
            z_cc(0:p) = (z_cb(0:p) + z_cb(-1:p - 1))/2._wp

            dz_min = minval(z_cb(0:p) - z_cb(-1:p - 1))

            if (num_procs > 1) call s_mpi_reduce_min(dz_min)
        end if

    end subroutine s_generate_serial_grid

    !> Generate a uniform or stretched rectilinear grid in parallel from user parameters.
    impure subroutine s_generate_parallel_grid

#ifdef MFC_MPI
        real(wp) :: length  !< domain lengths
        ! Locations of cell boundaries
        real(wp), allocatable, dimension(:) :: x_cb_glb, y_cb_glb, z_cb_glb  !< Locations of cell boundaries
        character(LEN=path_len + name_len)  :: file_loc                      !< Generic string used to store the address of a file
        integer                             :: ifile, ierr, data_size
        integer, dimension(MPI_STATUS_SIZE) :: status
        integer                             :: i, j                          !< Generic loop integers

        allocate (x_cb_glb(-1:m_glb))
        allocate (y_cb_glb(-1:n_glb))
        allocate (z_cb_glb(-1:p_glb))

        ! Uniform grid: dx_min = (x_end - x_beg) / (m_glb + 1)
        dx_min = (x_domain%end - x_domain%beg)/real(m_glb + 1, wp)
        do i = 0, m_glb
            x_cb_glb(i - 1) = x_domain%beg + dx_min*real(i, wp)
        end do
        x_cb_glb(m_glb) = x_domain%end
        ! Hyperbolic tangent grid stretching in x-direction (parallel version)
        if (stretch_x) then
            length = abs(x_cb_glb(m_glb) - x_cb_glb(-1))

            x_cb_glb = x_cb_glb/length

            x_a = x_a/length
            x_b = x_b/length

            do j = 1, loops_x
                do i = -1, m_glb
                    x_cb_glb(i) = x_cb_glb(i)/a_x*(a_x + log(cosh(a_x*(x_cb_glb(i) - x_a))) + log(cosh(a_x*(x_cb_glb(i) - x_b))) &
                             & - 2._wp*log(cosh(a_x*(x_b - x_a)/2._wp)))
                end do
            end do

            x_cb_glb = x_cb_glb*length
        end if

        ! Grid generation in the y-direction
        if (n_glb > 0) then
            ! Axisymmetric cylindrical grid (r, z): half-cell offset at r=0 axis
            if (grid_geometry == 2 .and. f_approx_equal(y_domain%beg, 0.0_wp)) then
                dy_min = (y_domain%end - y_domain%beg)/real(2*n_glb + 1, wp)
                y_cb_glb(-1) = y_domain%beg
                do i = 1, n_glb
                    y_cb_glb(i - 1) = y_domain%beg + dy_min*real(2*i - 1, wp)
                end do
            else
                dy_min = (y_domain%end - y_domain%beg)/real(n_glb + 1, wp)
                do i = 0, n_glb
                    y_cb_glb(i - 1) = y_domain%beg + dy_min*real(i, wp)
                end do
            end if
            y_cb_glb(n_glb) = y_domain%end
            if (stretch_y) then
                length = abs(y_cb_glb(n_glb) - y_cb_glb(-1))

                y_cb_glb = y_cb_glb/length

                y_a = y_a/length
                y_b = y_b/length

                do j = 1, loops_y
                    do i = -1, n_glb
                        y_cb_glb(i) = y_cb_glb(i)/a_y*(a_y + log(cosh(a_y*(y_cb_glb(i) - y_a))) + log(cosh(a_y*(y_cb_glb(i) - y_b) &
                                 & )) - 2._wp*log(cosh(a_y*(y_b - y_a)/2._wp)))
                    end do
                end do

                y_cb_glb = y_cb_glb*length
            end if

            ! Grid generation in the z-direction
            if (p_glb > 0) then
                dz_min = (z_domain%end - z_domain%beg)/real(p_glb + 1, wp)
                do i = 0, p_glb
                    z_cb_glb(i - 1) = z_domain%beg + dz_min*real(i, wp)
                end do
                z_cb_glb(p_glb) = z_domain%end
                if (stretch_z) then
                    length = abs(z_cb_glb(p_glb) - z_cb_glb(-1))

                    z_cb_glb = z_cb_glb/length
                    z_a = z_a/length
                    z_b = z_b/length

                    do j = 1, loops_z
                        do i = -1, p_glb
                            z_cb_glb(i) = z_cb_glb(i)/a_z*(a_z + log(cosh(a_z*(z_cb_glb(i) - z_a))) + log(cosh(a_z*(z_cb_glb(i) &
                                     & - z_b))) - 2._wp*log(cosh(a_z*(z_b - z_a)/2._wp)))
                        end do
                    end do

                    z_cb_glb = z_cb_glb*length
                end if
            end if
        end if

        ! Write cell boundary locations to grid data files
        file_loc = trim(case_dir) // '/restart_data' // trim(mpiiofs) // 'x_cb.dat'
        data_size = m_glb + 2
        call MPI_FILE_OPEN(MPI_COMM_SELF, file_loc, ior(MPI_MODE_WRONLY, MPI_MODE_CREATE), mpi_info_int, ifile, ierr)
        call s_check_mpi_file_open(ierr, file_loc)
        call MPI_FILE_WRITE(ifile, x_cb_glb, data_size, mpi_p, status, ierr)
        call MPI_FILE_CLOSE(ifile, ierr)

        if (n > 0) then
            file_loc = trim(case_dir) // '/restart_data' // trim(mpiiofs) // 'y_cb.dat'
            data_size = n_glb + 2
            call MPI_FILE_OPEN(MPI_COMM_SELF, file_loc, ior(MPI_MODE_WRONLY, MPI_MODE_CREATE), mpi_info_int, ifile, ierr)
            call s_check_mpi_file_open(ierr, file_loc)
            call MPI_FILE_WRITE(ifile, y_cb_glb, data_size, mpi_p, status, ierr)
            call MPI_FILE_CLOSE(ifile, ierr)

            if (p > 0) then
                file_loc = trim(case_dir) // '/restart_data' // trim(mpiiofs) // 'z_cb.dat'
                data_size = p_glb + 2
                call MPI_FILE_OPEN(MPI_COMM_SELF, file_loc, ior(MPI_MODE_WRONLY, MPI_MODE_CREATE), mpi_info_int, ifile, ierr)
                call s_check_mpi_file_open(ierr, file_loc)
                call MPI_FILE_WRITE(ifile, z_cb_glb, data_size, mpi_p, status, ierr)
                call MPI_FILE_CLOSE(ifile, ierr)
            end if
        end if

        deallocate (x_cb_glb, y_cb_glb, z_cb_glb)
#endif

    end subroutine s_generate_parallel_grid

    !> Computation of parameters, allocation procedures, and/or any other tasks needed to properly setup the module
    impure subroutine s_initialize_grid_module

        if (parallel_io .neqv. .true.) then
            s_generate_grid => s_generate_serial_grid
        else
            s_generate_grid => s_generate_parallel_grid
        end if

    end subroutine s_initialize_grid_module

    !> Deallocation procedures for the module
    impure subroutine s_finalize_grid_module

        s_generate_grid => null()

    end subroutine s_finalize_grid_module

end module m_grid
