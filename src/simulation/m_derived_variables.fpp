!>
!! @file
!! @brief Contains module m_derived_variables

!> @brief Derives diagnostic flow quantities (vorticity, speed of sound, numerical Schlieren, etc.) from conservative and primitive
!! variables
#:include 'macros.fpp'

module m_derived_variables

    use m_derived_types
    use m_global_parameters
    use m_data_output
    use m_compile_specific
    use m_helper
    use m_finite_differences

    implicit none

    private; public :: s_initialize_derived_variables_module, s_initialize_derived_variables, s_compute_derived_variables, &
        & s_finalize_derived_variables_module

    ! @name Variables for computing acceleration
    !> @{
    real(wp), public, allocatable, dimension(:,:,:) :: accel_mag
    real(wp), public, allocatable, dimension(:,:,:) :: x_accel, y_accel, z_accel
    !> @}
    $:GPU_DECLARE(create='[accel_mag, x_accel, y_accel, z_accel]')

contains

    !> Computation of parameters, allocation procedures, and/or any other tasks needed to properly setup the module
    impure subroutine s_initialize_derived_variables_module

        ! Allocating the variables which will store the coefficients of the centered family of finite-difference schemes. Note that
        ! sufficient space is allocated so that the coefficients up to any chosen order of accuracy may be bookkept. However, if
        ! higher than fourth-order accuracy coefficients are wanted, the formulae required to compute these coefficients will have
        ! to be implemented in the subroutine s_compute_finite_difference_coefficients.

        ! Allocating centered finite-difference coefficients. The coefficient (second) index is extended by fd_number beyond
        ! the interior on each side, as s_compute_finite_difference_coefficients fills it.
        if (probe_wrt .or. ib) then
            @:ALLOCATE(fd_coeff_x(-fd_number:fd_number,-fd_number:m + fd_number))
            if (n > 0) then
                @:ALLOCATE(fd_coeff_y(-fd_number:fd_number,-fd_number:n + fd_number))
            end if
            if (p > 0) then
                @:ALLOCATE(fd_coeff_z(-fd_number:fd_number,-fd_number:p + fd_number))
            end if

            @:ALLOCATE(accel_mag(0:m, 0:n, 0:p))
            @:ALLOCATE(x_accel(0:m, 0:n, 0:p))
            if (n > 0) then
                @:ALLOCATE(y_accel(0:m, 0:n, 0:p))
                if (p > 0) then
                    @:ALLOCATE(z_accel(0:m, 0:n, 0:p))
                end if
            end if
        end if

    end subroutine s_initialize_derived_variables_module

    !> Allocate and open derived variables. Computing FD coefficients.
    impure subroutine s_initialize_derived_variables

        if (probe_wrt .or. ib) then
            ! Opening and writing header of flow probe files
            if (proc_rank == 0 .and. probe_wrt) then
                call s_open_probe_files()
            end if
            ! Computing centered finite difference coefficients (s_compute_finite_difference_coefficients always extends
            ! fd_number beyond the interior on each side; the allocation above matches)
            call s_compute_finite_difference_coefficients(m, x_cc, fd_coeff_x, buff_size, fd_number, fd_order)
            $:GPU_UPDATE(device='[fd_coeff_x]')

            if (n > 0) then
                call s_compute_finite_difference_coefficients(n, y_cc, fd_coeff_y, buff_size, fd_number, fd_order)
                $:GPU_UPDATE(device='[fd_coeff_y]')
            end if
            if (p > 0) then
                call s_compute_finite_difference_coefficients(p, z_cc, fd_coeff_z, buff_size, fd_number, fd_order)
                $:GPU_UPDATE(device='[fd_coeff_z]')
            end if
        end if

    end subroutine s_initialize_derived_variables

    !> Writes coherent body information, communication files, and probes.
    subroutine s_compute_derived_variables(t_step, q_cons_vf, q_prim_ts1, q_prim_ts2)

        integer, intent(in)                             :: t_step
        type(scalar_field), dimension(:), intent(inout) :: q_cons_vf
        type(vector_field), dimension(:), intent(inout) :: q_prim_ts1, q_prim_ts2
        integer                                         :: i, j, k  !< Generic loop iterators

        if (probe_wrt) then
            call s_derive_acceleration_component(1, q_prim_ts1(1)%vf, q_prim_ts1(2)%vf, q_prim_ts2(1)%vf, q_prim_ts2(2)%vf, x_accel)
            if (n > 0) then
                call s_derive_acceleration_component(2, q_prim_ts1(1)%vf, q_prim_ts1(2)%vf, q_prim_ts2(1)%vf, q_prim_ts2(2)%vf, &
                                                     & y_accel)
            end if
            if (p > 0) then
                call s_derive_acceleration_component(3, q_prim_ts1(1)%vf, q_prim_ts1(2)%vf, q_prim_ts2(1)%vf, q_prim_ts2(2)%vf, &
                                                     & z_accel)
            end if

            $:GPU_PARALLEL_LOOP(private='[i, j, k]', collapse=3)
            do k = 0, p
                do j = 0, n
                    do i = 0, m
                        if (p > 0) then
                            accel_mag(i, j, k) = sqrt(x_accel(i, j, k)**2._wp + y_accel(i, j, k)**2._wp + z_accel(i, j, k)**2._wp)
                        else if (n > 0) then
                            accel_mag(i, j, k) = sqrt(x_accel(i, j, k)**2._wp + y_accel(i, j, k)**2._wp)
                        else
                            accel_mag(i, j, k) = x_accel(i, j, k)
                        end if
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()

            $:GPU_UPDATE(host='[accel_mag]')

            call s_write_probe_files(t_step, q_cons_vf, accel_mag)
        end if

    end subroutine s_compute_derived_variables

    !> Compute a component of the acceleration field from the primitive variables
    subroutine s_derive_acceleration_component(i, q_prim_vf0, q_prim_vf1, q_prim_vf2, q_prim_vf3, q_sf)

        integer, intent(in)                                 :: i
        type(scalar_field), dimension(sys_size), intent(in) :: q_prim_vf0
        type(scalar_field), dimension(sys_size), intent(in) :: q_prim_vf1
        type(scalar_field), dimension(sys_size), intent(in) :: q_prim_vf2
        type(scalar_field), dimension(sys_size), intent(in) :: q_prim_vf3
        real(wp), dimension(0:m,0:n,0:p), intent(out)       :: q_sf
        integer                                             :: j, k, l, r, c  !< Generic loop iterators, velocity index
        real(wp)                                            :: conv, r_inv
        ! Material acceleration Du_i/Dt: third-order backward time difference plus (u . grad) u_i. In 3D cylindrical the theta
        ! derivative carries 1/r, and the r and theta components add -u_theta^2/r and +u_theta u_r/r once per cell

        c = eqn_idx%mom%beg + i - 1
        ! One kernel per dimensionality, so each touches only the fd_coeff arrays allocated for it
        #:for ND in [1, 2, 3]
            if (num_dims == ${ND}$) then
                $:GPU_PARALLEL_LOOP(private='[j, k, l, r, conv, r_inv]', collapse=3)
                do l = 0, p
                    do k = 0, n
                        do j = 0, m
                            r_inv = 1._wp
                            if (grid_geometry == 3) r_inv = 1._wp/y_cc(k)
                            conv = 0._wp
                            $:GPU_LOOP(parallelism='[seq]')
                            do r = -fd_number, fd_number
                                conv = conv + q_prim_vf0(eqn_idx%mom%beg)%sf(j, k, l)*fd_coeff_x(r, j)*q_prim_vf0(c)%sf(r + j, k, l)
                                #:if ND >= 2
                                    conv = conv + q_prim_vf0(eqn_idx%mom%beg + 1)%sf(j, k, l)*fd_coeff_y(r, &
                                                             & k)*q_prim_vf0(c)%sf(j, r + k, l)
                                #:endif
                                #:if ND == 3
                                    conv = conv + q_prim_vf0(eqn_idx%mom%beg + 2)%sf(j, k, l)*fd_coeff_z(r, &
                                                             & l)*q_prim_vf0(c)%sf(j, k, r + l)*r_inv
                                #:endif
                            end do
                            if (grid_geometry == 3 .and. i == 2) conv = conv - q_prim_vf0(eqn_idx%mom%end)%sf(j, k, l)**2*r_inv
                            if (grid_geometry == 3 .and. i == 3) conv = conv + q_prim_vf0(eqn_idx%mom%end)%sf(j, k, &
                                & l)*q_prim_vf0(eqn_idx%mom%beg + 1)%sf(j, k, l)*r_inv
                            q_sf(j, k, l) = (11._wp*q_prim_vf0(c)%sf(j, k, l) - 18._wp*q_prim_vf1(c)%sf(j, k, &
                                 & l) + 9._wp*q_prim_vf2(c)%sf(j, k, l) - 2._wp*q_prim_vf3(c)%sf(j, k, l))/(6._wp*dt) + conv
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if
        #:endfor

    end subroutine s_derive_acceleration_component

    !> Deallocation procedures for the module
    impure subroutine s_finalize_derived_variables_module

        ! Closing flow probe files
        if (proc_rank == 0 .and. probe_wrt) then
            call s_close_probe_files()
        end if

        if (probe_wrt .or. ib) then
            @:DEALLOCATE(accel_mag)
            @:DEALLOCATE(x_accel)
            if (n > 0) then
                @:DEALLOCATE(y_accel)
                if (p > 0) then
                    @:DEALLOCATE(z_accel)
                end if
            end if
            @:DEALLOCATE(fd_coeff_x)
            if (n > 0) then
                @:DEALLOCATE(fd_coeff_y)
            end if
            if (p > 0) then
                @:DEALLOCATE(fd_coeff_z)
            end if
        end if

    end subroutine s_finalize_derived_variables_module

end module m_derived_variables
