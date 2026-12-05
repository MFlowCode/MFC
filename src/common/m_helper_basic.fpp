!>
!! @file
!! @brief Contains module m_helper_basic

#:include 'macros.fpp'

!> @brief Basic floating-point utilities: approximate equality, default detection, and coordinate bounds
module m_helper_basic

    use m_derived_types
    use m_precision_select
    use m_constants, only: recon_type_weno, recon_type_muscl, pi

    implicit none

    private
    public :: f_approx_equal, f_approx_in_array, f_is_default, f_all_default, f_is_integer, f_optional_true, f_is_finite_gpu, &
        & s_configure_coordinate_bounds, s_update_cell_bounds, f_save_index, f_cyl_to_cart, f_cart_to_cyl, f_cyl_vec_to_cart, &
        & f_cart_vec_to_cyl

contains

    !> Check if two floating point numbers of wp are within tolerance.
    !! @param tol_input Relative error (default = 1.e-10_wp).
    logical elemental function f_approx_equal(a, b, tol_input) result(res)

        $:GPU_ROUTINE(parallelism='[seq]')
        real(wp), intent(in)           :: a, b
        real(wp), optional, intent(in) :: tol_input
        real(wp)                       :: tol

        if (present(tol_input)) then
            tol = tol_input
        else
            if (wp == single_precision) then
                tol = 1.e-6_wp
            else
                tol = 1.e-10_wp
            end if
        end if

        if (a == b) then
            res = .true.
        else if (a == 0._wp .or. b == 0._wp .or. (abs(a) + abs(b) < tiny(a))) then
            res = (abs(a - b) < (tol*tiny(a)))
        else
            res = (abs(a - b)/min(abs(a) + abs(b), huge(a)) < tol)
        end if

    end function f_approx_equal

    !> Check if a wp value approximately matches any element of an array within tolerance.
    !! @param tol_input Relative error (default = 1e-10_wp).
    logical function f_approx_in_array(a, b, tol_input) result(res)

        $:GPU_ROUTINE(parallelism='[seq]')
        real(wp), intent(in)           :: a
        real(wp), intent(in)           :: b(:)
        real(wp), optional, intent(in) :: tol_input
        real(wp)                       :: tol
        integer                        :: i

        res = .false.

        if (present(tol_input)) then
            tol = tol_input
        else
            if (wp == single_precision) then
                tol = 1.e-6_wp
            else
                tol = 1.e-10_wp
            end if
        end if

        do i = 1, size(b)
            if (f_approx_equal(a, b(i), tol)) then
                res = .true.
                exit
            end if
        end do

    end function f_approx_in_array

    !> Check if a real(wp) variable is of default value.
    logical elemental function f_is_default(var) result(res)

        $:GPU_ROUTINE(parallelism='[seq]')
        real(wp), intent(in) :: var

        res = f_approx_equal(var, dflt_real)

    end function f_is_default

    !> True when an optional logical is present and true.
    logical function f_optional_true(flag) result(res)

        logical, optional, intent(in) :: flag

        res = .false.
        if (present(flag)) res = flag

    end function f_optional_true

    !> Check if ALL elements of a real(wp) array are of default value.
    logical function f_all_default(var_array) result(res)

        real(wp), intent(in) :: var_array(:)

        res = all(f_is_default(var_array))

    end function f_all_default

    !> Check if a real(wp) variable is an integer.
    logical elemental function f_is_integer(var) result(res)

        $:GPU_ROUTINE(parallelism='[seq]')
        real(wp), intent(in) :: var

        res = f_approx_equal(var, real(nint(var), wp))

    end function f_is_integer

    !> True when val is neither NaN nor infinite, without ieee_arithmetic so it is callable on the device.
    logical function f_is_finite_gpu(val) result(is_finite)

        $:GPU_ROUTINE(function_name='f_is_finite_gpu', parallelism='[seq]', cray_inline=True)

        real(wp), intent(in) :: val

        is_finite = val == val .and. abs(val) <= huge(val)

    end function f_is_finite_gpu

    !> Cartesian point (x, y, z) = (x, r sin(theta), r cos(theta)) of the cylindrical point (x, r, theta), the convention of the 3D
    !! cylindrical patches. A negative r is the point across the axis, (|r|, theta + pi).
    pure function f_cyl_to_cart(cyl) result(cart)

        $:GPU_ROUTINE(function_name='f_cyl_to_cart', parallelism='[seq]', cray_inline=True)
        real(wp), dimension(3), intent(in) :: cyl
        real(wp), dimension(3)             :: cart

        cart(1) = cyl(1); cart(2) = cyl(2)*sin(cyl(3)); cart(3) = cyl(2)*cos(cyl(3))

    end function f_cyl_to_cart

    !> (x, r, theta) of the Cartesian point cart, theta in [0, 2 pi): the inverse of f_cyl_to_cart
    pure function f_cart_to_cyl(cart) result(cyl)

        $:GPU_ROUTINE(function_name='f_cart_to_cyl', parallelism='[seq]', cray_inline=True)
        real(wp), dimension(3), intent(in) :: cart
        real(wp), dimension(3)             :: cyl

        cyl(1) = cart(1); cyl(2) = sqrt(cart(2)**2 + cart(3)**2); cyl(3) = modulo(atan2(cart(2), cart(3)), 2._wp*pi)

    end function f_cart_to_cyl

    !> Cartesian components of the vector (v_x, v_r, v_theta) held in the basis at azimuth theta: e_r = (0, sin, cos), e_theta = (0,
    !! cos, -sin)
    pure function f_cyl_vec_to_cart(v, theta) result(c)

        $:GPU_ROUTINE(function_name='f_cyl_vec_to_cart', parallelism='[seq]', cray_inline=True)
        real(wp), dimension(3), intent(in) :: v
        real(wp), intent(in)               :: theta
        real(wp), dimension(3)             :: c

        c(1) = v(1); c(2) = v(2)*sin(theta) + v(3)*cos(theta); c(3) = v(2)*cos(theta) - v(3)*sin(theta)

    end function f_cyl_vec_to_cart

    !> (v_x, v_r, v_theta) at azimuth theta of the Cartesian vector c, the inverse of f_cyl_vec_to_cart
    pure function f_cart_vec_to_cyl(c, theta) result(v)

        $:GPU_ROUTINE(function_name='f_cart_vec_to_cyl', parallelism='[seq]', cray_inline=True)
        real(wp), dimension(3), intent(in) :: c
        real(wp), intent(in)               :: theta
        real(wp), dimension(3)             :: v

        v(1) = c(1); v(2) = c(2)*sin(theta) + c(3)*cos(theta); v(3) = c(2)*cos(theta) - c(3)*sin(theta)

    end function f_cart_vec_to_cyl

    !> Index of the save written at t_step: t_step itself under CFL-based stepping (the caller passes the save count), else
    !! t_step/t_step_save.
    pure integer function f_save_index(t_step, cfl_mode, t_step_save) result(idx)

        integer, intent(in) :: t_step, t_step_save
        logical, intent(in) :: cfl_mode

        idx = merge(t_step, t_step/t_step_save, cfl_mode)

    end function f_save_index

    !> Compute ghost-cell buffer size and set interior/buffered coordinate index bounds.
    subroutine s_configure_coordinate_bounds(recon_type, weno_polyn, muscl_polyn, igr_order, buff_size, idwint, idwbuff, viscous, &
        & euler_lagrange, m, n, p, num_dims, igr, ib, fd_number, gp_layers)

        integer, intent(in)                                :: recon_type, weno_polyn, muscl_polyn
        integer, intent(in)                                :: m, n, p, num_dims, igr_order, fd_number
        integer, intent(in), optional                      :: gp_layers  !< IB ghost-point shell depth (simulation)
        integer, intent(inout)                             :: buff_size
        type(int_bounds_info), dimension(3), intent(inout) :: idwint, idwbuff
        logical, intent(in)                                :: viscous, euler_lagrange
        logical, intent(in)                                :: igr
        logical, intent(in)                                :: ib

        ! Determine ghost cell buffer size for boundary conditions

        if (igr) then
            buff_size = (igr_order - 1)/2 + 2
        else if (recon_type == recon_type_weno) then
            if (viscous) then
                buff_size = 2*weno_polyn + 2
            else
                buff_size = weno_polyn + 2
            end if
        else if (recon_type == recon_type_muscl) then
            buff_size = muscl_polyn + 2
        end if

        ! Correction for the smearing function of Lagrangian bubbles and particles
        if (euler_lagrange) then
            buff_size = max(buff_size + fd_number, mapCells + 1 + fd_number)
        end if

        if (ib) then
            ! an image point lies up to about 2*sqrt(num_dims) cells per ghost layer from its ghost point; 10 covers 3 layers
            buff_size = max(buff_size, 10)
            if (present(gp_layers)) buff_size = max(buff_size, 10 + 4*(gp_layers - 3))
        end if

        ! Configuring Coordinate Direction Indexes
        idwint(1)%beg = 0; idwint(2)%beg = 0; idwint(3)%beg = 0
        idwint(1)%end = m; idwint(2)%end = n; idwint(3)%end = p

        idwbuff(1)%beg = -buff_size
        if (num_dims > 1) then; idwbuff(2)%beg = -buff_size; else; idwbuff(2)%beg = 0; end if
        if (num_dims > 2) then; idwbuff(3)%beg = -buff_size; else; idwbuff(3)%beg = 0; end if

        idwbuff(1)%end = idwint(1)%end - idwbuff(1)%beg
        idwbuff(2)%end = idwint(2)%end - idwbuff(2)%beg
        idwbuff(3)%end = idwint(3)%end - idwbuff(3)%beg

    end subroutine s_configure_coordinate_bounds

    !> Update the min and max number of cells in each set of axes
    !! @param bounds min and max values to update
    elemental subroutine s_update_cell_bounds(bounds, m, n, p)

        type(cell_num_bounds), intent(out) :: bounds
        integer, intent(in)                :: m, n, p

        bounds%mn_max = max(m, n)
        bounds%np_max = max(n, p)
        bounds%mp_max = max(m, p)
        bounds%mnp_max = max(m, n, p)
        bounds%mn_min = min(m, n)
        bounds%np_min = min(n, p)
        bounds%mp_min = min(m, p)
        bounds%mnp_min = min(m, n, p)

    end subroutine s_update_cell_bounds

end module m_helper_basic
