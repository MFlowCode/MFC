#:include 'case.fpp'
#:include 'macros.fpp'

!>
!! @file
!! @brief Contains module m_helper

!> @brief Utility routines for bubble model setup, coordinate transforms, array sampling, and special functions
module m_helper

    use m_derived_types
    use m_global_parameters
    use m_constants, only: BC_PERIODIC, seed_kind, ib_state_nfields, down_sample_factor
    use m_helper_basic, only: f_is_finite_gpu, f_is_default, f_cart_to_cyl
    use ieee_arithmetic  !< For checking NaN

    implicit none

    private
    public :: s_pack_ib_state, s_comp_n_from_prim, s_comp_n_from_cons, s_initialize_bubbles_model, s_initialize_nonpoly, &
        & s_simpson, s_transcoeff, s_int_to_str, s_transform_vec, s_transform_triangle, s_transform_model, s_swap, f_cross, &
        & f_create_transform_matrix, f_create_bbox, s_print_2D_array, f_xor, f_logical_to_int, associated_legendre, real_ylm, &
        & double_factorial, factorial, f_cut_on, f_cut_off, s_downsample_data, s_upsample_data, s_cross_product, f_unit_vector, &
        & s_prng, modmul, s_prng_splitmix32, f_local_rank_owns_location, s_locate_cell, s_sort_int_key_value, f_finite_vec, &
        & f_num_cloud_particles, f_particle_cloud_index, f_cloud_particle_density

contains

    !> Computes the bubble number density n from the primitive variables
    subroutine s_comp_n_from_prim(vftmp, Rtmp, ntmp, weights)

        $:GPU_ROUTINE(parallelism='[seq]')
        real(wp), intent(in)                :: vftmp
        real(wp), dimension(nb), intent(in) :: Rtmp
        real(wp), intent(out)               :: ntmp
        real(wp), dimension(nb), intent(in) :: weights
        real(wp)                            :: R3

        R3 = dot_product(weights, Rtmp**3._wp)
        ntmp = (3._wp/(4._wp*pi))*vftmp/R3

    end subroutine s_comp_n_from_prim

    !> Compute the bubble number density from the conservative void fraction and weighted bubble radii.
    subroutine s_comp_n_from_cons(vftmp, nRtmp, ntmp, weights)

        $:GPU_ROUTINE(parallelism='[seq]')
        real(wp), intent(in)                :: vftmp
        real(wp), dimension(nb), intent(in) :: nRtmp
        real(wp), intent(out)               :: ntmp
        real(wp), dimension(nb), intent(in) :: weights
        real(wp)                            :: nR3

        nR3 = dot_product(weights, nRtmp**3._wp)
        ntmp = sqrt((4._wp*pi/3._wp)*nR3/vftmp)

    end subroutine s_comp_n_from_cons

    !> Print a 2D real array to standard output, optionally dividing each element by a given scalar.
    impure subroutine s_print_2D_array(A, div)

        real(wp), dimension(:,:), intent(in) :: A
        real(wp), optional, intent(in)       :: div
        integer                              :: i, j
        integer                              :: local_m, local_n
        real(wp)                             :: c

        local_m = size(A, 1)
        local_n = size(A, 2)

        if (present(div)) then
            c = div
        else
            c = 1._wp
        end if

        print *, local_m, local_n

        do i = 1, local_m
            do j = 1, local_n
                write (*, fmt="(F12.4)", advance="no") A(i, j)/c
            end do
            write (*, fmt="(A1)") " "
        end do
        write (*, fmt="(A1)") " "

    end subroutine s_print_2D_array

    !> Initialize bubble model arrays for Euler or Lagrangian bubbles with polytropic or non-polytropic gas.
    impure subroutine s_initialize_bubbles_model()

        ! Allocate memory
        if (bubbles_euler) then
            @:ALLOCATE(weight(nb), R0(nb))
            if (.not. polytropic) then
                @:ALLOCATE(pb0(nb), Pe_T(nb), k_g(nb), k_v(nb), mass_g0(nb), mass_v0(nb))
                @:ALLOCATE(Re_trans_T(nb), Re_trans_c(nb), Im_trans_T(nb), Im_trans_c(nb))
            else if (qbmm) then
                @:ALLOCATE(pb0(nb))
            end if

            ! Compute quadrature weights and nodes for polydisperse simulations
            if (nb > 1) then
                call s_simpson(weight, R0)
            else
                ! nb == 1 (nb < 1 is rejected by case_validator.py)
                R0 = 1._wp
                weight = 1._wp
            end if
            R0 = R0*bub_pp%R0ref
        end if

        ! Initialize bubble variables
        call s_initialize_bubble_vars()

    end subroutine s_initialize_bubbles_model

    !> Set bubble physical parameters and nondimensional numbers from the input configuration.
    impure subroutine s_initialize_bubble_vars()

        R0ref = bub_pp%R0ref; p0ref = bub_pp%p0ref
        rho0ref = bub_pp%rho0ref
        ss = bub_pp%ss; pv = bub_pp%pv; vd = bub_pp%vd
        mu_l = bub_pp%mu_l; mu_v = bub_pp%mu_v; mu_g = bub_pp%mu_g
        gam_v = bub_pp%gam_v; gam_g = bub_pp%gam_g
        if (.not. polytropic) then
            if (bubbles_euler) then
                M_v = bub_pp%M_v; M_g = bub_pp%M_g
                k_v = bub_pp%k_v; k_g = bub_pp%k_g
            end if
            R_v = bub_pp%R_v; R_g = bub_pp%R_g
            Tw = bub_pp%T0ref
        end if
        if (bubbles_lagrange) then
            cp_v = bub_pp%cp_v; cp_g = bub_pp%cp_g
            k_vl = bub_pp%k_v; k_gl = bub_pp%k_g
        end if

        ! Input quantities
        if (bubbles_euler .and. (.not. polytropic)) then
            if (thermal == 2) then
                gam_m = 1._wp
            else
                gam_m = gam_g
            end if
        end if

        ! Nondimensional numbers
        Eu = p0ref
        Ca = Eu - pv
        if (.not. f_is_default(bub_pp%ss)) Web = 1._wp/ss
        if (.not. f_is_default(bub_pp%mu_l)) Re_inv = mu_l
        if (.not. polytropic) Pe_c = 1._wp/vd

        if (bubbles_euler) then
            ! Initialize variables for non-polytropic (Preston) model
            if (.not. polytropic) then
                call s_initialize_nonpoly()
            end if
            ! Initialize pb based on surface tension for qbmm (polytropic)
            if (qbmm .and. polytropic) then
                pb0 = Eu
                if (.not. f_is_default(Web)) then
                    pb0 = pb0 + 2._wp/Web/R0
                end if
            end if
        end if

    end subroutine s_initialize_bubble_vars

    !> Initializes non-polydisperse bubble modeling
    impure subroutine s_initialize_nonpoly()

        integer                 :: ir
        real(wp), dimension(nb) :: chi_vw0, cp_m0, k_m0, rho_m0, x_vw, omegaN
        real(wp), parameter     :: k_poly = 1._wp  !< polytropic index used to compute isothermal natural frequency
        ! Chapman-Enskog transport coefficients for vapor-gas mixture, Ando JAS (2010)

        phi_vg = (1._wp + sqrt(mu_v/mu_g)*(M_g/M_v)**(0.25_wp))**2/(sqrt(8._wp)*sqrt(1._wp + M_v/M_g))
        phi_gv = (1._wp + sqrt(mu_g/mu_v)*(M_v/M_g)**(0.25_wp))**2/(sqrt(8._wp)*sqrt(1._wp + M_g/M_v))

        ! Initial internal bubble pressure (Euler number + Laplace pressure)
        pb0 = Eu + 2._wp/Web/R0

        ! Vapor mass fraction at bubble wall, Ando JAS (2010)
        chi_vw0 = 1._wp/(1._wp + R_v/R_g*(pb0/pv - 1._wp))

        ! Mixture specific heat from mass-weighted vapor/gas contributions
        cp_m0 = chi_vw0*R_v*gam_v/(gam_v - 1._wp) + (1._wp - chi_vw0)*R_g*gam_g/(gam_g - 1._wp)

        ! mole fraction of vapor (Eq. 2.23 in Ando 2010)
        x_vw = M_g*chi_vw0/(M_v + (M_g - M_v)*chi_vw0)

        ! thermal conductivity for gas/vapor mixture (Eq. 2.21 in Ando 2010)
        k_m0 = x_vw*k_v/(x_vw + (1._wp - x_vw)*phi_vg) + (1._wp - x_vw)*k_g/(x_vw*phi_gv + 1._wp - x_vw)
        k_g(:) = k_g(:)/k_m0(:)
        k_v(:) = k_v(:)/k_m0(:)

        ! mixture density (Eq. 2.20 in Ando 2010)
        rho_m0 = pv/(chi_vw0*R_v*Tw)

        ! mass of gas/vapor
        mass_g0(:) = (4._wp*pi/3._wp)*(pb0(:) - pv)/(R_g*Tw)*R0(:)**3
        mass_v0(:) = (4._wp*pi/3._wp)*pv/(R_v*Tw)*R0(:)**3

        ! Peclet numbers
        Pe_T(:) = rho_m0*cp_m0(:)/k_m0(:)

        ! Bubble natural frequency, Ando JAS (2010)
        omegaN(:) = sqrt(3._wp*k_poly*Ca + 2._wp*(3._wp*k_poly - 1._wp)/(Web*R0))/R0/sqrt(rho0ref)
        do ir = 1, nb
            call s_transcoeff(omegaN(ir)*R0(ir), Pe_T(ir)*R0(ir), Re_trans_T(ir), Im_trans_T(ir))
            call s_transcoeff(omegaN(ir)*R0(ir), Pe_c*R0(ir), Re_trans_c(ir), Im_trans_c(ir))
        end do
        Im_trans_T = 0._wp

    end subroutine s_initialize_nonpoly

    !> Computes the transfer coefficient for the non-polytropic bubble compression process
    elemental subroutine s_transcoeff(omega, peclet, Re_trans, Im_trans)

        real(wp), intent(in)  :: omega, peclet
        real(wp), intent(out) :: Re_trans, Im_trans
        complex(wp)           :: imag, trans, c1, c2, c3

        imag = (0._wp, 1._wp)

        c1 = imag*omega*peclet
        c2 = sqrt(c1)
        c3 = (exp(c2) - exp(-c2))/(exp(c2) + exp(-c2))  ! TANH(c2)
        trans = ((c2/c3 - 1._wp)**(-1) - 3._wp/c1)**(-1)  ! transfer function

        Re_trans = trans
        Im_trans = aimag(trans)

    end subroutine s_transcoeff

    !> Convert an integer to its trimmed string representation.
    elemental subroutine s_int_to_str(i, res)

        integer, intent(in)             :: i
        character(len=*), intent(inout) :: res

        write (res, '(I0)') i
        res = trim(res)

    end subroutine s_int_to_str

    !> Compute the Simpson weights for quadrature
    subroutine s_simpson(local_weight, local_R0)

        real(wp), dimension(:), intent(inout) :: local_weight
        real(wp), dimension(:), intent(inout) :: local_R0
        integer                               :: ir
        real(wp)                              :: R0mn, R0mx, dphi, tmp, sd
        real(wp), dimension(nb)               :: phi

        sd = poly_sigma
        R0mn = 0.8_wp*exp(-2.8_wp*sd)
        R0mx = 0.2_wp*exp(9.5_wp*sd) + 1._wp

        ! phi = ln( R0 ) & return R0
        do ir = 1, nb
            phi(ir) = log(R0mn) + (ir - 1._wp)*log(R0mx/R0mn)/(nb - 1._wp)
            local_R0(ir) = exp(phi(ir))
        end do

        #:if not MFC_CASE_OPTIMIZATION or nb > 1
            dphi = phi(2) - phi(1)
        #:endif

        ! weights for quadrature using Simpson's rule
        do ir = 2, nb - 1
            ! Gaussian
            tmp = exp(-0.5_wp*(phi(ir)/sd)**2)/sqrt(2._wp*pi)/sd
            if (mod(ir, 2) == 0) then
                local_weight(ir) = tmp*4._wp*dphi/3._wp
            else
                local_weight(ir) = tmp*2._wp*dphi/3._wp
            end if
        end do
        tmp = exp(-0.5_wp*(phi(1)/sd)**2)/sqrt(2._wp*pi)/sd
        local_weight(1) = tmp*dphi/3._wp
        tmp = exp(-0.5_wp*(phi(nb)/sd)**2)/sqrt(2._wp*pi)/sd
        local_weight(nb) = tmp*dphi/3._wp

    end subroutine s_simpson

    !> Compute the cross product of two vectors.
    pure function f_cross(a, b) result(c)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), dimension(3), intent(in) :: a, b
        real(wp), dimension(3)             :: c

        c(1) = a(2)*b(3) - a(3)*b(2)
        c(2) = a(3)*b(1) - a(1)*b(3)
        c(3) = a(1)*b(2) - a(2)*b(1)

    end function f_cross

    !> Generate a unit vector uniformly distributed on the sphere from two random parameters.
    function f_unit_vector(theta, eta) result(vec)

        $:GPU_ROUTINE(parallelism='[seq]')
        real(wp), intent(in)   :: theta, eta
        real(wp)               :: zeta, xi
        real(wp), dimension(3) :: vec

        xi = 2._wp*pi*theta
        zeta = acos(2._wp*eta - 1._wp)
        vec(1) = sin(zeta)*cos(xi)
        vec(2) = sin(zeta)*sin(xi)
        vec(3) = cos(zeta)

    end function f_unit_vector

    !> True when the first num_dims components of v are finite.
    function f_finite_vec(v) result(finite)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), dimension(3), intent(in) :: v
        logical                            :: finite
        integer                            :: dir

        finite = .true.
        do dir = 1, num_dims
            finite = finite .and. f_is_finite_gpu(v(dir))
        end do

    end function f_finite_vec

    !> Generate a pseudo-random number between 0 and 1 using a linear congruential generator.
    subroutine s_prng(var, seed)

        $:GPU_ROUTINE(parallelism='[seq]')
        integer, intent(inout) :: seed
        real(wp), intent(out)  :: var

        seed = mod(modmul(seed), modulus)
        var = seed/real(modulus, wp)

    end subroutine s_prng

    !> Compute a modular multiplication step for the linear congruential pseudo-random number generator.
    function modmul(a) result(val)

        $:GPU_ROUTINE(parallelism='[seq]')
        integer, intent(in) :: a
        integer             :: val
        real(wp)            :: x, y

        x = (multiplier/real(modulus, wp))*a + (increment/real(modulus, wp))
        y = nint((x - floor(x))*decimal_trim)/decimal_trim
        val = nint(y*modulus)

    end function modmul

    !> Uniform draw in [0, 1) (1 only via single-precision rounding) from a 32-bit SplitMix-style generator (Weyl sequence hashed by
    !! the MurmurHash3 finalizer). Exact integer arithmetic, so the stream is compiler-independent; period 2^32, and different seeds
    !! give unrelated streams.
    subroutine s_prng_splitmix32(var, state)

        $:GPU_ROUTINE(function_name='s_prng_splitmix32', parallelism='[seq]', cray_inline=True)

        real(wp), intent(out)                  :: var
        integer(kind=seed_kind), intent(inout) :: state  !< reduced mod 2^32 on each draw
        integer(kind=seed_kind)                :: z

        state = iand(state + 2654435769_seed_kind, 4294967295_seed_kind)
        z = f_mulmod32(ieor(state, ishft(state, -16)), 2246822507_seed_kind)
        z = f_mulmod32(ieor(z, ishft(z, -13)), 3266489909_seed_kind)
        z = ieor(z, ishft(z, -16))
        var = real(z, wp)/4294967296._wp

    end subroutine s_prng_splitmix32

    !> a*b mod 2^32 for a, b in [0, 2^32), split into 16-bit halves of b so no intermediate exceeds 2^49
    pure function f_mulmod32(a, b) result(c)

        $:GPU_ROUTINE(parallelism='[seq]')

        integer(kind=seed_kind), intent(in) :: a, b
        integer(kind=seed_kind)             :: c

        c = iand(a*iand(b, 65535_seed_kind) + iand(a*ishft(b, -16), 65535_seed_kind)*65536_seed_kind, 4294967295_seed_kind)

    end function f_mulmod32

    !> Compute the cross product c = a x b of two 3D vectors.
    subroutine s_cross_product(a, b, c)

        $:GPU_ROUTINE(parallelism='[seq]')
        real(wp), intent(in)  :: a(3), b(3)
        real(wp), intent(out) :: c(3)

        c(1) = a(2)*b(3) - a(3)*b(2)
        c(2) = a(3)*b(1) - a(1)*b(3)
        c(3) = a(1)*b(2) - a(2)*b(1)

    end subroutine s_cross_product

    !> Swap two real numbers.
    elemental subroutine s_swap(lhs, rhs)

        real(wp), intent(inout) :: lhs, rhs
        real(wp)                :: ltemp

        ltemp = lhs
        lhs = rhs
        rhs = ltemp

    end subroutine s_swap

    !> Sort the key-value pair by the key
    pure subroutine s_sort_int_key_value(keys, vals, n)

        integer, dimension(:), intent(inout) :: keys, vals
        integer, intent(in)                  :: n
        integer                              :: i, j, key, val

        do i = 2, n
            key = keys(i); val = vals(i)

            j = i
            do while (j > 1)
                if (keys(j - 1) <= key) exit
                j = j - 1
            end do

            keys(j + 1:i) = keys(j:i - 1)
            vals(j + 1:i) = vals(j:i - 1)
            keys(j) = key; vals(j) = val
        end do

    end subroutine s_sort_int_key_value

    !> Create a transformation matrix.
    function f_create_transform_matrix(param, center) result(out_matrix)

        type(ic_model_parameters), intent(in)          :: param
        real(wp), dimension(1:3), optional, intent(in) :: center
        real(wp), dimension(1:4,1:4)                   :: sc, rz, rx, ry, tr, t_back, t_to_origin, out_matrix

        sc = transpose(reshape([param%scale(1), 0._wp, 0._wp, 0._wp, 0._wp, param%scale(2), 0._wp, 0._wp, 0._wp, 0._wp, &
                       & param%scale(3), 0._wp, 0._wp, 0._wp, 0._wp, 1._wp], shape(sc)))

        rz = transpose(reshape([cos(param%rotate(3)), -sin(param%rotate(3)), 0._wp, 0._wp, sin(param%rotate(3)), &
                       & cos(param%rotate(3)), 0._wp, 0._wp, 0._wp, 0._wp, 1._wp, 0._wp, 0._wp, 0._wp, 0._wp, 1._wp], shape(rz)))

        rx = transpose(reshape([1._wp, 0._wp, 0._wp, 0._wp, 0._wp, cos(param%rotate(1)), -sin(param%rotate(1)), 0._wp, 0._wp, &
                       & sin(param%rotate(1)), cos(param%rotate(1)), 0._wp, 0._wp, 0._wp, 0._wp, 1._wp], shape(rx)))

        ry = transpose(reshape([cos(param%rotate(2)), 0._wp, sin(param%rotate(2)), 0._wp, 0._wp, 1._wp, 0._wp, 0._wp, &
                       & -sin(param%rotate(2)), 0._wp, cos(param%rotate(2)), 0._wp, 0._wp, 0._wp, 0._wp, 1._wp], shape(ry)))

        tr = transpose(reshape([1._wp, 0._wp, 0._wp, param%translate(1), 0._wp, 1._wp, 0._wp, param%translate(2), 0._wp, 0._wp, &
                       & 1._wp, param%translate(3), 0._wp, 0._wp, 0._wp, 1._wp], shape(tr)))

        if (present(center)) then
            ! Translation matrix to move center to the origin
            t_to_origin = transpose(reshape([1._wp, 0._wp, 0._wp, -center(1), 0._wp, 1._wp, 0._wp, -center(2), 0._wp, 0._wp, &
                                    & 1._wp, -center(3), 0._wp, 0._wp, 0._wp, 1._wp], shape(tr)))

            ! Translation matrix to move center back to original position
            t_back = transpose(reshape([1._wp, 0._wp, 0._wp, center(1), 0._wp, 1._wp, 0._wp, center(2), 0._wp, 0._wp, 1._wp, &
                               & center(3), 0._wp, 0._wp, 0._wp, 1._wp], shape(tr)))

            out_matrix = matmul(tr, matmul(t_back, matmul(ry, matmul(rx, matmul(rz, matmul(sc, t_to_origin))))))
        else
            out_matrix = matmul(ry, matmul(rx, rz))
        end if

    end function f_create_transform_matrix

    !> Transform a vector by a matrix.
    subroutine s_transform_vec(vec, matrix)

        real(wp), dimension(1:3), intent(inout)  :: vec
        real(wp), dimension(1:4,1:4), intent(in) :: matrix
        real(wp), dimension(1:4)                 :: tmp

        tmp = matmul(matrix, [vec(1), vec(2), vec(3), 1._wp])
        vec = tmp(1:3)

    end subroutine s_transform_vec

    !> Transform a triangle by a matrix, one vertex at a time.
    subroutine s_transform_triangle(triangle, matrix, matrix_n)

        type(t_triangle), intent(inout)          :: triangle
        real(wp), dimension(1:4,1:4), intent(in) :: matrix, matrix_n
        integer                                  :: i

        do i = 1, 3
            call s_transform_vec(triangle%v(i,:), matrix)
        end do

        call s_transform_vec(triangle%n(1:3), matrix_n)

    end subroutine s_transform_triangle

    !> Transform a model by a matrix, one triangle at a time.
    subroutine s_transform_model(model, matrix, matrix_n)

        type(t_model), intent(inout)             :: model
        real(wp), dimension(1:4,1:4), intent(in) :: matrix, matrix_n
        integer                                  :: i

        do i = 1, size(model%trs)
            call s_transform_triangle(model%trs(i), matrix, matrix_n)
        end do

    end subroutine s_transform_model

    !> Create a bounding box for a model.
    function f_create_bbox(model) result(bbox)

        type(t_model), intent(in) :: model
        type(t_bbox)              :: bbox
        integer                   :: i, j

        if (size(model%trs) == 0) then
            bbox%min = 0._wp
            bbox%max = 0._wp
            return
        end if

        bbox%min = model%trs(1)%v(1,:)
        bbox%max = model%trs(1)%v(1,:)

        do i = 1, size(model%trs)
            do j = 1, 3
                bbox%min = min(bbox%min, model%trs(i)%v(j,:))
                bbox%max = max(bbox%max, model%trs(i)%v(j,:))
            end do
        end do

    end function f_create_bbox

    !> Perform XOR on lhs and rhs.
    elemental function f_xor(lhs, rhs) result(res)

        logical, intent(in) :: lhs, rhs
        logical             :: res

        res = (lhs .and. .not. rhs) .or. (.not. lhs .and. rhs)

    end function f_xor

    !> Convert a logical to 1 or 0.
    elemental function f_logical_to_int(predicate) result(int)

        logical, intent(in) :: predicate
        integer             :: int

        if (predicate) then
            int = 1
        else
            int = 0
        end if

    end function f_logical_to_int

    !> Real spherical harmonic Y_lm(theta, phi). theta = polar angle from +z (acos(z/r)), phi = atan2(y,x). Uses associated Legendre
    !! P_l^|m|(cos theta). Standard normalisation.
    function real_ylm(theta, phi, l, m) result(Y)

        integer, intent(in)  :: l, m
        real(wp), intent(in) :: theta, phi
        real(wp)             :: Y, x, prefac
        integer              :: m_abs

        m_abs = abs(m)
        if (m_abs > l) then
            Y = 0._wp
            return
        end if
        x = cos(theta)
        prefac = sqrt((2*l + 1)*real(factorial(l - m_abs), wp)/real(factorial(l + m_abs), wp)/(4._wp*pi))
        if (m == 0) then
            Y = prefac*associated_legendre(x, l, 0)
        else if (m > 0) then
            Y = prefac*sqrt(2._wp)*associated_legendre(x, l, m_abs)*cos(m*phi)
        else
            Y = prefac*sqrt(2._wp)*associated_legendre(x, l, m_abs)*sin(m_abs*phi)
        end if

    end function real_ylm

    !> Associated Legendre polynomial P_l^m(x) (Ferrers function, Condon-Shortley phase). Valid for integer l >= 0, 0 <= m <= l, and
    !! x in [-1,1]. Returns 0 for |m| > l or l < 0. Formulas: DLMF 14.10.3 (recurrence in degree), Wikipedia "Associated Legendre
    !! polynomials" (P_l^l and P_l^{l-1} identities). Recurrence: (l-m)P_l^m = (2l-1)x P_{l-1}^m - (l+m-1)P_{l-2}^m.
    !! @param x argument (typically cos(theta)), should be in [-1,1]
    !! @param l degree (>= 0)
    !! @param m_order order (0 <= m_order <= l)
    recursive function associated_legendre(x, l, m_order) result(result_P)

        integer, intent(in)  :: l, m_order
        real(wp), intent(in) :: x
        real(wp)             :: result_P
        real(wp)             :: one_minus_x2

        ! Out-of-domain: P_l^m = 0 for |m| > l or l < 0 (standard convention)

        if (l < 0 .or. m_order < 0 .or. m_order > l) then
            result_P = 0._wp
            return
        end if

        if (m_order <= 0 .and. l <= 0) then
            result_P = 1._wp
        else if (l == 1 .and. m_order <= 0) then
            result_P = x
        else if (l == 1 .and. m_order == 1) then
            one_minus_x2 = max(0._wp, 1._wp - x**2)
            result_P = -sqrt(one_minus_x2)
        else if (m_order == l) then
            ! P_l^l(x) = (-1)^l (2l-1)!! (1-x^2)^(l/2). Use real exponent for odd l
            one_minus_x2 = max(0._wp, 1._wp - x**2)
            result_P = (-1)**l*real(double_factorial(2*l - 1), wp)*one_minus_x2**(0.5_wp*real(l, wp))
        else if (m_order == l - 1) then
            result_P = x*(2*l - 1)*associated_legendre(x, l - 1, l - 1)
        else
            result_P = ((2*l - 1)*x*associated_legendre(x, l - 1, m_order) - (l + m_order - 1)*associated_legendre(x, l - 2, &
                        & m_order))/(l - m_order)
        end if

    end function associated_legendre

    !> Calculate the double factorial of an integer
    elemental function double_factorial(n_in) result(R_result)

        integer, intent(in)      :: n_in
        integer, parameter       :: int64_kind = selected_int_kind(18)  !< kind holding >= 18 decimal digits (64-bit integer)
        integer(kind=int64_kind) :: R_result
        integer                  :: i

        R_result = product((/(i, i=n_in, 1, -2)/))

    end function double_factorial

    !> Calculate the factorial of an integer
    elemental function factorial(n_in) result(R_result)

        integer, intent(in)      :: n_in
        integer, parameter       :: int64_kind = selected_int_kind(18)  !< kind holding >= 18 decimal digits (64-bit integer)
        integer(kind=int64_kind) :: R_result
        integer                  :: i

        R_result = product((/(i, i=n_in, 1, -1)/))

    end function factorial

    !> Calculate a smooth cut-on function that is zero for x values smaller than zero and goes to one, for generating smooth initial
    !! conditions
    function f_cut_on(x, eps) result(fx)

        real(wp), intent(in) :: x, eps
        real(wp)             :: fx

        fx = 1 - f_gx(x/eps)/(f_gx(x/eps) + f_gx(1 - x/eps))

    end function f_cut_on

    !> Calculate a smooth cut-off function that is one for x values smaller than zero and goes to zero, for generating smooth
    !! initial conditions
    function f_cut_off(x, eps) result(fx)

        real(wp), intent(in) :: x, eps
        real(wp)             :: fx

        fx = f_gx(x/eps)/(f_gx(x/eps) + f_gx(1 - x/eps))

    end function f_cut_off

    !> Helper function for f_cut_on and f_cut_off
    function f_gx(x) result(gx)

        real(wp), intent(in) :: x
        real(wp)             :: gx

        if (x > 0) then
            gx = exp(-1._wp/x)
        else
            gx = 0._wp
        end if

    end function f_gx

    !> Downsample conservative variable fields by a factor of 3 in each direction using volume averaging.
    subroutine s_downsample_data(q_cons_vf, q_cons_temp, m_ds, n_ds, p_ds, m_glb_ds, n_glb_ds, p_glb_ds)

        type(scalar_field), dimension(sys_size), intent(inout) :: q_cons_vf, q_cons_temp

        ! Down sampling variables
        integer                :: i, j, k, l
        integer                :: ix, iy, iz, x_id, y_id, z_id
        integer, intent(inout) :: m_ds, n_ds, p_ds, m_glb_ds, n_glb_ds, p_glb_ds

        m_ds = int((m + 1)/down_sample_factor) - 1
        n_ds = int((n + 1)/down_sample_factor) - 1
        p_ds = int((p + 1)/down_sample_factor) - 1

        m_glb_ds = int((m_glb + 1)/down_sample_factor) - 1
        n_glb_ds = int((n_glb + 1)/down_sample_factor) - 1
        p_glb_ds = int((p_glb + 1)/down_sample_factor) - 1

        do l = -1, p_ds + 1
            do k = -1, n_ds + 1
                do j = -1, m_ds + 1
                    x_id = 3*j + 1
                    y_id = 3*k + 1
                    z_id = 3*l + 1
                    do i = 1, sys_size
                        q_cons_temp(i)%sf(j, k, l) = 0

                        do iz = -1, 1
                            do iy = -1, 1
                                do ix = -1, 1
                                    q_cons_temp(i)%sf(j, k, l) = q_cons_temp(i)%sf(j, k, &
                                                & l) + (1._wp/27._wp)*q_cons_vf(i)%sf(x_id + ix, y_id + iy, z_id + iz)
                                end do
                            end do
                        end do
                    end do
                end do
            end do
        end do

    end subroutine s_downsample_data

    !> Upsample conservative variable fields from a coarsened grid back to the original resolution using interpolation.
    subroutine s_upsample_data(q_cons_vf, q_cons_temp)

        type(scalar_field), intent(inout), dimension(sys_size) :: q_cons_vf, q_cons_temp
        integer                                                :: i, j, k, l
        integer                                                :: ix, iy, iz
        integer                                                :: x_id, y_id, z_id
        real(wp), dimension(4)                                 :: temp

        do l = 0, p
            do k = 0, n
                do j = 0, m
                    do i = 1, sys_size
                        ix = int(j/3._wp)
                        iy = int(k/3._wp)
                        iz = int(l/3._wp)

                        x_id = j - int(3*ix) - 1
                        y_id = k - int(3*iy) - 1
                        z_id = l - int(3*iz) - 1

                        temp(1) = (2._wp/3._wp)*q_cons_temp(i)%sf(ix, iy, iz) + (1._wp/3._wp)*q_cons_temp(i)%sf(ix + x_id, iy, iz)
                        temp(2) = (2._wp/3._wp)*q_cons_temp(i)%sf(ix, iy + y_id, iz) + (1._wp/3._wp)*q_cons_temp(i)%sf(ix + x_id, &
                             & iy + y_id, iz)
                        temp(3) = (2._wp/3._wp)*temp(1) + (1._wp/3._wp)*temp(2)

                        temp(1) = (2._wp/3._wp)*q_cons_temp(i)%sf(ix, iy, iz + z_id) + (1._wp/3._wp)*q_cons_temp(i)%sf(ix + x_id, &
                             & iy, iz + z_id)
                        temp(2) = (2._wp/3._wp)*q_cons_temp(i)%sf(ix, iy + y_id, &
                             & iz + z_id) + (1._wp/3._wp)*q_cons_temp(i)%sf(ix + x_id, iy + y_id, iz + z_id)
                        temp(4) = (2._wp/3._wp)*temp(1) + (1._wp/3._wp)*temp(2)

                        q_cons_vf(i)%sf(j, k, l) = (2._wp/3._wp)*temp(3) + (1._wp/3._wp)*temp(4)
                    end do
                end do
            end do
        end do

    end subroutine s_upsample_data

    !> @brief True if `location` falls within this rank's own subdomain (a strict partition - each location is owned by exactly one
    !! rank, unlike an overlapping multi-rank ghost-stencil neighborhood). Used by both pre_process (to decide which
    !! generated/namelist IBs a rank writes to its own restart_data/ib_state_0.dat chunk) and simulation (to decide which IBs a rank
    !! owns for its own periodic IB-state writes) so the two stay consistent. glb_bounds_in is the global domain extent, used only
    !! to project a location that falls just outside the domain (floating-point edge case) onto the domain so some rank still claims
    !! it.
    function f_local_rank_owns_location(location, glb_bounds_in) result(owns_location)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), dimension(3), intent(in)          :: location
        type(bounds_info), dimension(3), intent(in) :: glb_bounds_in
        logical                                     :: owns_location
        real(wp), dimension(3)                      :: projected_location

        owns_location = .true.

#ifdef MFC_MPI
        if (num_procs > 1) then
            projected_location(:) = location(:)
            ! 3D cylindrical: a body is placed in Cartesian space, the ranks own (x, r, theta) ranges
            if (cyl_coord .and. p > 0) projected_location = f_cart_to_cyl(location)

            ! catch the edge case where the location lies just outside the computational domain
            #:for X, ID, DIM in [('x', 1, 'm'), ('y', 2, 'n'), ('z', 3, 'p')]
                if (num_dims >= ${ID}$) then
                    if (ib_bc_${X}$%beg /= BC_PERIODIC) then
                        ! if it is outside the domain in one direction, project it somewhere inside so at least one rank owns it
                        if (projected_location(${ID}$) < glb_bounds_in(${ID}$)%beg) then
                            projected_location(${ID}$) = glb_bounds_in(${ID}$)%beg
                        else if (glb_bounds_in(${ID}$)%end < projected_location(${ID}$)) then
                            projected_location(${ID}$) = glb_bounds_in(${ID}$)%end - 1.0e-10_wp
                        end if
                    else
                        ! a periodic image (e.g. the contact point of a pair across the edge) is owned where it wraps to
                        projected_location(${ID}$) = glb_bounds_in(${ID}$)%beg + modulo(projected_location(${ID}$) &
                                           & - glb_bounds_in(${ID}$)%beg, glb_bounds_in(${ID}$)%end - glb_bounds_in(${ID}$)%beg)
                    end if
                    owns_location = owns_location .and. ${X}$_cb(-1) <= projected_location(${ID}$) &
                        & .and. projected_location(${ID}$) < ${X}$_cb(${DIM}$)
                end if
            #:endfor
        end if
#endif

    end function f_local_rank_owns_location

    !> Total requested particle count over the clouds of one particle_type.
    pure function f_num_cloud_particles(particle_type) result(num_particles)

        integer, intent(in) :: particle_type
        integer             :: num_particles

        num_particles = sum(particle_cloud(1:num_particle_clouds)%num_particles, &
                            & mask=particle_cloud(1:num_particle_clouds)%particle_type == particle_type)

    end function f_num_cloud_particles

    !> Cloud holding the particle_index-th particle of particle_type, in generation order; 0 past the last
    pure function f_particle_cloud_index(particle_index, particle_type) result(cloud_idx)

        integer, intent(in) :: particle_index, particle_type
        integer             :: cloud_idx, index_in_cloud

        index_in_cloud = particle_index
        do cloud_idx = 1, num_particle_clouds
            if (particle_cloud(cloud_idx)%particle_type /= particle_type) cycle
            if (index_in_cloud <= particle_cloud(cloud_idx)%num_particles) return
            index_in_cloud = index_in_cloud - particle_cloud(cloud_idx)%num_particles
        end do
        cloud_idx = 0

    end function f_particle_cloud_index

    !> Density of the EL cloud that generated EL input-file row input_row, or default_density if no cloud sets one
    pure function f_cloud_particle_density(input_row, default_density) result(density)

        integer, intent(in)  :: input_row
        real(wp), intent(in) :: default_density
        real(wp)             :: density
        integer              :: cloud_idx, el_particle_type

        density = default_density
        el_particle_type = merge(PARTICLE_TYPE_EL_BUBBLE, PARTICLE_TYPE_EL_PARTICLE, bubbles_lagrange)
        cloud_idx = f_particle_cloud_index(input_row, el_particle_type)
        if (cloud_idx == 0) return
        if (.not. f_is_default(particle_cloud(cloud_idx)%density)) density = particle_cloud(cloud_idx)%density

    end function f_cloud_particle_density

    !> Locate the cell holding pos by bisection on the cell boundaries, and its computational coordinates scoord (cell index plus
    !! the fraction of the cell width). Positions beyond the buffer region clamp to its edge cell.
    subroutine s_locate_cell(pos, cell, scoord)

        $:GPU_ROUTINE(function_name='s_locate_cell',parallelism='[seq]', cray_inline=True)

        real(wp), dimension(3), intent(in)  :: pos
        real(wp), dimension(3), intent(out) :: scoord
        integer, dimension(3), intent(out)  :: cell
        integer                             :: lo, hi, mid

        cell(3) = 0
        scoord(3) = 0._wp
        #:for D, CB, N in [(1, 'x_cb', 'm'), (2, 'y_cb', 'n'), (3, 'z_cb', 'p')]
            if (${D}$ < 3 .or. num_dims == 3) then
                ! Smallest cell in the buffered range whose right boundary exceeds pos
                lo = -buff_size; hi = ${N}$ + buff_size
                do while (lo < hi)
                    mid = lo + (hi - lo)/2
                    if (pos(${D}$) >= ${CB}$(mid)) then
                        lo = mid + 1
                    else
                        hi = mid
                    end if
                end do
                cell(${D}$) = lo
                ! Cell 0 starts at the domain boundary, so the center of cell i is at scoord = i + 1/2
                scoord(${D}$) = cell(${D}$) + (pos(${D}$) - ${CB}$(cell(${D}$) - 1))/(${CB}$(cell(${D}$)) - ${CB}$(cell(${D}$) - 1))
            end if
        #:endfor

    end subroutine s_locate_cell

    !> One IB's restart_data/ib_state record; see ib_state_nfields for the layout.
    pure subroutine s_pack_ib_state(ib_patch, time, buf, mass_bank)

        type(ib_patch_parameters), intent(in)              :: ib_patch
        real(wp), intent(in)                               :: time
        real(wp), dimension(ib_state_nfields), intent(out) :: buf
        real(wp), optional, intent(in)                     :: mass_bank  !< ib_mass_relax bank; 0 when absent

        buf(1) = time
        buf(2:4) = ib_patch%force(1:3)
        buf(5:7) = ib_patch%torque(1:3)
        buf(8:10) = ib_patch%vel(1:3)
        buf(11:13) = ib_patch%angular_vel(1:3)
        buf(14:16) = ib_patch%angles(1:3)
        buf(17) = ib_patch%x_centroid
        buf(18) = ib_patch%y_centroid
        buf(19) = ib_patch%z_centroid
        buf(20) = ib_patch%radius
        buf(21) = ib_patch%Twall
        buf(22) = 0._wp
        if (present(mass_bank)) buf(22) = mass_bank

    end subroutine s_pack_ib_state

end module m_helper
