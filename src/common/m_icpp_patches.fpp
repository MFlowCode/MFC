!>
!! @file
!! @brief Contains module m_icpp_patches

#:include 'case.fpp'
#:include 'ExtrusionHardcodedIC.fpp'
#:include '1dHardcodedIC.fpp'
#:include '2dHardcodedIC.fpp'
#:include '3dHardcodedIC.fpp'
#:include 'macros.fpp'

!> @brief Constructs initial condition patch geometries (lines, circles, rectangles, spheres, etc.) on the grid
module m_icpp_patches

    use m_patch_geometries
    use m_model  ! Subroutine(s) related to STL files
    use m_derived_types  ! Definitions of the derived types
    use m_global_parameters
    use m_constants, only: max_2d_fourier_modes, max_sph_harm_degree, small_radius, BC_PERIODIC
    use m_helper_basic
    use m_helper
    use m_mpi_common
    use m_assign_variables
    use m_variables_conversion

    implicit none

    private; public :: s_apply_icpp_patches, s_apply_ib_thermal_layers

    real(wp)          :: x_centroid, y_centroid, z_centroid
    real(wp)          :: length_x, length_y, length_z
    integer           :: smooth_patch_id
    real(wp)          :: smooth_coeff                        !< Smoothing coefficient (mirrors ic_patch_parameters%smooth_coeff)
    real(wp)          :: eta                                 !< Pseudo volume fraction for patch boundary smoothing
    real(wp)          :: cart_y, cart_z
    type(bounds_info) :: x_boundary, y_boundary, z_boundary  !< Patch boundary locations in x, y, z
    character(len=5)  :: istr                                !< used by the @:Hardcoded*D() macro expansions

contains

    !> Dispatch each initial condition patch to its geometry-specific initialization routine.
    impure subroutine s_apply_icpp_patches(patch_id_fp, q_prim_vf, g)

        type(ic_grid), intent(in)                                      :: g
        type(scalar_field), dimension(1:sys_size), intent(inout)       :: q_prim_vf
        integer(pid_kind), dimension(0:g%m,0:g%n,0:g%p), intent(inout) :: patch_id_fp
        integer                                                        :: i

        if (.not. g%hardcoded .and. any(patch_icpp(1:num_patches)%hcid /= dflt_int)) then
            call s_mpi_abort('Hard-coded initial conditions (hcid) are only supported on the pre_process grid.')
        end if

        ! Load STL/OBJ models once into the shared flat arrays if any patch is an STL/OBJ model (geometry 21)

        do i = 1, num_patches
            if (patch_icpp(i)%geometry == icpp_model) then
                call s_instantiate_STL_models()
                exit
            end if
        end do
        do i = 1, num_patches
            if (patch_icpp(i)%geometry == icpp_airfoil) then
                call s_build_airfoil_grid(patch_icpp(i)%airfoil_id, min(g%dx_min, g%dy_min))
            end if
        end do
        !  3D Patch Geometries

        if (g%p > 0) then
            do i = 1, num_patches
                if (proc_rank == 0) then
                    print *, 'Processing patch', i
                end if

                !> ICPP Patches
                !> @{
                ! Spherical patch
                if (patch_icpp(i)%geometry == icpp_sphere) then
                    call s_icpp_sphere(i, patch_id_fp, q_prim_vf, g)
                    ! Cuboidal patch
                else if (patch_icpp(i)%geometry == icpp_cuboid) then
                    call s_icpp_cuboid(i, patch_id_fp, q_prim_vf, g)
                    ! Cylindrical patch
                else if (patch_icpp(i)%geometry == icpp_cylinder) then
                    call s_icpp_cylinder(i, patch_id_fp, q_prim_vf, g)
                    ! Swept plane patch
                else if (patch_icpp(i)%geometry == icpp_sweep_plane) then
                    call s_icpp_sweep_plane(i, patch_id_fp, q_prim_vf, g)
                    ! Ellipsoidal patch
                else if (patch_icpp(i)%geometry == icpp_ellipsoid) then
                    call s_icpp_ellipsoid(i, patch_id_fp, q_prim_vf, g)
                    ! 3D spherical harmonic patch
                else if (patch_icpp(i)%geometry == icpp_spherical_harmonic) then
                    call s_icpp_3d_spherical_harmonic(i, patch_id_fp, q_prim_vf, g)
                    ! 3D Modified circular patch
                else if (patch_icpp(i)%geometry == icpp_3d_varcircle) then
                    call s_icpp_3dvarcircle(i, patch_id_fp, q_prim_vf, g)
                    ! 3D STL patch
                else if (patch_icpp(i)%geometry == icpp_model) then
                    call s_icpp_model(i, patch_id_fp, q_prim_vf, g)
                else if (patch_icpp(i)%geometry == icpp_airfoil) then
                    call s_icpp_airfoil(i, patch_id_fp, q_prim_vf, g)
                end if
            end do
            !> @}

            ! 2D Patch Geometries
        else if (g%n > 0) then
            do i = 1, num_patches
                if (proc_rank == 0) then
                    print *, 'Processing patch', i
                end if

                !> ICPP Patches
                !> @{
                ! Circular patch
                if (patch_icpp(i)%geometry == icpp_circle) then
                    call s_icpp_circle(i, patch_id_fp, q_prim_vf, g)
                    ! Rectangular patch
                else if (patch_icpp(i)%geometry == icpp_rectangle) then
                    call s_icpp_rectangle(i, patch_id_fp, q_prim_vf, g)
                    ! Swept line patch
                else if (patch_icpp(i)%geometry == icpp_sweep_line) then
                    call s_icpp_sweep_line(i, patch_id_fp, q_prim_vf, g)
                    ! Elliptical patch
                else if (patch_icpp(i)%geometry == icpp_ellipse) then
                    call s_icpp_ellipse(i, patch_id_fp, q_prim_vf, g)
                    ! Unimplemented patch (formerly isentropic vortex)
                else if (patch_icpp(i)%geometry == icpp_isentropic_vortex) then
                    call s_mpi_abort('This used to be the isentropic vortex patch, ' &
                                     & // 'which no longer exists. See Examples. Exiting.')
                    ! 2D modal (Fourier) patch
                else if (patch_icpp(i)%geometry == icpp_2d_modal) then
                    call s_icpp_2d_modal(i, patch_id_fp, q_prim_vf, g)
                    ! Spiral patch
                else if (patch_icpp(i)%geometry == icpp_spiral) then
                    call s_icpp_spiral(i, patch_id_fp, q_prim_vf, g)
                    ! Modified circular patch
                else if (patch_icpp(i)%geometry == icpp_varcircle) then
                    call s_icpp_varcircle(i, patch_id_fp, q_prim_vf, g)
                    ! TaylorGreen vortex patch
                else if (patch_icpp(i)%geometry == icpp_taylor_green) then
                    call s_icpp_2D_TaylorGreen_vortex(i, patch_id_fp, q_prim_vf, g)
                    ! STL patch
                else if (patch_icpp(i)%geometry == icpp_model) then
                    call s_icpp_model(i, patch_id_fp, q_prim_vf, g)
                else if (patch_icpp(i)%geometry == icpp_airfoil) then
                    call s_icpp_airfoil(i, patch_id_fp, q_prim_vf, g)
                end if
                !> @}
            end do

            ! 1D Patch Geometries
        else
            do i = 1, num_patches
                if (proc_rank == 0) then
                    print *, 'Processing patch', i
                end if

                ! Line segment patch
                if (patch_icpp(i)%geometry == icpp_line_segment) then
                    call s_icpp_line_segment(i, patch_id_fp, q_prim_vf, g)
                    ! 1d analytical
                else if (patch_icpp(i)%geometry == icpp_bubble_pulse) then
                    call s_icpp_1d_bubble_pulse(i, patch_id_fp, q_prim_vf, g)
                end if
            end do
        end if

    end subroutine s_apply_icpp_patches

    !> Start the gas around each circle/sphere IB with a positive thermal layer in the conduction solution for a wall impulsively brought
    !! to Twall a time t0 ago, T = T_inf + (Twall - T_inf)*(R/r)^((d-1)/2)*erfc((r - R)/delta), delta = 2*sqrt(alpha*t0). Exact for
    !! a sphere and the leading-order term for a cylinder (Carslaw & Jaeger). Pressure and composition are kept, so density scales
    !! as T_inf/T. Where layers overlap, the IB with the largest temperature change sets the cell. On the cells of frame g; span is
    !! the domain's extent per direction (periodic images).
    impure subroutine s_apply_ib_thermal_layers(q_prim_vf, q_T_sf, g, span)

        type(scalar_field), dimension(sys_size), intent(inout) :: q_prim_vf
        type(scalar_field), intent(inout)                      :: q_T_sf
        type(ic_grid), intent(in)                              :: g
        real(wp), intent(in)                                   :: span(3)
        ! erfc(6) ~ 2e-17: beyond 6 delta a layer changes nothing
        real(wp), parameter :: reach = 6._wp
        real(wp)            :: x(3), c(3), r, R_ib, dT, dT_i, T_inf
        logical             :: periodic(3)
        integer             :: i, j, k, l, d

        periodic = [bc_x%beg == BC_PERIODIC, bc_y%beg == BC_PERIODIC, bc_z%beg == BC_PERIODIC]

        do l = 0, g%p
            do k = 0, g%n
                do j = 0, g%m
                    x = 0._wp
                    x(1) = g%x_cc(j)
                    if (g%n > 0) x(2) = g%y_cc(k)
                    if (g%p > 0) x(3) = g%z_cc(l)
                    T_inf = q_T_sf%sf(j, k, l)
                    dT = 0._wp
                    do i = 1, num_ibs
                        if (.not. patch_ib(i)%thermal_layer > 0._wp) cycle
                        c = [patch_ib(i)%x_centroid, patch_ib(i)%y_centroid, patch_ib(i)%z_centroid]
                        do d = 1, num_dims
                            c(d) = x(d) - c(d)
                            if (periodic(d)) c(d) = c(d) - span(d)*nint(c(d)/span(d))
                        end do
                        r = norm2(c(1:num_dims))
                        R_ib = patch_ib(i)%radius
                        if (r - R_ib > reach*patch_ib(i)%thermal_layer) cycle
                        dT_i = (patch_ib(i)%Twall - T_inf)*(R_ib/max(r, R_ib))**(0.5_wp*real(num_dims - 1, &
                                & wp))*erfc(max(r - R_ib, 0._wp)/patch_ib(i)%thermal_layer)
                        if (abs(dT_i) > abs(dT)) dT = dT_i
                    end do
                    if (dT /= 0._wp) then
                        q_prim_vf(eqn_idx%cont%beg)%sf(j, k, l) = q_prim_vf(eqn_idx%cont%beg)%sf(j, k, l)*T_inf/(T_inf + dT)
                        q_T_sf%sf(j, k, l) = T_inf + dT
                    end if
                end do
            end do
        end do

    end subroutine s_apply_ib_thermal_layers

    !> The line segment patch is a 1D geometry that may be used, for example, in creating a Riemann problem. The geometry of the
    !! patch is well-defined when its centroid and length in the x-coordinate direction are provided. Note that the line segment
    !! patch DOES NOT allow for the smearing of its boundaries.
    subroutine s_icpp_line_segment(patch_id, patch_id_fp, q_prim_vf, g)

        integer, intent(in)                                            :: patch_id
        type(ic_grid), intent(in)                                      :: g
        integer(pid_kind), dimension(0:g%m,0:g%n,0:g%p), intent(inout) :: patch_id_fp
        type(scalar_field), dimension(1:sys_size), intent(inout)       :: q_prim_vf

        ! Generic loop iterators
        integer :: i, j, k

        ! Placeholders for the cell boundary values

        @:HardcodedDimensionsExtrusion()
        @:Hardcoded1DVariables()

        j = 0
        k = 0

        ! Transferring the line segment's centroid and length information
        x_centroid = patch_icpp(patch_id)%x_centroid
        length_x = patch_icpp(patch_id)%length_x

        ! Computing the beginning and end x-coordinates of the line segment based on its centroid and length
        x_boundary%beg = x_centroid - 0.5_wp*length_x
        x_boundary%end = x_centroid + 0.5_wp*length_x

        ! Set eta=1 (no smoothing for this patch type)
        eta = 1._wp

        ! Assign patch vars if cell is covered and patch has write permission
        do i = 0, g%m
            if (x_boundary%beg <= g%x_cc(i) .and. x_boundary%end >= g%x_cc(i) &
                & .and. patch_icpp(patch_id)%alter_patch(patch_id_fp(i, 0, 0))) then
                call s_assign_patch_primitive_variables(patch_id, i, 0, 0, eta, q_prim_vf, patch_id_fp)

                @:analytical()

                ! check if this should load a hardcoded patch
                if (patch_icpp(patch_id)%hcid /= dflt_int) then
                    @:Hardcoded1D()
                end if

                ! Updating the patch identities bookkeeping variable
                if (1._wp - eta < sgm_eps) patch_id_fp(i, 0, 0) = patch_id
            end if
        end do
        @:HardcodedDeallocation()

    end subroutine s_icpp_line_segment

    !> The spiral patch is a 2D geometry that may be used, The geometry of the patch is well-defined when its centroid and radius
    !! are provided. Note that the circular patch DOES allow for the smoothing of its boundary.
    impure subroutine s_icpp_spiral(patch_id, patch_id_fp, q_prim_vf, g)

        integer, intent(in)                                            :: patch_id
        type(ic_grid), intent(in)                                      :: g
        integer(pid_kind), dimension(0:g%m,0:g%n,0:g%p), intent(inout) :: patch_id_fp
        type(scalar_field), dimension(1:sys_size), intent(inout)       :: q_prim_vf
        integer                                                        :: i, j, k  !< Generic loop iterators
        real(wp)                                                       :: th, thickness, nturns, mya
        real(wp)                                                       :: spiral_x_min, spiral_x_max, spiral_y_min, spiral_y_max
        integer, allocatable, dimension(:,:)                           :: logic_grid

        @:HardcodedDimensionsExtrusion()
        @:Hardcoded2DVariables()

        ! Transferring the circular patch's radius, centroid, smearing patch identity and smearing coefficient information
        x_centroid = patch_icpp(patch_id)%x_centroid
        y_centroid = patch_icpp(patch_id)%y_centroid
        mya = patch_icpp(patch_id)%radius
        thickness = patch_icpp(patch_id)%length_x
        nturns = patch_icpp(patch_id)%length_y

        allocate (logic_grid(0:g%m,0:g%n))
        logic_grid = 0
        do k = 0, int(g%m*91*nturns)
            th = k/real(int(g%m*91._wp*nturns))*nturns*2._wp*pi

            spiral_x_min = minval((/f_r(th, 0.0_wp, mya)*cos(th), f_r(th, thickness, mya)*cos(th)/))
            spiral_y_min = minval((/f_r(th, 0.0_wp, mya)*sin(th), f_r(th, thickness, mya)*sin(th)/))

            spiral_x_max = maxval((/f_r(th, 0.0_wp, mya)*cos(th), f_r(th, thickness, mya)*cos(th)/))
            spiral_y_max = maxval((/f_r(th, 0.0_wp, mya)*sin(th), f_r(th, thickness, mya)*sin(th)/))

            do j = 0, g%n; do i = 0, g%m
                if ((g%x_cc(i) > spiral_x_min) .and. (g%x_cc(i) < spiral_x_max) .and. (g%y_cc(j) > spiral_y_min) .and. (g%y_cc(j) &
                    & < spiral_y_max)) then
                    logic_grid(i, j) = 1
                end if
            end do; end do
        end do

        do j = 0, g%n
            do i = 0, g%m
                if (logic_grid(i, j) == 1) then
                    call s_assign_patch_primitive_variables(patch_id, i, j, 0, eta, q_prim_vf, patch_id_fp)

                    @:analytical()
                    if (patch_icpp(patch_id)%hcid /= dflt_int) then
                        @:Hardcoded2D()
                    end if

                    ! Updating the patch identities bookkeeping variable
                    if (1._wp - eta < sgm_eps) patch_id_fp(i, j, 0) = patch_id
                end if
            end do
        end do
        @:HardcodedDeallocation()

    end subroutine s_icpp_spiral

    !> The circular patch is a 2D geometry that may be used, for example, in creating a bubble or a droplet. The geometry of the
    !! patch is well-defined when its centroid and radius are provided. Note that the circular patch DOES allow for the smoothing of
    !! its boundary.
    subroutine s_icpp_circle(patch_id, patch_id_fp, q_prim_vf, g)

        integer, intent(in)                                            :: patch_id
        type(ic_grid), intent(in)                                      :: g
        integer(pid_kind), dimension(0:g%m,0:g%n,0:g%p), intent(inout) :: patch_id_fp
        type(scalar_field), dimension(1:sys_size), intent(inout)       :: q_prim_vf
        real(wp)                                                       :: radius
        integer                                                        :: i, j, k  !< Generic loop iterators

        @:HardcodedDimensionsExtrusion()
        @:Hardcoded2DVariables()

        ! Transferring the circular patch's radius, centroid, smearing patch identity and smearing coefficient information

        x_centroid = patch_icpp(patch_id)%x_centroid
        y_centroid = patch_icpp(patch_id)%y_centroid
        radius = patch_icpp(patch_id)%radius
        smooth_patch_id = patch_icpp(patch_id)%smooth_patch_id
        smooth_coeff = patch_icpp(patch_id)%smooth_coeff

        ! Initialize eta=1; modified if smoothing is enabled
        eta = 1._wp

        ! Assign patch vars if cell is covered and patch has write permission

        do j = 0, g%n
            do i = 0, g%m
                if (patch_icpp(patch_id)%smoothen) then
                    ! Smooth Heaviside via hyperbolic tangent; smooth_coeff controls interface sharpness
                    eta = tanh(smooth_coeff/min(g%dx_min, &
                               & g%dy_min)*(sqrt((g%x_cc(i) - x_centroid)**2 + (g%y_cc(j) - y_centroid)**2) - radius))*(-0.5_wp) &
                               & + 0.5_wp
                end if

                if ((f_is_inside_cylinder(g%x_cc(i) - x_centroid, g%y_cc(j) - y_centroid, 0._wp, radius, &
                    & 0._wp) .and. patch_icpp(patch_id)%alter_patch(patch_id_fp(i, j, 0))) .or. patch_id_fp(i, j, &
                    & 0) == smooth_patch_id) then
                    call s_assign_patch_primitive_variables(patch_id, i, j, 0, eta, q_prim_vf, patch_id_fp)

                    @:analytical()
                    if (patch_icpp(patch_id)%hcid /= dflt_int) then
                        @:Hardcoded2D()
                    end if
                end if
            end do
        end do
        @:HardcodedDeallocation()

    end subroutine s_icpp_circle

    !> The varcircle patch is a 2D geometry that may be used . It generatres an annulus
    subroutine s_icpp_varcircle(patch_id, patch_id_fp, q_prim_vf, g)

        ! Patch identifier
        integer, intent(in)                                            :: patch_id
        type(ic_grid), intent(in)                                      :: g
        integer(pid_kind), dimension(0:g%m,0:g%n,0:g%p), intent(inout) :: patch_id_fp
        type(scalar_field), dimension(1:sys_size), intent(inout)       :: q_prim_vf

        ! Generic loop iterators
        integer  :: i, j, k
        real(wp) :: radius, myr, thickness

        @:HardcodedDimensionsExtrusion()
        @:Hardcoded2DVariables()

        ! Transferring the circular patch's radius, centroid, smearing patch identity and smearing coefficient information
        x_centroid = patch_icpp(patch_id)%x_centroid
        y_centroid = patch_icpp(patch_id)%y_centroid
        radius = patch_icpp(patch_id)%radius
        smooth_patch_id = patch_icpp(patch_id)%smooth_patch_id
        smooth_coeff = patch_icpp(patch_id)%smooth_coeff
        thickness = patch_icpp(patch_id)%epsilon

        ! Initialize eta=1; modified if smoothing is enabled
        eta = 1._wp

        ! Assign patch vars if cell is covered and patch has write permission
        do j = 0, g%n
            do i = 0, g%m
                myr = sqrt((g%x_cc(i) - x_centroid)**2 + (g%y_cc(j) - y_centroid)**2)

                if (myr <= radius + thickness/2._wp .and. myr >= radius - thickness/2._wp &
                    & .and. patch_icpp(patch_id)%alter_patch(patch_id_fp(i, j, 0))) then
                    call s_assign_patch_primitive_variables(patch_id, i, j, 0, eta, q_prim_vf, patch_id_fp)

                    @:analytical()
                    if (patch_icpp(patch_id)%hcid /= dflt_int) then
                        @:Hardcoded2D()
                    end if

                    ! Updating the patch identities bookkeeping variable
                    if (1._wp - eta < sgm_eps) patch_id_fp(i, j, 0) = patch_id

                    ! eqn_idx%alf is the void fraction only with Euler-Euler bubbles; otherwise it is alpha_rho(1)
                    if (bubbles_euler) then
                        q_prim_vf(eqn_idx%alf)%sf(i, j, &
                                  & 0) = patch_icpp(patch_id)%alpha(1)*exp(-0.5_wp*((myr - radius)**2._wp)/(thickness/3._wp)**2._wp)
                    end if
                end if
            end do
        end do
        @:HardcodedDeallocation()

    end subroutine s_icpp_varcircle

    !> Initialize a 3D variable-thickness circular annulus patch extruded along the z-axis.
    subroutine s_icpp_3dvarcircle(patch_id, patch_id_fp, q_prim_vf, g)

        ! Patch identifier
        integer, intent(in)                                            :: patch_id
        type(ic_grid), intent(in)                                      :: g
        integer(pid_kind), dimension(0:g%m,0:g%n,0:g%p), intent(inout) :: patch_id_fp
        type(scalar_field), dimension(1:sys_size), intent(inout)       :: q_prim_vf

        ! Generic loop iterators
        integer  :: i, j, k
        real(wp) :: radius, myr, thickness

        @:HardcodedDimensionsExtrusion()
        @:Hardcoded3DVariables()

        ! Transferring the circular patch's radius, centroid, smearing patch identity and smearing coefficient information
        x_centroid = patch_icpp(patch_id)%x_centroid
        y_centroid = patch_icpp(patch_id)%y_centroid
        z_centroid = patch_icpp(patch_id)%z_centroid
        length_z = patch_icpp(patch_id)%length_z
        radius = patch_icpp(patch_id)%radius
        smooth_patch_id = patch_icpp(patch_id)%smooth_patch_id
        smooth_coeff = patch_icpp(patch_id)%smooth_coeff
        thickness = patch_icpp(patch_id)%epsilon

        ! Initialize eta=1; modified if smoothing is enabled
        eta = 1._wp

        ! write for all z

        ! Assign patch vars if cell is covered and patch has write permission
        do k = 0, g%p
            do j = 0, g%n
                do i = 0, g%m
                    if (grid_geometry == 3) then
                        call s_convert_cylindrical_to_cartesian_coord(g%y_cc(j), g%z_cc(k))
                    else
                        cart_y = g%y_cc(j)
                    end if
                    myr = sqrt((g%x_cc(i) - x_centroid)**2 + (cart_y - y_centroid)**2)

                    if (myr <= radius + thickness/2._wp .and. myr >= radius - thickness/2._wp &
                        & .and. patch_icpp(patch_id)%alter_patch(patch_id_fp(i, j, k))) then
                        call s_assign_patch_primitive_variables(patch_id, i, j, k, eta, q_prim_vf, patch_id_fp)

                        @:analytical()
                        if (patch_icpp(patch_id)%hcid /= dflt_int) then
                            @:Hardcoded3D()
                        end if

                        ! Updating the patch identities bookkeeping variable
                        if (1._wp - eta < sgm_eps) patch_id_fp(i, j, k) = patch_id

                        ! eqn_idx%alf is the void fraction only with Euler-Euler bubbles; otherwise it is alpha_rho(1)
                        if (bubbles_euler) then
                            q_prim_vf(eqn_idx%alf)%sf(i, j, &
                                      & k) = patch_icpp(patch_id)%alpha(1)*exp(-0.5_wp*((myr - radius)**2._wp)/(thickness/3._wp) &
                                      & **2._wp)
                        end if
                    end if
                end do
            end do
        end do
        @:HardcodedDeallocation()

    end subroutine s_icpp_3dvarcircle

    !> The elliptical patch is a 2D geometry. The geometry of the patch is well-defined when its centroid and radii are provided.
    !! Note that the elliptical patch DOES allow for the smoothing of its boundary
    subroutine s_icpp_ellipse(patch_id, patch_id_fp, q_prim_vf, g)

        integer, intent(in)                                            :: patch_id
        type(ic_grid), intent(in)                                      :: g
        integer(pid_kind), dimension(0:g%m,0:g%n,0:g%p), intent(inout) :: patch_id_fp
        type(scalar_field), dimension(1:sys_size), intent(inout)       :: q_prim_vf
        integer                                                        :: i, j, k  !< Generic loop operators
        real(wp)                                                       :: a, b

        @:HardcodedDimensionsExtrusion()
        @:Hardcoded2DVariables()

        ! Transferring the elliptical patch's radii, centroid, smearing patch identity, and smearing coefficient information
        x_centroid = patch_icpp(patch_id)%x_centroid
        y_centroid = patch_icpp(patch_id)%y_centroid
        a = patch_icpp(patch_id)%radii(1)
        b = patch_icpp(patch_id)%radii(2)
        smooth_patch_id = patch_icpp(patch_id)%smooth_patch_id
        smooth_coeff = patch_icpp(patch_id)%smooth_coeff

        ! Initialize eta=1; modified if smoothing is enabled
        eta = 1._wp

        ! Assign patch vars if cell is covered and patch has write permission
        do j = 0, g%n
            do i = 0, g%m
                if (patch_icpp(patch_id)%smoothen) then
                    eta = tanh(smooth_coeff/min(g%dx_min, &
                               & g%dy_min)*(sqrt(((g%x_cc(i) - x_centroid)/a)**2 + ((g%y_cc(j) - y_centroid)/b)**2) - 1._wp)) &
                               & *(-0.5_wp) + 0.5_wp
                end if

                if ((f_is_inside_ellipse(g%x_cc(i) - x_centroid, g%y_cc(j) - y_centroid, [2._wp*a, 2._wp*b, &
                    & 0._wp]) .and. patch_icpp(patch_id)%alter_patch(patch_id_fp(i, j, 0))) .or. patch_id_fp(i, j, &
                    & 0) == smooth_patch_id) then
                    call s_assign_patch_primitive_variables(patch_id, i, j, 0, eta, q_prim_vf, patch_id_fp)

                    @:analytical()
                    if (patch_icpp(patch_id)%hcid /= dflt_int) then
                        @:Hardcoded2D()
                    end if

                    ! Updating the patch identities bookkeeping variable
                    if (1._wp - eta < sgm_eps) patch_id_fp(i, j, 0) = patch_id
                end if
            end do
        end do
        @:HardcodedDeallocation()

    end subroutine s_icpp_ellipse

    !> The ellipsoidal patch is a 3D geometry. The geometry of the patch is well-defined when its centroid and radii are provided.
    !! Note that the ellipsoidal patch DOES allow for the smoothing of its boundary
    subroutine s_icpp_ellipsoid(patch_id, patch_id_fp, q_prim_vf, g)

        ! Patch identifier
        integer, intent(in)                                            :: patch_id
        type(ic_grid), intent(in)                                      :: g
        integer(pid_kind), dimension(0:g%m,0:g%n,0:g%p), intent(inout) :: patch_id_fp
        type(scalar_field), dimension(1:sys_size), intent(inout)       :: q_prim_vf

        ! Generic loop iterators
        integer  :: i, j, k
        real(wp) :: a, b, c

        @:HardcodedDimensionsExtrusion()
        @:Hardcoded3DVariables()

        ! Transferring the ellipsoidal patch's radii, centroid, smearing patch identity, and smearing coefficient information
        x_centroid = patch_icpp(patch_id)%x_centroid
        y_centroid = patch_icpp(patch_id)%y_centroid
        z_centroid = patch_icpp(patch_id)%z_centroid
        a = patch_icpp(patch_id)%radii(1)
        b = patch_icpp(patch_id)%radii(2)
        c = patch_icpp(patch_id)%radii(3)
        smooth_patch_id = patch_icpp(patch_id)%smooth_patch_id
        smooth_coeff = patch_icpp(patch_id)%smooth_coeff

        ! Initialize eta=1; modified if smoothing is enabled
        eta = 1._wp

        ! Assign patch vars if cell is covered and patch has write permission
        do k = 0, g%p
            do j = 0, g%n
                do i = 0, g%m
                    if (grid_geometry == 3) then
                        call s_convert_cylindrical_to_cartesian_coord(g%y_cc(j), g%z_cc(k))
                    else
                        cart_y = g%y_cc(j)
                        cart_z = g%z_cc(k)
                    end if

                    if (patch_icpp(patch_id)%smoothen) then
                        eta = tanh(smooth_coeff/min(g%dx_min, g%dy_min, &
                                   & g%dz_min)*(sqrt(((g%x_cc(i) - x_centroid)/a)**2 + ((cart_y - y_centroid)/b)**2 + ((cart_z &
                                   & - z_centroid)/c)**2) - 1._wp))*(-0.5_wp) + 0.5_wp
                    end if

                    if ((f_is_inside_ellipsoid(g%x_cc(i) - x_centroid, cart_y - y_centroid, cart_z - z_centroid, [2._wp*a, &
                        & 2._wp*b, 2._wp*c]) .and. patch_icpp(patch_id)%alter_patch(patch_id_fp(i, j, k))) .or. patch_id_fp(i, j, &
                        & k) == smooth_patch_id) then
                        call s_assign_patch_primitive_variables(patch_id, i, j, k, eta, q_prim_vf, patch_id_fp)

                        @:analytical()
                        if (patch_icpp(patch_id)%hcid /= dflt_int) then
                            @:Hardcoded3D()
                        end if

                        ! Updating the patch identities bookkeeping variable
                        if (1._wp - eta < sgm_eps) patch_id_fp(i, j, k) = patch_id
                    end if
                end do
            end do
        end do
        @:HardcodedDeallocation()

    end subroutine s_icpp_ellipsoid

    !> The rectangular patch is a 2D geometry that may be used, for example, in creating a solid boundary, or pre-/post- shock
    !! region, in alignment with the axes of the Cartesian coordinate system. The geometry of such a patch is well- defined when its
    !! centroid and lengths in the x- and y- coordinate directions are provided. Please note that the rectangular patch DOES NOT
    !! allow for the smoothing of its boundaries.
    subroutine s_icpp_rectangle(patch_id, patch_id_fp, q_prim_vf, g)

        integer, intent(in)                                            :: patch_id
        type(ic_grid), intent(in)                                      :: g
        integer(pid_kind), dimension(0:g%m,0:g%n,0:g%p), intent(inout) :: patch_id_fp
        type(scalar_field), dimension(1:sys_size), intent(inout)       :: q_prim_vf
        integer                                                        :: i, j, k  !< generic loop iterators

        @:HardcodedDimensionsExtrusion()
        @:Hardcoded2DVariables()

        ! Transferring the rectangle's centroid and length information
        x_centroid = patch_icpp(patch_id)%x_centroid
        y_centroid = patch_icpp(patch_id)%y_centroid
        length_x = patch_icpp(patch_id)%length_x
        length_y = patch_icpp(patch_id)%length_y

        ! Computing the beginning and the end x- and y-coordinates of the rectangle based on its centroid and lengths
        x_boundary%beg = x_centroid - 0.5_wp*length_x
        x_boundary%end = x_centroid + 0.5_wp*length_x
        y_boundary%beg = y_centroid - 0.5_wp*length_y
        y_boundary%end = y_centroid + 0.5_wp*length_y

        ! Set eta=1 (no smoothing for this patch type)
        eta = 1._wp

        ! Assign patch vars if cell is covered and patch has write permission
        do j = 0, g%n
            do i = 0, g%m
                if (f_is_inside_cuboid(g%x_cc(i) - x_centroid, g%y_cc(j) - y_centroid, 0._wp, [length_x, length_y, 0._wp])) then
                    if (patch_icpp(patch_id)%alter_patch(patch_id_fp(i, j, 0))) then
                        call s_assign_patch_primitive_variables(patch_id, i, j, 0, eta, q_prim_vf, patch_id_fp)

                        @:analytical()

                        if (patch_icpp(patch_id)%hcid /= dflt_int) then
                            @:Hardcoded2D()
                        end if

                        ! Updating the patch identities bookkeeping variable
                        if (1._wp - eta < sgm_eps) patch_id_fp(i, j, 0) = patch_id
                    end if
                end if
            end do
        end do
        @:HardcodedDeallocation()

    end subroutine s_icpp_rectangle

    !> The swept line patch is a 2D geometry that may be used, for example, in creating a solid boundary, or pre-/post- shock
    !! region, at an angle with respect to the axes of the Cartesian coordinate system. The geometry of the patch is well-defined
    !! when its centroid and normal vector, aimed in the sweep direction, are provided. Note that the sweep line patch DOES allow
    !! the smoothing of its boundary.
    subroutine s_icpp_sweep_line(patch_id, patch_id_fp, q_prim_vf, g)

        integer, intent(in)                                            :: patch_id
        type(ic_grid), intent(in)                                      :: g
        integer(pid_kind), dimension(0:g%m,0:g%n,0:g%p), intent(inout) :: patch_id_fp
        type(scalar_field), dimension(1:sys_size), intent(inout)       :: q_prim_vf
        integer                                                        :: i, j, k  !< Generic loop operators
        real(wp)                                                       :: a, b, c

        @:HardcodedDimensionsExtrusion()
        @:Hardcoded3DVariables()

        ! Transferring the centroid information of the line to be swept
        x_centroid = patch_icpp(patch_id)%x_centroid
        y_centroid = patch_icpp(patch_id)%y_centroid
        smooth_patch_id = patch_icpp(patch_id)%smooth_patch_id
        smooth_coeff = patch_icpp(patch_id)%smooth_coeff

        ! Obtaining coefficients of the equation describing the sweep line
        a = patch_icpp(patch_id)%normal(1)
        b = patch_icpp(patch_id)%normal(2)
        c = -a*x_centroid - b*y_centroid

        ! Initialize eta=1; modified if smoothing is enabled
        eta = 1._wp

        ! Assign patch vars if cell is covered and patch has write permission
        do j = 0, g%n
            do i = 0, g%m
                if (patch_icpp(patch_id)%smoothen) then
                    eta = 5.e-1_wp + 5.e-1_wp*tanh(smooth_coeff/min(g%dx_min, &
                                                   & g%dy_min)*(a*g%x_cc(i) + b*g%y_cc(j) + c)/sqrt(a**2 + b**2))
                end if

                if ((a*g%x_cc(i) + b*g%y_cc(j) + c >= 0._wp .and. patch_icpp(patch_id)%alter_patch(patch_id_fp(i, j, &
                    & 0))) .or. patch_id_fp(i, j, 0) == smooth_patch_id) then
                    call s_assign_patch_primitive_variables(patch_id, i, j, 0, eta, q_prim_vf, patch_id_fp)

                    @:analytical()
                    if (patch_icpp(patch_id)%hcid /= dflt_int) then
                        @:Hardcoded3D()
                    end if

                    ! Updating the patch identities bookkeeping variable
                    if (1._wp - eta < sgm_eps) patch_id_fp(i, j, 0) = patch_id
                end if
            end do
        end do
        @:HardcodedDeallocation()

    end subroutine s_icpp_sweep_line

    !> The Taylor Green vortex is 2D decaying vortex that may be used, for example, to verify the effects of viscous attenuation.
    !! Geometry of the patch is well-defined when its centroid are provided.
    subroutine s_icpp_2D_TaylorGreen_Vortex(patch_id, patch_id_fp, q_prim_vf, g)

        integer, intent(in)                                            :: patch_id
        type(ic_grid), intent(in)                                      :: g
        integer(pid_kind), dimension(0:g%m,0:g%n,0:g%p), intent(inout) :: patch_id_fp
        type(scalar_field), dimension(1:sys_size), intent(inout)       :: q_prim_vf
        integer                                                        :: i, j, k  !< generic loop iterators
        real(wp)                                                       :: L0, U0   !< Taylor Green Vortex parameters

        @:HardcodedDimensionsExtrusion()
        @:Hardcoded2DVariables()

        ! Transferring the patch's centroid and length information
        x_centroid = patch_icpp(patch_id)%x_centroid
        y_centroid = patch_icpp(patch_id)%y_centroid
        length_x = patch_icpp(patch_id)%length_x
        length_y = patch_icpp(patch_id)%length_y

        ! Computing the beginning and the end x- and y-coordinates of the patch based on its centroid and lengths
        x_boundary%beg = x_centroid - 0.5_wp*length_x
        x_boundary%end = x_centroid + 0.5_wp*length_x
        y_boundary%beg = y_centroid - 0.5_wp*length_y
        y_boundary%end = y_centroid + 0.5_wp*length_y

        ! Set eta=1 (no smoothing for this patch type)
        eta = 1._wp
        ! U0 is the characteristic velocity of the vortex
        U0 = patch_icpp(patch_id)%vel(1)
        ! L0 is the characteristic length of the vortex
        L0 = patch_icpp(patch_id)%vel(2)
        ! Assign patch vars if cell is covered and patch has write permission
        do j = 0, g%n
            do i = 0, g%m
                if (f_is_inside_cuboid(g%x_cc(i) - x_centroid, g%y_cc(j) - y_centroid, 0._wp, [length_x, length_y, &
                    & 0._wp]) .and. patch_icpp(patch_id)%alter_patch(patch_id_fp(i, j, 0))) then
                    call s_assign_patch_primitive_variables(patch_id, i, j, 0, eta, q_prim_vf, patch_id_fp)

                    @:analytical()
                    if (patch_icpp(patch_id)%hcid /= dflt_int) then
                        @:Hardcoded2D()
                    end if

                    ! Updating the patch identities bookkeeping variable
                    if (1._wp - eta < sgm_eps) patch_id_fp(i, j, 0) = patch_id

                    ! Assign Parameters
                    q_prim_vf(eqn_idx%mom%beg)%sf(i, j, 0) = U0*sin(g%x_cc(i)/L0)*cos(g%y_cc(j)/L0)
                    q_prim_vf(eqn_idx%mom%end)%sf(i, j, 0) = -U0*cos(g%x_cc(i)/L0)*sin(g%y_cc(j)/L0)
                    q_prim_vf(eqn_idx%E)%sf(i, j, &
                              & 0) = patch_icpp(patch_id)%pres + (cos(2._wp*g%x_cc(i)/L0) + cos(2._wp*g%y_cc(j)/L0)) &
                              & *q_prim_vf(1)%sf(i, j, 0)*U0*U0/4._wp
                end if
            end do
        end do
        @:HardcodedDeallocation()

    end subroutine s_icpp_2D_TaylorGreen_Vortex

    !> Initialize a 1D bubble-pulse patch with analytical primitive variable profiles.
    subroutine s_icpp_1d_bubble_pulse(patch_id, patch_id_fp, q_prim_vf, g)

        ! Description: This patch assigns the primitive variables as analytical functions such that the code can be verified.

        ! Patch identifier
        integer, intent(in)                                            :: patch_id
        type(ic_grid), intent(in)                                      :: g
        integer(pid_kind), dimension(0:g%m,0:g%n,0:g%p), intent(inout) :: patch_id_fp
        type(scalar_field), dimension(1:sys_size), intent(inout)       :: q_prim_vf

        ! Generic loop iterators
        integer :: i, j, k
        ! Placeholders for the cell boundary values

        @:HardcodedDimensionsExtrusion()
        @:Hardcoded1DVariables()

        ! Transferring the patch's centroid and length information
        x_centroid = patch_icpp(patch_id)%x_centroid
        length_x = patch_icpp(patch_id)%length_x

        ! Computing the beginning and the end x- and y-coordinates of the patch based on its centroid and lengths
        x_boundary%beg = x_centroid - 0.5_wp*length_x
        x_boundary%end = x_centroid + 0.5_wp*length_x

        ! Set eta=1 (no smoothing for this patch type)
        eta = 1._wp

        ! Assign patch vars if cell is covered and patch has write permission
        do i = 0, g%m
            if (x_boundary%beg <= g%x_cc(i) .and. x_boundary%end >= g%x_cc(i) &
                & .and. patch_icpp(patch_id)%alter_patch(patch_id_fp(i, 0, 0))) then
                call s_assign_patch_primitive_variables(patch_id, i, 0, 0, eta, q_prim_vf, patch_id_fp)

                @:analytical()
                if (patch_icpp(patch_id)%hcid /= dflt_int) then
                    @:Hardcoded1D()
                end if
            end if
        end do
        @:HardcodedDeallocation()

    end subroutine s_icpp_1D_bubble_pulse

    !> 2D modal (Fourier) patch. theta = atan2(y - y_centroid, x - x_centroid). Additive (modal_use_exp_form false): R = radius +
    !! sum_n [fourier_cos*cos(n*theta)+fourier_sin*sin(n*theta)]; coefficients are absolute (same units as radius). R is clipped to
    !! max(R,0). If modal_clip_r_to_min, R = max(R, modal_r_min). Exponential (modal_use_exp_form true): R = radius*exp(sum);
    !! coefficients are relative (dimensionless).
    subroutine s_icpp_2d_modal(patch_id, patch_id_fp, q_prim_vf, g)

        integer, intent(in)                                            :: patch_id
        type(ic_grid), intent(in)                                      :: g
        integer(pid_kind), dimension(0:g%m,0:g%n,0:g%p), intent(inout) :: patch_id_fp
        type(scalar_field), dimension(1:sys_size), intent(inout)       :: q_prim_vf
        real(wp)                                                       :: r, theta, R_boundary, sum_series
        integer                                                        :: i, j, nn

        x_centroid = patch_icpp(patch_id)%x_centroid
        y_centroid = patch_icpp(patch_id)%y_centroid
        smooth_patch_id = patch_icpp(patch_id)%smooth_patch_id
        smooth_coeff = patch_icpp(patch_id)%smooth_coeff
        eta = 1._wp

        do j = 0, g%n
            do i = 0, g%m
                r = sqrt((g%x_cc(i) - x_centroid)**2 + (g%y_cc(j) - y_centroid)**2)
                if (r < small_radius) then
                    theta = 0._wp
                else
                    theta = atan2(g%y_cc(j) - y_centroid, g%x_cc(i) - x_centroid)
                end if
                sum_series = 0._wp
                do nn = 1, max_2d_fourier_modes
                    sum_series = sum_series + patch_icpp(patch_id)%fourier_cos(nn)*cos(real(nn, &
                                                         & wp)*theta) + patch_icpp(patch_id)%fourier_sin(nn)*sin(real(nn, wp)*theta)
                end do
                if (patch_icpp(patch_id)%modal_use_exp_form) then
                    R_boundary = patch_icpp(patch_id)%radius*exp(sum_series)
                else
                    R_boundary = patch_icpp(patch_id)%radius + sum_series
                    R_boundary = max(R_boundary, 0._wp)
                    if (patch_icpp(patch_id)%modal_clip_r_to_min) then
                        R_boundary = max(R_boundary, patch_icpp(patch_id)%modal_r_min)
                    end if
                end if
                if (patch_icpp(patch_id)%smoothen) then
                    eta = 0.5_wp + 0.5_wp*tanh(smooth_coeff/min(g%dx_min, g%dy_min)*(R_boundary - r))
                end if
                if ((r <= R_boundary .and. patch_icpp(patch_id)%alter_patch(patch_id_fp(i, j, 0))) .or. patch_id_fp(i, j, &
                    & 0) == smooth_patch_id) then
                    call s_assign_patch_primitive_variables(patch_id, i, j, 0, eta, q_prim_vf, patch_id_fp)
                end if
            end do
        end do

    end subroutine s_icpp_2d_modal

    !> 3D spherical harmonic patch. Surface r = radius + sum_lm sph_har_coeff(l,m)*Y_lm(theta,phi). theta = acos(z/r), phi =
    !! atan2(y,x) relative to centroid.
    subroutine s_icpp_3d_spherical_harmonic(patch_id, patch_id_fp, q_prim_vf, g)

        integer, intent(in) :: patch_id
        type(ic_grid), intent(in) :: g
        integer(pid_kind), dimension(0:g%m,0:g%n,0:g%p), intent(inout) :: patch_id_fp
        type(scalar_field), dimension(1:sys_size), intent(inout) :: q_prim_vf
        real(wp) :: dx_loc, dy_loc, dz_loc, r, theta, phi, R_surface, eta_local
        integer :: i, j, k, ll, mm

        x_centroid = patch_icpp(patch_id)%x_centroid
        y_centroid = patch_icpp(patch_id)%y_centroid
        z_centroid = patch_icpp(patch_id)%z_centroid
        smooth_patch_id = patch_icpp(patch_id)%smooth_patch_id
        smooth_coeff = patch_icpp(patch_id)%smooth_coeff
        eta_local = 1._wp

        do k = 0, g%p
            do j = 0, g%n
                do i = 0, g%m
                    if (grid_geometry == 3) then
                        call s_convert_cylindrical_to_cartesian_coord(g%y_cc(j), g%z_cc(k))
                        dx_loc = g%x_cc(i) - x_centroid
                        dy_loc = cart_y - y_centroid
                        dz_loc = cart_z - z_centroid
                    else
                        dx_loc = g%x_cc(i) - x_centroid
                        dy_loc = g%y_cc(j) - y_centroid
                        dz_loc = g%z_cc(k) - z_centroid
                    end if
                    r = sqrt(dx_loc**2 + dy_loc**2 + dz_loc**2)
                    if (r < small_radius) then
                        theta = 0._wp
                        phi = 0._wp
                    else
                        theta = acos(min(1._wp, max(-1._wp, dz_loc/r)))
                        phi = atan2(dy_loc, dx_loc)
                    end if
                    R_surface = patch_icpp(patch_id)%radius
                    do ll = 0, max_sph_harm_degree
                        do mm = -ll, ll
                            if (patch_icpp(patch_id)%sph_har_coeff(ll, mm) == 0._wp) cycle
                            R_surface = R_surface + patch_icpp(patch_id)%sph_har_coeff(ll, mm)*real_ylm(theta, phi, ll, mm)
                        end do
                    end do
                    if (patch_icpp(patch_id)%smoothen) then
                        eta_local = 0.5_wp + 0.5_wp*tanh(smooth_coeff/min(g%dx_min, g%dy_min, g%dz_min)*(R_surface - r))
                    end if
                    if ((r <= R_surface .and. patch_icpp(patch_id)%alter_patch(patch_id_fp(i, j, k))) .or. patch_id_fp(i, j, &
                        & k) == smooth_patch_id) then
                        call s_assign_patch_primitive_variables(patch_id, i, j, k, eta_local, q_prim_vf, patch_id_fp)
                    end if
                end do
            end do
        end do

    end subroutine s_icpp_3d_spherical_harmonic

    !> The spherical patch is a 3D geometry that may be used, for example, in creating a bubble or a droplet. The patch geometry is
    !! well-defined when its centroid and radius are provided. Please note that the spherical patch DOES allow for the smoothing of
    !! its boundary.
    subroutine s_icpp_sphere(patch_id, patch_id_fp, q_prim_vf, g)

        integer, intent(in)                                            :: patch_id
        type(ic_grid), intent(in)                                      :: g
        integer(pid_kind), dimension(0:g%m,0:g%n,0:g%p), intent(inout) :: patch_id_fp
        type(scalar_field), dimension(1:sys_size), intent(inout)       :: q_prim_vf

        ! Generic loop iterators
        integer  :: i, j, k
        real(wp) :: radius

        @:HardcodedDimensionsExtrusion()
        @:Hardcoded3DVariables()

        ! Variables to initialize the pressure field that corresponds to the bubble-collapse test case found in Tiwari et al. (2013)

        ! Transferring spherical patch's radius, centroid, smoothing patch identity and smoothing coefficient information
        x_centroid = patch_icpp(patch_id)%x_centroid
        y_centroid = patch_icpp(patch_id)%y_centroid
        z_centroid = patch_icpp(patch_id)%z_centroid
        radius = patch_icpp(patch_id)%radius
        smooth_patch_id = patch_icpp(patch_id)%smooth_patch_id
        smooth_coeff = patch_icpp(patch_id)%smooth_coeff

        ! Initialize eta=1; modified if smoothing is enabled
        eta = 1._wp

        ! Assign patch vars if cell is covered and patch has write permission
        do k = 0, g%p
            do j = 0, g%n
                do i = 0, g%m
                    if (grid_geometry == 3) then
                        call s_convert_cylindrical_to_cartesian_coord(g%y_cc(j), g%z_cc(k))
                    else
                        cart_y = g%y_cc(j)
                        cart_z = g%z_cc(k)
                    end if

                    if (patch_icpp(patch_id)%smoothen) then
                        eta = tanh(smooth_coeff/min(g%dx_min, g%dy_min, &
                                   & g%dz_min)*(sqrt((g%x_cc(i) - x_centroid)**2 + (cart_y - y_centroid)**2 + (cart_z &
                                   & - z_centroid)**2) - radius))*(-0.5_wp) + 0.5_wp
                    end if

                    if ((f_is_inside_sphere(g%x_cc(i) - x_centroid, cart_y - y_centroid, cart_z - z_centroid, &
                        & radius) .and. patch_icpp(patch_id)%alter_patch(patch_id_fp(i, j, k))) .or. patch_id_fp(i, j, &
                        & k) == smooth_patch_id) then
                        call s_assign_patch_primitive_variables(patch_id, i, j, k, eta, q_prim_vf, patch_id_fp)

                        @:analytical()
                        if (patch_icpp(patch_id)%hcid /= dflt_int) then
                            @:Hardcoded3D()
                        end if
                    end if
                end do
            end do
        end do
        @:HardcodedDeallocation()

    end subroutine s_icpp_sphere

    !> The cuboidal patch is a 3D geometry that may be used, for example, in creating a solid boundary, or pre-/post-shock region,
    !! which is aligned with the axes of the Cartesian coordinate system. The geometry of such a patch is well- defined when its
    !! centroid and lengths in the x-, y- and z-coordinate directions are provided. Please notice that the cuboidal patch DOES NOT
    !! allow for the smearing of its boundaries.
    subroutine s_icpp_cuboid(patch_id, patch_id_fp, q_prim_vf, g)

        integer, intent(in)                                            :: patch_id
        type(ic_grid), intent(in)                                      :: g
        integer(pid_kind), dimension(0:g%m,0:g%n,0:g%p), intent(inout) :: patch_id_fp
        type(scalar_field), dimension(1:sys_size), intent(inout)       :: q_prim_vf
        integer                                                        :: i, j, k  !< Generic loop iterators

        @:HardcodedDimensionsExtrusion()
        @:Hardcoded3DVariables()

        ! Transferring the cuboid's centroid and length information
        x_centroid = patch_icpp(patch_id)%x_centroid
        y_centroid = patch_icpp(patch_id)%y_centroid
        z_centroid = patch_icpp(patch_id)%z_centroid
        length_x = patch_icpp(patch_id)%length_x
        length_y = patch_icpp(patch_id)%length_y
        length_z = patch_icpp(patch_id)%length_z

        ! Computing the beginning and the end x-, y- and z-coordinates of the cuboid based on its centroid and lengths
        x_boundary%beg = x_centroid - 0.5_wp*length_x
        x_boundary%end = x_centroid + 0.5_wp*length_x
        y_boundary%beg = y_centroid - 0.5_wp*length_y
        y_boundary%end = y_centroid + 0.5_wp*length_y
        z_boundary%beg = z_centroid - 0.5_wp*length_z
        z_boundary%end = z_centroid + 0.5_wp*length_z

        ! Set eta=1 (no smoothing for this patch type)
        eta = 1._wp

        ! Assign patch vars if cell is covered and patch has write permission
        do k = 0, g%p
            do j = 0, g%n
                do i = 0, g%m
                    if (grid_geometry == 3) then
                        call s_convert_cylindrical_to_cartesian_coord(g%y_cc(j), g%z_cc(k))
                    else
                        cart_y = g%y_cc(j)
                        cart_z = g%z_cc(k)
                    end if

                    if (f_is_inside_cuboid(g%x_cc(i) - x_centroid, cart_y - y_centroid, cart_z - z_centroid, [length_x, length_y, &
                        & length_z])) then
                        if (patch_icpp(patch_id)%alter_patch(patch_id_fp(i, j, k))) then
                            call s_assign_patch_primitive_variables(patch_id, i, j, k, eta, q_prim_vf, patch_id_fp)

                            @:analytical()
                            if (patch_icpp(patch_id)%hcid /= dflt_int) then
                                @:Hardcoded3D()
                            end if

                            ! Updating the patch identities bookkeeping variable
                            if (1._wp - eta < sgm_eps) patch_id_fp(i, j, k) = patch_id
                        end if
                    end if
                end do
            end do
        end do
        @:HardcodedDeallocation()

    end subroutine s_icpp_cuboid

    !> The cylindrical patch is a 3D geometry that may be used, for example, in setting up a cylindrical solid boundary confinement,
    !! like a blood vessel. The geometry of this patch is well-defined when the centroid, the radius and the length along the
    !! cylinder's axis, parallel to the x-, y- or z-coordinate direction, are provided. Please note that the cylindrical patch DOES
    !! allow for the smoothing of its lateral boundary.
    subroutine s_icpp_cylinder(patch_id, patch_id_fp, q_prim_vf, g)

        integer, intent(in)                                            :: patch_id
        type(ic_grid), intent(in)                                      :: g
        integer(pid_kind), dimension(0:g%m,0:g%n,0:g%p), intent(inout) :: patch_id_fp
        type(scalar_field), dimension(1:sys_size), intent(inout)       :: q_prim_vf
        integer                                                        :: i, j, k  !< Generic loop iterators
        real(wp)                                                       :: radius

        @:HardcodedDimensionsExtrusion()
        @:Hardcoded3DVariables()

        ! Transferring the cylindrical patch's centroid, length, radius, smoothing patch identity and smoothing coefficient
        ! information
        x_centroid = patch_icpp(patch_id)%x_centroid
        y_centroid = patch_icpp(patch_id)%y_centroid
        z_centroid = patch_icpp(patch_id)%z_centroid
        length_x = patch_icpp(patch_id)%length_x
        length_y = patch_icpp(patch_id)%length_y
        length_z = patch_icpp(patch_id)%length_z
        radius = patch_icpp(patch_id)%radius
        smooth_patch_id = patch_icpp(patch_id)%smooth_patch_id
        smooth_coeff = patch_icpp(patch_id)%smooth_coeff

        ! Computing the beginning and the end x-, y- and z-coordinates of the cylinder based on its centroid and lengths
        x_boundary%beg = x_centroid - 0.5_wp*length_x
        x_boundary%end = x_centroid + 0.5_wp*length_x
        y_boundary%beg = y_centroid - 0.5_wp*length_y
        y_boundary%end = y_centroid + 0.5_wp*length_y
        z_boundary%beg = z_centroid - 0.5_wp*length_z
        z_boundary%end = z_centroid + 0.5_wp*length_z

        ! Initialize eta=1; modified if smoothing is enabled
        eta = 1._wp

        ! Assign patch vars if cell is covered and patch has write permission
        do k = 0, g%p
            do j = 0, g%n
                do i = 0, g%m
                    if (grid_geometry == 3) then
                        call s_convert_cylindrical_to_cartesian_coord(g%y_cc(j), g%z_cc(k))
                    else
                        cart_y = g%y_cc(j)
                        cart_z = g%z_cc(k)
                    end if

                    if (patch_icpp(patch_id)%smoothen) then
                        if (.not. f_is_default(length_x)) then
                            eta = tanh(smooth_coeff/min(g%dy_min, &
                                       & g%dz_min)*(sqrt((cart_y - y_centroid)**2 + (cart_z - z_centroid)**2) - radius))*(-0.5_wp) &
                                       & + 0.5_wp
                        else if (.not. f_is_default(length_y)) then
                            eta = tanh(smooth_coeff/min(g%dx_min, &
                                       & g%dz_min)*(sqrt((g%x_cc(i) - x_centroid)**2 + (cart_z - z_centroid)**2) - radius)) &
                                       & *(-0.5_wp) + 0.5_wp
                        else
                            eta = tanh(smooth_coeff/min(g%dx_min, &
                                       & g%dy_min)*(sqrt((g%x_cc(i) - x_centroid)**2 + (cart_y - y_centroid)**2) - radius)) &
                                       & *(-0.5_wp) + 0.5_wp
                        end if
                    end if

                    if (((.not. f_is_default(length_x) .and. f_is_inside_cylinder(cart_y - y_centroid, cart_z - z_centroid, &
                        & g%x_cc(i) - x_centroid, radius, &
                        & length_x)) .or. (.not. f_is_default(length_y) .and. f_is_inside_cylinder(g%x_cc(i) - x_centroid, &
                        & cart_z - z_centroid, cart_y - y_centroid, radius, &
                        & length_y)) .or. (.not. f_is_default(length_z) .and. f_is_inside_cylinder(g%x_cc(i) - x_centroid, &
                        & cart_y - y_centroid, cart_z - z_centroid, radius, &
                        & length_z)) .and. patch_icpp(patch_id)%alter_patch(patch_id_fp(i, j, k))) .or. patch_id_fp(i, j, &
                        & k) == smooth_patch_id) then
                        call s_assign_patch_primitive_variables(patch_id, i, j, k, eta, q_prim_vf, patch_id_fp)

                        @:analytical()
                        if (patch_icpp(patch_id)%hcid /= dflt_int) then
                            @:Hardcoded3D()
                        end if

                        ! Updating the patch identities bookkeeping variable
                        if (1._wp - eta < sgm_eps) patch_id_fp(i, j, k) = patch_id
                    end if
                end do
            end do
        end do
        @:HardcodedDeallocation()

    end subroutine s_icpp_cylinder

    !> The swept plane patch is a 3D geometry that may be used, for example, in creating a solid boundary, or pre-/post- shock
    !! region, at an angle with respect to the axes of the Cartesian coordinate system. The geometry of the patch is well-defined
    !! when its centroid and normal vector, aimed in the sweep direction, are provided. Note that the sweep plane patch DOES allow
    !! the smoothing of its boundary.
    subroutine s_icpp_sweep_plane(patch_id, patch_id_fp, q_prim_vf, g)

        integer, intent(in)                                            :: patch_id
        type(ic_grid), intent(in)                                      :: g
        integer(pid_kind), dimension(0:g%m,0:g%n,0:g%p), intent(inout) :: patch_id_fp
        type(scalar_field), dimension(1:sys_size), intent(inout)       :: q_prim_vf
        integer                                                        :: i, j, k  !< Generic loop iterators
        real(wp)                                                       :: a, b, c, d

        @:HardcodedDimensionsExtrusion()
        @:Hardcoded3DVariables()

        ! Transferring the centroid information of the plane to be swept
        x_centroid = patch_icpp(patch_id)%x_centroid
        y_centroid = patch_icpp(patch_id)%y_centroid
        z_centroid = patch_icpp(patch_id)%z_centroid
        smooth_patch_id = patch_icpp(patch_id)%smooth_patch_id
        smooth_coeff = patch_icpp(patch_id)%smooth_coeff

        ! Obtaining coefficients of the equation describing the sweep plane
        a = patch_icpp(patch_id)%normal(1)
        b = patch_icpp(patch_id)%normal(2)
        c = patch_icpp(patch_id)%normal(3)
        d = -a*x_centroid - b*y_centroid - c*z_centroid

        ! Initialize eta=1; modified if smoothing is enabled
        eta = 1._wp

        ! Assign patch vars if cell is covered and patch has write permission
        do k = 0, g%p
            do j = 0, g%n
                do i = 0, g%m
                    if (grid_geometry == 3) then
                        call s_convert_cylindrical_to_cartesian_coord(g%y_cc(j), g%z_cc(k))
                    else
                        cart_y = g%y_cc(j)
                        cart_z = g%z_cc(k)
                    end if

                    if (patch_icpp(patch_id)%smoothen) then
                        eta = 5.e-1_wp + 5.e-1_wp*tanh(smooth_coeff/min(g%dx_min, g%dy_min, &
                                                       & g%dz_min)*(a*g%x_cc(i) + b*cart_y + c*cart_z + d)/sqrt(a**2 + b**2 + c**2))
                    end if

                    if ((a*g%x_cc(i) + b*cart_y + c*cart_z + d >= 0._wp .and. patch_icpp(patch_id)%alter_patch(patch_id_fp(i, j, &
                        & k))) .or. patch_id_fp(i, j, k) == smooth_patch_id) then
                        call s_assign_patch_primitive_variables(patch_id, i, j, k, eta, q_prim_vf, patch_id_fp)

                        @:analytical()
                        if (patch_icpp(patch_id)%hcid /= dflt_int) then
                            @:Hardcoded3D()
                        end if

                        ! Updating the patch identities bookkeeping variable
                        if (1._wp - eta < sgm_eps) patch_id_fp(i, j, k) = patch_id
                    end if
                end do
            end do
        end do
        @:HardcodedDeallocation()

    end subroutine s_icpp_sweep_plane

    !> The STL patch is a 2/3D geometry that is imported from an STL file.
    subroutine s_icpp_model(patch_id, patch_id_fp, q_prim_vf, g)

        integer, intent(in) :: patch_id
        type(ic_grid), intent(in) :: g
        integer(pid_kind), dimension(0:g%m,0:g%n,0:g%p), intent(inout) :: patch_id_fp
        type(scalar_field), dimension(1:sys_size), intent(inout) :: q_prim_vf
        integer :: i, j, k                 !< loop iterators
        integer :: model_id                !< Index into the preloading stl_models(:)
        real(wp) :: threshold              !< Inside/outside cutoff for this model
        real(wp), dimension(1:3) :: point  !< Cell-center query point
        logical :: in_box                  !< Whether the cell center lies in the model's bounding box

        model_id = patch_icpp(patch_id)%model_id
        threshold = stl_models(model_id)%model_threshold

        do i = 0, g%m; do j = 0, g%n; do k = 0, g%p
            point = (/g%x_cc(i), g%y_cc(j), 0._wp/)
            if (g%p > 0) point(3) = g%z_cc(k)
            if (grid_geometry == 3) point = f_convert_cyl_to_cart(point)

            ! Run the winding test only on cells whose Cartesian point lies inside the bounding box, else skip the calculation
            in_box = point(1) >= stl_bounding_boxes(model_id, 1, 1) .and. point(1) <= stl_bounding_boxes(model_id, 1, &
                           & 3) .and. point(2) >= stl_bounding_boxes(model_id, 2, &
                           & 1) .and. point(2) <= stl_bounding_boxes(model_id, 2, 3)
            if (g%p > 0 .or. grid_geometry == 3) then
                in_box = in_box .and. point(3) >= stl_bounding_boxes(model_id, 3, &
                                            & 1) .and. point(3) <= stl_bounding_boxes(model_id, 3, 3)
            end if

            if (in_box) then
                eta = f_model_is_inside(gpu_ntrs(model_id), model_id, point)
            else
                eta = 0._wp
            end if

            if (eta > threshold) then
                eta = 1._wp
            else if (.not. patch_icpp(patch_id)%smoothen) then
                eta = 0._wp
            end if

            call s_assign_patch_primitive_variables(patch_id, i, j, k, eta, q_prim_vf, patch_id_fp)

            @:analytical()
        end do; end do; end do

    end subroutine s_icpp_model

    !> NACA 4-digit airfoil ib_airfoil(airfoil_id), the shape of the airfoil immersed boundary (geometry 4 and 11), unrotated: the
    !! leading edge at the centroid, the chord along +x and, in 3D, the span length_z centred on z_centroid. No smoothing.
    subroutine s_icpp_airfoil(patch_id, patch_id_fp, q_prim_vf, g)

        integer, intent(in)                                            :: patch_id
        type(ic_grid), intent(in)                                      :: g
        integer(pid_kind), dimension(0:g%m,0:g%n,0:g%p), intent(inout) :: patch_id_fp
        type(scalar_field), dimension(1:sys_size), intent(inout)       :: q_prim_vf
        integer                                                        :: i, j, k

        x_centroid = patch_icpp(patch_id)%x_centroid
        y_centroid = patch_icpp(patch_id)%y_centroid
        z_centroid = 0._wp
        if (g%p > 0) z_centroid = patch_icpp(patch_id)%z_centroid
        eta = 1._wp

        do k = 0, g%p
            do j = 0, g%n
                do i = 0, g%m
                    cart_y = g%y_cc(j)
                    cart_z = 0._wp
                    if (g%p > 0) then
                        cart_z = g%z_cc(k)
                        if (grid_geometry == 3) call s_convert_cylindrical_to_cartesian_coord(g%y_cc(j), g%z_cc(k))
                    end if
                    if (f_is_inside_airfoil(g%x_cc(i) - x_centroid, cart_y - y_centroid, cart_z - z_centroid, &
                        & patch_icpp(patch_id)%length_z, &
                        & patch_icpp(patch_id)%airfoil_id) .and. patch_icpp(patch_id)%alter_patch(patch_id_fp(i, j, k))) then
                        call s_assign_patch_primitive_variables(patch_id, i, j, k, eta, q_prim_vf, patch_id_fp)

                        @:analytical()

                        patch_id_fp(i, j, k) = patch_id
                    end if
                end do
            end do
        end do

    end subroutine s_icpp_airfoil

    !> Convert cylindrical (r, theta) coordinates to Cartesian (y, z) module variables.
    subroutine s_convert_cylindrical_to_cartesian_coord(cyl_y, cyl_z)

        real(wp), intent(in)   :: cyl_y, cyl_z
        real(wp), dimension(3) :: cart

        cart = f_cyl_to_cart([0._wp, cyl_y, cyl_z])
        cart_y = cart(2); cart_z = cart(3)

    end subroutine s_convert_cylindrical_to_cartesian_coord

    !> Return a 3D Cartesian coordinate vector from a cylindrical (x, r, theta) input vector.
    function f_convert_cyl_to_cart(cyl) result(cart)

        real(wp), dimension(1:3), intent(in) :: cyl
        real(wp), dimension(1:3)             :: cart

        cart = f_cyl_to_cart(cyl)

    end function f_convert_cyl_to_cart

    !> Archimedes spiral function
    elemental function f_r(myth, offset, a)

        real(wp), intent(in) :: myth, offset, a
        real(wp)             :: b
        real(wp)             :: f_r

        ! r(th) = a + b*th

        b = 2._wp*a/(2._wp*pi)
        f_r = a + b*myth + offset

    end function f_r

end module m_icpp_patches
