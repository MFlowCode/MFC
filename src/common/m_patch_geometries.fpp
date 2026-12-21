!>
!! @file
!! @brief Contains module m_patch_geometries

#:include 'macros.fpp'

!> @brief Contains helper functions specific to various patch gemoetries for determining if a grid cell lies inside of or outside of
!! a patch geometry
module m_patch_geometries

    use m_derived_types
    use m_global_parameters
    use m_variables_conversion
    use m_helper
    use m_helper_basic
    use m_constants
    use m_model

    implicit none

    public :: f_is_inside_sphere, f_is_inside_cylinder, f_is_inside_cuboid, f_is_inside_airfoil, f_is_inside_ellipse, &
        & f_is_inside_ellipsoid, f_is_inside_patch, s_update_patch_rotation_matrix, s_get_ib_bound, s_get_ib_aabb, &
        & s_build_airfoil_grid

contains

    !> Check if the x, y, and z coordinates would be located inside a sphere with the patch_id's radius
    function f_is_inside_sphere(x, y, z, radius) result(is_inside)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), intent(in) :: radius, x, y, z
        logical              :: is_inside

        is_inside = x**2 + y**2 + z**2 <= radius**2

    end function f_is_inside_sphere

    !> Check which length of the cylinder is not default. Use that direction as the height and the other two coordinate
    ! values as the radius check
    function f_is_inside_cylinder(polar_x, polar_y, height, radius, length) result(is_inside)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), intent(in) :: polar_x, polar_y, height, radius, length
        logical              :: is_inside

        ! check if the circular component of the cylinder is correct
        is_inside = polar_x**2 + polar_y**2 <= radius**2

        ! in 3D, also check the length of the cylinder
        if (num_dims == 3) is_inside = is_inside .and. -0.5_wp*length <= height .and. 0.5_wp*length >= height

    end function f_is_inside_cylinder

    !> Check if the x, y, and possibly z coordinates would be located inside a cuboid with the patch_id's lengths
    function f_is_inside_cuboid(x, y, z, length) result(is_inside)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), intent(in)               :: x, y, z
        real(wp), dimension(3), intent(in) :: length
        logical                            :: is_inside

        ! check if x and y are inside the rectangle plane at z=0
        is_inside = -0.5_wp*length(1) <= x .and. 0.5_wp*length(1) >= x .and. -0.5_wp*length(2) <= y .and. 0.5_wp*length(2) >= y

        ! if we are in 3D, this is a cuboid and so we must also check the z axis
        if (num_dims == 3) is_inside = is_inside .and. -0.5_wp*length(3) <= z .and. 0.5_wp*length(3) >= z

    end function f_is_inside_cuboid

    !> Check if the x, y, are bounded by a NACA airfoil. Check if the z coordinate is inside the left and right edges of the
    !! airfoil, if set.
    function f_is_inside_airfoil(x, y, z, length, airfoil_id) result(is_inside)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), intent(in) :: x, y, z, length
        integer, intent(in)  :: airfoil_id
        logical              :: is_inside
        integer              :: k
        real(wp)             :: segment_fraction, surface_height
        real(wp)             :: vertex_1(1:2), vertex_2(1:2)

        is_inside = .false.

        ! check the initial x bounds of the grid cell
        if (.not. (x >= 0._wp .and. x <= ib_airfoil(airfoil_id)%c)) return

        ! if we are in 3D, we must also check the z axis
        if (num_dims == 3 .and. (.not. (-0.5_wp*length <= z .and. 0.5_wp*length >= z))) return

        ! find the segment spanning x on the surface bounding this half
        k = 1
        if (y >= 0._wp) then
            do while (ib_airfoil_grids(airfoil_id)%upper(k, 2, 1) < x)
                k = k + 1
            end do
            vertex_1 = ib_airfoil_grids(airfoil_id)%upper(k, 1,:)
            vertex_2 = ib_airfoil_grids(airfoil_id)%upper(k, 2,:)
        else
            do while (ib_airfoil_grids(airfoil_id)%lower(k, 2, 1) < x)
                k = k + 1
            end do
            vertex_1 = ib_airfoil_grids(airfoil_id)%lower(k, 1,:)
            vertex_2 = ib_airfoil_grids(airfoil_id)%lower(k, 2,:)
        end if

        ! inside if y is between the chord side and the surface height interpolated along the segment
        segment_fraction = (x - vertex_1(1))/(vertex_2(1) - vertex_1(1))
        surface_height = vertex_1(2) + segment_fraction*(vertex_2(2) - vertex_1(2))
        is_inside = merge(y <= surface_height, y >= surface_height, y >= 0._wp)

    end function f_is_inside_airfoil

    function f_is_inside_ellipse(x, y, length) result(is_inside)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), intent(in)               :: x, y
        real(wp), dimension(3), intent(in) :: length
        logical                            :: is_inside

        ! Ellipse condition (x/a)^2 + (y/b)^2 <= 1
        is_inside = (x/(0.5_wp*length(1)))**2 + (y/(0.5_wp*length(2)))**2 <= 1._wp

    end function f_is_inside_ellipse

    !> Check if x, y, z lie inside the ellipsoid with full axis lengths length(1:3)
    function f_is_inside_ellipsoid(x, y, z, length) result(is_inside)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), intent(in)               :: x, y, z
        real(wp), dimension(3), intent(in) :: length
        logical                            :: is_inside

        is_inside = (x/(0.5_wp*length(1)))**2 + (y/(0.5_wp*length(2)))**2 + (z/(0.5_wp*length(3)))**2 <= 1._wp

    end function f_is_inside_ellipsoid

    !> Is xyz_local, a point already in the patch frame, inside the patch? Dispatches on the IB patch geometry number.
    function f_is_inside_patch(patch, xyz_local) result(is_inside)

        $:GPU_ROUTINE(parallelism='[seq]')

        type(ib_patch_parameters), intent(in) :: patch
        real(wp), dimension(3), intent(in)    :: xyz_local
        logical                               :: is_inside
        real(wp), dimension(3)                :: length, offset_local

        length = [patch%length_x, patch%length_y, patch%length_z]
        offset_local = xyz_local - patch%centroid_offset

        select case (patch%geometry)
        case (2)  ! circle
            is_inside = f_is_inside_cylinder(xyz_local(1), xyz_local(2), 0._wp, patch%radius, 0._wp)
        case (3, 9)  ! rectangle, cuboid
            is_inside = f_is_inside_cuboid(xyz_local(1), xyz_local(2), xyz_local(3), length)
        case (4)  ! 2D airfoil
            is_inside = f_is_inside_airfoil(offset_local(1), offset_local(2), 0._wp, 0._wp, patch%airfoil_id)
        case (11)  ! 3D airfoil
            is_inside = f_is_inside_airfoil(offset_local(1), offset_local(2), offset_local(3), patch%length_z, patch%airfoil_id)
        case (5, 12)  ! STL model
            is_inside = f_model_is_inside(gpu_ntrs(patch%model_id), patch%model_id, &
                                          & offset_local) > stl_models(patch%model_id)%model_threshold
        case (6)  ! ellipse
            is_inside = f_is_inside_ellipse(xyz_local(1), xyz_local(2), length)
        case (8)  ! sphere
            is_inside = f_is_inside_sphere(xyz_local(1), xyz_local(2), xyz_local(3), patch%radius)
        case (10)  ! cylinder along x
            is_inside = f_is_inside_cylinder(xyz_local(2), xyz_local(3), xyz_local(1), patch%radius, patch%length_x)
        case default
            is_inside = .false.
        end select

    end function f_is_inside_patch

    !> Compute a patch's rotation matrix (patch frame to fluid frame) and its inverse from its angles, z then y then x in 3D
    subroutine s_update_patch_rotation_matrix(patch)

        $:GPU_ROUTINE(parallelism='[seq]')

        type(ib_patch_parameters), intent(inout) :: patch
        real(wp), dimension(3, 3)                :: rotation_x, rotation_y, rotation_z
        real(wp), dimension(3, 3)                :: rotation_xy, rotation  !< x then y rotation, and the full rotation
        real(wp)                                 :: angle
        integer                                  :: i, j

        ! Element stores and explicit products only: constructors, strided sections and matmul/transpose here cost a device
        ! allocation (a heap call on AMD, a garbage-sized launch allocation under NVHPC OpenACC)
        angle = patch%angles(3)
        rotation_z(1, 1) = cos(angle); rotation_z(1, 2) = -sin(angle); rotation_z(1, 3) = 0._wp
        rotation_z(2, 1) = sin(angle); rotation_z(2, 2) = cos(angle); rotation_z(2, 3) = 0._wp
        rotation_z(3, 1) = 0._wp; rotation_z(3, 2) = 0._wp; rotation_z(3, 3) = 1._wp

        if (num_dims == 3) then
            angle = patch%angles(1)
            rotation_x(1, 1) = 1._wp; rotation_x(1, 2) = 0._wp; rotation_x(1, 3) = 0._wp
            rotation_x(2, 1) = 0._wp; rotation_x(2, 2) = cos(angle); rotation_x(2, 3) = -sin(angle)
            rotation_x(3, 1) = 0._wp; rotation_x(3, 2) = sin(angle); rotation_x(3, 3) = cos(angle)

            angle = patch%angles(2)
            rotation_y(1, 1) = cos(angle); rotation_y(1, 2) = 0._wp; rotation_y(1, 3) = sin(angle)
            rotation_y(2, 1) = 0._wp; rotation_y(2, 2) = 1._wp; rotation_y(2, 3) = 0._wp
            rotation_y(3, 1) = -sin(angle); rotation_y(3, 2) = 0._wp; rotation_y(3, 3) = cos(angle)

            ! rotation = (rotation_x rotation_y) rotation_z
            do j = 1, 3
                do i = 1, 3
                    rotation_xy(i, j) = rotation_x(i, 1)*rotation_y(1, j) + rotation_x(i, 2)*rotation_y(2, j) + rotation_x(i, &
                                & 3)*rotation_y(3, j)
                end do
            end do
            do j = 1, 3
                do i = 1, 3
                    rotation(i, j) = rotation_xy(i, 1)*rotation_z(1, j) + rotation_xy(i, 2)*rotation_z(2, j) + rotation_xy(i, &
                             & 3)*rotation_z(3, j)
                end do
            end do
        else
            rotation = rotation_z
        end if

        ! rotation is orthogonal, so its inverse is its transpose
        do j = 1, 3
            do i = 1, 3
                patch%rotation_matrix(i, j) = rotation(i, j)
                patch%rotation_matrix_inverse(i, j) = rotation(j, i)
            end do
        end do

    end subroutine s_update_patch_rotation_matrix

    !> Radius about the patch centroid that holds the whole patch
    subroutine s_get_ib_bound(patch, bound)

        $:GPU_ROUTINE(parallelism='[seq]')

        type(ib_patch_parameters), intent(in) :: patch
        real(wp), intent(out)                 :: bound
        real(wp), dimension(2)                :: x_limits, y_limits, z_limits

        if (patch%geometry == ib_circle .or. patch%geometry == ib_sphere) then
            bound = patch%radius
        else if (patch%geometry == ib_rectangle) then
            bound = 0.5_wp*sqrt(patch%length_x**2 + patch%length_y**2)
        else if (patch%geometry == ib_airfoil_2d .or. patch%geometry == ib_airfoil_3d) then
            bound = ib_airfoil(patch%airfoil_id)%c
        else if (patch%geometry == ib_model_2d) then
            x_limits(1) = stl_bounding_boxes(patch%model_id, 1, 1)
            x_limits(2) = stl_bounding_boxes(patch%model_id, 1, 3)
            y_limits(1) = stl_bounding_boxes(patch%model_id, 2, 1)
            y_limits(2) = stl_bounding_boxes(patch%model_id, 2, 3)

            bound = 0.5_wp*sqrt((x_limits(2) - x_limits(1))**2 + (y_limits(2) - y_limits(1))**2)
        else if (patch%geometry == ib_ellipse) then
            bound = 0.5_wp*max(patch%length_x, patch%length_y)
        else if (patch%geometry == ib_ellipsoid) then
            bound = 0.5_wp*max(patch%length_x, patch%length_y, patch%length_z)
        else if (patch%geometry == ib_cuboid) then
            bound = 0.5_wp*sqrt(patch%length_x**2 + patch%length_y**2 + patch%length_z**2)
        else if (patch%geometry == ib_cylinder) then
            bound = sqrt(patch%radius**2 + patch%length_x**2)
        else if (patch%geometry == ib_model_3d) then
            ! Local-space bounding box extents (min=1, max=2 in the third index)
            x_limits(1) = stl_bounding_boxes(patch%model_id, 1, 1) + patch%centroid_offset(1)
            x_limits(2) = stl_bounding_boxes(patch%model_id, 1, 3) + patch%centroid_offset(1)
            y_limits(1) = stl_bounding_boxes(patch%model_id, 2, 1) + patch%centroid_offset(2)
            y_limits(2) = stl_bounding_boxes(patch%model_id, 2, 3) + patch%centroid_offset(2)
            z_limits(1) = stl_bounding_boxes(patch%model_id, 3, 1) + patch%centroid_offset(3)
            z_limits(2) = stl_bounding_boxes(patch%model_id, 3, 3) + patch%centroid_offset(3)

            bound = 0.5_wp*sqrt((x_limits(2) - x_limits(1))**2 + (y_limits(2) - y_limits(1))**2 + (z_limits(2) - z_limits(1))**2)
        end if

    end subroutine s_get_ib_bound

    !> World-space axis-aligned bounding box of an IB patch centred at center: an STL model's local box (shifted by centroid_offset)
    !! rotated corner by corner, the bounding radius for every other geometry.
    subroutine s_get_ib_aabb(patch, center, bbox_min, bbox_max)

        $:GPU_ROUTINE(parallelism='[seq]')

        type(ib_patch_parameters), intent(in) :: patch
        real(wp), dimension(3), intent(in)    :: center
        real(wp), dimension(3), intent(out)   :: bbox_min, bbox_max
        real(wp), dimension(3)                :: world_corner, local_corner
        real(wp), dimension(2)                :: x_limits, y_limits, z_limits
        real(wp)                              :: bound
        integer                               :: corner_x, corner_y, corner_z, dim

        if (patch%geometry == ib_model_2d .or. patch%geometry == ib_model_3d) then
            ! local box extents (min = 1, max = 3 in the third index); a 2D model's corners sit at z = 0
            x_limits(1) = stl_bounding_boxes(patch%model_id, 1, 1) + patch%centroid_offset(1)
            x_limits(2) = stl_bounding_boxes(patch%model_id, 1, 3) + patch%centroid_offset(1)
            y_limits(1) = stl_bounding_boxes(patch%model_id, 2, 1) + patch%centroid_offset(2)
            y_limits(2) = stl_bounding_boxes(patch%model_id, 2, 3) + patch%centroid_offset(2)
            z_limits = 0._wp
            if (patch%geometry == ib_model_3d) then
                z_limits(1) = stl_bounding_boxes(patch%model_id, 3, 1) + patch%centroid_offset(3)
                z_limits(2) = stl_bounding_boxes(patch%model_id, 3, 3) + patch%centroid_offset(3)
            end if
            bbox_min = 1e12
            bbox_max = -1e12
            do corner_x = 1, 2
                do corner_y = 1, 2
                    do corner_z = 1, 2
                        local_corner(1) = x_limits(corner_x); local_corner(2) = y_limits(corner_y)
                        local_corner(3) = z_limits(corner_z)
                        ! Explicit products: this matmul, once inlined into a target region, crashes ifx 2026.1 at -O1+
                        do dim = 1, 3
                            world_corner(dim) = patch%rotation_matrix(dim, 1)*local_corner(1) + patch%rotation_matrix(dim, &
                                         & 2)*local_corner(2) + patch%rotation_matrix(dim, 3)*local_corner(3) + center(dim)
                        end do
                        bbox_min = min(bbox_min, world_corner)
                        bbox_max = max(bbox_max, world_corner)
                    end do
                end do
            end do
        else
            call s_get_ib_bound(patch, bound)
            bbox_min = center - bound
            bbox_max = center + bound
        end if

    end subroutine s_get_ib_aabb

    !> Build the NACA surface segments of ib_airfoil(airfoil_id) once, with about 10 points per surface_spacing of chord (the same
    !! on every rank). Shared by airfoil IB patches, airfoil initial-condition patches and airfoil-shaped particle clouds.
    subroutine s_build_airfoil_grid(airfoil_id, surface_spacing)

        integer, intent(in)  :: airfoil_id
        real(wp), intent(in) :: surface_spacing
        integer              :: j, num_points
        real(wp)             :: chord, max_camber_position, max_camber, max_thickness
        real(wp)             :: x_over_chord, camber, camber_slope, half_thickness, upper_x, upper_y, lower_x, lower_y
        real(wp)             :: sin_camber_angle, cos_camber_angle
        real(wp)             :: edge(1:2)  !< segment vector from vertex 1 to vertex 2

        chord = ib_airfoil(airfoil_id)%c
        max_camber_position = ib_airfoil(airfoil_id)%p
        max_camber = ib_airfoil(airfoil_id)%m
        max_thickness = ib_airfoil(airfoil_id)%t

        num_points = int(10._wp*chord/surface_spacing) + 1

        ! Np is set with the allocation, so a later call with another spacing cannot desize a built grid
        if (.not. allocated(ib_airfoil_grids(airfoil_id)%upper)) then
            ib_airfoil_grids(airfoil_id)%Np = num_points
            $:GPU_UPDATE(device='[ib_airfoil_grids(airfoil_id)%Np]')
            @:ALLOCATE(ib_airfoil_grids(airfoil_id)%upper(1:num_points - 1, 1:3, 1:2))
            @:ALLOCATE(ib_airfoil_grids(airfoil_id)%lower(1:num_points - 1, 1:3, 1:2))

            ! segments run from the leading edge to the trailing edge
            ib_airfoil_grids(airfoil_id)%upper(1, 1,:) = 0._wp
            ib_airfoil_grids(airfoil_id)%lower(1, 1,:) = 0._wp

            do j = 1, num_points - 2
                ! cosine spacing clusters points at the leading and trailing edges, Katz & Plotkin (2001)
                ! "Low-Speed Aerodynamics", 2nd ed., Cambridge University Press
                x_over_chord = 0.5_wp*(1._wp - cos(pi*real(j, wp)/real(num_points - 1, wp)))
                ! NACA 4-digit camber line and thickness, Jacobs, Ward & Pinkerton (1933) NACA Report 460
                if (x_over_chord <= max_camber_position) then
                    camber = (max_camber/max_camber_position**2)*(2*max_camber_position*x_over_chord - x_over_chord**2)
                    camber_slope = (2*max_camber/max_camber_position**2)*(max_camber_position - x_over_chord)
                else
                    camber = (max_camber/(1 - max_camber_position)**2)*(1 - 2*max_camber_position &
                              & + 2*max_camber_position*x_over_chord - x_over_chord**2)
                    camber_slope = (2*max_camber/(1 - max_camber_position)**2)*(max_camber_position - x_over_chord)
                end if

                half_thickness = (5._wp*max_thickness)*(0.2969_wp*x_over_chord**0.5_wp - 0.126_wp*x_over_chord &
                                  & - 0.3516_wp*x_over_chord**2._wp + 0.2843_wp*x_over_chord**3 - 0.1015_wp*x_over_chord**4)
                sin_camber_angle = camber_slope/(1 + camber_slope**2)**0.5_wp
                cos_camber_angle = 1/(1 + camber_slope**2)**0.5_wp

                upper_x = (x_over_chord - half_thickness*sin_camber_angle)*chord
                upper_y = (camber + half_thickness*cos_camber_angle)*chord
                lower_x = (x_over_chord + half_thickness*sin_camber_angle)*chord
                lower_y = (camber - half_thickness*cos_camber_angle)*chord

                ! each surface point ends segment j and starts segment j + 1
                ib_airfoil_grids(airfoil_id)%upper(j, 2,:) = [upper_x, upper_y]
                ib_airfoil_grids(airfoil_id)%upper(j + 1, 1,:) = [upper_x, upper_y]
                ib_airfoil_grids(airfoil_id)%lower(j, 2,:) = [lower_x, lower_y]
                ib_airfoil_grids(airfoil_id)%lower(j + 1, 1,:) = [lower_x, lower_y]
            end do

            ib_airfoil_grids(airfoil_id)%upper(num_points - 1, 2,:) = [chord, 0._wp]
            ib_airfoil_grids(airfoil_id)%lower(num_points - 1, 2,:) = [chord, 0._wp]

            ! outward unit normals: left of the edge on the upper surface, right of it on the lower
            do j = 1, num_points - 1
                edge = ib_airfoil_grids(airfoil_id)%upper(j, 2,:) - ib_airfoil_grids(airfoil_id)%upper(j, 1,:)
                ib_airfoil_grids(airfoil_id)%upper(j, 3,:) = [-edge(2), edge(1)]/norm2(edge)
                edge = ib_airfoil_grids(airfoil_id)%lower(j, 2,:) - ib_airfoil_grids(airfoil_id)%lower(j, 1,:)
                ib_airfoil_grids(airfoil_id)%lower(j, 3,:) = [edge(2), -edge(1)]/norm2(edge)
            end do

            $:GPU_UPDATE(device='[ib_airfoil_grids(airfoil_id)%upper, ib_airfoil_grids(airfoil_id)%lower]')
        end if

    end subroutine s_build_airfoil_grid

end module m_patch_geometries
