!>
!!@file
!! @brief Contains module m_compute_levelset

#:include 'macros.fpp'

!> @brief Computes signed-distance level-set fields and surface normals for immersed-boundary patch geometries
module m_compute_levelset

    use m_ib_patches
    use m_model
    use m_derived_types
    use m_global_parameters
    use m_mpi_proxy
    use m_helper_basic

    implicit none

    private; public :: s_apply_levelset

contains

    !> Dispatch level-set distance and normal computations for all ghost points based on patch geometry type
    impure subroutine s_apply_levelset(gps, num_gps)

        type(ghost_point), dimension(:), intent(inout) :: gps
        integer, intent(in)                            :: num_gps
        integer                                        :: i, patch_id, patch_geometry

        ! no kernel over a zero-size patch_ib map: a rank can hold no patch after a handoff

        if (num_ibs == 0) return

        !  3D Patch Geometries

        if (p > 0) then
            $:GPU_PARALLEL_LOOP(private='[i, patch_id, patch_geometry]', copy='[gps]', &
                                & copyin='[patch_ib(1:num_ibs), ib_airfoil, ib_airfoil_grids]')
            do i = 1, num_gps
                patch_id = gps(i)%ib_patch_id
                patch_geometry = patch_ib(patch_id)%geometry

                if (patch_geometry == ib_sphere) then
                    call s_sphere_levelset(gps(i))
                else if (patch_geometry == ib_cuboid) then
                    call s_cuboid_levelset(gps(i))
                else if (patch_geometry == ib_cylinder) then
                    call s_cylinder_levelset(gps(i))
                else if (patch_geometry == ib_airfoil_3d) then
                    call s_3d_airfoil_levelset(gps(i))
                else if (patch_geometry == ib_model_3d) then
                    call s_model_levelset(gps(i))
                else if (patch_geometry == ib_ellipsoid) then
                    call s_ellipsoid_levelset(gps(i))
                end if
            end do
            $:END_GPU_PARALLEL_LOOP()

            ! 2D Patch Geometries
        else if (n > 0) then
            $:GPU_PARALLEL_LOOP(private='[i, patch_id, patch_geometry]', copy='[gps]', &
                                & copyin='[patch_ib(1:num_ibs), ib_airfoil, ib_airfoil_grids]')
            do i = 1, num_gps
                patch_id = gps(i)%ib_patch_id
                patch_geometry = patch_ib(patch_id)%geometry

                if (patch_geometry == ib_circle) then
                    call s_circle_levelset(gps(i))
                else if (patch_geometry == ib_rectangle) then
                    call s_rectangle_levelset(gps(i))
                else if (patch_geometry == ib_airfoil_2d) then
                    call s_airfoil_levelset(gps(i))
                else if (patch_geometry == ib_model_2d) then
                    call s_model_levelset(gps(i))
                else if (patch_geometry == ib_ellipse) then
                    call s_ellipse_levelset(gps(i))
                end if
            end do
            $:END_GPU_PARALLEL_LOOP()
        end if

    end subroutine s_apply_levelset

    !> Compute the signed distance and outward normal from a ghost point to a circular immersed boundary
    subroutine s_circle_levelset(gp)

        $:GPU_ROUTINE(parallelism='[seq]')

        type(ghost_point), intent(inout) :: gp
        real(wp)                         :: radius, dist
        real(wp), dimension(3)           :: dist_vec
        integer                          :: i, j, ib_patch_id  !< Loop index variables
        ib_patch_id = gp%ib_patch_id
        i = gp%loc(1)
        j = gp%loc(2)

        radius = patch_ib(ib_patch_id)%radius

        dist_vec(1) = x_cc(i) - (patch_ib(ib_patch_id)%x_centroid + real(gp%x_periodicity, &
                 & wp)*(glb_bounds(1)%end - glb_bounds(1)%beg))
        dist_vec(2) = y_cc(j) - (patch_ib(ib_patch_id)%y_centroid + real(gp%y_periodicity, &
                 & wp)*(glb_bounds(2)%end - glb_bounds(2)%beg))
        dist_vec(3) = 0._wp
        dist = sqrt(sum(dist_vec**2))

        gp%levelset = dist - radius
        if (f_approx_equal(dist, 0._wp)) then
            dist_vec = 0._wp
        else
            dist_vec = dist_vec/dist
        end if
        call s_store_normal(gp, dist_vec)

    end subroutine s_circle_levelset

    !> Compute the signed distance and outward normal from a ghost point to a 2D NACA airfoil surface
    subroutine s_airfoil_levelset(gp)

        $:GPU_ROUTINE(parallelism='[seq]')

        type(ghost_point), intent(inout) :: gp
        real(wp)                         :: distance
        integer                          :: airfoil_id
        real(wp), dimension(1:3)         :: xy_local, offset, normals  !< x and y coordinates in local IB frame
        real(wp), dimension(1:2)         :: center
        real(wp), dimension(1:3,1:3)     :: rotation, inverse_rotation
        integer                          :: i, j, ib_patch_id          !< Loop index variables
        ib_patch_id = gp%ib_patch_id
        i = gp%loc(1)
        j = gp%loc(2)

        airfoil_id = patch_ib(ib_patch_id)%airfoil_id
        center(1) = patch_ib(ib_patch_id)%x_centroid + real(gp%x_periodicity, wp)*(glb_bounds(1)%end - glb_bounds(1)%beg)
        center(2) = patch_ib(ib_patch_id)%y_centroid + real(gp%y_periodicity, wp)*(glb_bounds(2)%end - glb_bounds(2)%beg)

        inverse_rotation(:,:) = patch_ib(ib_patch_id)%rotation_matrix_inverse(:,:)
        rotation(:,:) = patch_ib(ib_patch_id)%rotation_matrix(:,:)
        offset(:) = patch_ib(ib_patch_id)%centroid_offset(:)

        xy_local(1) = x_cc(i) - center(1); xy_local(2) = y_cc(j) - center(2); xy_local(3) = 0._wp  ! frame centered on IB
        call s_rotate(inverse_rotation, xy_local)  ! rotate the frame into the IB's coordinate
        xy_local = xy_local - offset  ! airfoils are a patch that require a centroid offset

        call s_airfoil_distance_normals(airfoil_id, xy_local, normals, distance)
        gp%levelset = distance
        call s_store_rotated_normal(gp, rotation, normals)  ! convert the normal vector back to global grid coordinates

    end subroutine s_airfoil_levelset

    !> Compute the signed distance and outward normal from a ghost point to a 3D extruded airfoil surface
    subroutine s_3d_airfoil_levelset(gp)

        $:GPU_ROUTINE(parallelism='[seq]')

        type(ghost_point), intent(inout) :: gp
        real(wp)                         :: dist_surf, dist_side
        integer                          :: airfoil_id
        real(wp)                         :: lz, z_max, z_min
        real(wp), dimension(1:3)         :: xyz_local, center, offset, normal  !< x, y, z coordinates in local IB frame
        real(wp), dimension(1:3)         :: surface_normals
        real(wp), dimension(1:3,1:3)     :: rotation, inverse_rotation
        integer                          :: i, j, l, ib_patch_id               !< Loop index variables
        ib_patch_id = gp%ib_patch_id
        i = gp%loc(1)
        j = gp%loc(2)
        l = gp%loc(3)

        airfoil_id = patch_ib(ib_patch_id)%airfoil_id
        center(1) = patch_ib(ib_patch_id)%x_centroid + real(gp%x_periodicity, wp)*(glb_bounds(1)%end - glb_bounds(1)%beg)
        center(2) = patch_ib(ib_patch_id)%y_centroid + real(gp%y_periodicity, wp)*(glb_bounds(2)%end - glb_bounds(2)%beg)
        center(3) = patch_ib(ib_patch_id)%z_centroid + real(gp%z_periodicity, wp)*(glb_bounds(3)%end - glb_bounds(3)%beg)

        lz = patch_ib(ib_patch_id)%length_z
        inverse_rotation(:,:) = patch_ib(ib_patch_id)%rotation_matrix_inverse(:,:)
        rotation(:,:) = patch_ib(ib_patch_id)%rotation_matrix(:,:)
        offset(:) = patch_ib(ib_patch_id)%centroid_offset(:)

        z_max = lz/2
        z_min = -lz/2

        xyz_local(1) = x_cc(i) - center(1); xyz_local(2) = y_cc(j) - center(2); xyz_local(3) = z_cc(l) - center(3)
        call s_rotate(inverse_rotation, xyz_local)  ! rotate the frame into the IB's coordinates
        xyz_local = xyz_local - offset  ! airfoils are a patch that require a centroid offset

        call s_airfoil_distance_normals(airfoil_id, xyz_local, surface_normals, dist_surf)

        dist_side = min(abs(xyz_local(3) - z_min), abs(z_max - xyz_local(3)))

        if (dist_side < dist_surf) then
            gp%levelset = dist_side
            normal = 0._wp
            if (f_approx_equal(dist_side, abs(xyz_local(3) - z_min))) then
                normal(3) = -1._wp
            else
                normal(3) = 1._wp
            end if
            call s_store_rotated_normal(gp, rotation, normal)
        else
            gp%levelset = dist_surf
            call s_store_rotated_normal(gp, rotation, surface_normals)
        end if

    end subroutine s_3d_airfoil_levelset

    !> @brief Distance and outward normal from a point in the airfoil frame to the surface
    subroutine s_airfoil_distance_normals(airfoil_id, point, normals, distance)

        $:GPU_ROUTINE(parallelism='[seq]')

        integer, intent(in)                   :: airfoil_id
        real(wp), dimension(1:3), intent(in)  :: point
        real(wp), dimension(1:3), intent(out) :: normals
        real(wp), intent(out)                 :: distance
        integer                               :: num_segments
        real(wp)                              :: lower_distance, upper_distance
        real(wp), dimension(3)                :: lower_normal, upper_normal

        ! test the STLs for the upper and lower segment of the array
        num_segments = ib_airfoil_grids(airfoil_id)%Np - 1
        call s_distance_normals_2D(ib_airfoil_grids(airfoil_id)%lower, num_segments, point, lower_normal, lower_distance)
        call s_distance_normals_2D(ib_airfoil_grids(airfoil_id)%upper, num_segments, point, upper_normal, upper_distance)

        ! return the distance and normal of whichever surface is closer
        if (lower_distance <= upper_distance) then
            distance = lower_distance
            normals = lower_normal
        else
            distance = upper_distance
            normals = upper_normal
        end if

    end subroutine s_airfoil_distance_normals

    !> Compute the signed distance and outward normal from a ghost point to a 2D rectangle
    subroutine s_rectangle_levelset(gp)

        $:GPU_ROUTINE(parallelism='[seq]')

        type(ghost_point), intent(inout) :: gp
        real(wp)                         :: top_right(2), bottom_left(2)
        real(wp)                         :: min_dist
        real(wp)                         :: side_dists(4)
        real(wp)                         :: length_x, length_y
        real(wp), dimension(1:3)         :: xy_local, dist_vec  !< x and y coordinates in local IB frame
        real(wp), dimension(2)           :: center              !< x and y coordinates in local IB frame
        real(wp), dimension(1:3,1:3)     :: rotation, inverse_rotation
        integer                          :: i, j, k             !< Loop index variables
        integer                          :: idx                 !< Shortest path direction indicator
        integer                          :: ib_patch_id         !< patch ID
        ib_patch_id = gp%ib_patch_id
        i = gp%loc(1)
        j = gp%loc(2)

        length_x = patch_ib(ib_patch_id)%length_x
        length_y = patch_ib(ib_patch_id)%length_y
        center(1) = patch_ib(ib_patch_id)%x_centroid + real(gp%x_periodicity, wp)*(glb_bounds(1)%end - glb_bounds(1)%beg)
        center(2) = patch_ib(ib_patch_id)%y_centroid + real(gp%y_periodicity, wp)*(glb_bounds(2)%end - glb_bounds(2)%beg)
        inverse_rotation(:,:) = patch_ib(ib_patch_id)%rotation_matrix_inverse(:,:)
        rotation(:,:) = patch_ib(ib_patch_id)%rotation_matrix(:,:)

        top_right(1) = length_x/2
        top_right(2) = length_y/2
        bottom_left(1) = -length_x/2
        bottom_left(2) = -length_y/2

        ! convert grid to local coordinates
        xy_local(1) = x_cc(i) - center(1); xy_local(2) = y_cc(j) - center(2); xy_local(3) = 0._wp
        call s_rotate(inverse_rotation, xy_local)

        side_dists(1) = bottom_left(1) - xy_local(1)
        side_dists(2) = top_right(1) - xy_local(1)
        side_dists(3) = bottom_left(2) - xy_local(2)
        side_dists(4) = top_right(2) - xy_local(2)
        min_dist = side_dists(1)
        idx = 1

        do k = 2, 4
            if (abs(side_dists(k)) < abs(min_dist)) then
                idx = k
                min_dist = side_dists(idx)
            end if
        end do

        gp%levelset = side_dists(idx)
        dist_vec = 0._wp
        if (.not. f_approx_equal(side_dists(idx), 0._wp)) then
            if (idx == 1 .or. idx == 2) then
                ! vector points along the x axis
                dist_vec(1) = side_dists(idx)/abs(side_dists(idx))
            else
                ! vector points along the y axis
                dist_vec(2) = side_dists(idx)/abs(side_dists(idx))
            end if
            ! convert the normal vector back into the global coordinate system
            call s_store_rotated_normal(gp, rotation, dist_vec)
        else
            dist_vec = 0._wp
            call s_store_normal(gp, dist_vec)
        end if

    end subroutine s_rectangle_levelset

    !> Compute the signed distance and outward normal from a ghost point to an elliptical immersed boundary
    subroutine s_ellipse_levelset(gp)

        $:GPU_ROUTINE(parallelism='[seq]')

        type(ghost_point), intent(inout) :: gp
        real(wp)                         :: ellipse_coeffs(2)        !< a and b in the ellipse equation
        real(wp)                         :: quadratic_coeffs(3)      !< A, B, C in the quadratic equation to compute levelset
        real(wp)                         :: length_x, length_y
        real(wp), dimension(1:3)         :: xy_local, normal_vector  !< x and y coordinates in local IB frame
        real(wp), dimension(2)           :: center                   !< x and y coordinates in local IB frame
        real(wp), dimension(1:3,1:3)     :: rotation, inverse_rotation
        integer                          :: i, j                     !< Loop index variables
        integer                          :: ib_patch_id              !< patch ID
        ib_patch_id = gp%ib_patch_id
        i = gp%loc(1)
        j = gp%loc(2)

        length_x = patch_ib(ib_patch_id)%length_x
        length_y = patch_ib(ib_patch_id)%length_y
        center(1) = patch_ib(ib_patch_id)%x_centroid + real(gp%x_periodicity, wp)*(glb_bounds(1)%end - glb_bounds(1)%beg)
        center(2) = patch_ib(ib_patch_id)%y_centroid + real(gp%y_periodicity, wp)*(glb_bounds(2)%end - glb_bounds(2)%beg)
        inverse_rotation(:,:) = patch_ib(ib_patch_id)%rotation_matrix_inverse(:,:)
        rotation(:,:) = patch_ib(ib_patch_id)%rotation_matrix(:,:)

        ellipse_coeffs(1) = 0.5_wp*length_x
        ellipse_coeffs(2) = 0.5_wp*length_y

        xy_local(1) = x_cc(i) - center(1); xy_local(2) = y_cc(j) - center(2); xy_local(3) = 0._wp
        call s_rotate(inverse_rotation, xy_local)

        normal_vector = xy_local
        ! get the normal direction via the coordinate transformation method
        normal_vector(2) = normal_vector(2)*(ellipse_coeffs(1)/ellipse_coeffs(2))**2._wp
        normal_vector = normal_vector/sqrt(dot_product(normal_vector, normal_vector))  ! normalize the vector
        call s_store_rotated_normal(gp, rotation, normal_vector)  ! save after rotating the vector to the global frame

        ! use the normal vector to set up the quadratic equation for the levelset, using A, B, and C in indices 1, 2, and 3
        quadratic_coeffs(1) = (normal_vector(1)/ellipse_coeffs(1))**2 + (normal_vector(2)/ellipse_coeffs(2))**2
        quadratic_coeffs(2) = 2._wp*((xy_local(1)*normal_vector(1)/(ellipse_coeffs(1)**2)) + (xy_local(2)*normal_vector(2) &
                         & /(ellipse_coeffs(2)**2)))
        quadratic_coeffs(3) = (xy_local(1)/ellipse_coeffs(1))**2._wp + (xy_local(2)/ellipse_coeffs(2))**2._wp - 1._wp

        ! compute the levelset with the quadratic equation [ -B + sqrt(B^2 - 4AC) ] / 2A
        gp%levelset = -0.5_wp*(-quadratic_coeffs(2) + sqrt(quadratic_coeffs(2)**2._wp - 4._wp*quadratic_coeffs(1) &
                               & *quadratic_coeffs(3)))/quadratic_coeffs(1)

    end subroutine s_ellipse_levelset

    !> Signed distance and outward normal from a ghost point to an ellipsoidal immersed boundary, as for the ellipse: the normal is
    !! the gradient of the implicit surface at the ghost point and the distance is taken along it to the surface
    subroutine s_ellipsoid_levelset(gp)

        $:GPU_ROUTINE(parallelism='[seq]')

        type(ghost_point), intent(inout) :: gp
        real(wp), dimension(3)           :: semi, xyz_local, nrm, center
        real(wp)                         :: qa, qb, qc  !< A, B, C of the quadratic for the distance along nrm
        integer                          :: ib_patch_id

        ib_patch_id = gp%ib_patch_id
        semi(1) = 0.5_wp*patch_ib(ib_patch_id)%length_x; semi(2) = 0.5_wp*patch_ib(ib_patch_id)%length_y
        semi(3) = 0.5_wp*patch_ib(ib_patch_id)%length_z
        center(1) = patch_ib(ib_patch_id)%x_centroid + real(gp%x_periodicity, wp)*(glb_bounds(1)%end - glb_bounds(1)%beg)
        center(2) = patch_ib(ib_patch_id)%y_centroid + real(gp%y_periodicity, wp)*(glb_bounds(2)%end - glb_bounds(2)%beg)
        center(3) = patch_ib(ib_patch_id)%z_centroid + real(gp%z_periodicity, wp)*(glb_bounds(3)%end - glb_bounds(3)%beg)

        xyz_local(1) = x_cc(gp%loc(1)) - center(1); xyz_local(2) = y_cc(gp%loc(2)) - center(2)
        xyz_local(3) = z_cc(gp%loc(3)) - center(3)
        call s_rotate(patch_ib(ib_patch_id)%rotation_matrix_inverse, xyz_local)

        nrm = xyz_local/semi**2
        if (f_approx_equal(sqrt(dot_product(nrm, nrm)), 0._wp)) then
            nrm(1) = 1._wp; nrm(2) = 0._wp; nrm(3) = 0._wp
        end if
        nrm = nrm/sqrt(dot_product(nrm, nrm))
        call s_store_rotated_normal(gp, patch_ib(ib_patch_id)%rotation_matrix, nrm)

        ! xyz_local + t nrm on the surface: qa t^2 + qb t + qc = 0, qc < 0 inside; the levelset is -t
        qa = sum((nrm/semi)**2)
        qb = 2._wp*sum(xyz_local*nrm/semi**2)
        qc = sum((xyz_local/semi)**2) - 1._wp
        gp%levelset = -0.5_wp*(-qb + sqrt(qb**2 - 4._wp*qa*qc))/qa

    end subroutine s_ellipsoid_levelset

    !> Compute the signed distance and outward normal from a ghost point to a cuboid immersed boundary
    subroutine s_cuboid_levelset(gp)

        $:GPU_ROUTINE(parallelism='[seq]')

        type(ghost_point), intent(inout) :: gp
        real(wp)                         :: Right, Left, Bottom, Top, Front, Back
        real(wp)                         :: min_dist
        real(wp)                         :: dist_left, dist_right, dist_bottom, dist_top, dist_back, dist_front
        real(wp), dimension(3)           :: center
        real(wp)                         :: length_x, length_y, length_z
        real(wp), dimension(1:3)         :: xyz_local, dist_vec  !< x and y coordinates in local IB frame
        real(wp), dimension(1:3,1:3)     :: rotation, inverse_rotation
        integer                          :: i, j, k              !< Loop index variables
        integer                          :: ib_patch_id          !< patch ID
        ib_patch_id = gp%ib_patch_id
        i = gp%loc(1)
        j = gp%loc(2)
        k = gp%loc(3)

        length_x = patch_ib(ib_patch_id)%length_x
        length_y = patch_ib(ib_patch_id)%length_y
        length_z = patch_ib(ib_patch_id)%length_z

        center(1) = patch_ib(ib_patch_id)%x_centroid + real(gp%x_periodicity, wp)*(glb_bounds(1)%end - glb_bounds(1)%beg)
        center(2) = patch_ib(ib_patch_id)%y_centroid + real(gp%y_periodicity, wp)*(glb_bounds(2)%end - glb_bounds(2)%beg)
        center(3) = patch_ib(ib_patch_id)%z_centroid + real(gp%z_periodicity, wp)*(glb_bounds(3)%end - glb_bounds(3)%beg)

        inverse_rotation(:,:) = patch_ib(ib_patch_id)%rotation_matrix_inverse(:,:)
        rotation(:,:) = patch_ib(ib_patch_id)%rotation_matrix(:,:)

        Right = length_x/2
        Left = -length_x/2
        Top = length_y/2
        Bottom = -length_y/2
        Front = length_z/2
        Back = -length_z/2

        xyz_local(1) = x_cc(i) - center(1); xyz_local(2) = y_cc(j) - center(2); xyz_local(3) = z_cc(k) - center(3)  ! IB frame
        call s_rotate(inverse_rotation, xyz_local)  ! rotate the frame into the IB's coordinate

        dist_left = Left - xyz_local(1)
        dist_right = xyz_local(1) - Right
        dist_bottom = Bottom - xyz_local(2)
        dist_top = xyz_local(2) - Top
        dist_back = Back - xyz_local(3)
        dist_front = xyz_local(3) - Front

        min_dist = min(abs(dist_left), abs(dist_right), abs(dist_bottom), abs(dist_top), abs(dist_back), abs(dist_front))
        dist_vec = 0._wp

        if (f_approx_equal(min_dist, abs(dist_left))) then
            gp%levelset = dist_left
            if (.not. f_approx_equal(dist_left, 0._wp)) then
                dist_vec(1) = dist_left/abs(dist_left)
            end if
        else if (f_approx_equal(min_dist, abs(dist_right))) then
            gp%levelset = dist_right
            if (.not. f_approx_equal(dist_right, 0._wp)) then
                dist_vec(1) = -dist_right/abs(dist_right)
            end if
        else if (f_approx_equal(min_dist, abs(dist_bottom))) then
            gp%levelset = dist_bottom
            if (.not. f_approx_equal(dist_bottom, 0._wp)) then
                dist_vec(2) = dist_bottom/abs(dist_bottom)
            end if
        else if (f_approx_equal(min_dist, abs(dist_top))) then
            gp%levelset = dist_top
            if (.not. f_approx_equal(dist_top, 0._wp)) then
                dist_vec(2) = -dist_top/abs(dist_top)
            end if
        else if (f_approx_equal(min_dist, abs(dist_back))) then
            gp%levelset = dist_back
            if (.not. f_approx_equal(dist_back, 0._wp)) then
                dist_vec(3) = dist_back/abs(dist_back)
            end if
        else if (f_approx_equal(min_dist, abs(dist_front))) then
            gp%levelset = dist_front
            if (.not. f_approx_equal(dist_front, 0._wp)) then
                dist_vec(3) = -dist_front/abs(dist_front)
            end if
        end if

        call s_store_rotated_normal(gp, rotation, dist_vec)

    end subroutine s_cuboid_levelset

    !> Compute the signed distance and outward normal from a ghost point to a spherical immersed boundary
    subroutine s_sphere_levelset(gp)

        $:GPU_ROUTINE(parallelism='[seq]')

        type(ghost_point), intent(inout) :: gp
        real(wp)                         :: radius, dist
        real(wp), dimension(3)           :: dist_vec, center, periodicity
        integer                          :: i, j, k, ib_patch_id  !< Loop index variables
        ib_patch_id = gp%ib_patch_id
        i = gp%loc(1)
        j = gp%loc(2)
        k = gp%loc(3)

        radius = patch_ib(ib_patch_id)%radius
        periodicity(1) = real(gp%x_periodicity, wp)*(glb_bounds(1)%end - glb_bounds(1)%beg)
        periodicity(2) = real(gp%y_periodicity, wp)*(glb_bounds(2)%end - glb_bounds(2)%beg)
        periodicity(3) = real(gp%z_periodicity, wp)*(glb_bounds(3)%end - glb_bounds(3)%beg)
        center(1) = patch_ib(ib_patch_id)%x_centroid
        center(2) = patch_ib(ib_patch_id)%y_centroid
        center(3) = patch_ib(ib_patch_id)%z_centroid
        center = center + periodicity

        dist_vec(1) = x_cc(i) - center(1)
        dist_vec(2) = y_cc(j) - center(2)
        dist_vec(3) = z_cc(k) - center(3)
        dist = sqrt(sum(dist_vec**2))
        gp%levelset = dist - radius
        if (f_approx_equal(dist, 0._wp)) then
            dist_vec(1) = 1._wp; dist_vec(2) = 0._wp; dist_vec(3) = 0._wp
        else
            dist_vec = dist_vec/dist
        end if
        call s_store_normal(gp, dist_vec)

    end subroutine s_sphere_levelset

    !> Compute the signed distance and outward normal from a ghost point to a cylindrical immersed boundary
    subroutine s_cylinder_levelset(gp)

        $:GPU_ROUTINE(parallelism='[seq]')

        type(ghost_point), intent(inout) :: gp
        real(wp)                         :: radius
        real(wp), dimension(3)           :: dist_sides_vec, dist_surface_vec, length, surf_vec
        real(wp), dimension(2)           :: boundary
        real(wp)                         :: dist_side, dist_surface, side_pos, surf_dist
        integer                          :: i, j, k            !< Loop index variables
        integer                          :: ib_patch_id        !< patch ID
        real(wp), dimension(1:3)         :: xyz_local, center  !< x and y coordinates in local IB frame
        real(wp), dimension(1:3,1:3)     :: rotation, inverse_rotation

        ib_patch_id = gp%ib_patch_id
        i = gp%loc(1)
        j = gp%loc(2)
        k = gp%loc(3)

        radius = patch_ib(ib_patch_id)%radius
        center(1) = patch_ib(ib_patch_id)%x_centroid + real(gp%x_periodicity, wp)*(glb_bounds(1)%end - glb_bounds(1)%beg)
        center(2) = patch_ib(ib_patch_id)%y_centroid + real(gp%y_periodicity, wp)*(glb_bounds(2)%end - glb_bounds(2)%beg)
        center(3) = patch_ib(ib_patch_id)%z_centroid + real(gp%z_periodicity, wp)*(glb_bounds(3)%end - glb_bounds(3)%beg)
        length(1) = patch_ib(ib_patch_id)%length_x
        length(2) = patch_ib(ib_patch_id)%length_y
        length(3) = patch_ib(ib_patch_id)%length_z

        inverse_rotation(:,:) = patch_ib(ib_patch_id)%rotation_matrix_inverse(:,:)
        rotation(:,:) = patch_ib(ib_patch_id)%rotation_matrix(:,:)

        if (.not. f_approx_equal(length(1), 0._wp)) then
            boundary(1) = -0.5_wp*length(1)
            boundary(2) = 0.5_wp*length(1)
            dist_sides_vec = 0._wp; dist_sides_vec(1) = 1._wp
            dist_surface_vec = 1._wp; dist_surface_vec(1) = 0._wp
        else if (.not. f_approx_equal(length(2), 0._wp)) then
            boundary(1) = -0.5_wp*length(2)
            boundary(2) = 0.5_wp*length(2)
            dist_sides_vec = 0._wp; dist_sides_vec(2) = 1._wp
            dist_surface_vec = 1._wp; dist_surface_vec(2) = 0._wp
        else if (.not. f_approx_equal(length(3), 0._wp)) then
            boundary(1) = -0.5_wp*length(3)
            boundary(2) = 0.5_wp*length(3)
            dist_sides_vec = 0._wp; dist_sides_vec(3) = 1._wp
            dist_surface_vec = 1._wp; dist_surface_vec(3) = 0._wp
        end if

        xyz_local(1) = x_cc(i) - center(1); xyz_local(2) = y_cc(j) - center(2); xyz_local(3) = z_cc(k) - center(3)  ! IB frame
        call s_rotate(inverse_rotation, xyz_local)  ! rotate the frame into the IB's coordinates

        ! get distance to flat edge of cylinder
        side_pos = dot_product(xyz_local, dist_sides_vec)
        dist_side = min(abs(side_pos - boundary(1)), abs(boundary(2) - side_pos))
        ! get distance to curved side of cylinder
        surf_vec = xyz_local*dist_surface_vec
        surf_dist = sqrt(surf_vec(1)**2 + surf_vec(2)**2 + surf_vec(3)**2)  ! not norm2, which allocates on the device heap
        dist_surface = surf_dist - radius

        if (dist_side < abs(dist_surface)) then
            ! if the closest edge is flat
            gp%levelset = -dist_side
            if (f_approx_equal(dist_side, abs(side_pos - boundary(1)))) then
                surf_vec = -dist_sides_vec
                call s_store_rotated_normal(gp, rotation, surf_vec)
            else
                call s_store_rotated_normal(gp, rotation, dist_sides_vec)
            end if
        else
            gp%levelset = dist_surface
            xyz_local = surf_vec/max(surf_dist, sgm_eps)
            call s_store_rotated_normal(gp, rotation, xyz_local)
        end if

    end subroutine s_cylinder_levelset

    !> The STL patch is a 2/3D geometry that is imported from an STL file.
    subroutine s_model_levelset(gp)

        $:GPU_ROUTINE(parallelism='[seq]')

        type(ghost_point), intent(inout) :: gp
        integer                          :: i, j, k, patch_id, boundary_edge_count
        real(wp), dimension(1:3)         :: center, xyz_local
        real(wp)                         :: normals(1:3)  !< Boundary normal buffer
        real(wp)                         :: distance
        real(wp), dimension(1:3,1:3)     :: inverse_rotation, rotation

        patch_id = gp%ib_patch_id
        i = gp%loc(1)
        j = gp%loc(2)
        k = gp%loc(3)

        ! load in model values via the stl model index
        boundary_edge_count = gpu_boundary_edge_count(patch_ib(patch_id)%model_id)

        center = 0._wp
        if (.not. f_is_default(patch_ib(patch_id)%x_centroid)) center(1) = patch_ib(patch_id)%x_centroid + real(gp%x_periodicity, &
            & wp)*(glb_bounds(1)%end - glb_bounds(1)%beg)
        if (.not. f_is_default(patch_ib(patch_id)%y_centroid)) center(2) = patch_ib(patch_id)%y_centroid + real(gp%y_periodicity, &
            & wp)*(glb_bounds(2)%end - glb_bounds(2)%beg)
        if (p > 0) then
            if (.not. f_is_default(patch_ib(patch_id)%z_centroid)) center(3) = patch_ib(patch_id)%z_centroid &
                & + real(gp%z_periodicity, wp)*(glb_bounds(3)%end - glb_bounds(3)%beg)
        end if

        inverse_rotation(:,:) = patch_ib(patch_id)%rotation_matrix_inverse(:,:)
        rotation(:,:) = patch_ib(patch_id)%rotation_matrix(:,:)

        ! determine where we are located in space
        xyz_local(1) = x_cc(i) - center(1); xyz_local(2) = y_cc(j) - center(2); xyz_local(3) = 0._wp
        if (p > 0) then
            xyz_local(3) = z_cc(k) - center(3)
        end if
        call s_rotate(inverse_rotation, xyz_local)
        ! match the marker test in s_apply_ib_patches, which subtracts the offset too
        xyz_local = xyz_local - patch_ib(patch_id)%centroid_offset

        ! 3D models
        if (p > 0) then
            ! Get the boundary normals and shortest distance between the cell center and the model boundary
            call s_distance_normals_3D(gpu_ntrs(patch_ib(patch_id)%model_id), patch_ib(patch_id)%model_id, xyz_local, normals, &
                                       & distance)

            ! Get the shortest distance between the cell center and the model boundary
            gp%levelset = distance
            gp%levelset = -abs(gp%levelset)

            ! Assign the levelset_norm
            call s_store_rotated_normal(gp, rotation, normals(1:3))
        else
            ! 2D models
            call s_distance_normals_2D(gpu_boundary_v(:,:,:,patch_ib(patch_id)%model_id), boundary_edge_count, xyz_local, &
                                       & normals, distance)
            gp%levelset = -abs(distance)
            call s_store_rotated_normal(gp, rotation, normals(1:3))
        end if

    end subroutine s_model_levelset

    !> gp%levelset_norm = v, stored component by component: an array-valued store into a ghost-point entry inside a GPU kernel is
    !! intermittently overwritten by another thread on AMD GPUs (see s_compute_image_points)
    subroutine s_store_normal(gp, v)

        $:GPU_ROUTINE(parallelism='[seq]')

        type(ghost_point), intent(inout)   :: gp
        real(wp), dimension(3), intent(in) :: v
        integer                            :: d

        do d = 1, 3
            gp%levelset_norm(d) = v(d)
        end do

    end subroutine s_store_normal

    !> v = rotation*v, written out: matmul here, inlined into the levelset kernels, crashes ifx 2026.1 at -O1 and above
    subroutine s_rotate(rotation, v)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), dimension(3, 3), intent(in) :: rotation
        real(wp), dimension(3), intent(inout) :: v
        real(wp), dimension(3)                :: v0
        integer                               :: d

        v0 = v
        do d = 1, 3
            v(d) = rotation(d, 1)*v0(1) + rotation(d, 2)*v0(2) + rotation(d, 3)*v0(3)
        end do

    end subroutine s_rotate

    !> gp%levelset_norm = rotation v, stored component by component: an array-valued store into a ghost-point entry inside a GPU
    !! kernel is intermittently overwritten by another thread on AMD GPUs (see s_compute_image_points)
    subroutine s_store_rotated_normal(gp, rotation, v)

        $:GPU_ROUTINE(parallelism='[seq]')

        type(ghost_point), intent(inout)      :: gp
        real(wp), dimension(3, 3), intent(in) :: rotation
        real(wp), dimension(3), intent(in)    :: v
        integer                               :: d

        do d = 1, 3
            gp%levelset_norm(d) = rotation(d, 1)*v(1) + rotation(d, 2)*v(2) + rotation(d, 3)*v(3)
        end do

    end subroutine s_store_rotated_normal

end module m_compute_levelset
