!>
!! @file
!! @brief Contains module m_ib_patches

#:include 'case.fpp'
#:include 'ExtrusionHardcodedIC.fpp'
#:include '1dHardcodedIC.fpp'
#:include '2dHardcodedIC.fpp'
#:include '3dHardcodedIC.fpp'
#:include 'macros.fpp'

!> @brief Immersed boundary patch geometry constructors for 2D and 3D shapes
module m_ib_patches

    use m_patch_geometries
    use m_model  ! Subroutine(s) related to STL files
    use m_derived_types  ! Definitions of the derived types
    use m_global_parameters
    use m_helper_basic
    use m_helper
    use m_mpi_common
    use m_constants

    implicit none

    private; public :: s_apply_ib_patches, s_update_ib_rotation_matrix, s_instantiate_STL_models, s_decode_patch_periodicity, &
        & s_encode_patch_periodicity, s_initialize_ib_airfoils, s_get_periodicities, s_get_ib_bound, s_get_ib_aabb, &
        & s_get_neighborhood_idx, s_update_ib_lookup, s_compact_ib_lookup, s_merge_ib_lookup, s_finalize_ib_patches, &
        & s_get_ib_markers_bbox, f_ib_cell_xyz, f_ib_grid_loc

    !> lookup arrays for converting global IB indices to local indices
    integer, dimension(num_ib_patches_max_namelist) :: ib_lookup_keys, ib_lookup_vals
    $:GPU_DECLARE(create='[ib_lookup_keys, ib_lookup_vals]')

    !> Holds each step's arrivals while they are sorted and merged in. Host only.
    integer, dimension(num_ib_patches_max_namelist) :: ib_new_keys, ib_new_vals

    !> Bounding cells (il, ir, jl, jr, kl, kr) of each patch in each periodic image, filled by s_get_ib_boxes
    integer, allocatable, dimension(:,:,:,:,:) :: ib_box
    $:GPU_DECLARE(create='[ib_box]')

contains

    !> Apply all immersed boundary patch geometries to mark interior cells in the IB marker array
    impure subroutine s_apply_ib_patches(ib_markers)

        type(integer_field), intent(inout) :: ib_markers

        if (many_ib_patch_parallelism) then
            call s_apply_ib_patches_ib_parallelism(ib_markers)
        else
            call s_apply_ib_patches_grid_cell_parallelism(ib_markers)
        end if

    end subroutine s_apply_ib_patches

    subroutine s_apply_ib_patches_grid_cell_parallelism(ib_markers)

        type(integer_field), intent(inout) :: ib_markers
        integer :: patch_id, airfoil_id, model_id, encoded_patch_id, i, j, k, il, ir, jl, jr, kl, kr, xp, yp, zp  !< iterators
        integer :: xp_lower, xp_upper, yp_lower, yp_upper, zp_lower, zp_upper                                     !< periodic bounds
        real(wp), dimension(3) :: center, xyz_local, length
        real(wp) :: radius, eta

        $:GPU_UPDATE(host='[patch_ib(1:num_ibs)]')

        ! A cell inside several bodies is assigned by f_ib_marker, not by this rank's slot order, which depends on the decomposition
        !  3D Patch Geometries
        if (num_dims == 3) then
            call s_get_periodicities(xp_lower, xp_upper, yp_lower, yp_upper, zp_lower, zp_upper)
            do xp = xp_lower, xp_upper
                do yp = yp_lower, yp_upper
                    do zp = zp_lower, zp_upper
                        do patch_id = 1, num_ibs
                            center(1) = patch_ib(patch_id)%x_centroid + real(xp, wp)*(glb_bounds(1)%end - glb_bounds(1)%beg)
                            center(2) = patch_ib(patch_id)%y_centroid + real(yp, wp)*(glb_bounds(2)%end - glb_bounds(2)%beg)
                            center(3) = patch_ib(patch_id)%z_centroid + real(zp, wp)*(glb_bounds(3)%end - glb_bounds(3)%beg)

                            ! encode the periodicity information into the patch_id
                            call s_encode_patch_periodicity(patch_ib(patch_id)%gbl_patch_id, xp, yp, zp, encoded_patch_id)

                            ! find the indices to the left and right of the IB in i, j, k
                            call s_get_bounding_indices(patch_ib(patch_id), center, il, ir, jl, jr, kl, kr)

                            ! skip patches whose bounding box does not overlap this rank's domain
                            if (ir < il .or. jr < jl .or. kr < kl) cycle

                            $:GPU_PARALLEL_LOOP(private='[i, j, k, xyz_local, length, radius, airfoil_id, eta]', &
                                                & copyin='[patch_id, encoded_patch_id, center]', collapse=3)
                            do k = kl, kr
                                do j = jl, jr
                                    do i = il, ir
                                        ! get coordinate frame centered on IB
                                        ! inline, not f_ib_cell_xyz: called here, it makes NVHPC OpenACC mark no cells
                                        xyz_local(1) = x_cc(i); xyz_local(2) = y_cc(j); xyz_local(3) = z_cc(k)
                                        if (grid_geometry == 3) then
                                            xyz_local(2) = y_cc(j)*sin(z_cc(k)); xyz_local(3) = y_cc(j)*cos(z_cc(k))
                                        end if
                                        xyz_local = xyz_local - center
                                        ! rotate the frame into the IB's coordinates
                                        xyz_local = matmul(patch_ib(patch_id)%rotation_matrix_inverse, xyz_local)

                                        ! perform the interior check for the patch geometry of this IB
                                        if (patch_ib(patch_id)%geometry == ib_sphere) then
                                            ! sphere geometry
                                            radius = patch_ib(patch_id)%radius

                                            if (f_is_inside_sphere(xyz_local(1), xyz_local(2), xyz_local(3), &
                                                & radius)) ib_markers%sf(i, j, k) = f_ib_marker(ib_markers%sf(i, j, k), &
                                                & encoded_patch_id)
                                        else if (patch_ib(patch_id)%geometry == ib_cuboid) then
                                            ! cuboid geometry
                                            length(1) = patch_ib(patch_id)%length_x; length(2) = patch_ib(patch_id)%length_y
                                            length(3) = patch_ib(patch_id)%length_z
                                            if (f_is_inside_cuboid(xyz_local(1), xyz_local(2), xyz_local(3), &
                                                & length)) ib_markers%sf(i, j, k) = f_ib_marker(ib_markers%sf(i, j, k), &
                                                & encoded_patch_id)
                                        else if (patch_ib(patch_id)%geometry == ib_cylinder) then
                                            ! cylinder geometry
                                            radius = patch_ib(patch_id)%radius
                                            if (f_is_inside_cylinder(xyz_local(2), xyz_local(3), xyz_local(1), radius, &
                                                & patch_ib(patch_id)%length_x)) ib_markers%sf(i, j, &
                                                & k) = f_ib_marker(ib_markers%sf(i, j, k), encoded_patch_id)
                                        else if (patch_ib(patch_id)%geometry == ib_airfoil_3d) then
                                            ! 3D airfoil geometry
                                            airfoil_id = patch_ib(patch_id)%airfoil_id
                                            xyz_local = xyz_local - patch_ib(patch_id)%centroid_offset
                                            if (f_is_inside_airfoil(xyz_local(1), xyz_local(2), xyz_local(3), &
                                                & patch_ib(patch_id)%length_z, airfoil_id)) ib_markers%sf(i, j, &
                                                & k) = f_ib_marker(ib_markers%sf(i, j, k), encoded_patch_id)
                                        else if (patch_ib(patch_id)%geometry == ib_ellipsoid) then
                                            length(1) = patch_ib(patch_id)%length_x; length(2) = patch_ib(patch_id)%length_y
                                            length(3) = patch_ib(patch_id)%length_z
                                            if (f_is_inside_ellipsoid(xyz_local(1), xyz_local(2), xyz_local(3), &
                                                & length)) ib_markers%sf(i, j, k) = f_ib_marker(ib_markers%sf(i, j, k), &
                                                & encoded_patch_id)
                                        else if (patch_ib(patch_id)%geometry == ib_model_3d) then
                                            ! STL model geometry
                                            xyz_local = xyz_local - patch_ib(patch_id)%centroid_offset
                                            model_id = patch_ib(patch_id)%model_id
                                            eta = f_model_is_inside(gpu_ntrs(model_id), model_id, xyz_local)
                                            if (eta > stl_models(model_id)%model_threshold) then
                                                ib_markers%sf(i, j, k) = f_ib_marker(ib_markers%sf(i, j, k), encoded_patch_id)
                                            end if
                                        end if
                                    end do
                                end do
                            end do
                            $:END_GPU_PARALLEL_LOOP()
                        end do
                    end do
                end do
            end do

            ! 2D Patch Geometries
        else if (num_dims == 2) then
            call s_get_periodicities(xp_lower, xp_upper, yp_lower, yp_upper)
            do xp = xp_lower, xp_upper
                do yp = yp_lower, yp_upper
                    do patch_id = 1, num_ibs
                        center(1) = patch_ib(patch_id)%x_centroid + real(xp, wp)*(glb_bounds(1)%end - glb_bounds(1)%beg)
                        center(2) = patch_ib(patch_id)%y_centroid + real(yp, wp)*(glb_bounds(2)%end - glb_bounds(2)%beg)
                        center(3) = 0._wp

                        ! encode the periodicity information into the patch_id
                        call s_encode_patch_periodicity(patch_ib(patch_id)%gbl_patch_id, xp, yp, 0, encoded_patch_id)

                        ! find the indices to the left and right of the IB in i, j, k
                        call s_get_bounding_indices(patch_ib(patch_id), center, il, ir, jl, jr, kl, kr)

                        ! skip patches whose bounding box does not overlap this rank's domain
                        if (ir < il .or. jr < jl) cycle

                        $:GPU_PARALLEL_LOOP(private='[i, j, xyz_local, airfoil_id, eta, length, radius]', copyin='[patch_id, &
                                            & encoded_patch_id, center]', collapse=2)
                        do j = jl, jr
                            do i = il, ir
                                ! get coordinate frame centered on IB
                                xyz_local(1) = x_cc(i) - center(1); xyz_local(2) = y_cc(j) - center(2)
                                xyz_local(3) = 0._wp
                                ! rotate the frame into the IB's coordinates
                                xyz_local = matmul(patch_ib(patch_id)%rotation_matrix_inverse, xyz_local)

                                ! perform the interior check for the patch geometry of this IB
                                if (patch_ib(patch_id)%geometry == ib_circle) then
                                    ! circular geometries
                                    radius = patch_ib(patch_id)%radius
                                    if (f_is_inside_cylinder(xyz_local(1), xyz_local(2), 0._wp, radius, 0._wp)) ib_markers%sf(i, &
                                        & j, 0) = f_ib_marker(ib_markers%sf(i, j, 0), encoded_patch_id)
                                else if (patch_ib(patch_id)%geometry == ib_rectangle) then
                                    ! rectangular geometries
                                    length(1) = patch_ib(patch_id)%length_x; length(2) = patch_ib(patch_id)%length_y
                                    length(3) = 0._wp
                                    if (f_is_inside_cuboid(xyz_local(1), xyz_local(2), xyz_local(3), length)) ib_markers%sf(i, j, &
                                        & 0) = f_ib_marker(ib_markers%sf(i, j, 0), encoded_patch_id)
                                else if (patch_ib(patch_id)%geometry == ib_airfoil_2d) then
                                    ! 2D airfoil geometry
                                    airfoil_id = patch_ib(patch_id)%airfoil_id
                                    xyz_local = xyz_local - patch_ib(patch_id)%centroid_offset
                                    if (f_is_inside_airfoil(xyz_local(1), xyz_local(2), 0._wp, 0._wp, &
                                        & airfoil_id)) ib_markers%sf(i, j, 0) = f_ib_marker(ib_markers%sf(i, j, 0), &
                                        & encoded_patch_id)
                                else if (patch_ib(patch_id)%geometry == ib_model_2d) then
                                    ! STL model geometry
                                    xyz_local = xyz_local - patch_ib(patch_id)%centroid_offset
                                    model_id = patch_ib(patch_id)%model_id
                                    eta = f_model_is_inside(gpu_ntrs(model_id), model_id, xyz_local)
                                    if (eta > stl_models(model_id)%model_threshold) then
                                        ib_markers%sf(i, j, 0) = f_ib_marker(ib_markers%sf(i, j, 0), encoded_patch_id)
                                    end if
                                else if (patch_ib(patch_id)%geometry == ib_ellipse) then
                                    ! ellipse geometry
                                    length(1) = patch_ib(patch_id)%length_x; length(2) = patch_ib(patch_id)%length_y
                                    length(3) = 0._wp
                                    if (f_is_inside_ellipse(xyz_local(1), xyz_local(2), length)) ib_markers%sf(i, j, &
                                        & 0) = f_ib_marker(ib_markers%sf(i, j, 0), encoded_patch_id)
                                end if
                            end do
                        end do
                        $:END_GPU_PARALLEL_LOOP()
                    end do
                end do
            end do
        end if

    end subroutine s_apply_ib_patches_grid_cell_parallelism

    subroutine s_apply_ib_patches_ib_parallelism(ib_markers)

        type(integer_field), intent(inout) :: ib_markers
        integer                            :: patch_id, airfoil_id, model_id, encoded_patch_id, i, j, k, xp, yp, zp  !< iterators
        integer                            :: xp_lower, xp_upper, yp_lower, yp_upper, zp_lower, zp_upper  !< periodic bounds
        real(wp), dimension(3)             :: center, xyz_local, length
        real(wp)                           :: radius, eta
        integer                            :: ii, jj, kk, nbox(3)

        if (num_dims == 3) then
            ! get the periodicities
            call s_get_periodicities(xp_lower, xp_upper, yp_lower, yp_upper, zp_lower, zp_upper)
            call s_get_ib_boxes(xp_lower, xp_upper, yp_lower, yp_upper, zp_lower, zp_upper, nbox)

            do xp = xp_lower, xp_upper
                do yp = yp_lower, yp_upper
                    do zp = zp_lower, zp_upper
                        ! One thread per (patch, box cell); a thread per patch walking its box serially left the GPU idle
                        $:GPU_PARALLEL_LOOP(collapse=4, private='[i, j, k, ii, jj, kk, xyz_local, length, radius, patch_id, &
                                            & airfoil_id, model_id, encoded_patch_id, center, eta]', copyin='[xp, yp, zp, nbox]')
                        do patch_id = 1, num_ibs
                            do kk = 0, nbox(3) - 1
                                do jj = 0, nbox(2) - 1
                                    do ii = 0, nbox(1) - 1
                                        center(1) = patch_ib(patch_id)%x_centroid + real(xp, &
                                               & wp)*(glb_bounds(1)%end - glb_bounds(1)%beg)
                                        center(2) = patch_ib(patch_id)%y_centroid + real(yp, &
                                               & wp)*(glb_bounds(2)%end - glb_bounds(2)%beg)
                                        center(3) = patch_ib(patch_id)%z_centroid + real(zp, &
                                               & wp)*(glb_bounds(3)%end - glb_bounds(3)%beg)
                                        call s_encode_patch_periodicity(patch_ib(patch_id)%gbl_patch_id, xp, yp, zp, &
                                                                        & encoded_patch_id)
                                        i = ib_box(1, patch_id, xp, yp, zp) + ii
                                        j = ib_box(3, patch_id, xp, yp, zp) + jj
                                        k = ib_box(5, patch_id, xp, yp, zp) + kk
                                        if (i > ib_box(2, patch_id, xp, yp, zp) .or. j > ib_box(4, patch_id, xp, yp, &
                                            & zp) .or. k > ib_box(6, patch_id, xp, yp, zp)) cycle
                                        ! get coordinate frame centered on IB
                                        ! inline, not f_ib_cell_xyz: called here, it makes NVHPC OpenACC mark no cells
                                        xyz_local(1) = x_cc(i); xyz_local(2) = y_cc(j); xyz_local(3) = z_cc(k)
                                        if (grid_geometry == 3) then
                                            xyz_local(2) = y_cc(j)*sin(z_cc(k)); xyz_local(3) = y_cc(j)*cos(z_cc(k))
                                        end if
                                        xyz_local = xyz_local - center
                                        ! rotate the frame into the IB's coordinates
                                        xyz_local = matmul(patch_ib(patch_id)%rotation_matrix_inverse, xyz_local)

                                        ! perform the interior check for the patch geometry of this IB. Writes to ib_markers use
                                        ! an atomic max (not a plain assignment) because this loop is parallel over patch_id: the
                                        ! soft-sphere collision model allows particles to physically interpenetrate by design, so
                                        ! two different patches can both claim the same overlapping cell here. A plain write would
                                        ! be a data race with a nondeterministic winner; the atomic max makes the higher
                                        ! encoded_patch_id win consistently every time, regardless of thread scheduling.
                                        if (patch_ib(patch_id)%geometry == ib_sphere) then
                                            ! sphere geometry
                                            radius = patch_ib(patch_id)%radius

                                            if (f_is_inside_sphere(xyz_local(1), xyz_local(2), xyz_local(3), radius)) then
                                                $:GPU_ATOMIC(atomic='update')
                                                ib_markers%sf(i, j, k) = max(ib_markers%sf(i, j, k), encoded_patch_id)
                                            end if
                                        else if (patch_ib(patch_id)%geometry == ib_cuboid) then
                                            ! cuboid geometry
                                            length(1) = patch_ib(patch_id)%length_x; length(2) = patch_ib(patch_id)%length_y
                                            length(3) = patch_ib(patch_id)%length_z
                                            if (f_is_inside_cuboid(xyz_local(1), xyz_local(2), xyz_local(3), length)) then
                                                $:GPU_ATOMIC(atomic='update')
                                                ib_markers%sf(i, j, k) = max(ib_markers%sf(i, j, k), encoded_patch_id)
                                            end if
                                        else if (patch_ib(patch_id)%geometry == ib_cylinder) then
                                            ! cylinder geometry
                                            radius = patch_ib(patch_id)%radius
                                            if (f_is_inside_cylinder(xyz_local(2), xyz_local(3), xyz_local(1), radius, &
                                                & patch_ib(patch_id)%length_x)) then
                                                $:GPU_ATOMIC(atomic='update')
                                                ib_markers%sf(i, j, k) = max(ib_markers%sf(i, j, k), encoded_patch_id)
                                            end if
                                        else if (patch_ib(patch_id)%geometry == ib_airfoil_3d) then
                                            ! 3D airfoil geometry
                                            airfoil_id = patch_ib(patch_id)%airfoil_id
                                            xyz_local = xyz_local - patch_ib(patch_id)%centroid_offset
                                            if (f_is_inside_airfoil(xyz_local(1), xyz_local(2), xyz_local(3), &
                                                & patch_ib(patch_id)%length_z, airfoil_id)) then
                                                $:GPU_ATOMIC(atomic='update')
                                                ib_markers%sf(i, j, k) = max(ib_markers%sf(i, j, k), encoded_patch_id)
                                            end if
                                        else if (patch_ib(patch_id)%geometry == ib_ellipsoid) then
                                            length(1) = patch_ib(patch_id)%length_x; length(2) = patch_ib(patch_id)%length_y
                                            length(3) = patch_ib(patch_id)%length_z
                                            if (f_is_inside_ellipsoid(xyz_local(1), xyz_local(2), xyz_local(3), length)) then
                                                $:GPU_ATOMIC(atomic='update')
                                                ib_markers%sf(i, j, k) = max(ib_markers%sf(i, j, k), encoded_patch_id)
                                            end if
                                        else if (patch_ib(patch_id)%geometry == ib_model_3d) then
                                            ! STL model geometry
                                            xyz_local = xyz_local - patch_ib(patch_id)%centroid_offset
                                            model_id = patch_ib(patch_id)%model_id
                                            eta = f_model_is_inside(gpu_ntrs(model_id), model_id, xyz_local)
                                            if (eta > stl_models(model_id)%model_threshold) then
                                                $:GPU_ATOMIC(atomic='update')
                                                ib_markers%sf(i, j, k) = max(ib_markers%sf(i, j, k), encoded_patch_id)
                                            end if
                                        end if
                                    end do
                                end do
                            end do
                        end do
                        $:END_GPU_PARALLEL_LOOP()
                    end do
                end do
            end do
        else if (num_dims == 2) then
            ! get the periodicities
            call s_get_periodicities(xp_lower, xp_upper, yp_lower, yp_upper)
            call s_get_ib_boxes(xp_lower, xp_upper, yp_lower, yp_upper, 0, 0, nbox)

            do xp = xp_lower, xp_upper
                do yp = yp_lower, yp_upper
                    $:GPU_PARALLEL_LOOP(collapse=3, private='[i, j, ii, jj, xyz_local, length, radius, patch_id, airfoil_id, &
                                        & model_id, encoded_patch_id, center, eta]', copyin='[xp, yp, nbox]')
                    do patch_id = 1, num_ibs
                        do jj = 0, nbox(2) - 1
                            do ii = 0, nbox(1) - 1
                                center(1) = patch_ib(patch_id)%x_centroid + real(xp, wp)*(glb_bounds(1)%end - glb_bounds(1)%beg)
                                center(2) = patch_ib(patch_id)%y_centroid + real(yp, wp)*(glb_bounds(2)%end - glb_bounds(2)%beg)
                                center(3) = 0._wp
                                call s_encode_patch_periodicity(patch_ib(patch_id)%gbl_patch_id, xp, yp, 0, encoded_patch_id)
                                i = ib_box(1, patch_id, xp, yp, 0) + ii
                                j = ib_box(3, patch_id, xp, yp, 0) + jj
                                if (i > ib_box(2, patch_id, xp, yp, 0) .or. j > ib_box(4, patch_id, xp, yp, 0)) cycle
                                ! get coordinate frame centered on IB
                                xyz_local(1) = x_cc(i) - center(1); xyz_local(2) = y_cc(j) - center(2)
                                xyz_local(3) = 0._wp
                                ! rotate the frame into the IB's coordinates
                                xyz_local = matmul(patch_ib(patch_id)%rotation_matrix_inverse, xyz_local)

                                ! perform the interior check for the patch geometry of this IB. Writes to ib_markers use an
                                ! atomic max (not a plain assignment) because this loop is parallel over patch_id: the
                                ! soft-sphere collision model allows particles to physically interpenetrate by design, so two
                                ! different patches can both claim the same overlapping cell here. A plain write would be a data
                                ! race with a nondeterministic winner; the atomic max makes the higher encoded_patch_id win
                                ! consistently every time, regardless of thread scheduling.
                                if (patch_ib(patch_id)%geometry == ib_circle) then
                                    ! circular geometries
                                    radius = patch_ib(patch_id)%radius
                                    if (f_is_inside_cylinder(xyz_local(1), xyz_local(2), 0._wp, radius, 0._wp)) then
                                        $:GPU_ATOMIC(atomic='update')
                                        ib_markers%sf(i, j, 0) = max(ib_markers%sf(i, j, 0), encoded_patch_id)
                                    end if
                                else if (patch_ib(patch_id)%geometry == ib_rectangle) then
                                    ! rectangular geometries
                                    length(1) = patch_ib(patch_id)%length_x; length(2) = patch_ib(patch_id)%length_y
                                    length(3) = 0._wp
                                    if (f_is_inside_cuboid(xyz_local(1), xyz_local(2), xyz_local(3), length)) then
                                        $:GPU_ATOMIC(atomic='update')
                                        ib_markers%sf(i, j, 0) = max(ib_markers%sf(i, j, 0), encoded_patch_id)
                                    end if
                                else if (patch_ib(patch_id)%geometry == ib_airfoil_2d) then
                                    ! 2D airfoil geometry
                                    airfoil_id = patch_ib(patch_id)%airfoil_id
                                    xyz_local = xyz_local - patch_ib(patch_id)%centroid_offset
                                    if (f_is_inside_airfoil(xyz_local(1), xyz_local(2), 0._wp, 0._wp, airfoil_id)) then
                                        $:GPU_ATOMIC(atomic='update')
                                        ib_markers%sf(i, j, 0) = max(ib_markers%sf(i, j, 0), encoded_patch_id)
                                    end if
                                else if (patch_ib(patch_id)%geometry == ib_model_2d) then
                                    ! STL model geometry
                                    xyz_local = xyz_local - patch_ib(patch_id)%centroid_offset
                                    model_id = patch_ib(patch_id)%model_id
                                    eta = f_model_is_inside(gpu_ntrs(model_id), model_id, xyz_local)
                                    if (eta > stl_models(model_id)%model_threshold) then
                                        $:GPU_ATOMIC(atomic='update')
                                        ib_markers%sf(i, j, 0) = max(ib_markers%sf(i, j, 0), encoded_patch_id)
                                    end if
                                else if (patch_ib(patch_id)%geometry == ib_ellipse) then
                                    ! ellipse geometry
                                    length(1) = patch_ib(patch_id)%length_x; length(2) = patch_ib(patch_id)%length_y
                                    length(3) = 0._wp
                                    if (f_is_inside_ellipse(xyz_local(1), xyz_local(2), length)) then
                                        $:GPU_ATOMIC(atomic='update')
                                        ib_markers%sf(i, j, 0) = max(ib_markers%sf(i, j, 0), encoded_patch_id)
                                    end if
                                end if
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()
                end do
            end do
        end if

    end subroutine s_apply_ib_patches_ib_parallelism

    !> Fill ib_box with the bounding cells of every patch in every periodic image; nbox is the largest box in cells
    impure subroutine s_get_ib_boxes(xp_lower, xp_upper, yp_lower, yp_upper, zp_lower, zp_upper, nbox)

        integer, intent(in)    :: xp_lower, xp_upper, yp_lower, yp_upper, zp_lower, zp_upper
        integer, intent(out)   :: nbox(3)
        integer                :: patch_id, xp, yp, zp, il, ir, jl, jr, kl, kr, nb1, nb2, nb3
        real(wp), dimension(3) :: center

        if (.not. allocated(ib_box)) then
            @:ALLOCATE(ib_box(6, num_local_ibs_max, -1:1, -1:1, -1:1))
        end if

        nb1 = 0; nb2 = 0; nb3 = 0
        $:GPU_PARALLEL_LOOP(private='[patch_id, xp, yp, zp, il, ir, jl, jr, kl, kr, center]', copyin='[xp_lower, xp_upper, &
                            & yp_lower, yp_upper, zp_lower, zp_upper]', reduction='[[nb1, nb2, nb3]]', reductionOp='[max]')
        do patch_id = 1, num_ibs
            do xp = xp_lower, xp_upper
                do yp = yp_lower, yp_upper
                    do zp = zp_lower, zp_upper
                        center(1) = patch_ib(patch_id)%x_centroid + real(xp, wp)*(glb_bounds(1)%end - glb_bounds(1)%beg)
                        center(2) = patch_ib(patch_id)%y_centroid + real(yp, wp)*(glb_bounds(2)%end - glb_bounds(2)%beg)
                        center(3) = 0._wp
                        if (num_dims == 3) center(3) = patch_ib(patch_id)%z_centroid + real(zp, &
                            & wp)*(glb_bounds(3)%end - glb_bounds(3)%beg)
                        call s_get_bounding_indices(patch_ib(patch_id), center, il, ir, jl, jr, kl, kr)
                        ib_box(1, patch_id, xp, yp, zp) = il
                        ib_box(2, patch_id, xp, yp, zp) = ir
                        ib_box(3, patch_id, xp, yp, zp) = jl
                        ib_box(4, patch_id, xp, yp, zp) = jr
                        ib_box(5, patch_id, xp, yp, zp) = kl
                        ib_box(6, patch_id, xp, yp, zp) = kr
                        nb1 = max(nb1, ir - il + 1)
                        nb2 = max(nb2, jr - jl + 1)
                        nb3 = max(nb3, kr - kl + 1)
                    end do
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()
        nbox = [nb1, nb2, nb3]

    end subroutine s_get_ib_boxes

    impure subroutine s_finalize_ib_patches()

        if (allocated(ib_box)) then
            @:DEALLOCATE(ib_box)
        end if

    end subroutine s_finalize_ib_patches

    !> Initialize the NACA surface grids for all airfoil IB patches. Must be called after the grid is established (so dx is valid)
    !! and before s_apply_ib_patches or s_apply_levelset.
    subroutine s_initialize_ib_airfoils()

        integer  :: i, airfoil_id
        real(wp) :: min_grid_spacing  !< smallest cell width across all ranks

        if (.not. any(patch_ib(1:num_ibs)%geometry == ib_airfoil_2d .or. patch_ib(1:num_ibs)%geometry == ib_airfoil_3d)) return

        ! size the surface on the global minimum spacing so every rank builds the same airfoil
        min_grid_spacing = min(dx_min, dy_min)
        if (num_procs > 1) call s_mpi_allreduce_min(min(dx_min, dy_min), min_grid_spacing)

        do i = 1, num_ibs
            if (patch_ib(i)%geometry /= ib_airfoil_2d .and. patch_ib(i)%geometry /= ib_airfoil_3d) cycle

            airfoil_id = patch_ib(i)%airfoil_id
            call s_build_airfoil_grid(airfoil_id, min_grid_spacing)

            $:GPU_UPDATE(device='[ib_airfoil(airfoil_id)]')
        end do

    end subroutine s_initialize_ib_airfoils

    !> Compute a rotation matrix for converting to the rotating frame of the boundary
    subroutine s_update_ib_rotation_matrix(patch_id)

        $:GPU_ROUTINE(parallelism='[seq]')

        integer, intent(in)       :: patch_id
        real(wp), dimension(3, 3) :: rx, ry, rz  !< x, y and z rotation matrices
        real(wp), dimension(3, 3) :: rxy, r      !< x then y rotation, and the full rotation
        real(wp)                  :: angle
        integer                   :: i, j

        ! Element stores and explicit products only: constructors, strided sections and matmul/transpose here cost a device
        ! allocation (a heap call on AMD, a garbage-sized launch allocation under NVHPC OpenACC)
        angle = patch_ib(patch_id)%angles(3)
        rz(1, 1) = cos(angle); rz(1, 2) = -sin(angle); rz(1, 3) = 0._wp
        rz(2, 1) = sin(angle); rz(2, 2) = cos(angle); rz(2, 3) = 0._wp
        rz(3, 1) = 0._wp; rz(3, 2) = 0._wp; rz(3, 3) = 1._wp

        if (num_dims == 3) then
            angle = patch_ib(patch_id)%angles(1)
            rx(1, 1) = 1._wp; rx(1, 2) = 0._wp; rx(1, 3) = 0._wp
            rx(2, 1) = 0._wp; rx(2, 2) = cos(angle); rx(2, 3) = -sin(angle)
            rx(3, 1) = 0._wp; rx(3, 2) = sin(angle); rx(3, 3) = cos(angle)

            angle = patch_ib(patch_id)%angles(2)
            ry(1, 1) = cos(angle); ry(1, 2) = 0._wp; ry(1, 3) = sin(angle)
            ry(2, 1) = 0._wp; ry(2, 2) = 1._wp; ry(2, 3) = 0._wp
            ry(3, 1) = -sin(angle); ry(3, 2) = 0._wp; ry(3, 3) = cos(angle)

            ! r = (rx ry) rz
            do j = 1, 3
                do i = 1, 3
                    rxy(i, j) = rx(i, 1)*ry(1, j) + rx(i, 2)*ry(2, j) + rx(i, 3)*ry(3, j)
                end do
            end do
            do j = 1, 3
                do i = 1, 3
                    r(i, j) = rxy(i, 1)*rz(1, j) + rxy(i, 2)*rz(2, j) + rxy(i, 3)*rz(3, j)
                end do
            end do
        else
            r = rz
        end if

        ! r is orthogonal, so its inverse is its transpose
        do j = 1, 3
            do i = 1, 3
                patch_ib(patch_id)%rotation_matrix(i, j) = r(i, j)
                patch_ib(patch_id)%rotation_matrix_inverse(i, j) = r(j, i)
            end do
        end do

    end subroutine s_update_ib_rotation_matrix

    subroutine s_get_ib_bound(patch, bound)

        $:GPU_ROUTINE(parallelism='[seq]')

        type(ib_patch_parameters), intent(in) :: patch
        real(wp), intent(out)                 :: bound
        real(wp), dimension(2)                :: lx, ly, lz

        if (patch%geometry == ib_circle .or. patch%geometry == ib_sphere) then
            ! circle and sphere geometries
            bound = patch%radius
        else if (patch%geometry == ib_rectangle) then
            bound = 0.5_wp*sqrt(patch%length_x**2 + patch%length_y**2)
        else if (patch%geometry == ib_airfoil_2d .or. patch%geometry == ib_airfoil_3d) then
            ! rectangular geometries
            bound = ib_airfoil(patch%airfoil_id)%c
        else if (patch%geometry == ib_model_2d) then
            ! STL model geometry
            lx(1) = stl_bounding_boxes(patch%model_id, 1, 1)
            lx(2) = stl_bounding_boxes(patch%model_id, 1, 3)
            ly(1) = stl_bounding_boxes(patch%model_id, 2, 1)
            ly(2) = stl_bounding_boxes(patch%model_id, 2, 3)

            bound = 0.5_wp*sqrt((lx(2) - lx(1))**2 + (ly(2) - ly(1))**2)
        else if (patch%geometry == ib_ellipse) then
            ! ellipse geometry
            bound = 0.5_wp*max(patch%length_x, patch%length_y)
        else if (patch%geometry == ib_ellipsoid) then
            bound = 0.5_wp*max(patch%length_x, patch%length_y, patch%length_z)
        else if (patch%geometry == ib_cuboid) then
            ! cuboid geometries
            bound = 0.5_wp*sqrt(patch%length_x**2 + patch%length_y**2 + patch%length_z**2)
        else if (patch%geometry == ib_cylinder) then
            ! cylinder geometry
            bound = sqrt(patch%radius**2 + patch%length_x**2)
        else if (patch%geometry == ib_model_3d) then
            ! Local-space bounding box extents (min=1, max=2 in the third index)
            lx(1) = stl_bounding_boxes(patch%model_id, 1, 1) + patch%centroid_offset(1)
            lx(2) = stl_bounding_boxes(patch%model_id, 1, 3) + patch%centroid_offset(1)
            ly(1) = stl_bounding_boxes(patch%model_id, 2, 1) + patch%centroid_offset(2)
            ly(2) = stl_bounding_boxes(patch%model_id, 2, 3) + patch%centroid_offset(2)
            lz(1) = stl_bounding_boxes(patch%model_id, 3, 1) + patch%centroid_offset(3)
            lz(2) = stl_bounding_boxes(patch%model_id, 3, 3) + patch%centroid_offset(3)

            bound = 0.5_wp*sqrt((lx(2) - lx(1))**2 + (ly(2) - ly(1))**2 + (lz(2) - lz(1))**2)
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
        real(wp), dimension(2)                :: lx, ly, lz
        real(wp)                              :: bound
        integer                               :: cx, cy, cz, d

        if (patch%geometry == ib_model_2d .or. patch%geometry == ib_model_3d) then
            ! local box extents (min = 1, max = 3 in the third index); a 2D model's corners sit at z = 0
            lx(1) = stl_bounding_boxes(patch%model_id, 1, 1) + patch%centroid_offset(1)
            lx(2) = stl_bounding_boxes(patch%model_id, 1, 3) + patch%centroid_offset(1)
            ly(1) = stl_bounding_boxes(patch%model_id, 2, 1) + patch%centroid_offset(2)
            ly(2) = stl_bounding_boxes(patch%model_id, 2, 3) + patch%centroid_offset(2)
            lz = 0._wp
            if (patch%geometry == ib_model_3d) then
                lz(1) = stl_bounding_boxes(patch%model_id, 3, 1) + patch%centroid_offset(3)
                lz(2) = stl_bounding_boxes(patch%model_id, 3, 3) + patch%centroid_offset(3)
            end if
            bbox_min = 1e12
            bbox_max = -1e12
            do cx = 1, 2
                do cy = 1, 2
                    do cz = 1, 2
                        local_corner(1) = lx(cx); local_corner(2) = ly(cy); local_corner(3) = lz(cz)
                        ! Explicit products: this matmul, once inlined into a target region, crashes ifx 2026.1 at -O1+ (same as
                        ! s_rotate in m_compute_levelset, which NVHPC could not inline from here)
                        do d = 1, 3
                            world_corner(d) = patch%rotation_matrix(d, 1)*local_corner(1) + patch%rotation_matrix(d, &
                                         & 2)*local_corner(2) + patch%rotation_matrix(d, 3)*local_corner(3) + center(d)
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

    !> Interior cells (0:m, 0:n, 0:p) that can hold a body marker: the union over every body and periodic image of the boxes
    !! s_apply_ib_patches draws in (s_get_bounding_indices); empty (hi < lo) if no body reaches this rank's frame.
    impure subroutine s_get_ib_markers_bbox(lo, hi)

        integer, intent(out) :: lo(3), hi(3)
        integer              :: patch_id, xp, yp, zp, il, ir, jl, jr, kl, kr
        integer              :: xp_lower, xp_upper, yp_lower, yp_upper, zp_lower, zp_upper
        real(wp)             :: center(3)

        $:GPU_UPDATE(host='[patch_ib(1:num_ibs)]')
        lo = [m, n, p] + 1; hi = -1
        call s_get_periodicities(xp_lower, xp_upper, yp_lower, yp_upper, zp_lower, zp_upper)
        do xp = xp_lower, xp_upper
            do yp = yp_lower, yp_upper
                do zp = zp_lower, zp_upper
                    do patch_id = 1, num_ibs
                        center(1) = patch_ib(patch_id)%x_centroid + real(xp, wp)*(glb_bounds(1)%end - glb_bounds(1)%beg)
                        center(2) = patch_ib(patch_id)%y_centroid + real(yp, wp)*(glb_bounds(2)%end - glb_bounds(2)%beg)
                        center(3) = 0._wp
                        if (num_dims == 3) center(3) = patch_ib(patch_id)%z_centroid + real(zp, &
                            & wp)*(glb_bounds(3)%end - glb_bounds(3)%beg)
                        call s_get_bounding_indices(patch_ib(patch_id), center, il, ir, jl, jr, kl, kr)
                        if (ir < il .or. jr < jl .or. kr < kl) cycle
                        lo = min(lo, [il, jl, kl]); hi = max(hi, [ir, jr, kr])
                    end do
                end do
            end do
        end do
        lo = max(lo, 0); hi = min(hi, [m, n, p])

    end subroutine s_get_ib_markers_bbox

    subroutine s_get_bounding_indices(patch, center, il, ir, jl, jr, kl, kr)

        $:GPU_ROUTINE(parallelism='[seq]')

        type(ib_patch_parameters), intent(in) :: patch
        real(wp), dimension(3), intent(in)    :: center
        integer, intent(out)                  :: il, ir, jl, jr, kl, kr
        real(wp), dimension(3)                :: bbox_min, bbox_max
        real(wp)                              :: r_lo, r_hi  !< 3D cylindrical: radial extent of the box
        logical                               :: outside_domain

        call s_get_ib_aabb(patch, center, bbox_min, bbox_max)

        ! 3D cylindrical: the Cartesian box spans |r| in [r_lo, r_hi] (a halo row below the axis holds |r| = -y_cc) and any theta
        if (grid_geometry == 3) then
            r_hi = sqrt(max(bbox_min(2)**2, bbox_max(2)**2) + max(bbox_min(3)**2, bbox_max(3)**2))
            r_lo = sqrt(max(bbox_min(2), -bbox_max(2), 0._wp)**2 + max(bbox_min(3), -bbox_max(3), 0._wp)**2)
            if (bbox_min(1) > x_cc(m + buff_size) .or. bbox_max(1) < x_cc(-buff_size) .or. r_lo > y_cc(n + buff_size)) then
                il = 1; ir = 0; jl = 1; jr = 0; kl = 1; kr = 0
                return
            end if
            il = -buff_size; ir = m + buff_size
            jl = -buff_size; jr = n + buff_size
            call get_indices_from_bounds(bbox_min(1), bbox_max(1), x_cc, il, ir)
            call get_indices_from_bounds(r_lo, r_hi, y_cc, jl, jr)
            if (r_lo < -y_cc(-buff_size)) jl = -buff_size
            kl = -buff_size; kr = p + buff_size
            return
        end if

        ! completely skip patches whose bounding box does not overlap this rank's domain
        ! Markers cover the full halo: image-point stencils of ghost points near a rank boundary read markers up to
        ! 2*gp_layers+1 cells into it, and an undrawn cell there reads as fluid.
        outside_domain = bbox_min(1) > x_cc(m + buff_size) .or. bbox_max(1) < x_cc(-buff_size) .or. bbox_min(2) > y_cc(n &
                                  & + buff_size) .or. bbox_max(2) < y_cc(-buff_size)
        if (num_dims == 3) then
            outside_domain = outside_domain .or. bbox_min(3) > z_cc(p + buff_size) .or. bbox_max(3) < z_cc(-buff_size)
        end if

        if (outside_domain) then
            il = 1; ir = 0
            jl = 1; jr = 0
            kl = 1; kr = 0
            return
        end if

        il = -buff_size
        jl = -buff_size
        kl = -buff_size
        ir = m + buff_size
        jr = n + buff_size
        kr = p + buff_size
        call get_indices_from_bounds(bbox_min(1), bbox_max(1), x_cc, il, ir)
        call get_indices_from_bounds(bbox_min(2), bbox_max(2), y_cc, jl, jr)
        if (num_dims == 3) call get_indices_from_bounds(bbox_min(3), bbox_max(3), z_cc, kl, kr)

    end subroutine s_get_bounding_indices

    subroutine get_indices_from_bounds(left_bound, right_bound, cell_centers, left_index, right_index)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), intent(in)                         :: left_bound, right_bound
        integer, intent(inout)                       :: left_index, right_index
        real(wp), dimension(-buff_size:), intent(in) :: cell_centers
        integer                                      :: itr_left, itr_middle, itr_right

        itr_left = left_index
        itr_right = right_index

        do while (itr_left + 1 < itr_right)
            itr_middle = (itr_left + itr_right)/2
            if (cell_centers(itr_middle) < left_bound) then
                itr_left = itr_middle
            else if (cell_centers(itr_middle) > left_bound) then
                itr_right = itr_middle
            else
                itr_left = itr_middle
                exit
            end if
        end do
        left_index = itr_left

        itr_right = right_index
        do while (itr_left + 1 < itr_right)
            itr_middle = (itr_left + itr_right)/2
            if (cell_centers(itr_middle) < right_bound) then
                itr_left = itr_middle
            else if (cell_centers(itr_middle) > right_bound) then
                itr_right = itr_middle
            else
                itr_right = itr_middle
                exit
            end if
        end do
        right_index = itr_right

    end subroutine get_indices_from_bounds

    !> Cartesian position of cell (i, j, k)'s centre; 3D cylindrical (x, r, theta) cells through f_cyl_to_cart, 2D at z = 0
    function f_ib_cell_xyz(i, j, k) result(xyz)

        $:GPU_ROUTINE(function_name='f_ib_cell_xyz', parallelism='[seq]', cray_inline=True)
        integer, intent(in)    :: i, j, k
        real(wp), dimension(3) :: xyz

        xyz(1) = x_cc(i); xyz(2) = y_cc(j); xyz(3) = 0._wp
        if (p > 0) xyz(3) = z_cc(k)
        if (grid_geometry == 3) xyz = f_cyl_to_cart(xyz)

    end function f_ib_cell_xyz

    !> Grid coordinates of the Cartesian point xyz, the inverse of f_ib_cell_xyz: 3D cylindrical (x, r, theta), theta in the
    !! domain's [0, 2 pi) (every rank holds the full turn; a stencil reaching across the axis reads the rows below it, s_axis);
    !! elsewhere xyz itself
    function f_ib_grid_loc(xyz) result(loc)

        $:GPU_ROUTINE(function_name='f_ib_grid_loc', parallelism='[seq]', cray_inline=True)
        real(wp), dimension(3), intent(in) :: xyz
        real(wp), dimension(3)             :: loc

        loc = xyz
        if (grid_geometry == 3) loc = f_cart_to_cyl(xyz)

    end function f_ib_grid_loc

    !> Encode the patch ID with a unique offset containing periodicity information
    subroutine s_encode_patch_periodicity(patch_id, x_periodicity, y_periodicity, z_periodicity, encoded_patch_id)

        $:GPU_ROUTINE(parallelism='[seq]')

        integer, intent(in)  :: patch_id, x_periodicity, y_periodicity, z_periodicity
        integer, intent(out) :: encoded_patch_id
        integer              :: temp_x_per, temp_y_per, temp_z_per, offset

        encoded_patch_id = patch_id

        temp_x_per = x_periodicity; if (x_periodicity == -1) temp_x_per = 2
        temp_y_per = y_periodicity; if (y_periodicity == -1) temp_y_per = 2
        temp_z_per = z_periodicity; if (z_periodicity == -1) temp_z_per = 2

        offset = (num_gbl_ibs + 1)*temp_x_per + 3*(num_gbl_ibs + 1)*temp_y_per + 9*(num_gbl_ibs + 1)*temp_z_per
        encoded_patch_id = patch_id + offset

    end subroutine s_encode_patch_periodicity

    !> Decode the encoded ID to recover the original patch ID and periodicity
    !> Marker of a cell inside the body encoded new and already marked old: between two bodies the larger encoded id (as the
    !! ib_parallelism path), independent of the rank's slot order; between periodic images of one body the later one, as the image
    !! loops run in the same order on every rank
    pure integer function f_ib_marker(old, new)

        $:GPU_ROUTINE(parallelism='[seq]')

        integer, intent(in) :: old, new

        f_ib_marker = new
        if (mod(old - 1, num_gbl_ibs + 1) /= mod(new - 1, num_gbl_ibs + 1)) f_ib_marker = max(old, new)

    end function f_ib_marker

    subroutine s_decode_patch_periodicity(encoded_patch_id, patch_id, x_periodicity, y_periodicity, z_periodicity)

        $:GPU_ROUTINE(parallelism='[seq]')

        integer, intent(in)            :: encoded_patch_id
        integer, intent(out)           :: patch_id
        integer, intent(out), optional :: x_periodicity, y_periodicity, z_periodicity
        integer                        :: offset, remainder, xp, yp, zp, base

        base = num_gbl_ibs + 1

        patch_id = mod(encoded_patch_id - 1, base) + 1
        offset = (encoded_patch_id - patch_id)/base

        xp = mod(offset, 3)
        remainder = offset/3
        yp = mod(remainder, 3)
        zp = remainder/3

        ! Reverse map: 2 -> -1, 0 -> 0, 1 -> 1
        if (present(x_periodicity) .and. present(y_periodicity) .and. present(z_periodicity)) then
            x_periodicity = xp; if (xp == 2) x_periodicity = -1
            y_periodicity = yp; if (yp == 2) y_periodicity = -1
            z_periodicity = zp; if (zp == 2) z_periodicity = -1
        end if

    end subroutine s_decode_patch_periodicity

    !> binary search to retrieve the local IB patch index using the global index
    subroutine s_get_neighborhood_idx(gbl_idx, neighborhood_idx, num_entries)

        $:GPU_ROUTINE(parallelism='[seq]')

        integer, intent(in)           :: gbl_idx
        integer, intent(out)          :: neighborhood_idx
        integer, intent(in), optional :: num_entries
        integer                       :: lo, hi, mid

        neighborhood_idx = -1
        lo = 1
        hi = num_ibs
        if (present(num_entries)) hi = num_entries

        do while (lo <= hi)
            mid = lo + (hi - lo)/2
            if (ib_lookup_keys(mid) == gbl_idx) then
                neighborhood_idx = ib_lookup_vals(mid)
                return
            else if (ib_lookup_keys(mid) < gbl_idx) then
                lo = mid + 1
            else
                hi = mid - 1
            end if
        end do

    end subroutine s_get_neighborhood_idx

    !> Completely rebuilds the ib lookup map, used at startup
    subroutine s_update_ib_lookup()

        integer :: i

        @:PROHIBIT(num_ibs > num_ib_patches_max_namelist, &
                   & "num_ibs exceeds the IB lookup capacity. Increase num_ib_patches_max_namelist.")

        do i = 1, num_ibs
            ib_lookup_keys(i) = patch_ib(i)%gbl_patch_id
            ib_lookup_vals(i) = i
        end do
        call s_sort_int_key_value(ib_lookup_keys, ib_lookup_vals, num_ibs)

        $:GPU_UPDATE(device='[ib_lookup_keys(1:num_ibs), ib_lookup_vals(1:num_ibs)]')

    end subroutine s_update_ib_lookup

    !> Drop the entries whose patches left the neighborhood and renumber the survivors onto the patch_ib slots they were compacted
    !! into. Keys are never reordered, so the map stays sorted for free and only the values move: O(num_ibs_old) against re-sorting
    !! the whole map.
    subroutine s_compact_ib_lookup(old_to_new, num_ibs_old)

        integer, dimension(:), intent(in) :: old_to_new  !< old patch_ib slot -> new slot, -1 if dropped
        integer, intent(in)               :: num_ibs_old
        integer                           :: i, k

        k = 0
        do i = 1, num_ibs_old
            if (old_to_new(ib_lookup_vals(i)) < 0) cycle
            k = k + 1
            ib_lookup_keys(k) = ib_lookup_keys(i)
            ib_lookup_vals(k) = old_to_new(ib_lookup_vals(i))
        end do
        @:ASSERT(k == num_ibs, 'IB lookup and patch_ib disagree on the surviving patch count')

        $:GPU_UPDATE(device='[ib_lookup_keys(1:num_ibs), ib_lookup_vals(1:num_ibs)]')

    end subroutine s_compact_ib_lookup

    !> Fold patch_ib(num_ibs_pre+1:num_ibs) into the map: sort just the arrivals, then merge the two sorted runs downward from the
    !! top. O(num_ibs) plus the sort of the few arrivals. They are copied out first because the runs share this array and merging in
    !! place would overwrite entries still to be read.
    subroutine s_merge_ib_lookup(num_ibs_pre)

        integer, intent(in) :: num_ibs_pre
        integer             :: i, j, k, r
        logical             :: take_old

        call nvtxStartRange("MERGE-IB-LOOKUP")

        r = num_ibs - num_ibs_pre
        if (r <= 0) return

        do i = 1, r
            ib_new_keys(i) = patch_ib(num_ibs_pre + i)%gbl_patch_id
            ib_new_vals(i) = num_ibs_pre + i
        end do
        call s_sort_int_key_value(ib_new_keys, ib_new_vals, r)

        i = num_ibs_pre; j = r; k = num_ibs
        do while (j >= 1)
            ! Fortran does not short-circuit .and., so the exhausted-head test stands on its own
            take_old = .false.
            if (i >= 1) take_old = ib_lookup_keys(i) > ib_new_keys(j)

            if (take_old) then
                ib_lookup_keys(k) = ib_lookup_keys(i); ib_lookup_vals(k) = ib_lookup_vals(i)
                i = i - 1
            else
                ib_lookup_keys(k) = ib_new_keys(j); ib_lookup_vals(k) = ib_new_vals(j)
                j = j - 1
            end if
            k = k - 1
        end do

        $:GPU_UPDATE(device='[ib_lookup_keys(1:num_ibs), ib_lookup_vals(1:num_ibs)]')

        call nvtxEndRange()

    end subroutine s_merge_ib_lookup

    !> Determine the periodic wrapping bounds in each direction
    subroutine s_get_periodicities(xp_lower, xp_upper, yp_lower, yp_upper, zp_lower, zp_upper)

        integer, intent(out)           :: xp_lower, xp_upper, yp_lower, yp_upper
        integer, intent(out), optional :: zp_lower, zp_upper

        ! check domain wraps in x, y

        #:for X in [('x'), ('y')]
            ! check for periodicity
            if (ib_bc_${X}$%beg == BC_PERIODIC) then
                ${X}$p_lower = -1
                ${X}$p_upper = 1
            else
                ! if it is not periodic, then both elements are 0
                ${X}$p_lower = 0
                ${X}$p_upper = 0
            end if
        #:endfor

        ! 3D cylindrical: bodies are placed in Cartesian space, where theta wraps by itself
        if (grid_geometry == 3) then
            yp_lower = 0; yp_upper = 0
        end if

        ! z only if 3D
        if (present(zp_lower) .and. num_dims == 3 .and. grid_geometry /= 3) then
            if (ib_bc_z%beg == BC_PERIODIC) then
                zp_lower = -1
                zp_upper = 1
            else
                zp_lower = 0
                zp_upper = 0
            end if
        else if (present(zp_lower)) then
            zp_lower = 0
            zp_upper = 0
        end if

    end subroutine s_get_periodicities

    !> Archimedes spiral function
    pure elemental function f_r(myth, offset, a)

        $:GPU_ROUTINE(parallelism='[seq]')
        real(wp), intent(in) :: myth, offset, a
        real(wp)             :: b
        real(wp)             :: f_r

        ! r(th) = a + b*th

        b = 2._wp*a/(2._wp*pi)
        f_r = a + b*myth + offset

    end function f_r

end module m_ib_patches
