!>
!! @file
!! @brief Contains module m_collisions

#:include 'macros.fpp'

!> @brief Collision handling for immersed boundaries and Euler-Lagrange particles: contact detection, soft-sphere normal and
!! tangential forces, wall overlaps, and torques
module m_collisions

    use m_derived_types      !< Definitions of the derived types
    use m_global_parameters  !< Definitions of the global parameters
    use m_helper
    use m_helper_basic       !< Functions to compare floating point numbers
    use m_constants
    use m_compute_levelset
    use m_ib_patches
    use m_model
    use m_mpi_proxy

    implicit none

    private; public :: s_apply_IB_collisions, s_apply_EL_collisions, s_initialize_collisions_module, &
        & s_finalize_collisions_module, f_neighborhood_ranks_own_location, collisions_active
    ! overlap distances for computing collisions
    integer, allocatable, dimension(:,:)  :: collision_lookup
    real(wp), allocatable, dimension(:,:) :: wall_overlap_distances
    real(wp)                              :: spring_stiffness, damping_parameter
    $:GPU_DECLARE(create='[spring_stiffness, damping_parameter]')
    $:GPU_DECLARE(create='[collision_lookup, wall_overlap_distances]')

    !> true when any IB-IB or IB-wall contact was detected on this rank since the last adaptive-dt computation
    logical :: collisions_active

    !> Uniform bins over a bounding box for the contact search: bin b = 0..nb - 1 spans lo + [b, b + 1)*w in each direction
    type t_bin_grid
        real(wp), dimension(3) :: lo, w
        integer, dimension(3)  :: nb
    end type t_bin_grid

    !> Most bins per stored body in a contact-search grid; sparser sets get wider bins
    real(wp), parameter :: max_bins_per_body = 16._wp

    !> EL contact cell list: el_bin_head(b) is the last particle pushed onto bin b (0 if empty), el_bin_next(k) the next one in k's
    !! bin
    integer, allocatable, dimension(:) :: el_bin_head, el_bin_next
    $:GPU_DECLARE(create='[el_bin_head, el_bin_next]')

    !> IB contact search store: this rank's IBs at 1..num_ibs, then periodic images of those near a periodic global boundary. Entry
    !! k is a sphere at ib_store_pos(k,:) of radius ib_store_rad(k), the copy of patch_ib(ib_store_idx(k)) with encoded id
    !! ib_store_enc(k) (which carries the image); ib_bin_head and ib_bin_next are its cell list.
    real(wp), allocatable, dimension(:,:) :: ib_store_pos
    real(wp), allocatable, dimension(:)   :: ib_store_rad
    integer, allocatable, dimension(:)    :: ib_store_idx, ib_store_enc, ib_bin_head, ib_bin_next
    $:GPU_DECLARE(create='[ib_store_pos, ib_store_rad, ib_store_idx, ib_store_enc, ib_bin_head, ib_bin_next]')

contains

    !> @brief the point that decides which rank owns a body pair: the contact point built from the lower global id's own centroid
    !! and the minimum-image offset to the other, so every rank holding the pair computes the same bits whichever periodic images it
    !! found the pair through
    subroutine s_pair_owner_point(pa, pb, point)

        $:GPU_ROUTINE(parallelism='[seq]')
        type(ib_patch_parameters), intent(in) :: pa, pb
        real(wp), intent(out)                 :: point(3)
        real(wp)                              :: base(3), rel(3), rb, span, d

        if (pa%gbl_patch_id < pb%gbl_patch_id) then
            base(1) = pa%x_centroid; base(2) = pa%y_centroid; base(3) = 0._wp
            rel(1) = pb%x_centroid - base(1); rel(2) = pb%y_centroid - base(2); rel(3) = 0._wp - base(3); rb = pa%radius
            if (num_dims == 3) then
                base(3) = pa%z_centroid; rel(3) = pb%z_centroid - base(3)
            end if
        else
            base(1) = pb%x_centroid; base(2) = pb%y_centroid; base(3) = 0._wp
            rel(1) = pa%x_centroid - base(1); rel(2) = pa%y_centroid - base(2); rel(3) = 0._wp - base(3); rb = pb%radius
            if (num_dims == 3) then
                base(3) = pb%z_centroid; rel(3) = pa%z_centroid - base(3)
            end if
        end if
        #:for X, D in [('x', 1), ('y', 2), ('z', 3)]
            if (num_dims >= ${D}$ .and. ib_bc_${X}$%beg == BC_PERIODIC) then
                span = glb_bounds(${D}$)%end - glb_bounds(${D}$)%beg
                rel(${D}$) = rel(${D}$) - span*anint(rel(${D}$)/span)
            end if
        #:endfor
        d = norm2(rel)  ! once, as a scalar: norm2 inside the array expression needs a device heap temporary
        point = base + rel/d*(rb - 0.5_wp*(pa%radius + pb%radius - d))

    end subroutine s_pair_owner_point

    !> @brief inverse effective tangential mass of a sphere or circle at its contact point: 1/m + r^2/I
    function f_inv_tangential_mass(patch) result(inv_mass)

        $:GPU_ROUTINE(parallelism='[seq]')
        type(ib_patch_parameters), intent(in) :: patch
        real(wp)                              :: inv_mass

        inv_mass = 1._wp/patch%mass
        if (patch%moment > 0._wp) inv_mass = inv_mass + patch%radius**2/patch%moment

    end function f_inv_tangential_mass

    !> @brief scales the slip velocity into the friction direction, -F_t = mu*|F_n|*v_t/max(|v_t|, eps). With ib_friction_slip_eps >
    !! 0, eps is floored at the stick limit mu*|F_n|*dt/m_t, which keeps the explicit update stable. With 0 it is v_t/|v_t|, left
    !! unscaled at exactly zero slip.
    subroutine s_friction_direction(tangential_vector, normal_force_mag, inv_mass_t)

        $:GPU_ROUTINE(parallelism='[seq]')
        real(wp), intent(inout) :: tangential_vector(3)
        real(wp), intent(in)    :: normal_force_mag, inv_mass_t
        real(wp)                :: slip

        slip = norm2(tangential_vector)
        if (ib_friction_slip_eps > 0._wp) then
            tangential_vector = tangential_vector/max(slip, ib_friction_slip_eps, &
                & coefficient_of_friction*normal_force_mag*dt*inv_mass_t)
        else if (.not. f_approx_equal(slip, 0._wp)) then
            tangential_vector = tangential_vector/slip
        end if

    end subroutine s_friction_direction

    subroutine s_initialize_collisions_module()

        real(wp) :: e

        e = coefficient_of_restitution
        damping_parameter = -2._wp*log(e)/collision_time
        spring_stiffness = (pi**2 + log(e)**2)/(collision_time**2)
        $:GPU_UPDATE(device='[damping_parameter, spring_stiffness]')

        ! particles are loaded after this, so the EL part of the lookup grows on the first s_apply_EL_collisions
        call s_resize_collision_lookup(0)

        if (ib) then
            @:ALLOCATE(wall_overlap_distances(num_local_ibs_max*27, 6))
            wall_overlap_distances = 0
            $:GPU_UPDATE(device='[wall_overlap_distances]')
        end if

        collisions_active = .false.
        $:GPU_UPDATE(device='[coefficient_of_friction, ib_friction_slip_eps]')
        $:GPU_UPDATE(device='[ib_bc_x%beg, ib_bc_x%end, ib_bc_y%beg, ib_bc_y%end, ib_bc_z%beg, ib_bc_z%end]')

    end subroutine s_initialize_collisions_module

    !> Make collision_lookup hold the IB pair bound (when ib) and twice num_pairs EL pairs; it only grows. Contents are rebuilt by
    !! every detection, so they are not kept.
    subroutine s_resize_collision_lookup(num_pairs)

        integer, intent(in) :: num_pairs
        integer             :: capacity

        capacity = max(2*num_pairs, 1)
        if (ib) capacity = max(capacity, num_local_ibs_max*27*8)
        if (allocated(collision_lookup)) then
            if (size(collision_lookup, 1) >= capacity) return
            @:DEALLOCATE(collision_lookup)
        end if
        @:ALLOCATE(collision_lookup(capacity, 4))
        collision_lookup = 0
        $:GPU_UPDATE(device='[collision_lookup]')

    end subroutine s_resize_collision_lookup

    subroutine s_apply_IB_collisions(forces, torques)

        real(wp), dimension(num_ibs, 3), intent(inout) :: forces, torques
        integer                                        :: num_considered_collisions, i, l, pid1, pid2, decoded_id
        integer, dimension(3)                          :: periodic_image_1, periodic_image_2
        logical                                        :: any_wall_collision
        real(wp), dimension(3)                         :: pos, vel, angular_vel, force, torque
        real(wp), dimension(3)                         :: pos_2, vel_2, angular_vel_2, torque_2, contact_point, dpos
        real(wp), dimension(6)                         :: wall_overlaps
        real(wp)                                       :: radius, mass, max_overlap, distance, overlap_distance

        ! return if no collisions

        if (collision_model == 0) return

        ! iterating over particles, determine if they are colliding with the wall
        max_overlap = 0._wp
        $:GPU_PARALLEL_LOOP(private='[i, pos, wall_overlaps]', reduction='[[max_overlap]]', reductionOp='[max]')
        do i = 1, num_ibs
            pos(1) = patch_ib(i)%x_centroid; pos(2) = patch_ib(i)%y_centroid; pos(3) = 0._wp
            if (num_dims == 3) pos(3) = patch_ib(i)%z_centroid
            call s_detect_wall_overlaps(pos, patch_ib(i)%radius, .true., wall_overlaps)
            wall_overlap_distances(i,:) = wall_overlaps
            max_overlap = max(max_overlap, maxval(wall_overlaps))
        end do
        $:END_GPU_PARALLEL_LOOP()
        any_wall_collision = max_overlap > 0._wp

        ! apply wall collisions
        $:GPU_PARALLEL_LOOP(private='[i, l, pos, vel, radius, angular_vel, mass, wall_overlaps, force, torque]', &
                            & copy='[forces, torques]')
        do i = 1, num_ibs
            pos(1) = patch_ib(i)%x_centroid; pos(2) = patch_ib(i)%y_centroid; pos(3) = 0._wp
            if (num_dims == 3) pos(3) = patch_ib(i)%z_centroid
            vel = patch_ib(i)%vel
            angular_vel = patch_ib(i)%angular_vel
            radius = patch_ib(i)%radius
            mass = patch_ib(i)%mass
            wall_overlaps = wall_overlap_distances(i,:)

            force = 0._wp; torque = 0._wp
            select case (collision_model)
            case(1)  ! soft sphere model
                call s_soft_sphere_wall_force(pos, vel, radius, mass, f_inv_tangential_mass(patch_ib(i)), wall_overlaps, force, &
                                              & angular_vel, torque)
            end select

            ! one thread per IB, so no atomics
            do l = 1, num_dims
                forces(i, l) = forces(i, l) + force(l)
                torques(i, l) = torques(i, l) + torque(l)
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

        ! cell-list search; every pair in the lookup overlaps
        call s_detect_ib_collisions(num_considered_collisions)

        ! accumulate across RK stages; consumed (and reset) by s_compute_dt once per time step
        collisions_active = collisions_active .or. any_wall_collision .or. (num_considered_collisions > 0)

        ! apply IB-IB collisions
        $:GPU_PARALLEL_LOOP(private='[i, l, pid1, pid2, decoded_id, periodic_image_1, periodic_image_2, pos, vel, angular_vel, &
                            & pos_2, vel_2, angular_vel_2, force, torque, torque_2, distance, overlap_distance, contact_point, &
                            & dpos]', copy='[forces, torques]')
        do i = 1, num_considered_collisions
            pid1 = collision_lookup(i, 1)
            pid2 = collision_lookup(i, 2)
            if (pid1 <= 0 .or. pid2 <= 0) cycle

            ! the encoded ids carry which periodic image of each IB is in contact
            call s_decode_patch_periodicity(collision_lookup(i, 3), decoded_id, periodic_image_1(1), periodic_image_1(2), &
                                            & periodic_image_1(3))
            call s_decode_patch_periodicity(collision_lookup(i, 4), decoded_id, periodic_image_2(1), periodic_image_2(2), &
                                            & periodic_image_2(3))
            pos(1) = patch_ib(pid1)%x_centroid; pos(2) = patch_ib(pid1)%y_centroid; pos(3) = 0._wp
            pos_2(1) = patch_ib(pid2)%x_centroid; pos_2(2) = patch_ib(pid2)%y_centroid; pos_2(3) = 0._wp
            if (num_dims == 3) then
                pos(3) = patch_ib(pid1)%z_centroid
                pos_2(3) = patch_ib(pid2)%z_centroid
            end if
            do l = 1, num_dims
                pos(l) = pos(l) + real(periodic_image_1(l), wp)*(glb_bounds(l)%end - glb_bounds(l)%beg)
                pos_2(l) = pos_2(l) + real(periodic_image_2(l), wp)*(glb_bounds(l)%end - glb_bounds(l)%beg)
            end do

            ! only overlapping pairs are passed to the collision model
            dpos = pos_2 - pos
            distance = norm2(dpos)
            overlap_distance = patch_ib(pid1)%radius + patch_ib(pid2)%radius - distance
            if (overlap_distance <= 0._wp .or. distance < sgm_eps) cycle

            ! IB forces are summed across ranks afterwards, so only the rank holding the contact point applies the pair; the point
            ! is computed the same way on every rank (pid1 and the images are rank-local)
            call s_pair_owner_point(patch_ib(pid1), patch_ib(pid2), contact_point)
            if (.not. f_local_rank_owns_location(contact_point, glb_bounds)) cycle

            vel = patch_ib(pid1)%vel
            vel_2 = patch_ib(pid2)%vel
            angular_vel = patch_ib(pid1)%angular_vel
            angular_vel_2 = patch_ib(pid2)%angular_vel

            force = 0._wp; torque = 0._wp; torque_2 = 0._wp
            select case (collision_model)
            case (1)  ! soft sphere model
                call s_perform_soft_sphere_collision(pos, vel, patch_ib(pid1)%radius, patch_ib(pid1)%mass, pos_2, vel_2, &
                                                     & patch_ib(pid2)%radius, patch_ib(pid2)%mass, &
                                                     & f_inv_tangential_mass(patch_ib(pid1)) &
                                                     & + f_inv_tangential_mass(patch_ib(pid2)), force, angular_vel, &
                                                     & angular_vel_2, torque, torque_2)
            end select

            ! equal and opposite force on the second IB
            do l = 1, num_dims
                $:GPU_ATOMIC(atomic='update')
                forces(pid1, l) = forces(pid1, l) + force(l)
                $:GPU_ATOMIC(atomic='update')
                torques(pid1, l) = torques(pid1, l) + torque(l)
                $:GPU_ATOMIC(atomic='update')
                forces(pid2, l) = forces(pid2, l) - force(l)
                $:GPU_ATOMIC(atomic='update')
                torques(pid2, l) = torques(pid2, l) + torque_2(l)
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_apply_IB_collisions

    !> Add the wall and particle-particle contact accelerations of the num_particles owned EL particles to accelerations, dividing
    !! by the same inertia as the hydrodynamic force (mass plus added mass). The num_halo copies stored after them are partners
    !! only: the rank owning each copy computes the same pair and applies the opposite force itself.
    subroutine s_apply_EL_collisions(num_particles, num_halo, positions, velocities, radii, masses, added_masses, accelerations)

        integer, intent(in)                     :: num_particles, num_halo
        real(wp), dimension(:,:,:), intent(in)  :: positions, velocities  !< (particle, component, RK level); level 2 is current
        real(wp), dimension(:), intent(in)      :: radii, masses, added_masses
        real(wp), dimension(:,:), intent(inout) :: accelerations
        integer                                 :: num_considered_collisions, i, l, pid1, pid2
        logical                                 :: any_wall_collision
        real(wp), dimension(3)                  :: pos, vel, pos_2, vel_2, force
        real(wp), dimension(6)                  :: wall_overlaps
        real(wp)                                :: max_overlap

        if (collision_model == 0) return

        ! room for 12 contacts per owned particle (3D close packing), sized from the local count
        if (12*num_particles > size(collision_lookup, 1)) call s_resize_collision_lookup(12*num_particles)

        ! apply wall collisions; one thread per particle, so no atomics
        max_overlap = 0._wp
        $:GPU_PARALLEL_LOOP(private='[i, l, pos, vel, wall_overlaps, force]', reduction='[[max_overlap]]', reductionOp='[max]')
        do i = 1, num_particles
            pos = positions(i,:,2)
            if (num_dims == 2) pos(3) = 0._wp
            vel = velocities(i,:,2)
            ! reflective faces get mirror-image halo particles instead (s_build_halo_particles)
            call s_detect_wall_overlaps(pos, radii(i), .false., wall_overlaps)
            max_overlap = max(max_overlap, maxval(wall_overlaps))

            force = 0._wp
            select case (collision_model)
            case (1)  ! soft sphere model
                call s_soft_sphere_wall_force(pos, vel, radii(i), masses(i), 1._wp/masses(i), wall_overlaps, force)
            end select

            do l = 1, num_dims
                accelerations(i, l) = accelerations(i, l) + force(l)/(masses(i) + added_masses(i))
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()
        any_wall_collision = max_overlap > 0._wp

        ! cell-list search; every pair in the lookup overlaps
        call s_detect_el_collisions(num_particles, num_halo, positions, radii, num_considered_collisions)
        if (num_considered_collisions > size(collision_lookup, 1)) then
            ! more contacts than reserved (e.g. deep overlaps or unequal radii): grow to the count found and detect again
            call s_resize_collision_lookup(num_considered_collisions)
            call s_detect_el_collisions(num_particles, num_halo, positions, radii, num_considered_collisions)
        end if

        ! accumulate across RK stages; consumed (and reset) by s_compute_dt once per time step
        collisions_active = collisions_active .or. any_wall_collision .or. (num_considered_collisions > 0)

        ! apply particle-particle collisions
        $:GPU_PARALLEL_LOOP(private='[i, l, pid1, pid2, pos, vel, pos_2, vel_2, force]')
        do i = 1, num_considered_collisions
            pid1 = collision_lookup(i, 1)
            pid2 = collision_lookup(i, 2)
            pos = positions(pid1,:,2)
            pos_2 = positions(pid2,:,2)
            if (num_dims == 2) then
                pos(3) = 0._wp
                pos_2(3) = 0._wp
            end if
            vel = velocities(pid1,:,2)
            vel_2 = velocities(pid2,:,2)

            force = 0._wp
            select case (collision_model)
            case (1)  ! soft sphere model
                call s_perform_soft_sphere_collision(pos, vel, radii(pid1), masses(pid1), pos_2, vel_2, radii(pid2), &
                                                     & masses(pid2), 1._wp/masses(pid1) + 1._wp/masses(pid2), force)
            end select

            ! equal and opposite force on the second particle; a halo copy (pid2 > num_particles) has no added mass here and its
            ! owner applies the force itself
            do l = 1, num_dims
                $:GPU_ATOMIC(atomic='update')
                accelerations(pid1, l) = accelerations(pid1, l) + force(l)/(masses(pid1) + added_masses(pid1))
            end do
            if (pid2 <= num_particles) then
                do l = 1, num_dims
                    $:GPU_ATOMIC(atomic='update')
                    accelerations(pid2, l) = accelerations(pid2, l) - force(l)/(masses(pid2) + added_masses(pid2))
                end do
            end if
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_apply_EL_collisions

    !> Linear spring-dashpot with Coulomb friction (Cundall & Strack, Geotechnique 29(1), 1979) between two overlapping spheres or
    !! circles. Body 2 receives -force_1. Rotation and torques are included only when they are passed.
    subroutine s_perform_soft_sphere_collision(pos_1, vel_1, radius_1, mass_1, pos_2, vel_2, radius_2, mass_2, inv_mass_t, &
        & force_1, angular_vel_1, angular_vel_2, torque_1, torque_2)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), dimension(3), intent(in) :: pos_1, vel_1, pos_2, vel_2
        real(wp), intent(in) :: radius_1, mass_1, radius_2, mass_2
        real(wp), intent(in) :: inv_mass_t  !< inverse effective tangential mass of the contact, for the friction stick limit
        real(wp), dimension(3), intent(out) :: force_1
        real(wp), dimension(3), intent(in), optional :: angular_vel_1, angular_vel_2
        real(wp), dimension(3), intent(out), optional :: torque_1, torque_2
        real(wp) :: overlap_distance, center_distance
        real(wp), dimension(3) :: normal_vector
        real(wp), dimension(3) :: normal_velocity, tangential_vector, normal_force, tangential_force, radial_vector, &
             & rotation_velocity, vel1, vel2
        real(wp) :: k, eta, effective_mass  ! the spring stiffness and damping coefficient and mass of a specific interaction

        force_1 = 0._wp
        if (present(torque_1)) torque_1 = 0._wp
        if (present(torque_2)) torque_2 = 0._wp

        ! the caller guarantees overlap_distance > 0; coincident centers have no contact direction
        normal_vector = pos_2 - pos_1
        center_distance = norm2(normal_vector)
        if (center_distance < sgm_eps) return
        overlap_distance = radius_1 + radius_2 - center_distance
        normal_vector = normal_vector/center_distance

        ! compute constants of the collision
        effective_mass = 1.0_wp/((1.0_wp/mass_1) + (1._wp/mass_2))
        k = spring_stiffness*effective_mass
        eta = damping_parameter*effective_mass

        ! velocity of each surface at the contact point
        vel1 = vel_1
        vel2 = vel_2
        if (present(torque_1)) then
            radial_vector = normal_vector*(radius_1 - 0.5_wp*overlap_distance)
            call s_cross_product(angular_vel_1, radial_vector, rotation_velocity)
            vel1 = vel_1 + rotation_velocity
            radial_vector = normal_vector*(-1.0_wp)*(radius_2 - 0.5_wp*overlap_distance)
            call s_cross_product(angular_vel_2, radial_vector, rotation_velocity)
            vel2 = vel_2 + rotation_velocity
        end if

        normal_velocity = dot_product(vel1 - vel2, normal_vector)*normal_vector
        tangential_vector = (vel1 - vel2) - normal_velocity

        ! compute force and torque
        normal_force = -k*overlap_distance*normal_vector - eta*normal_velocity
        call s_friction_direction(tangential_vector, norm2(normal_force), inv_mass_t)
        tangential_force = -coefficient_of_friction*norm2(normal_force)*tangential_vector
        force_1 = normal_force + tangential_force

        ! body 2's lever arm and tangential force both flip, so its torque keeps the sign
        if (present(torque_1)) then
            radial_vector = normal_vector*radius_1
            call s_cross_product(radial_vector, tangential_force, torque_1)
            torque_2 = torque_1*radius_2/radius_1
        end if

    end subroutine s_perform_soft_sphere_collision

    !> Soft-sphere contact between one sphere or circle and every domain wall it overlaps. A reflective face acts as the
    !! mirror-image body, whose contact gives the same normal force and no tangential slip, so it is a frictionless wall.
    subroutine s_soft_sphere_wall_force(pos, vel, radius, mass, inv_mass_t, wall_overlaps, force, angular_vel, torque)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), dimension(3), intent(in) :: pos, vel
        real(wp), intent(in) :: radius, mass
        real(wp), intent(in) :: inv_mass_t  !< inverse effective tangential mass, for the friction stick limit
        real(wp), dimension(6), intent(in) :: wall_overlaps
        real(wp), dimension(3), intent(out) :: force
        real(wp), dimension(3), intent(in), optional :: angular_vel
        real(wp), dimension(3), intent(out), optional :: torque
        integer :: i, face_bc
        real(wp), dimension(3) :: normal_force, tangential_force, normal_vector, normal_velocity, tangential_vector, wall_torque, &
             & radial_vector, rotation_velocity, velocity
        real(wp) :: k, eta  ! the spring stiffness and damping coefficient for a specific

        force = 0._wp
        if (present(torque)) torque = 0._wp

        ! ensure the local rank owns that collision before proceeding
        if (.not. f_local_rank_owns_location(pos, glb_bounds)) return

        k = spring_stiffness*mass
        eta = damping_parameter*mass

        do i = 1, num_dims*2
            ! only compute force contributions if there was an overlap
            if (f_approx_equal(wall_overlaps(i), 0._wp)) cycle

            select case (i)
            case (1)  ! x domain left
                normal_vector(1) = -1._wp; normal_vector(2) = 0._wp; normal_vector(3) = 0._wp
                face_bc = ib_bc_x%beg
            case (2)  ! x domain right
                normal_vector(1) = 1._wp; normal_vector(2) = 0._wp; normal_vector(3) = 0._wp
                face_bc = ib_bc_x%end
            case (3)  ! y domain bottom
                normal_vector(1) = 0._wp; normal_vector(2) = -1._wp; normal_vector(3) = 0._wp
                face_bc = ib_bc_y%beg
            case (4)  ! y domain top
                normal_vector(1) = 0._wp; normal_vector(2) = 1._wp; normal_vector(3) = 0._wp
                face_bc = ib_bc_y%end
            case (5)  ! z domain back
                normal_vector(1) = 0._wp; normal_vector(2) = 0._wp; normal_vector(3) = -1._wp
                face_bc = ib_bc_z%beg
            case (6)  ! z domain front
                normal_vector(1) = 0._wp; normal_vector(2) = 0._wp; normal_vector(3) = 1._wp
                face_bc = ib_bc_z%end
            end select

            velocity = vel
            if (present(torque)) then
                ! get the vector that points from the centroid to the point of collision
                radial_vector = normal_vector*(radius - wall_overlaps(i))
                ! convert the angular velocity to linear velocity
                call s_cross_product(angular_vel, radial_vector, rotation_velocity)
                velocity = velocity + rotation_velocity
            end if

            ! standard soft-sphere collision  with the wall
            normal_velocity = dot_product(velocity, normal_vector)*normal_vector
            tangential_vector = velocity - normal_velocity
            normal_force = -k*wall_overlaps(i)*normal_vector - eta*normal_velocity
            tangential_force = 0._wp
            if (face_bc /= BC_REFLECTIVE) then
                call s_friction_direction(tangential_vector, norm2(normal_force), inv_mass_t)
                tangential_force = -coefficient_of_friction*norm2(normal_force)*tangential_vector
            end if
            force = force + (normal_force + tangential_force)

            ! compute the torque if that is requested
            if (present(torque)) then
                radial_vector = normal_vector*radius
                call s_cross_product(radial_vector, tangential_force, wall_torque)
                torque = torque + wall_torque
            end if
        end do

    end subroutine s_soft_sphere_wall_force

    !> Pair each IB on this rank with every overlapping IB or periodic image of one, from centroids and radii on a cell list (the
    !! contact model treats IBs as spheres or circles, so a body without a positive radius never collides). An image is a body
    !! shifted by one domain length along periodic directions, stored when its centroid is within 2 r_max of the domain. A pair is
    !! recorded once, by its lower global id, with the other body's image in its encoded id.
    subroutine s_detect_ib_collisions(num_considered_collisions)

        integer, intent(out)   :: num_considered_collisions
        type(t_bin_grid)       :: grid
        real(wp), dimension(3) :: span, lo, hi, pos
        real(wp)               :: r_max, margin, distance_squared
        integer, dimension(3)  :: bin
        integer                :: i, j, k, l, xp, yp, zp, xp_lower, xp_upper, yp_lower, yp_upper, zp_lower, zp_upper
        integer                :: num_stored, slot, enc, gbl_i, num_found, max_pairs
        integer                :: bx, by, bz, ix, iy, iz, nbx, nby, nbz
        logical                :: near_domain

        num_considered_collisions = 0
        if (num_ibs == 0) return
        call s_resize_ib_store(num_ibs)

        r_max = 0._wp
        $:GPU_PARALLEL_LOOP(private='[k]', reduction='[[r_max]]', reductionOp='[MAX]', copy='[r_max]')
        do k = 1, num_ibs
            r_max = max(r_max, patch_ib(k)%radius)
        end do
        $:END_GPU_PARALLEL_LOOP()
        if (r_max <= 0._wp) return

        margin = 2._wp*r_max
        lo = 0._wp; hi = 0._wp; span = 0._wp
        do l = 1, num_dims
            lo(l) = glb_bounds(l)%beg; hi(l) = glb_bounds(l)%end; span(l) = hi(l) - lo(l)
        end do
        call s_get_periodicities(xp_lower, xp_upper, yp_lower, yp_upper, zp_lower, zp_upper)

        $:GPU_PARALLEL_LOOP(private='[k]')
        do k = 1, num_ibs
            ib_store_pos(k, 1) = patch_ib(k)%x_centroid
            ib_store_pos(k, 2) = patch_ib(k)%y_centroid
            ib_store_pos(k, 3) = 0._wp
            if (num_dims == 3) ib_store_pos(k, 3) = patch_ib(k)%z_centroid
            ib_store_rad(k) = patch_ib(k)%radius
            ib_store_idx(k) = k
            ib_store_enc(k) = patch_ib(k)%gbl_patch_id
        end do
        $:END_GPU_PARALLEL_LOOP()

        ! images after the bodies; at most 26 per body, which the store holds
        num_stored = num_ibs
        $:GPU_PARALLEL_LOOP(private='[k, l, xp, yp, zp, pos, near_domain, slot, enc]', copy='[num_stored]', copyin='[span, lo, &
                            & hi, margin, xp_lower, xp_upper, yp_lower, yp_upper, zp_lower, zp_upper]')
        do k = 1, num_ibs
            if (patch_ib(k)%radius > 0._wp) then
                do xp = xp_lower, xp_upper
                    do yp = yp_lower, yp_upper
                        do zp = zp_lower, zp_upper
                            if (xp /= 0 .or. yp /= 0 .or. zp /= 0) then
                                pos(1) = patch_ib(k)%x_centroid + real(xp, wp)*span(1)
                                pos(2) = patch_ib(k)%y_centroid + real(yp, wp)*span(2)
                                pos(3) = 0._wp
                                if (num_dims == 3) pos(3) = patch_ib(k)%z_centroid + real(zp, wp)*span(3)
                                near_domain = .true.
                                do l = 1, num_dims
                                    if (pos(l) < lo(l) - margin .or. pos(l) > hi(l) + margin) near_domain = .false.
                                end do
                                if (near_domain) then
                                    $:GPU_ATOMIC(atomic='capture')
                                    num_stored = num_stored + 1
                                    slot = num_stored
                                    $:END_GPU_ATOMIC_CAPTURE()
                                    call s_encode_patch_periodicity(patch_ib(k)%gbl_patch_id, xp, yp, zp, enc)
                                    ib_store_pos(slot,:) = pos
                                    ib_store_rad(slot) = patch_ib(k)%radius
                                    ib_store_idx(slot) = k
                                    ib_store_enc(slot) = enc
                                end if
                            end if
                        end do
                    end do
                end do
            end if
        end do
        $:END_GPU_PARALLEL_LOOP()

        call s_bin_grid_from_bbox(ib_store_pos, ib_store_rad, num_stored, grid)
        call s_resize_ib_bins(grid%nb(1)*grid%nb(2)*grid%nb(3))
        call s_fill_cell_list(ib_store_pos, num_stored, grid, ib_bin_head, ib_bin_next)

        num_found = 0
        max_pairs = size(collision_lookup, 1)
        nbx = grid%nb(1); nby = grid%nb(2); nbz = grid%nb(3)
        $:GPU_PARALLEL_LOOP(private='[i, j, gbl_i, pos, bin, bx, by, bz, ix, iy, iz, distance_squared, slot]', &
                            & copy='[num_found]', copyin='[grid, nbx, nby, nbz, max_pairs]')
        do i = 1, num_ibs
            if (ib_store_rad(i) > 0._wp) then
                gbl_i = patch_ib(i)%gbl_patch_id
                pos = ib_store_pos(i,:)
                bin = f_bin_coords(pos, grid)
                bx = bin(1); by = bin(2); bz = bin(3)
                do iz = max(bz - 1, 0), min(bz + 1, nbz - 1)
                    do iy = max(by - 1, 0), min(by + 1, nby - 1)
                        do ix = max(bx - 1, 0), min(bx + 1, nbx - 1)
                            j = ib_bin_head(1 + ix + nbx*(iy + nby*iz))  ! f_bin_index
                            do while (j > 0)
                                if (ib_store_rad(j) > 0._wp .and. patch_ib(ib_store_idx(j))%gbl_patch_id > gbl_i) then
                                    distance_squared = (ib_store_pos(j, 1) - ib_store_pos(i, 1))**2 + (ib_store_pos(j, &
                                                        & 2) - ib_store_pos(i, 2))**2 + (ib_store_pos(j, 3) - ib_store_pos(i, 3))**2
                                    if (distance_squared < (ib_store_rad(i) + ib_store_rad(j))**2) then
                                        $:GPU_ATOMIC(atomic='capture')
                                        num_found = num_found + 1
                                        slot = num_found
                                        $:END_GPU_ATOMIC_CAPTURE()
                                        if (slot <= max_pairs) then
                                            collision_lookup(slot, 1) = i
                                            collision_lookup(slot, 2) = ib_store_idx(j)
                                            collision_lookup(slot, 3) = gbl_i
                                            collision_lookup(slot, 4) = ib_store_enc(j)
                                        end if
                                    end if
                                end if
                                j = ib_bin_next(j)
                            end do
                        end do
                    end do
                end do
            end if
        end do
        $:END_GPU_PARALLEL_LOOP()

        @:PROHIBIT(num_found > max_pairs, &
                   & "More collisions detected than memory to hold them. Consider increasing the size of the collision_lookup array")
        num_considered_collisions = num_found

    end subroutine s_detect_ib_collisions

    !> Make the IB store hold num_bodies bodies and up to 26 periodic images of each; it only grows.
    subroutine s_resize_ib_store(num_bodies)

        integer, intent(in) :: num_bodies
        integer             :: capacity

        if (allocated(ib_store_rad)) then
            if (size(ib_store_rad) >= 27*num_bodies) return
            @:DEALLOCATE(ib_store_pos, ib_store_rad, ib_store_idx, ib_store_enc, ib_bin_next)
        end if
        capacity = 27*(num_bodies + num_bodies/2)
        @:ALLOCATE(ib_store_pos(capacity, 3), ib_store_rad(capacity), ib_store_idx(capacity), ib_store_enc(capacity))
        @:ALLOCATE(ib_bin_next(capacity))

    end subroutine s_resize_ib_store

    !> Make the IB cell list hold num_bins bins; it only grows.
    subroutine s_resize_ib_bins(num_bins)

        integer, intent(in) :: num_bins

        if (allocated(ib_bin_head)) then
            if (size(ib_bin_head) >= num_bins) return
            @:DEALLOCATE(ib_bin_head)
        end if
        @:ALLOCATE(ib_bin_head(num_bins + num_bins/2))

    end subroutine s_resize_ib_bins

    !> Pair each owned EL particle i with every later owned particle or halo copy j that overlaps it, walking the cell list of its
    !! own and the adjacent bins. Appends every overlapping pair to collision_lookup and returns the full count, which exceeds the
    !! lookup size when pairs were dropped.
    subroutine s_detect_el_collisions(num_particles, num_halo, positions, radii, num_considered_collisions)

        integer, intent(in)                    :: num_particles, num_halo
        real(wp), dimension(:,:,:), intent(in) :: positions  !< (particle, component, RK level); level 2 is current
        real(wp), dimension(:), intent(in)     :: radii
        integer, intent(out)                   :: num_considered_collisions
        type(t_bin_grid)                       :: grid
        real(wp)                               :: distance_squared
        real(wp), dimension(3)                 :: pos
        integer, dimension(3)                  :: bin
        integer                                :: i, j, ix, iy, iz, pair_idx, num_found, max_pairs, num_stored
        integer                                :: bx, by, bz, nbx, nby, nbz

        num_found = 0
        num_considered_collisions = 0
        max_pairs = size(collision_lookup, 1)
        num_stored = num_particles + num_halo
        if (num_particles == 0) return

        call s_bin_grid_from_bbox(positions(:,:,2), radii, num_stored, grid)
        call s_resize_el_bins(grid%nb(1)*grid%nb(2)*grid%nb(3), num_stored)
        call s_fill_cell_list(positions(:,:,2), num_stored, grid, el_bin_head, el_bin_next)

        ! scalars in the walk: private arrays there spill to slow scratch memory on AMD GPUs
        nbx = grid%nb(1); nby = grid%nb(2); nbz = grid%nb(3)
        $:GPU_PARALLEL_LOOP(private='[i, j, pos, bin, bx, by, bz, ix, iy, iz, distance_squared, pair_idx]', copy='[num_found]', &
                            & copyin='[grid, nbx, nby, nbz, max_pairs]')
        do i = 1, num_particles
            pos = positions(i,:,2)
            bin = f_bin_coords(pos, grid)
            bx = bin(1); by = bin(2); bz = bin(3)
            do iz = max(bz - 1, 0), min(bz + 1, nbz - 1)
                do iy = max(by - 1, 0), min(by + 1, nby - 1)
                    do ix = max(bx - 1, 0), min(bx + 1, nbx - 1)
                        j = el_bin_head(1 + ix + nbx*(iy + nby*iz))  ! f_bin_index
                        do while (j > 0)
                            if (j > i) then
                                ! squared distances avoid norm2; d < r_i + r_j is the overlap test
                                distance_squared = (positions(j, 1, 2) - positions(i, 1, 2))**2 + (positions(j, 2, &
                                                    & 2) - positions(i, 2, 2))**2
                                if (num_dims == 3) distance_squared = distance_squared + (positions(j, 3, 2) - positions(i, 3, &
                                    & 2))**2
                                if (distance_squared < (radii(i) + radii(j))**2) then
                                    $:GPU_ATOMIC(atomic='capture')
                                    num_found = num_found + 1
                                    pair_idx = num_found
                                    $:END_GPU_ATOMIC_CAPTURE()
                                    if (pair_idx <= max_pairs) then
                                        collision_lookup(pair_idx, 1) = i
                                        collision_lookup(pair_idx, 2) = j
                                    end if
                                end if
                            end if
                            j = el_bin_next(j)
                        end do
                    end do
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

        num_considered_collisions = num_found

    end subroutine s_detect_el_collisions

    !> Make the EL cell list hold num_bins bins and num_stored particles; it only grows.
    subroutine s_resize_el_bins(num_bins, num_stored)

        integer, intent(in) :: num_bins, num_stored

        if (allocated(el_bin_head)) then
            if (size(el_bin_head) < num_bins) then
                @:DEALLOCATE(el_bin_head)
            end if
        end if
        if (.not. allocated(el_bin_head)) then
            @:ALLOCATE(el_bin_head(num_bins + num_bins/2))
        end if
        if (allocated(el_bin_next)) then
            if (size(el_bin_next) < num_stored) then
                @:DEALLOCATE(el_bin_next)
            end if
        end if
        if (.not. allocated(el_bin_next)) then
            @:ALLOCATE(el_bin_next(num_stored + num_stored/2))
        end if

    end subroutine s_resize_el_bins

    !> Uniform bins over the bounding box of n spheres (centers(1:n, 1:3), radii(1:n)), at least twice the largest radius wide so
    !! that two spheres in contact are in the same or adjacent bins.
    subroutine s_bin_grid_from_bbox(centers, radii, n, grid)

        real(wp), dimension(:,:), intent(in) :: centers
        real(wp), dimension(:), intent(in)   :: radii
        integer, intent(in)                  :: n
        type(t_bin_grid), intent(out)        :: grid
        real(wp)                             :: r_max, x_lo, y_lo, z_lo, x_hi, y_hi, z_hi
        real(wp), dimension(3)               :: hi
        integer                              :: k, l

        r_max = 0._wp
        x_lo = huge(1._wp); y_lo = huge(1._wp); z_lo = huge(1._wp)
        x_hi = -huge(1._wp); y_hi = -huge(1._wp); z_hi = -huge(1._wp)
        $:GPU_PARALLEL_LOOP(private='[k]', reduction='[[x_lo, y_lo, z_lo], [x_hi, y_hi, z_hi, r_max]]', reductionOp='[MIN, MAX]', &
                            & copy='[x_lo, y_lo, z_lo, x_hi, y_hi, z_hi, r_max]')
        do k = 1, n
            x_lo = min(x_lo, centers(k, 1)); x_hi = max(x_hi, centers(k, 1))
            y_lo = min(y_lo, centers(k, 2)); y_hi = max(y_hi, centers(k, 2))
            z_lo = min(z_lo, centers(k, 3)); z_hi = max(z_hi, centers(k, 3))
            r_max = max(r_max, radii(k))
        end do
        $:END_GPU_PARALLEL_LOOP()

        grid%lo = [x_lo, y_lo, z_lo]
        hi = [x_hi, y_hi, z_hi]
        grid%nb = 1
        grid%w = 1._wp
        do l = 1, num_dims
            grid%nb(l) = max(1, int(min((hi(l) - grid%lo(l))/(2._wp*r_max), 1.e9_wp)))
        end do
        ! wider bins find the same contacts: halve the most divided direction until the grid is within the bin budget
        do while (real(grid%nb(1), wp)*real(grid%nb(2), wp)*real(grid%nb(3), wp) > max(max_bins_per_body*real(n, wp), 1._wp))
            l = maxloc(grid%nb, 1)
            grid%nb(l) = max(1, grid%nb(l)/2)
        end do
        do l = 1, num_dims
            grid%w(l) = max((hi(l) - grid%lo(l))/real(grid%nb(l), wp), 2._wp*r_max)
        end do

    end subroutine s_bin_grid_from_bbox

    !> Push each of the n spheres onto the list of its bin: bin_head(b) is the last one pushed onto bin b (0 if empty) and
    !! bin_next(k) the next one in k's bin. bin_head and bin_next must hold the grid's bins and n entries.
    subroutine s_fill_cell_list(centers, n, grid, bin_head, bin_next)

        real(wp), dimension(:,:), intent(in) :: centers
        integer, intent(in)                  :: n
        type(t_bin_grid), intent(in)         :: grid
        integer, dimension(:), intent(inout) :: bin_head, bin_next
        real(wp), dimension(3)               :: pos
        integer, dimension(3)                :: bin
        integer                              :: b, k, old_head, num_bins

        num_bins = grid%nb(1)*grid%nb(2)*grid%nb(3)
        $:GPU_PARALLEL_LOOP(private='[b]', copyin='[num_bins]')
        do b = 1, num_bins
            bin_head(b) = 0
        end do
        $:END_GPU_PARALLEL_LOOP()

        $:GPU_PARALLEL_LOOP(private='[k, b, bin, pos, old_head]', copyin='[grid, n]')
        do k = 1, n
            pos = centers(k,:)
            bin = f_bin_coords(pos, grid)
            b = f_bin_index(bin, grid)
            $:GPU_ATOMIC(atomic='capture')
            old_head = bin_head(b)
            bin_head(b) = k
            $:END_GPU_ATOMIC_CAPTURE()
            bin_next(k) = old_head
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_fill_cell_list

    !> Bin (0-based, per direction) holding point x, clamped to the grid
    function f_bin_coords(x, grid) result(bin)

        $:GPU_ROUTINE(parallelism='[seq]')
        real(wp), dimension(3), intent(in) :: x
        type(t_bin_grid), intent(in)       :: grid
        integer, dimension(3)              :: bin
        integer                            :: l

        bin = 0
        do l = 1, num_dims
            bin(l) = min(int((x(l) - grid%lo(l))/grid%w(l)), grid%nb(l) - 1)
        end do

    end function f_bin_coords

    !> Index in a cell list of the bin with per-direction coordinates bin
    function f_bin_index(bin, grid) result(b)

        $:GPU_ROUTINE(parallelism='[seq]')
        integer, dimension(3), intent(in) :: bin
        type(t_bin_grid), intent(in)      :: grid
        integer                           :: b

        b = 1 + bin(1) + grid%nb(1)*(bin(2) + grid%nb(2)*bin(3))

    end function f_bin_index

    !> Distance a sphere or circle extends past each slip or no-slip domain wall, and each reflective face when reflective_walls
    !! (1/2: x beg/end, 3/4: y, 5/6: z); 0 if none. ib_bc_* are the global faces, so interior rank faces are never walls.
    subroutine s_detect_wall_overlaps(centroid, radius, reflective_walls, wall_overlaps)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), dimension(3), intent(in)  :: centroid
        real(wp), intent(in)                :: radius
        logical, intent(in)                 :: reflective_walls
        real(wp), dimension(6), intent(out) :: wall_overlaps

        wall_overlaps = 0._wp
        #:for X, DIR, IDX in [('x', 1, 1), ('y', 2, 3), ('z', 3, 5)]
            if (num_dims >= ${DIR}$) then
                ! with cyl_coord, a reflective y beg is the axis, not a mirror plane
                if (ib_bc_${X}$%beg == BC_SLIP_WALL .or. ib_bc_${X}$%beg == BC_NO_SLIP_WALL .or. (reflective_walls &
                    & .and. ib_bc_${X}$%beg == BC_REFLECTIVE .and. .not. (cyl_coord .and. ${DIR}$ == 2))) then
                    wall_overlaps(${IDX}$) = max(0._wp, glb_bounds(${DIR}$)%beg - (centroid(${DIR}$) - radius))
                end if
                if (ib_bc_${X}$%end == BC_SLIP_WALL .or. ib_bc_${X}$%end == BC_NO_SLIP_WALL .or. (reflective_walls &
                    & .and. ib_bc_${X}$%end == BC_REFLECTIVE)) then
                    wall_overlaps(${IDX}$ + 1) = max(0._wp, centroid(${DIR}$) + radius - glb_bounds(${DIR}$)%end)
                end if
            end if
        #:endfor

    end subroutine s_detect_wall_overlaps

    !> @brief function checks if this local MPI processor owns this specific collision
    function f_neighborhood_ranks_own_location(location) result(owns_collision)

        real(wp), dimension(3), intent(in) :: location
        logical                            :: owns_collision, periodic_owner
        real(wp)                           :: temp_neighbor_domain
        real(wp), dimension(3)             :: loc
        integer                            :: i

        owns_collision = .true.
        ! 3D cylindrical: a body is placed in Cartesian space, the ranks hold (x, r, theta) ranges
        loc = location
        if (cyl_coord .and. p > 0) loc = f_cart_to_cyl(location)

#ifdef MFC_MPI
        if (num_procs > 2) then
            ! catch the edge case where th collision lies just outside the computational domain
            owns_collision = .true.
            #:for X, ID in [('x', 1), ('y', 2,), ('z', 3,)]
                if (num_dims >= ${ID}$) then
                    if (ib_bc_${X}$%beg == BC_PERIODIC .and. neighbor_domain_${X}$%beg >= neighbor_domain_${X}$%end) then
                        ! project right side to the left
                        temp_neighbor_domain = neighbor_domain_${X}$%end + (glb_bounds(${ID}$)%end - glb_bounds(${ID}$)%beg)
                        periodic_owner = neighbor_domain_${X}$%beg <= loc(${ID}$) .and. loc(${ID}$) < temp_neighbor_domain
                        ! project the left side to the right
                        temp_neighbor_domain = neighbor_domain_${X}$%beg - (glb_bounds(${ID}$)%end - glb_bounds(${ID}$)%beg)
                        periodic_owner = periodic_owner .or. (temp_neighbor_domain <= loc(${ID}$) .and. loc(${ID}$) &
                                                              & < neighbor_domain_${X}$%end)

                        owns_collision = owns_collision .and. periodic_owner
                    else
                        owns_collision = owns_collision .and. neighbor_domain_${X}$%beg <= loc(${ID}$) .and. loc(${ID}$) &
                            & < neighbor_domain_${X}$%end
                    end if
                end if
            #:endfor
        end if
#endif

    end function f_neighborhood_ranks_own_location

    subroutine s_finalize_collisions_module()

        if (allocated(el_bin_head)) then
            @:DEALLOCATE(el_bin_head)
        end if
        if (allocated(el_bin_next)) then
            @:DEALLOCATE(el_bin_next)
        end if
        if (allocated(collision_lookup)) then
            @:DEALLOCATE(collision_lookup)
        end if
        if (ib) then
            @:DEALLOCATE(wall_overlap_distances)
            if (allocated(ib_store_rad)) then
                @:DEALLOCATE(ib_store_pos, ib_store_rad, ib_store_idx, ib_store_enc, ib_bin_next)
            end if
            if (allocated(ib_bin_head)) then
                @:DEALLOCATE(ib_bin_head)
            end if
        end if

    end subroutine s_finalize_collisions_module

end module m_collisions
