!>
!! @file m_particles_EL.fpp
!! @brief Contains module m_particles_EL

#:include 'macros.fpp'

!> Real fields of a particle MPI slot, as (names, indices, count) in pack order. Used by both pack and unpack routines to ensure
! consistent ordering of the fields.
#:set LAG_PARTICLE_REALS = [(['particle_mass', 'particle_rad'], '(k)', '1'), &
                          & (['particle_temp'], '(k, 1:2)', '2'), &
                          & (['f_p', 'fqs_fluct'], '(k, 1:3)', '3'), &
                          & (['particle_pos', 'particle_posPrev', 'particle_vel', 'particle_s'], '(k, 1:3, 1:2)', '6')]

!> Per-particle arrays as (name, type, extents after the particle index). State persists across stages and moves with the particle;
! scratch is recomputed every stage.
#:set PARTICLE_STATE = [('lag_part_id', 'integer', ['1:2']), ('particle_mass', 'real(wp)', []), &
                      & ('particle_seed', 'integer(seed_kind)', []), ('particle_rad', 'real(wp)', []), &
                      & ('particle_temp', 'real(wp)', ['1:2']), &
                      & ('particle_pos', 'real(wp)', ['1:3', '1:2']), &
                      & ('particle_posPrev', 'real(wp)', ['1:3', '1:2']), ('particle_vel', 'real(wp)', ['1:3', '1:2']), &
                      & ('particle_s', 'real(wp)', ['1:3', '1:2']), ('f_p', 'real(wp)', ['1:3']), &
                      & ('fqs_fluct', 'real(wp)', ['1:3'])]
#:set PARTICLE_SCRATCH = [('heat_rate', 'real(wp)', []), ('p_AM', 'real(wp)', []), ('particle_dposdt', 'real(wp)', ['1:3']), &
                        & ('particle_dveldt', 'real(wp)', ['1:3']), ('gSum', 'real(wp)', []), &
                        & ('fluid_vel_at_particle', 'real(wp)', ['1:3']), ('density_at_particle', 'real(wp)', []), &
                        & ('pres_at_particle', 'real(wp)', []), ('force_status', 'integer', []), &
                        & ('force_re_mach', 'real(wp)', ['1:2']), ('keep_particle', 'integer', []), ('gap_slots', 'integer', []), &
                        & ('fill_slots', 'integer', [])]
!> Real components of the state, in the order of an MPI slot: (name, subscripts after the particle index)
#:set PARTICLE_REALS = [(v[0], s) for v in PARTICLE_STATE if v[1] == 'real(wp)' &
                      & for s in ([''] if len(v[2]) == 0 else [', ' + str(i) for i in range(1, 4)] if len(v[2]) == 1 &
                      & else [', ' + str(i) + ', ' + str(j) for i in range(1, 4) for j in range(1, 3)])]
#:set PARTICLE_STATE_LIST = ', '.join(v[0] for v in PARTICLE_STATE) + ', n_el_particles_loc'
!> @brief Euler-Lagrange solid particle solver with two-way coupling.
!!
!! Tracks non-deformable solid particles in compressible flow using Gaussian volume-averaging (Maeda & Colonius, J. Computational
!! Physics, 361, 2018). Supports multiple drag correlations, pressure gradient and added mass forces.
!! Derived from the m_bubbles_EL module. Kernel functions are in m_particles_EL_kernels.
module m_particles_EL

    use m_global_parameters     !< Definitions of the global parameters
    use m_mpi_proxy             !< Message passing interface (MPI) module proxy
    use m_particles_EL_kernels  !< Definitions of the kernel functions
    use m_euler_lagrange        !< Utilities shared with the Lagrangian bubbles
    use m_variables_conversion  !< State variables type conversion procedures
    use m_eos
    use m_compile_specific
    use m_boundary_common
    use m_helper_basic          !< Functions to compare floating point numbers
    use m_sim_helpers
    use m_constants, only: coupling_one_way, coupling_two_way, coupling_four_way
    use m_collisions, only: s_apply_EL_collisions
    use m_helper
    use m_mpi_common
    use m_chemistry
    use ieee_arithmetic

    implicit none

    private
    public :: s_initialize_particles_EL_module, s_finalize_particles_EL_module, s_compute_particles_EL_dynamics, &
        & s_compute_particle_gradients, s_compute_particles_EL_source, s_update_lagrange_particles_tdv_rk, &
        & s_sync_particles_for_save, q_particles, lag_part_id, particle_pos, particle_posPrev, particle_vel, particle_rad, &
        & particle_mass, particle_temp, particle_seed, f_p, fqs_fluct, fluid_vel_at_particle, density_at_particle, &
        & s_lag_particle_bbox_local, s_particles_EL_rhs_frame, s_particles_EL_frame_smear, s_particles_EL_resmear, &
        & s_particles_EL_ship_guests, s_particles_EL_return_guests

    integer                              :: particle_cap  !< Allocated length of the per-particle arrays
    integer, allocatable, dimension(:,:) :: lag_part_id   !< Global and local IDs
    $:GPU_DECLARE(create='[lag_part_id]')

    real(wp), allocatable, dimension(:) :: particle_mass  !< Particle Mass
    $:GPU_DECLARE(create='[particle_mass]')

    real(wp), allocatable, dimension(:,:) :: particle_temp  !< Committed and stage temperatures [K]
    real(wp), allocatable, dimension(:)   :: heat_rate      !< Power transferred from the gas to a particle [W]
    $:GPU_DECLARE(create='[particle_temp, heat_rate]')
    real(wp), allocatable, dimension(:) :: p_AM  !< Particle Added Mass
    $:GPU_DECLARE(create='[p_AM]')

    integer(seed_kind), allocatable, dimension(:) :: particle_seed  !< State of the particle's fluctuation-model RNG
    $:GPU_DECLARE(create='[particle_seed]')

    ! Particle state arrays use dimensions (particle_cap, component, stage): component: 1=x, 2=y, 3=z for position/velocity stage:
    ! 1=committed state at current time level, 2=intermediate RK stage value

    real(wp), allocatable, dimension(:) :: particle_rad  !< Particle radius (constant: particles are rigid)
    $:GPU_DECLARE(create='[particle_rad]')

    ! (nPart, 1-> x or 2->y or 3 ->z, 1 -> actual or 2 -> temporal val)
    real(wp), allocatable, dimension(:,:,:) :: particle_pos      !< Particle's position
    real(wp), allocatable, dimension(:,:,:) :: particle_posPrev  !< Particle's previous position
    real(wp), allocatable, dimension(:,:,:) :: particle_vel      !< Particle's velocity
    real(wp), allocatable, dimension(:,:,:) :: particle_s        !< Particle's computational cell position in real format
    $:GPU_DECLARE(create='[particle_pos, particle_posPrev, particle_vel, particle_s]')
    ! RHS of the current RK stage: (nPart, 1-> x or 2->y or 3 ->z)
    real(wp), allocatable, dimension(:,:) :: particle_dposdt  !< Time derivative of the particle's position
    real(wp), allocatable, dimension(:,:) :: particle_dveldt  !< Time derivative of the particle's velocity
    $:GPU_DECLARE(create='[particle_dposdt, particle_dveldt]')

    !> Eulerian projection of particle data (volume fraction, momentum, sources)
    type(scalar_field), dimension(:), allocatable :: q_particles
    type(scalar_field), dimension(:), allocatable :: kahan_comp_particles  !< Kahan compensation for q_particles accumulation

    !> Interpolated Eulerian field gradients at particle locations
    type(scalar_field), dimension(:), allocatable :: field_vars        !< For cell quantities (field gradients, etc.)
    type(scalar_field), dimension(:), allocatable :: rhs_old           !< For previous rhs values
    type(scalar_field), dimension(:), allocatable :: weights_x_interp  !< For precomputing weights
    type(scalar_field), dimension(:), allocatable :: weights_y_interp  !< For precomputing weights
    type(scalar_field), dimension(:), allocatable :: weights_z_interp  !< For precomputing weights
    integer                                       :: nWeights_interp

    $:GPU_DECLARE(create='[q_particles, kahan_comp_particles, field_vars, rhs_old]')
    $:GPU_DECLARE(create='[weights_x_interp, weights_y_interp, weights_z_interp, nWeights_interp]')

    ! Particle Source terms for fluid coupling
    real(wp), allocatable, dimension(:,:) :: f_p  !< force on each particle
    $:GPU_DECLARE(create='[f_p]')

    real(wp), allocatable, dimension(:,:) :: fqs_fluct  !< QS fluctuation force on each particle
    $:GPU_DECLARE(create='[fqs_fluct]')

    real(wp), allocatable, dimension(:) :: gSum  !< gaussian sum for each particle
    $:GPU_DECLARE(create='[gSum]')

    real(wp), allocatable, dimension(:,:) :: fluid_vel_at_particle  !< fluid velocity at each particle
    real(wp), allocatable, dimension(:)   :: density_at_particle    !< density at each particle
    real(wp), allocatable, dimension(:)   :: pres_at_particle       !< fluid pressure at each particle
    $:GPU_DECLARE(create='[fluid_vel_at_particle, density_at_particle, pres_at_particle]')
    integer, allocatable, dimension(:)    :: force_status   !< First non-finite force term of each particle (0 if none)
    real(wp), allocatable, dimension(:,:) :: force_re_mach  !< Particle Reynolds and Mach numbers, reported with force_status
    $:GPU_DECLARE(create='[force_status, force_re_mach]')
    integer, allocatable, dimension(:) :: keep_particle  !< 1 if the particle stays on this rank, else 0
    integer, allocatable, dimension(:) :: gap_slots      !< Slots freed by removed particles
    integer, allocatable, dimension(:) :: fill_slots     !< Slots of the kept particles that move into gap_slots
    $:GPU_DECLARE(create='[keep_particle, gap_slots, fill_slots]')

    !> MPI slots, one column per particle: the real state components, and the global ID and fluctuation seed
    real(wp), allocatable, dimension(:,:)        :: send_reals, recv_reals
    integer(kind=8), allocatable, dimension(:,:) :: send_ints, recv_ints
    $:GPU_DECLARE(create='[send_reals, recv_reals, send_ints, recv_ints]')

    !> Four-way coupling halo: neighbor-rank copies within one cell of this rank's faces, stored after the owned particles
    integer :: n_halo_particles = 0

contains

    !> Allocate the particle and projected-field arrays, load this rank's n_loc particles from rows (input file, with global IDs
    !! ids, or restart), project them onto the grid, and precompute the interpolation and finite-difference weights.
    impure subroutine s_initialize_particles_EL_module(bc_type, rows, ids, n_loc)

        type(integer_field), dimension(1:num_dims,1:2), intent(in) :: bc_type
        real(wp), dimension(:,:), intent(in)                       :: rows
        integer, dimension(:), intent(in)                          :: ids
        integer, intent(in)                                        :: n_loc
        integer                                                    :: i, j, k, l, npts

        if (particle_params%coupling /= coupling_one_way .and. particle_params%coupling /= coupling_two_way &
            & .and. particle_params%coupling /= coupling_four_way) then
            call s_mpi_abort('Please check the particle_params%coupling input')
        end if

        nWeights_interp = particle_params%interpolation_order + 1

        call s_set_lag_comm_coords()

        ! Allocate space for the Eulerian fields needed to map the effect of the particles
        @:ALLOCATE(q_particles(1:part_q_idx%num))
        @:ALLOCATE(kahan_comp_particles(1:part_q_idx%num))
        do i = 1, part_q_idx%num
            @:ALLOCATE(q_particles(i)%sf(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, &
                       & idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end))
            @:ACC_SETUP_SFs(q_particles(i))
            @:ALLOCATE(kahan_comp_particles(i)%sf(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, &
                       & idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end))
            @:ACC_SETUP_SFs(kahan_comp_particles(i))
        end do

        @:ALLOCATE(field_vars(1:max(1, part_field_idx%num)))
        do i = 1, part_field_idx%num
            @:ALLOCATE(field_vars(i)%sf(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, &
                       & idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end))
            @:ACC_SETUP_SFs(field_vars(i))
        end do

        ! Fluid density and momentum RHS for the added mass; fields allocated only when it is on
        @:ALLOCATE(rhs_old(1:eqn_idx%mom%end))
        if (particle_params%added_mass_force > 0) then
            do i = 1, eqn_idx%mom%end
                @:ALLOCATE(rhs_old(i)%sf(idwint(1)%beg:idwint(1)%end, idwint(2)%beg:idwint(2)%end, idwint(3)%beg:idwint(3)%end))
                @:ACC_SETUP_SFs(rhs_old(i))
            end do
        end if

        @:ALLOCATE(weights_x_interp(1:nWeights_interp))
        do i = 1, nWeights_interp
            @:ALLOCATE(weights_x_interp(i)%sf(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end,1:1,1:1))
            @:ACC_SETUP_SFs(weights_x_interp(i))
        end do

        @:ALLOCATE(weights_y_interp(1:nWeights_interp))
        do i = 1, nWeights_interp
            @:ALLOCATE(weights_y_interp(i)%sf(idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end,1:1,1:1))
            @:ACC_SETUP_SFs(weights_y_interp(i))
        end do

        @:ALLOCATE(weights_z_interp(1:nWeights_interp))
        do i = 1, nWeights_interp
            @:ALLOCATE(weights_z_interp(i)%sf(idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end,1:1,1:1))
            @:ACC_SETUP_SFs(weights_z_interp(i))
        end do

        ! Particle MPI slot: 8 constants and the RNG state and 13 values per time level (s_pack_lag_particle)
        if (num_procs > 1) call s_initialize_lag_entity_mpi(8 + 13*2, 1, particle_params%nparticles_glb)

        call s_load_particles(rows, ids, n_loc)

        n_halo_particles = 0
        if (particle_params%coupling == coupling_four_way) then
            call s_check_halo_width()
            call s_build_halo_particles()
        end if

        call s_smear_field_contributions(bc_type, part_q_idx%alphaf, part_q_idx%alpha_p_up_squared%end, .true.)

        npts = (nWeights_interp - 1)/2
        call s_compute_barycentric_weights(npts)  ! For interpolation

        call s_initialize_lag_gradient(fd_order + 1)

        if (particle_params%added_mass_force > 0) then
            $:GPU_PARALLEL_LOOP(collapse=3, private='[i, j, k, l]')
            do k = idwint(3)%beg, idwint(3)%end
                do j = idwint(2)%beg, idwint(2)%end
                    do i = idwint(1)%beg, idwint(1)%end
                        do l = 1, eqn_idx%mom%end
                            rhs_old(l)%sf(i, j, k) = 0._wp
                        end do
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
        end if

    end subroutine s_initialize_particles_EL_module

    !> Store this rank's n_loc particles: on a fresh start rows hold x, y, z, u, v, w, radius with global IDs ids, on a restart the
    !! restart-file columns.
    impure subroutine s_load_particles(rows, ids, n_loc)

        real(wp), dimension(:,:), intent(in) :: rows
        integer, dimension(:), intent(in)    :: ids
        integer, intent(in)                  :: n_loc
        integer                              :: k, save_count
        real(wp)                             :: qtime

        call s_get_lag_restart_point(save_count, qtime)

        call s_allocate_particle_arrays(n_loc)
        if (save_count == 0) then
            do k = 1, n_loc
                call s_add_particle(rows(k,:), k, ids(k))
                lag_part_id(k, 1) = ids(k)  ! global ID
                lag_part_id(k, 2) = k  ! local ID
            end do
        else
            call s_restart_particles(rows, n_loc)
        end if
        n_el_particles_loc = n_loc

        call s_count_lag_entities_glb(n_el_particles_loc, n_el_particles_glb, particle_params%input_path)
        if (proc_rank == 0) print '(A,I0)', ' Lagrangian particles in the domain: ', n_el_particles_glb

        $:GPU_UPDATE(device='[particles_lagrange, particle_params]')

        $:GPU_UPDATE(device='[' + PARTICLE_STATE_LIST + ']')

        $:GPU_UPDATE(device='[dx, dy, dz, x_cb, x_cc, y_cb, y_cc, z_cb, z_cc]')

        ! Populate temporal variables
        call s_copy_particle_time_level(dest=2, src=1)

    end subroutine s_load_particles

    !> Store one particle from the input file: position, velocity, radius, mass from its cloud density or rho0ref_particle, and its
    !! fluctuation-model seed.
    impure subroutine s_add_particle(inputPart, part_id, glb_part_id)

        real(wp), dimension(num_lag_particle_input_vars), intent(in) :: inputPart
        integer, intent(in)                                          :: part_id, glb_part_id
        real(wp)                                                     :: volparticle
        integer, dimension(3)                                        :: cell

        particle_temp(part_id,1:2) = particle_pp%T0_particle
        particle_rad(part_id) = inputPart(7)
        particle_pos(part_id,1:3,1) = inputPart(1:3)
        particle_posPrev(part_id,1:3,1) = particle_pos(part_id,1:3,1)
        if (particle_params%vel_model > 0) then
            particle_vel(part_id,1:3,1) = inputPart(4:6)
            ! Components outside the simulated dimensions are never updated
            particle_vel(part_id,num_dims + 1:3,1) = 0._wp
        else
            particle_vel(part_id,1:3,1) = 0._wp
        end if

        ! Initialize Particle Sources
        f_p(part_id,1:3) = 0._wp
        fqs_fluct(part_id,1:3) = 0._wp
        p_AM(part_id) = 0._wp

        call s_locate_cell(particle_pos(part_id,1:3,1), cell, particle_s(part_id,1:3,1))

        ! Check if the particle is located in the ghost cell of a symmetric, or wall boundary
        if (f_lag_entity_in_wall(cell)) then
            call s_mpi_abort("Lagrange particle is in the ghost cells of a symmetric or wall boundary.")
        end if

        ! Initial particle mass
        volparticle = 4._wp/3._wp*pi*particle_rad(part_id)**3  ! volume
        particle_mass(part_id) = volparticle*f_cloud_particle_density(glb_part_id, particle_pp%rho0ref_particle)
        if (particle_mass(part_id) <= 0._wp) then
            call s_mpi_abort("The initial particle mass is negative or zero. Check the particle file.")
        end if

        particle_seed(part_id) = glb_part_id  ! s_prng_splitmix32 gives unrelated streams for different seeds

    end subroutine s_add_particle

    !> Store this rank's n_loc particles from the restart file columns io_data.
    impure subroutine s_restart_particles(io_data, n_loc)

        real(wp), dimension(:,:), intent(in) :: io_data
        integer, intent(in)                  :: n_loc
        integer, dimension(3)                :: cell
        integer                              :: i

        do i = 1, n_loc
            lag_part_id(i, 1) = int(io_data(i, 1))
            particle_pos(i,1:3,1) = io_data(i,2:4)
            particle_posPrev(i,1:3,1) = io_data(i,5:7)
            particle_vel(i,1:3,1) = io_data(i,8:10)
            particle_rad(i) = io_data(i, 11)
            particle_temp(i,1:2) = particle_pp%T0_particle
            if (particle_params%heat_transfer > 0) then
                if (io_data(i, 15) /= -1._wp) call s_mpi_abort("Particle restart has no temperature")
                particle_temp(i,1:2) = io_data(i, 14)
            end if
            ! rhs_old (fluid acceleration for the added mass) is not saved: the first stage after a restart uses zero
            fqs_fluct(i,1:3) = io_data(i,16:18)
            particle_mass(i) = io_data(i, 19)
            particle_seed(i) = ior(ishft(int(nint(io_data(i, 21)), seed_kind), 16), int(nint(io_data(i, 20)), seed_kind))
            ! Restart files without a saved seed hold 0: seed from the ID as on a fresh start
            if (particle_seed(i) == 0) particle_seed(i) = lag_part_id(i, 1)
            call s_locate_cell(particle_pos(i,1:3,1), cell, particle_s(i,1:3,1))
        end do

    end subroutine s_restart_particles

    !> Interpolate the fluid state to each particle, compute the drag, pressure-gradient, added-mass and fluctuating forces, and
    !! store the particle RHS for this RK stage. With two-way coupling, also project the forces onto the grid. Particles advance in
    !! lockstep with the fluid, using the same TVD RK stages (s_update_lagrange_particles_tdv_rk).
    subroutine s_compute_particles_EL_dynamics(q_prim_vf, bc_type, stage)

        type(scalar_field), dimension(sys_size), intent(in)        :: q_prim_vf
        type(integer_field), dimension(1:num_dims,1:2), intent(in) :: bc_type
        integer, intent(in)                                        :: stage
        integer, dimension(3)                                      :: cell
        real(wp)                                                   :: myMass, myR, my_mu, myGamma, rmass_add, myFluidRho, myPres
        real(wp)                                                   :: qv, pi_inf, gamma, vel_sum, c, pres, rho
        real(wp), dimension(2)                                     :: Re

        #:if not MFC_CASE_OPTIMIZATION and FIXED_BOUNDS
            real(wp), dimension(num_dims_max)       :: vel        !< Cell-avg. velocity
            real(wp), dimension(amd_num_fluids_max) :: alpha      !< Cell-avg. volume fraction
            real(wp), dimension(amd_num_fluids_max) :: alpha_rho  !< Cell-avg. partial density
        #:else
            real(wp), dimension(num_vels)   :: vel        !< Cell-avg. velocity
            real(wp), dimension(num_fluids) :: alpha      !< Cell-avg. volume fraction
            real(wp), dimension(num_fluids) :: alpha_rho  !< Cell-avg. partial density
        #:endif

        real(wp), dimension(3) :: myVel, myPos, force_vec, s_cell, my_fqs_fluct, new_fqs_fluct, myFluidVel
        integer(seed_kind)     :: mySeed, new_seed
        integer                :: k, l, i, i_c, j_c, k_c
        integer                :: my_status, max_status
        real(wp)               :: my_re_p, my_mach_p, solids, gas_temp, conductivity, nu, power

        call nvtxStartRange("LAGRANGE-PARTICLE-DYNAMICS")

        ! Compute Fluid-Particle Forces (drag/pressure/added mass) and convert to particle acceleration
        $:GPU_PARALLEL_LOOP(private='[i, k, l, cell, s_cell, myMass, myR, myPos, myVel, mySeed, my_fqs_fluct, new_fqs_fluct, &
                            & force_vec, rmass_add, new_seed, myFluidVel, myFluidRho, myPres, qv, pi_inf, gamma, myGamma, &
                            & vel_sum, vel, alpha, alpha_rho, Re, my_mu, pres, rho, i_c, j_c, k_c, c, my_status, my_re_p, &
                            & my_mach_p, solids, gas_temp, conductivity, nu, power]', copyin='[stage]')
        do k = 1, n_el_particles_loc + n_lag_guest
            if (lag_own(k) /= lag_frame) then
                force_status(k) = 0  ! another frame's particle: checked there
                cycle
            end if
            f_p(k,:) = 0._wp

            s_cell = particle_s(k,1:3,2)
            call s_get_cell(s_cell, cell)

            ! Current particle state
            myMass = particle_mass(k)
            myR = particle_rad(k)
            myPos = particle_pos(k,:,2)
            myVel = particle_vel(k,:,2)

            mySeed = particle_seed(k)
            my_fqs_fluct = fqs_fluct(k,:)

            particle_dposdt(k,:) = 0._wp
            particle_dveldt(k,:) = 0._wp
            density_at_particle(k) = 0._wp

            call s_interp_fluid_properties(myPos, cell, q_prim_vf, weights_x_interp, weights_y_interp, weights_z_interp, &
                                           & myFluidVel, myFluidRho, myPres)

            fluid_vel_at_particle(k,:) = myFluidVel
            density_at_particle(k) = myFluidRho
            pres_at_particle(k) = myPres

            ! Mixture properties of the host cell (scalar indices: device routine with a seq loop)
            i_c = cell(1); j_c = cell(2); k_c = cell(3)
            call s_compute_cell_state(q_prim_vf, pres, rho, gamma, pi_inf, Re, alpha, alpha_rho, vel, vel_sum, qv, i_c, j_c, k_c)

            ! Compute mixture sound speed
            call s_compute_speed_of_sound(myPres, myFluidRho, gamma, pi_inf, alpha, c)

            myGamma = (1._wp/gamma) + 1._wp

            call s_get_drag_viscosity(q_prim_vf, myPres, myFluidrho, pi_inf, alpha, Re, my_mu, cell(1), cell(2), cell(3))

            call s_get_particle_force(myPos, myR, myVel, my_mu, myGamma, mySeed, my_fqs_fluct, stage == 1, cell, q_particles, &
                                      & field_vars, rhs_old, weights_x_interp, weights_y_interp, weights_z_interp, force_vec, &
                                      & rmass_add, new_seed, new_fqs_fluct, myFluidVel, myFluidRho, c, my_status, my_re_p, &
                                      & my_mach_p, solids)

            if (particle_params%heat_transfer > 0) then
                ! Stored gamma is 1/(gamma_gas - 1). The Fox Mach/Re ratio stays finite at zero slip.
                gas_temp = myPres*gamma/(myFluidRho*cvs(1))
                conductivity = my_mu*myGamma*cvs(1)/particle_params%Pr
                nu = f_particle_nusselt(particle_params%heat_transfer, my_re_p, my_mach_p, my_mu/(myFluidRho*c*2._wp*myR), &
                                        & particle_params%Pr, solids)
                power = 2._wp*pi*myR*conductivity*nu*(gas_temp - particle_temp(k, 2))
                if (my_status == 0 .and. (.not. f_is_finite_gpu(power) .or. gas_temp <= 0._wp .or. particle_temp(k, &
                    & 2) <= 0._wp)) my_status = 5
                heat_rate(k) = power
            end if
            force_status(k) = my_status
            force_re_mach(k, 1) = my_re_p
            force_re_mach(k, 2) = my_mach_p

            p_AM(k) = rMass_add
            f_p(k,:) = f_p(k,:) + force_vec(:)

            if (particle_params%qs_fluct_force) then
                particle_seed(k) = new_seed
                fqs_fluct(k,:) = new_fqs_fluct
            end if

            select case (particle_params%vel_model)
            case (1)  ! Advected with fluid velocity
                particle_vel(k,:,1) = myFluidVel
                do l = 1, num_dims
                    particle_dposdt(k, l) = myFluidVel(l)
                end do
            case (2)  ! Newton's second law
                myMass = particle_mass(k) + p_AM(k)
                myVel = particle_vel(k,:,2)
                do l = 1, num_dims
                    particle_dposdt(k, l) = myVel(l)
                    particle_dveldt(k, l) = f_p(k, l)/myMass
                end do
            end select
        end do
        $:END_GPU_PARALLEL_LOOP()

        ! Abort on any non-finite particle force instead of letting it propagate
        max_status = 0
        $:GPU_PARALLEL_LOOP(private='[k]', reduction='[[max_status]]', reductionOp='[MAX]', copy='[max_status]')
        do k = 1, n_el_particles_loc + n_lag_guest
            max_status = max(max_status, force_status(k))
        end do
        $:END_GPU_PARALLEL_LOOP()
        if (max_status > 0) call s_abort_nonfinite_force()

        ! contact forces act on the particles only; they are not projected onto the fluid
        if (particle_params%coupling == coupling_four_way) then
            call s_apply_EL_collisions(n_el_particles_loc, n_halo_particles, particle_pos, particle_vel, particle_rad, &
                                       & particle_mass, p_AM, particle_dveldt)
        end if

        if (particle_params%coupling /= coupling_one_way) then  ! two-way or four-way
            call s_smear_field_contributions(bc_type, part_q_idx%Sm%beg, part_q_idx%SE, .false.)
        end if

        call nvtxEndRange

    end subroutine s_compute_particles_EL_dynamics

    !> Report every particle whose force is not finite (position, velocities, fluid state, Re, Ma and the force term that failed
    !! first) and abort the run.
    impure subroutine s_abort_nonfinite_force()

        integer                      :: k, n_bad, n_check
        real(wp)                     :: gas_temp
        integer, parameter           :: max_reported = 10
        character(len=16), parameter :: qs_names(3) = [character(len=16)::'Gidaspow','Parmar', 'Osnes']
        character(len=16), parameter :: qs_routines(3) = [character(len=16)::'f_qs_gidaspow','f_qs_parmar', 'f_qs_osnes']

        $:GPU_UPDATE(host='[force_status, force_re_mach, lag_part_id, particle_pos, particle_vel, fluid_vel_at_particle, &
                     & density_at_particle, pres_at_particle, f_p]')

        n_check = n_el_particles_loc + n_lag_guest
        if (any(force_status(1:n_check) == 5)) then
            $:GPU_UPDATE(host='[particle_temp, heat_rate]')
        end if
        n_bad = count(force_status(1:n_check) > 0)
        print '(A,I0,A,I0,A)', ' Invalid particle force or heat transfer on rank ', proc_rank, ' (', n_bad, ' particles):'
        do k = 1, n_check
            if (force_status(k) == 0) cycle
            if (force_status(k) /= 5) then
                print '(A,I0,2A)', '   particle ', lag_part_id(k, 1), ': non-finite ', trim(force_term_names(force_status(k)))
            end if
            select case (force_status(k))
            case (1)
                print '(5A)', '     where to look     ', trim(qs_names(particle_params%qs_force)), ' correlation (', &
                    & trim(qs_routines(particle_params%qs_force)), &
                    & ' in m_particles_EL_kernels.fpp): fluid density, slip ' &
                    & // 'velocity, drag viscosity (mu_ref, suth), Re_p, Ma_p'
            case (2)
                print '(A)', &
                    & '     where to look     pressure gradient at the particle (s_gradient_field, from the ' &
                    & // 'reconstructed face states), fluid pressure'
            case (3)
                print '(A)', &
                    & '     where to look     added mass in s_get_particle_force: fluid density and its gradient, fluid ' &
                    & // 'acceleration from rhs_old, Ma_p'
            case (4)
                print '(A)', &
                    & '     where to look     s_compute_qs_fluctuations: granular temperature, particle volume ' &
                    & // 'fraction, fluctuating force of the previous step'
            case (5)
                print '(A,I0,A)', '   particle ', lag_part_id(k, 1), ': invalid heat transfer'
                print '(A,2ES14.6)', '     T_p, Q_dot        ', particle_temp(k, 2), heat_rate(k)
                if (density_at_particle(k) > 0._wp) then
                    gas_temp = pres_at_particle(k)*gammas(1)/(density_at_particle(k)*cvs(1))
                    print '(A,ES14.6)', '     T_g               ', gas_temp
                    if (gas_temp <= 0._wp .or. particle_temp(k, 2) <= 0._wp) then
                        print '(A)', '     non-positive gas or particle temperature'
                    end if
                end if
                if (.not. f_is_finite_gpu(heat_rate(k))) print '(A)', '     non-finite heat transfer rate'
                print '(A)', '     where to look     particle and gas temperatures, transport properties and time step'
            end select
            print '(A,3ES14.6)', '     particle force    ', f_p(k,1:3)
            print '(A,3ES14.6)', '     position          ', particle_pos(k,1:3,2)
            print '(A,3ES14.6)', '     particle velocity ', particle_vel(k,1:3,2)
            print '(A,3ES14.6)', '     fluid velocity    ', fluid_vel_at_particle(k,1:3)
            print '(A,2ES14.6)', '     fluid rho, p      ', density_at_particle(k), pres_at_particle(k)
            print '(A,2ES14.6)', '     Re_p, Ma_p        ', force_re_mach(k,1:2)
            if (count(force_status(1:k) > 0) == max_reported) exit
        end do

        call s_mpi_abort('Invalid particle force or heat transfer. Check dt, the fluid state near the particle, ' &
                         & // 'and the particle input.')

    end subroutine s_abort_nonfinite_force

    !> Fluid viscosity for the drag correlations: from the mixture Reynolds number when viscous, from the mixture model with
    !! chemistry, otherwise mu_ref with an optional Sutherland correction.
    subroutine s_get_drag_viscosity(q_prim_vf, fluid_pres, fluid_rho, pi_inf_mix, alpha, Re_mix, mu, i, j, k)

        $:GPU_ROUTINE(function_name='s_get_drag_viscosity',parallelism='[seq]', cray_inline=True)

        type(scalar_field), dimension(sys_size), intent(in) :: q_prim_vf
        real(wp), intent(in)                                :: fluid_pres, fluid_rho, pi_inf_mix
        real(wp), dimension(num_fluids), intent(in)         :: alpha
        real(wp), dimension(2), intent(in)                  :: Re_mix
        real(wp), intent(out)                               :: mu
        integer, intent(in)                                 :: i, j, k
        real(wp), dimension(num_species)                    :: Ys
        real(wp), parameter                                 :: tref = 273._wp  !< Sutherland reference temperature
        real(wp)                                            :: mu_f
        real(wp)                                            :: fluid_temp, mix_mol_weight, cv_mix
        integer                                             :: l, d

        if (chemistry) then
            do d = 1, num_species
                Ys(d) = q_prim_vf(eqn_idx%species%beg + d - 1)%sf(i, j, k)
            end do
            call get_mixture_molecular_weight(Ys, mix_mol_weight)
            fluid_temp = fluid_pres*mix_mol_weight/(gas_constant*fluid_rho)
            call get_mixture_viscosity_mixavg(fluid_temp, Ys, mu)
        else
            if (viscous) then
                mu = 1._wp/Re_mix(1)
            else
                mu = 0._wp
                cv_mix = 0._wp
                do l = 1, num_fluids
                    cv_mix = cv_mix + alpha(l)*cvs(l)/gammas(l)  ! R = cv*(gamma - 1), with gammas = 1/(gamma - 1)
                end do
                do l = 1, num_fluids
                    ! Constant viscosity unless a Sutherland constant is given; only then is the temperature needed, and cv set
                    mu_f = particle_params%mu_ref(l)
                    if (particle_params%suth(l) > 0._wp) then
                        fluid_temp = (fluid_pres + pi_inf_mix)/(fluid_rho*cv_mix)
                        mu_f = mu_f*sqrt(fluid_temp/tref)*(1._wp + particle_params%suth(l)/tref)/(1._wp + particle_params%suth(l) &
                                         & /fluid_temp)
                    end if
                    mu = mu + alpha(l)*mu_f
                end do
            end if
        end if

    end subroutine s_get_drag_viscosity

    !> Project the particle quantities ind_start:ind_end of the current frame's own particles onto the grid with the Gaussian kernel
    !! (Maeda and Colonius, 2018) and turn the projected particle volume fraction into the fluid volume fraction. recompute_gSum
    !! relocates the particles and recomputes the kernel normalization. Level 0 first folds in the blocks' particles
    !! (lag_smear_hook) and exchanges the rank halos; a block frame folds the sources it deposits past its interior into its
    !! footprint and adds the footprint's level-0 injection.
    subroutine s_smear_field_contributions(bc_type, ind_start, ind_end, recompute_gSum)

        type(integer_field), dimension(1:num_dims,1:2), intent(in) :: bc_type
        integer, intent(in)                                        :: ind_start, ind_end
        logical, intent(in)                                        :: recompute_gSum
        integer                                                    :: i, nVar
        integer, dimension(:), allocatable                         :: vars_send

        if (recompute_gSum .and. lag_frame == 0 .and. associated(lag_smear_hook)) call lag_smear_hook()
        call s_deposit_particles(ind_start, ind_end, recompute_gSum)

        if (lag_frame > 0) then
            call s_lag_fp_fold(q_particles, ind_start, ind_end, lag_fp_of(lag_frame), .true., part_q_idx%alphaf)
            call s_lag_fp_inject(q_particles, ind_start, ind_end, lag_fp_of(lag_frame))
            return
        end if
        if (lag_fp_n > 0 .and. recompute_gSum) call s_lag_fp_add(q_particles, ind_start, ind_end, 0)

        nVar = ind_end - ind_start + 1
        allocate (vars_send(nVar))
        do i = 1, nVar
            vars_send(i) = ind_start + (i - 1)
        end do
        call nvtxStartRange("PARTICLES-LAGRANGE-BETA-COMM")
        call s_populate_beta_buffers(q_particles, kahan_comp_particles, bc_type, nVar, vars_send)
        call nvtxEndRange

        if (lag_fp_n > 0) call s_lag_fp_fill(q_particles, ind_start, ind_end, recompute_gSum)
        if (part_q_idx%alphaf >= ind_start .and. part_q_idx%alphaf <= ind_end) call s_alpha_p_to_alphaf()

    end subroutine s_smear_field_contributions

    !> Block frame lag_frame: project the volume-fraction fields of its own particles, then fold them into its footprint (fold) or
    !! add the footprint's level-0 injection (the RHS frame).
    impure subroutine s_particles_EL_frame_smear(fold)

        logical, intent(in) :: fold
        integer             :: ifp

        call s_deposit_particles(part_q_idx%alphaf, part_q_idx%alpha_p_up_squared%end, .true.)
        ifp = lag_fp_of(lag_frame)
        if (fold) then
            call s_lag_fp_fold(q_particles, part_q_idx%alphaf, part_q_idx%alpha_p_up_squared%end, ifp, .false., 0)
            return
        end if
        call s_lag_fp_inject(q_particles, part_q_idx%alphaf, part_q_idx%alpha_p_up_squared%end, ifp)
        call s_alpha_p_to_alphaf()

    end subroutine s_particles_EL_frame_smear

    !> Zero the projected fields ind_start:ind_end over the frame and add the frame's own particles to them.
    subroutine s_deposit_particles(ind_start, ind_end, recompute_gSum)

        integer, intent(in)    :: ind_start, ind_end
        logical, intent(in)    :: recompute_gSum
        integer                :: i, j, k, l
        real(wp)               :: myR, func_sum, power
        real(wp), dimension(3) :: myVel, myPos, s_cell, myForce
        integer, dimension(3)  :: cell

        $:GPU_PARALLEL_LOOP(private='[i, j, k, l]', collapse=4)
        do i = ind_start, ind_end
            do l = idwbuff(3)%beg, idwbuff(3)%end
                do k = idwbuff(2)%beg, idwbuff(2)%end
                    do j = idwbuff(1)%beg, idwbuff(1)%end
                        if (i <= part_q_idx%num) then
                            q_particles(i)%sf(j, k, l) = 0._wp
                            kahan_comp_particles(i)%sf(j, k, l) = 0._wp
                        end if
                    end do
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

        $:GPU_PARALLEL_LOOP(private='[i, k, cell, s_cell, myR, myPos, myVel, myForce, func_sum, power]')
        do k = 1, n_el_particles_loc + n_lag_guest
            if (lag_own(k) /= lag_frame) cycle
            myR = particle_rad(k)
            myPos = particle_pos(k,1:3,2)
            myVel = particle_vel(k,1:3,2)
            ! The gas receives the particle momentum change m du/dt; f_p excludes the -m_a du/dt solved implicitly
            myForce = f_p(k,:)*particle_mass(k)/(particle_mass(k) + p_AM(k))

            power = 0._wp
            if (particle_params%heat_transfer > 0 .and. ind_end == part_q_idx%SE) power = heat_rate(k)
            if (recompute_gSum) then
                ! Private actuals: OpenMP offload shares the temporary for a strided section across threads
                call s_locate_cell(myPos, cell, s_cell)
                particle_s(k,1:3,2) = s_cell

                ! Compute the total gaussian contribution for each particle for normalization
                call s_compute_gaussian_contribution(myPos, cell, func_sum)
                gSum(k) = func_sum
            else
                s_cell = particle_s(k,1:3,2)
                call s_get_cell(s_cell, cell)
                func_sum = gSum(k)
            end if

            call s_gaussian_atomic(myR, myVel, myPos, myForce, power, func_sum, cell, q_particles, ind_start, ind_end)
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_deposit_particles

    !> Turn the projected particle volume fraction into the fluid volume fraction, limited by the maximum void fraction.
    subroutine s_alpha_p_to_alphaf()

        integer :: j, k, l

        $:GPU_PARALLEL_LOOP(private='[j, k, l]', collapse=3)
        do l = idwbuff(3)%beg, idwbuff(3)%end
            do k = idwbuff(2)%beg, idwbuff(2)%end
                do j = idwbuff(1)%beg, idwbuff(1)%end
                    q_particles(part_q_idx%alphaf)%sf(j, k, l) = 1._wp - q_particles(part_q_idx%alphaf)%sf(j, k, l)
                    ! Limiting void fraction given max value
                    q_particles(part_q_idx%alphaf)%sf(j, k, l) = max(q_particles(part_q_idx%alphaf)%sf(j, k, l), &
                                & 1._wp - particle_params%valmaxvoid)
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_alpha_p_to_alphaf

    !> RHS hooks on the current frame: refresh the frame's interpolation weights, and on a block frame project its particles' volume
    !! fractions with the footprint's injection (begin) or put the RHS bounds back (end).
    impure subroutine s_particles_EL_rhs_frame(begin)

        logical, intent(in) :: begin
        logical             :: changed

        call s_lag_rhs_frame(begin, changed)
        if (changed) call s_compute_barycentric_weights((nWeights_interp - 1)/2)
        if (begin .and. lag_frame > 0) call s_particles_EL_frame_smear(.false.)

    end subroutine s_particles_EL_rhs_frame

    !> Project the particle volume fractions again (the blocks changed).
    impure subroutine s_particles_EL_resmear(bc_type)

        type(integer_field), dimension(1:num_dims,1:2), intent(in) :: bc_type

        call s_smear_field_contributions(bc_type, part_q_idx%alphaf, part_q_idx%alpha_p_up_squared%end, .true.)

    end subroutine s_particles_EL_resmear

    !> Add the two-way coupling source terms to the fluid RHS: volume-fraction terms and the projected particle forces (Maeda and
    !! Colonius, 2018).
    subroutine s_compute_particles_EL_source(q_cons_vf, q_prim_vf, rhs_vf)

        type(scalar_field), dimension(sys_size), intent(inout) :: q_cons_vf
        type(scalar_field), dimension(sys_size), intent(inout) :: q_prim_vf
        type(scalar_field), dimension(sys_size), intent(inout) :: rhs_vf
        integer                                                :: i, j, k, l
        real(wp)                                               :: dalphapdt, alpha_f, udot_gradalpha

        ! Spatial derivative of the fluid volume fraction and eulerian particle momentum fields.

        do l = 1, num_dims
            call s_lag_gradient_dir(q_particles(part_q_idx%alphaf)%sf, field_vars(part_field_idx%dalphaf%beg + l - 1)%sf, l)
            call s_lag_gradient_dir(q_particles(part_q_idx%alpha_p_up%beg + l - 1)%sf, &
                                    & field_vars(part_field_idx%dalpha_p_up%beg + l - 1)%sf, l)
        end do

        ! Pressure terms -(alpha_p/alpha_f) dp/dx_l and -(alpha_p/alpha_f) d(p u_l)/dx_l, the form the bubble solver uses: with
        ! the full particle force deposited, a cloud at rest in uniform pressure stays at rest
        do l = 1, num_dims
            call s_lag_gradient_dir(q_prim_vf(eqn_idx%E)%sf, field_vars(part_field_idx%dsrc_tmp)%sf, l)
            call s_add_pressure_source(rhs_vf(eqn_idx%mom%beg + l - 1))

            $:GPU_PARALLEL_LOOP(private='[i, j, k]', collapse=3)
            do k = idwbuff(3)%beg, idwbuff(3)%end
                do j = idwbuff(2)%beg, idwbuff(2)%end
                    do i = idwbuff(1)%beg, idwbuff(1)%end
                        field_vars(part_field_idx%src_tmp)%sf(i, j, k) = q_prim_vf(eqn_idx%E)%sf(i, j, &
                                   & k)*q_prim_vf(eqn_idx%mom%beg + l - 1)%sf(i, j, k)
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
            call s_lag_gradient_dir(field_vars(part_field_idx%src_tmp)%sf, field_vars(part_field_idx%dsrc_tmp)%sf, l)
            call s_add_pressure_source(rhs_vf(eqn_idx%E))
        end do

        ! Apply particle sources to the Eulerian RHS
        $:GPU_PARALLEL_LOOP(private='[i, j, k, l, alpha_f, dalphapdt, udot_gradalpha]', collapse=3)
        do k = idwint(3)%beg, idwint(3)%end
            do j = idwint(2)%beg, idwint(2)%end
                do i = idwint(1)%beg, idwint(1)%end
                    alpha_f = q_particles(part_q_idx%alphaf)%sf(i, j, k)

                    dalphapdt = 0._wp
                    udot_gradalpha = 0._wp
                    do l = 1, num_dims
                        dalphapdt = dalphapdt + field_vars(part_field_idx%dalpha_p_up%beg + l - 1)%sf(i, j, k)
                        udot_gradalpha = udot_gradalpha + q_prim_vf(eqn_idx%mom%beg + l - 1)%sf(i, j, &
                            & k)*field_vars(part_field_idx%dalphaf%beg + l - 1)%sf(i, j, k)
                    end do
                    dalphapdt = -dalphapdt
                    ! Add any contribution to dalphapdt from particles growing or shrinking

                    ! Step 1: Source terms for volume fraction corrections cons_var/alpha_f * (dalpha_p/dt - u dot grad(alpha_f))
                    do l = 1, eqn_idx%E
                        rhs_vf(l)%sf(i, j, k) = rhs_vf(l)%sf(i, j, k) + (q_cons_vf(l)%sf(i, j, &
                               & k)/alpha_f)*(dalphapdt - udot_gradalpha)
                    end do

                    ! Step 2: Interphase momentum and energy exchange (minus the particle's momentum change and work)
                    do l = 1, num_dims
                        rhs_vf(eqn_idx%mom%beg + l - 1)%sf(i, j, k) = rhs_vf(eqn_idx%mom%beg + l - 1)%sf(i, j, &
                               & k) + q_particles(part_q_idx%Sm%beg + l - 1)%sf(i, j, k)/alpha_f
                    end do
                    rhs_vf(eqn_idx%E)%sf(i, j, k) = rhs_vf(eqn_idx%E)%sf(i, j, k) + q_particles(part_q_idx%SE)%sf(i, j, k)/alpha_f

                    if (particle_params%added_mass_force > 0) then
                        do l = 1, eqn_idx%mom%end
                            rhs_old(l)%sf(i, j, k) = rhs_vf(l)%sf(i, j, k)
                        end do
                    end if
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_compute_particles_EL_source

    !> rhs -= (alpha_p/alpha_f)*field_vars(part_field_idx%dsrc_tmp).
    subroutine s_add_pressure_source(rhs)

        type(scalar_field), intent(inout) :: rhs
        integer                           :: i, j, k
        real(wp)                          :: alpha_f

        $:GPU_PARALLEL_LOOP(private='[i, j, k, alpha_f]', collapse=3)
        do k = idwint(3)%beg, idwint(3)%end
            do j = idwint(2)%beg, idwint(2)%end
                do i = idwint(1)%beg, idwint(1)%end
                    alpha_f = q_particles(part_q_idx%alphaf)%sf(i, j, k)
                    rhs%sf(i, j, k) = rhs%sf(i, j, k) - real((1._wp - alpha_f)/alpha_f*field_vars(part_field_idx%dsrc_tmp)%sf(i, &
                           & j, k), kind=stp)
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_add_pressure_source

    !> Advance particle positions and velocities by one TVD RK stage with the stage coefficients coef (a row of rk_coef), then apply
    !! boundary conditions and rank handover.
    impure subroutine s_update_lagrange_particles_tdv_rk(bc_type, stage, coef)

        type(integer_field), dimension(1:num_dims,1:2), intent(in) :: bc_type
        integer, intent(in)                                        :: stage
        real(wp), dimension(4), intent(in)                         :: coef
        integer                                                    :: k, q, cur
        real(wp)                                                   :: cp

        cur = merge(1, 2, stage == 1)
        if (particle_params%heat_transfer > 0) then
            ! Fixed particles exchange heat too. Only the material mass contributes to heat capacity.
            cp = particle_pp%cp_particle
            $:GPU_PARALLEL_LOOP(private='[k]', copyin='[coef, cur, cp]')
            do k = 1, n_el_particles_loc
                particle_temp(k, 2) = f_lag_rk_stage(particle_temp(k, cur), particle_temp(k, 1), &
                              & heat_rate(k)/(particle_mass(k)*cp), coef)
            end do
            $:END_GPU_PARALLEL_LOOP()
        end if

        if (particle_params%vel_model > 0) then
            $:GPU_PARALLEL_LOOP(private='[k, q]', copyin='[coef, cur, stage]')
            do k = 1, n_el_particles_loc
                do q = 1, 3
                    particle_posPrev(k, q, 2) = particle_pos(k, q, cur)
                    particle_pos(k, q, 2) = f_lag_rk_stage(particle_pos(k, q, cur), particle_pos(k, q, 1), particle_dposdt(k, q), &
                                 & coef)
                    particle_vel(k, q, 2) = f_lag_rk_stage(particle_vel(k, q, cur), particle_vel(k, q, 1), particle_dveldt(k, q), &
                                 & coef)
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()

            call s_enforce_EL_particles_boundary_conditions(bc_type)
        end if

        if (stage == time_stepper) call s_copy_particle_time_level(dest=1, src=2)

    end subroutine s_update_lagrange_particles_tdv_rk

    !> Enforce boundary conditions on Lagrangian particles: hand over the ones that changed rank, apply the domain boundaries,
    !! remove the ones outside, rebuild the four-way halo and re-smear onto the Eulerian grid.
    impure subroutine s_enforce_EL_particles_boundary_conditions(bc_type)

        type(integer_field), dimension(1:num_dims,1:2), intent(in) :: bc_type
        integer                                                    :: n_recv

        call nvtxStartRange("LAG-BC")
        n_halo_particles = 0

        if (num_procs > 1) then
            call nvtxStartRange("LAG-BC-TRANSFER")
            call s_exchange_particles(.false., n_recv)
            n_el_particles_loc = n_el_particles_loc + n_recv
            $:GPU_UPDATE(device='[n_el_particles_loc]')
            call nvtxEndRange
        end if

        call s_remove_particles_outside()

        if (particle_params%coupling == coupling_four_way) then
            call nvtxStartRange("LAG-BC-HALO")
            call s_build_halo_particles()
            call nvtxEndRange
        end if

        call s_smear_field_contributions(bc_type, part_q_idx%alphaf, part_q_idx%alpha_p_up_squared%end, .true.)

        call nvtxEndRange  ! LAG-BC

    end subroutine s_enforce_EL_particles_boundary_conditions

    !> Apply this rank's domain boundaries to particle k at the stage level; keep is 0 if it left the domain, else 1.
    subroutine s_apply_particle_domain_bc(k, keep)

        $:GPU_ROUTINE(function_name='s_apply_particle_domain_bc',parallelism='[seq]', cray_inline=True)

        integer, intent(in)  :: k
        integer, intent(out) :: keep
        integer              :: dir, q, wrap_loc
        real(wp)             :: wall_offset

        keep = 1
        ! with contacts the mirror force pushes the particle back, which needs overlap, so only mirror a crossed center
        wall_offset = merge(0._wp, particle_rad(k), particle_params%coupling == coupling_four_way)
        do dir = 1, num_dims
            if (particle_params%coupling == coupling_four_way) call s_reflect_lag_entity_at_wall(dir, particle_pos(k, dir, 2), &
                & particle_vel(k, dir, 2))
            call s_apply_lag_entity_domain_bc(dir, particle_pos(k, dir, 2), particle_posPrev(k, dir, 2), wall_offset, keep, &
                                              & wrap_loc)
            ! a periodic face this rank spans alone: move the particle to the opposite side on both time levels
            if (wrap_loc /= 0) then
                do q = 1, 2
                    particle_pos(k, dir, q) = f_shift_periodic(particle_pos(k, dir, q), dir, wrap_loc)
                    particle_posPrev(k, dir, q) = f_shift_periodic(particle_posPrev(k, dir, q), dir, wrap_loc)
                end do
            end if
        end do

    end subroutine s_apply_particle_domain_bc

    !> Apply the domain boundaries to every particle and remove the ones that left, moving the last kept particles into their slots
    !! (device data).
    impure subroutine s_remove_particles_outside()

        integer :: k, slot, keep, n_stored, n_removed, n_kept, n_gaps, n_fills

        n_stored = n_el_particles_loc
        n_removed = 0
        $:GPU_PARALLEL_LOOP(private='[k, keep]', reduction='[[n_removed]]', reductionOp='[+]', copy='[n_removed]')
        do k = 1, n_stored
            call s_apply_particle_domain_bc(k, keep)
            keep_particle(k) = keep
            n_removed = n_removed + (1 - keep)
        end do
        $:END_GPU_PARALLEL_LOOP()
        if (n_removed == 0) return

        ! as many kept particles lie past n_kept as there are gaps up to it
        n_kept = n_stored - n_removed
        n_gaps = 0
        n_fills = 0
        $:GPU_PARALLEL_LOOP(private='[k, slot]', copy='[n_gaps, n_fills]', copyin='[n_kept]')
        do k = 1, n_stored
            if (k <= n_kept .and. keep_particle(k) == 0) then
                $:GPU_ATOMIC(atomic='capture')
                n_gaps = n_gaps + 1
                slot = n_gaps
                $:END_GPU_ATOMIC_CAPTURE()
                gap_slots(slot) = k
            else if (k > n_kept .and. keep_particle(k) == 1) then
                $:GPU_ATOMIC(atomic='capture')
                n_fills = n_fills + 1
                slot = n_fills
                $:END_GPU_ATOMIC_CAPTURE()
                fill_slots(slot) = k
            end if
        end do
        $:END_GPU_PARALLEL_LOOP()

        $:GPU_PARALLEL_LOOP(private='[k]')
        do k = 1, n_gaps
            call s_copy_lag_particle(gap_slots(k), fill_slots(k))
        end do
        $:END_GPU_PARALLEL_LOOP()

        n_el_particles_loc = n_kept
        $:GPU_UPDATE(device='[n_el_particles_loc]')

    end subroutine s_remove_particles_outside

    !> Copy the state of the first n_stored particles from the device to the host, one contiguous column at a time.
    impure subroutine s_copy_particle_state_to_host(n_stored)

        integer, intent(in) :: n_stored

        if (n_stored > 0) then
            #:for NAME, T, DIMS in PARTICLE_STATE
                #:for I in range(1, int(DIMS[0][2:]) + 1) if len(DIMS) > 0 else [0]
                    #:for J in range(1, int(DIMS[1][2:]) + 1) if len(DIMS) > 1 else [0]
                        #:set COLUMN = NAME + '(1:n_stored' + (', ' + str(I) if I else '') + (', ' + str(J) if J else '') + ')'
                        $:GPU_UPDATE(host='[' + COLUMN + ']')
                    #:endfor
                #:endfor
            #:endfor
        end if

    end subroutine s_copy_particle_state_to_host

    !> Copy the owned particle count and the state of the first n_stored particles from the host to the device.
    impure subroutine s_copy_particle_state_to_device(n_stored)

        integer, intent(in) :: n_stored

        $:GPU_UPDATE(device='[n_el_particles_loc]')
        if (n_stored > 0) then
            #:for NAME, T, DIMS in PARTICLE_STATE
                #:for I in range(1, int(DIMS[0][2:]) + 1) if len(DIMS) > 0 else [0]
                    #:for J in range(1, int(DIMS[1][2:]) + 1) if len(DIMS) > 1 else [0]
                        #:set COLUMN = NAME + '(1:n_stored' + (', ' + str(I) if I else '') + (', ' + str(J) if J else '') + ')'
                        $:GPU_UPDATE(device='[' + COLUMN + ']')
                    #:endfor
                #:endfor
            #:endfor
        end if

    end subroutine s_copy_particle_state_to_device

    !> Copy time level src into dest (1: committed u^n, 2: stage value)
    impure subroutine s_copy_particle_time_level(dest, src)

        integer, intent(in) :: dest, src
        integer             :: k, ld, ls

        ! Local copies workaround ICE in NVHPC < 26.3

        ld = dest; ls = src
        $:GPU_PARALLEL_LOOP(private='[k]', copyin='[ld, ls]')
        do k = 1, n_el_particles_loc
            particle_pos(k,1:3,ld) = particle_pos(k,1:3,ls)
            particle_posPrev(k,1:3,ld) = particle_posPrev(k,1:3,ls)
            particle_vel(k,1:3,ld) = particle_vel(k,1:3,ls)
            particle_temp(k, ld) = particle_temp(k, ls)
            particle_s(k,1:3,ld) = particle_s(k,1:3,ls)
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_copy_particle_time_level

    !> Rank-local bounding box of the committed particle positions; pmin > pmax when the rank holds none.
    impure subroutine s_lag_particle_bbox_local(pmin, pmax)

        real(wp), dimension(3), intent(out) :: pmin, pmax
        real(wp)                            :: x1n, x2n, x3n, x1x, x2x, x3x
        integer                             :: k

        x1n = huge(1._wp); x2n = huge(1._wp); x3n = huge(1._wp)
        x1x = -huge(1._wp); x2x = -huge(1._wp); x3x = -huge(1._wp)
        $:GPU_PARALLEL_LOOP(private='[k]', reduction='[[x1n, x2n, x3n], [x1x, x2x, x3x]]', reductionOp='[MIN, MAX]', copy='[x1n, &
                            & x2n, x3n, x1x, x2x, x3x]')
        do k = 1, n_el_particles_loc
            x1n = min(x1n, particle_pos(k, 1, 1)); x1x = max(x1x, particle_pos(k, 1, 1))
            x2n = min(x2n, particle_pos(k, 2, 1)); x2x = max(x2x, particle_pos(k, 2, 1))
            x3n = min(x3n, particle_pos(k, 3, 1)); x3x = max(x3x, particle_pos(k, 3, 1))
        end do
        $:END_GPU_PARALLEL_LOOP()
        pmin = [x1n, x2n, x3n]; pmax = [x1x, x2x, x3x]

    end subroutine s_lag_particle_bbox_local

    !> Store the particle field gradients along dir (pressure, velocity, and density with added mass) from this sweep's
    !! reconstructed face states. Called inside the RHS direction loop, so the face states need no extra copy.
    subroutine s_compute_particle_gradients(qL, qR, dir)

        real(wp), dimension(idwbuff(1)%beg:,idwbuff(2)%beg:,idwbuff(3)%beg:,1:), intent(in) :: qL, qR
        integer, intent(in)                                                                 :: dir
        integer                                                                             :: i

        if (.not. (particle_params%pressure_gradient_force .or. particle_params%added_mass_force > 0)) return

        call s_gradient_field(qL, qR, field_vars(part_field_idx%dP%beg + dir - 1)%sf, dir, eqn_idx%E, eqn_idx%E)
        if (particle_params%added_mass_force > 0) then
            do i = 1, num_dims
                call s_gradient_field(qL, qR, field_vars(part_field_idx%du%beg + num_dims*(i - 1) + dir - 1)%sf, dir, &
                                      & eqn_idx%mom%beg + i - 1, eqn_idx%mom%beg + i - 1)
            end do
            ! Mixture density: the sum of the partial densities
            call s_gradient_field(qL, qR, field_vars(part_field_idx%drho%beg + dir - 1)%sf, dir, eqn_idx%cont%beg, eqn_idx%cont%end)
        end if

    end subroutine s_compute_particle_gradients

    !> Cell-centered derivative along dir of the sum of components fbeg:fend: the difference of the right and left reconstructed
    !! face states over the cell width. The face states are stored in (x, y, z) order for every sweep direction, so dq shares their
    !! (i, j, k) indexing.
    subroutine s_gradient_field(vL_field, vR_field, dq, dir, fbeg, fend)

        real(stp), dimension(idwbuff(1)%beg:,idwbuff(2)%beg:,idwbuff(3)%beg:), intent(out)  :: dq
        real(wp), dimension(idwbuff(1)%beg:,idwbuff(2)%beg:,idwbuff(3)%beg:,1:), intent(in) :: vL_field, vR_field
        integer, intent(in)                                                                 :: dir, fbeg, fend
        integer                                                                             :: i, j, k, f
        real(wp)                                                                            :: mydx, dsum

        $:GPU_PARALLEL_LOOP(private='[i, j, k, f, mydx, dsum]', collapse=3, copyin='[dir, fbeg, fend]')
        do k = idwbuff(3)%beg, idwbuff(3)%end
            do j = idwbuff(2)%beg, idwbuff(2)%end
                do i = idwbuff(1)%beg, idwbuff(1)%end
                    if (dir == 1) then
                        mydx = dx(i)
                    else if (dir == 2) then
                        mydx = dy(j)
                    else
                        mydx = dz(k)
                    end if
                    dsum = 0._wp
                    do f = fbeg, fend
                        dsum = dsum + (vR_field(i, j, k, f) - vL_field(i, j, k, f))
                    end do
                    dq(i, j, k) = dsum/mydx
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_gradient_field

    !> Barycentric Lagrange interpolation weights at every cell in each direction, computed once.
    impure subroutine s_compute_barycentric_weights(npts)

        integer, intent(in) :: npts
        integer             :: i, j, k, a, b
        real(wp)            :: prod_x, prod_y, prod_z, dx_loc, dy_loc, dz_loc

        $:GPU_PARALLEL_LOOP(private='[i, a, b, prod_x, dx_loc]', copyin = '[npts]')
        do i = idwbuff(1)%beg + npts, idwbuff(1)%end - npts
            do a = -npts, npts
                prod_x = 1._wp
                do b = -npts, npts
                    if (a /= b) then
                        dx_loc = x_cc(i + a) - x_cc(i + b)
                        prod_x = prod_x*dx_loc
                    end if
                end do
                weights_x_interp(a + npts + 1)%sf(i, 1, 1) = 1._wp/prod_x
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

        $:GPU_PARALLEL_LOOP(private='[j, a, b, prod_y, dy_loc]', copyin = '[npts]')
        do j = idwbuff(2)%beg + npts, idwbuff(2)%end - npts
            do a = -npts, npts
                prod_y = 1._wp
                do b = -npts, npts
                    if (a /= b) then
                        dy_loc = y_cc(j + a) - y_cc(j + b)
                        prod_y = prod_y*dy_loc
                    end if
                end do
                weights_y_interp(a + npts + 1)%sf(j, 1, 1) = 1._wp/prod_y
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

        if (num_dims == 3) then
            $:GPU_PARALLEL_LOOP(private='[k, a, b, prod_z, dz_loc]', copyin = '[npts]')
            do k = idwbuff(3)%beg + npts, idwbuff(3)%end - npts
                do a = -npts, npts
                    prod_z = 1._wp
                    do b = -npts, npts
                        if (a /= b) then
                            dz_loc = z_cc(k + a) - z_cc(k + b)
                            prod_z = prod_z*dz_loc
                        end if
                    end do
                    weights_z_interp(a + npts + 1)%sf(k, 1, 1) = 1._wp/prod_z
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
        end if

    end subroutine s_compute_barycentric_weights

    !> Copy the particle state and projected volume fraction to the host before a save, and abort if any particle position or
    !! velocity is NaN.
    impure subroutine s_sync_particles_for_save()

        integer :: k

        $:GPU_UPDATE(host='[lag_part_id, particle_pos, particle_posPrev, particle_vel, particle_rad, particle_mass, &
                     & particle_seed, fqs_fluct, particle_temp]')
        $:GPU_UPDATE(host='[q_particles(part_q_idx%alphaf)%sf]')

        do k = 1, n_el_particles_loc
            if (any(ieee_is_nan(particle_pos(k,:,1))) .or. any(ieee_is_nan(particle_vel(k,:,1)))) then
                call s_mpi_abort("Particle position or velocity is NaN: check the particle input file, or reduce dt.")
            end if
        end do

    end subroutine s_sync_particles_for_save

    !> Side of this rank particle k is sent across along dir: -1 or 1, or 0 for none. Copies for the halo go across a face within
    !! one cell, particles changing rank across the face they crossed during the stage.
    integer function f_send_side(k, dir, halo, has_beg, has_end) result(side)

        $:GPU_ROUTINE(parallelism='[seq]')

        integer, intent(in) :: k, dir
        logical, intent(in) :: halo, has_beg, has_end  !< has_beg, has_end: a neighbor rank lies across the face

        side = 0
        if (halo) then
            if (has_beg .and. f_within_cell_of_face(particle_pos(k, dir, 2), dir, -1)) side = -1
            if (has_end .and. f_within_cell_of_face(particle_pos(k, dir, 2), dir, 1)) side = 1
        else
            if (has_beg .and. f_crosses_rank_face(particle_posPrev(k, dir, 2), particle_pos(k, dir, 2), dir, -1)) side = -1
            if (has_end .and. f_crosses_rank_face(particle_posPrev(k, dir, 2), particle_pos(k, dir, 2), dir, 1)) side = 1
        end if

    end function f_send_side

    !> True if a particle sent across sides (sx, sy, sz) goes to the neighbor at offset (nx, ny, nz): a particle changing rank goes
    !! to that neighbor only, a halo copy also to every neighbor sharing a subset of those faces.
    logical function f_goes_to_neighbor(sx, sy, sz, nx, ny, nz, halo) result(goes)

        $:GPU_ROUTINE(parallelism='[seq]')

        integer, intent(in) :: sx, sy, sz, nx, ny, nz
        logical, intent(in) :: halo

        if (halo) then
            goes = (nx == 0 .or. nx == sx) .and. (ny == 0 .or. ny == sy) .and. (nz == 0 .or. nz == sz)
        else
            goes = nx == sx .and. ny == sy .and. nz == sz
        end if

    end function f_goes_to_neighbor

    !> Send the owned particles that changed rank, or copies of the ones near a rank face (halo), to the neighbor ranks and store
    !! the n_recv particles received from them after the owned ones (device data; only the MPI slots pass through the host).
    impure subroutine s_exchange_particles(halo, n_recv)

        logical, intent(in)                  :: halo
        integer, intent(out)                 :: n_recv
        integer                              :: k, l, q, slot, dir, side, sx, sy, sz, n_send, n_stored
        integer, dimension(MAX_NEIGHBORS)    :: counts, next_slot
        integer, dimension(MAX_NEIGHBORS, 3) :: offsets
        logical, dimension(3)                :: has_beg, has_end
        real(wp), dimension(3)               :: wrap_lo, wrap_hi

        offsets = neighbor_list
        has_beg = nidx(:)%beg == -1
        has_end = nidx(:)%end == 1

        counts = 0
        $:GPU_PARALLEL_LOOP(private='[k, l, sx, sy, sz]', copy='[counts]', copyin='[offsets, has_beg, has_end, halo, n_neighbors]')
        do k = 1, n_el_particles_loc
            sx = f_send_side(k, 1, halo, has_beg(1), has_end(1))
            sy = f_send_side(k, 2, halo, has_beg(2), has_end(2))
            sz = 0
            if (num_dims == 3) sz = f_send_side(k, 3, halo, has_beg(3), has_end(3))
            if (sx == 0 .and. sy == 0 .and. sz == 0) cycle
            do l = 1, n_neighbors
                if (f_goes_to_neighbor(sx, sy, sz, offsets(l, 1), offsets(l, 2), offsets(l, 3), halo)) then
                    $:GPU_ATOMIC(atomic='update')
                    counts(l) = counts(l) + 1
                end if
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

        p_send_counts = 0
        n_send = 0
        do l = 1, n_neighbors
            p_send_counts(offsets(l, 1), offsets(l, 2), offsets(l, 3)) = counts(l)
            next_slot(l) = n_send
            n_send = n_send + counts(l)
        end do
        call s_exchange_lag_entity_counts()
        n_recv = 0
        do l = 1, n_neighbors
            n_recv = n_recv + p_recv_counts(offsets(l, 1), offsets(l, 2), offsets(l, 3))
        end do
        if (n_send == 0 .and. n_recv == 0) return
        call s_reserve_particle_slots(n_send, n_recv)

        if (n_send > 0) then
            $:GPU_PARALLEL_LOOP(private='[k, l, sx, sy, sz, slot]', copy='[next_slot]', &
                                & copyin='[offsets, has_beg, has_end, halo, n_neighbors]')
            do k = 1, n_el_particles_loc
                sx = f_send_side(k, 1, halo, has_beg(1), has_end(1))
                sy = f_send_side(k, 2, halo, has_beg(2), has_end(2))
                sz = 0
                if (num_dims == 3) sz = f_send_side(k, 3, halo, has_beg(3), has_end(3))
                if (sx == 0 .and. sy == 0 .and. sz == 0) cycle
                do l = 1, n_neighbors
                    if (f_goes_to_neighbor(sx, sy, sz, offsets(l, 1), offsets(l, 2), offsets(l, 3), halo)) then
                        $:GPU_ATOMIC(atomic='capture')
                        next_slot(l) = next_slot(l) + 1
                        slot = next_slot(l)
                        $:END_GPU_ATOMIC_CAPTURE()
                        #:for C, VAR in enumerate(PARTICLE_REALS, 1)
                            send_reals(${C}$, slot) = ${VAR[0]}$(k${VAR[1]}$)
                        #:endfor
                        send_ints(1, slot) = lag_part_id(k, 1)
                        send_ints(2, slot) = particle_seed(k)
                    end if
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
            $:GPU_UPDATE(host='[send_reals(:, 1:n_send), send_ints(:, 1:n_send)]')
        end if

        call s_exchange_lag_entity_slots(send_reals, send_ints, recv_reals, recv_ints)
        if (n_recv == 0) return
        $:GPU_UPDATE(device='[recv_reals(:, 1:n_recv), recv_ints(:, 1:n_recv)]')

        n_stored = n_el_particles_loc
        call s_reserve_particles(n_stored, n_stored + n_recv, n_stored + n_recv)

        ! a particle from across a periodic boundary arrives a domain length away
        wrap_lo = -huge(1._wp)
        wrap_hi = huge(1._wp)
        #:for D, CB, N in [(1, 'x_cb', 'm'), (2, 'y_cb', 'n'), (3, 'z_cb', 'p')]
            if (num_dims >= ${D}$ .and. periodic_bc(${D}$)) then
                wrap_lo(${D}$) = ${CB}$(-1 - buff_size)
                wrap_hi(${D}$) = ${CB}$(${N}$ + buff_size)
            end if
        #:endfor

        $:GPU_PARALLEL_LOOP(private='[k, q, slot, dir, side]', copyin='[n_stored, wrap_lo, wrap_hi]')
        do slot = 1, n_recv
            k = n_stored + slot
            #:for C, VAR in enumerate(PARTICLE_REALS, 1)
                ${VAR[0]}$(k${VAR[1]}$) = recv_reals(${C}$, slot)
            #:endfor
            lag_part_id(k, 1) = int(recv_ints(1, slot))
            lag_part_id(k, 2) = k
            particle_seed(k) = recv_ints(2, slot)
            do dir = 1, num_dims
                side = 0
                if (particle_pos(k, dir, 2) > wrap_hi(dir)) side = 1
                if (particle_pos(k, dir, 2) < wrap_lo(dir)) side = -1
                if (side == 0) cycle
                do q = 1, 2
                    particle_pos(k, dir, q) = f_shift_periodic(particle_pos(k, dir, q), dir, side)
                    particle_posPrev(k, dir, q) = f_shift_periodic(particle_posPrev(k, dir, q), dir, side)
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_exchange_particles

    !> Make the MPI slot arrays hold n_send and n_recv particles; their contents are rebuilt for every exchange, so they are not
    !! kept.
    impure subroutine s_reserve_particle_slots(n_send, n_recv)

        integer, intent(in) :: n_send, n_recv

        #:for SIDE in ['send', 'recv']
            if (allocated(${SIDE}$_reals)) then
                if (size(${SIDE}$_reals, 2) < n_${SIDE}$) then
                    @:DEALLOCATE(${SIDE}$_reals, ${SIDE}$_ints)
                end if
            end if
            if (.not. allocated(${SIDE}$_reals)) then
                @:ALLOCATE(${SIDE}$_reals(1:${len(PARTICLE_REALS)}$, 1:n_${SIDE}$ + n_${SIDE}$/2 + 16))
                @:ALLOCATE(${SIDE}$_ints(1:2, 1:n_${SIDE}$ + n_${SIDE}$/2 + 16))
            end if
        #:endfor

    end subroutine s_reserve_particle_slots

    !> Four-way coupling: store copies of the particles within one cell of this rank's faces after the owned particles.
    impure subroutine s_build_halo_particles()

        integer :: n_recv

        if (num_procs > 1) then
            call s_exchange_particles(.true., n_recv)
            n_halo_particles = n_recv
        end if
        call s_add_halo_images()

    end subroutine s_build_halo_particles

    !> Four-way coupling: append images of the stored particles within one cell of this rank's faces (device data), shifted by the
    !! domain length across a periodic direction this rank spans alone and mirrored about a reflective boundary.
    impure subroutine s_add_halo_images()

        integer                :: dir, k, side, q, image, n_sources, n_images
        integer, dimension(2)  :: bc_faces
        real(wp), dimension(2) :: flip, offset
        real(wp)               :: length

        ! after decomposition, bc stays periodic only when this rank spans the direction, and reflective only on the boundary rank

        do dir = 1, num_dims
            bc_faces = [bc_x%beg, bc_x%end]
            if (dir == 2) bc_faces = [bc_y%beg, bc_y%end]
            if (dir == 3) bc_faces = [bc_z%beg, bc_z%end]
            if (.not. any(bc_faces == BC_PERIODIC .or. bc_faces == BC_REFLECTIVE)) cycle

            ! an image lies at flip*x + offset and moves at flip*u along dir
            length = glb_bounds(dir)%end - glb_bounds(dir)%beg
            flip = 1._wp
            offset = [length, -length]
            if (bc_faces(1) == BC_REFLECTIVE) then
                flip(1) = -1._wp
                offset(1) = 2._wp*pcomm_coords(dir)%beg
            end if
            if (bc_faces(2) == BC_REFLECTIVE) then
                flip(2) = -1._wp
                offset(2) = 2._wp*pcomm_coords(dir)%end
            end if

            ! sources include images made along earlier directions, which fills the edges and corners
            n_sources = n_el_particles_loc + n_halo_particles
            n_images = 0
            $:GPU_PARALLEL_LOOP(private='[k, side]', reduction='[[n_images]]', reductionOp='[+]', copy='[n_images]', &
                                & copyin='[dir, bc_faces]')
            do k = 1, n_sources
                do side = 1, 2
                    if (bc_faces(side) /= BC_PERIODIC .and. bc_faces(side) /= BC_REFLECTIVE) cycle
                    if (f_within_cell_of_face(particle_pos(k, dir, 2), dir, 2*side - 3)) n_images = n_images + 1
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
            if (n_images == 0) cycle

            call s_reserve_particles(n_sources, n_sources + n_images, n_sources + 2*n_images)

            n_images = 0
            $:GPU_PARALLEL_LOOP(private='[k, side, q, image]', copy='[n_images]', copyin='[dir, bc_faces, flip, offset, n_sources]')
            do k = 1, n_sources
                do side = 1, 2
                    if (bc_faces(side) /= BC_PERIODIC .and. bc_faces(side) /= BC_REFLECTIVE) cycle
                    if (f_within_cell_of_face(particle_pos(k, dir, 2), dir, 2*side - 3)) then
                        $:GPU_ATOMIC(atomic='capture')
                        n_images = n_images + 1
                        image = n_images
                        $:END_GPU_ATOMIC_CAPTURE()
                        image = n_sources + image
                        call s_copy_lag_particle(image, k)
                        do q = 1, 2
                            particle_pos(image, dir, q) = flip(side)*particle_pos(image, dir, q) + offset(side)
                            particle_posPrev(image, dir, q) = flip(side)*particle_posPrev(image, dir, q) + offset(side)
                            particle_vel(image, dir, q) = flip(side)*particle_vel(image, dir, q)
                        end do
                    end if
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
            n_halo_particles = n_halo_particles + n_images
        end do

    end subroutine s_add_halo_images

    !> Abort if a contact could reach past the one-cell halo: the largest particle diameter must fit in every cell at a rank face
    impure subroutine s_check_halo_width()

        real(wp) :: max_radius_loc, max_radius, min_face_cell

        max_radius_loc = 0._wp
        if (n_el_particles_loc > 0) max_radius_loc = maxval(particle_rad(1:n_el_particles_loc))
        max_radius = max_radius_loc
        if (num_procs > 1) call s_mpi_allreduce_max(max_radius_loc, max_radius)

        ! the first and last cells and the neighbor's cells across each face
        min_face_cell = minval([dx(-1), dx(0), dx(m), dx(m + 1), dy(-1), dy(0), dy(n), dy(n + 1)])
        if (num_dims == 3) min_face_cell = min(min_face_cell, dz(-1), dz(0), dz(p), dz(p + 1))
        @:PROHIBIT(2._wp*max_radius > min_face_cell, &
                   & "Four-way coupling needs particle diameters no larger than the cells at rank faces")

    end subroutine s_check_halo_width

    !> Pack particle k into MPI send slot q, in the field order of s_unpack_lag_particle
    impure subroutine s_pack_lag_particle(k, q)

        integer, intent(in) :: k, q
        integer             :: offset, pos, ierr

#ifdef MFC_MPI
        offset = (q - 1)*p_var_size
        pos = 0
        call MPI_Pack(lag_part_id(k, 1), 1, MPI_INTEGER, p_send_buff(offset), p_var_size, pos, MPI_COMM_WORLD, ierr)
        call MPI_Pack(particle_seed(k), 1, MPI_INTEGER8, p_send_buff(offset), p_var_size, pos, MPI_COMM_WORLD, ierr)
        #:for VARS, IDX, COUNT in LAG_PARTICLE_REALS
            #:for VAR in VARS
                call MPI_Pack(${VAR}$${IDX}$, ${COUNT}$, mpi_p, p_send_buff(offset), p_var_size, pos, MPI_COMM_WORLD, ierr)
            #:endfor
        #:endfor
#endif

    end subroutine s_pack_lag_particle

    !> Unpack particle k from MPI receive slot q, in the field order of s_pack_lag_particle
    impure subroutine s_unpack_lag_particle(k, q)

        integer, intent(in) :: k, q
        integer             :: offset, pos, ierr

#ifdef MFC_MPI
        offset = (q - 1)*p_var_size
        pos = 0
        call MPI_Unpack(p_recv_buff(offset), p_var_size, pos, lag_part_id(k, 1), 1, MPI_INTEGER, MPI_COMM_WORLD, ierr)
        call MPI_Unpack(p_recv_buff(offset), p_var_size, pos, particle_seed(k), 1, MPI_INTEGER8, MPI_COMM_WORLD, ierr)
        #:for VARS, IDX, COUNT in LAG_PARTICLE_REALS
            #:for VAR in VARS
                call MPI_Unpack(p_recv_buff(offset), p_var_size, pos, ${VAR}$${IDX}$, ${COUNT}$, mpi_p, MPI_COMM_WORLD, ierr)
            #:endfor
        #:endfor
#endif

    end subroutine s_unpack_lag_particle

    !> AMR, several ranks: copy each particle that a block on another rank owns to that rank, a guest there for the stage.
    impure subroutine s_particles_EL_ship_guests()

        integer              :: q, ns, nr
        integer, allocatable :: idx(:), dest(:), tag(:,:), src(:), tin(:,:)

        n_lag_guest = 0
        if (num_procs == 1) return
        $:GPU_UPDATE(host='[' + PARTICLE_STATE_LIST + ']')
        call s_lag_guest_sends(n_el_particles_loc, ns, idx, dest, tag)
        call s_lag_reserve_send(ns)
        do q = 1, ns
            call s_pack_lag_particle(idx(q), q)
        end do
        call s_lag_entity_alltoall(ns, dest, tag, nr, src, tin)
        if (n_el_particles_loc + nr > particle_cap) call s_grow_particle_arrays(n_el_particles_loc + nr)
        do q = 1, nr
            call s_unpack_lag_particle(n_el_particles_loc + q, q)
        end do
        call s_lag_guest_keep(n_el_particles_loc, nr, src, tin)
        $:GPU_UPDATE(device='[' + PARTICLE_STATE_LIST + ']')

    end subroutine s_particles_EL_ship_guests

    !> AMR, several ranks: return the guests' stage results to the ranks holding them.
    impure subroutine s_particles_EL_return_guests()

        integer              :: g, k, nr, pos, offset, ierr
        integer, allocatable :: dest(:), tag(:,:), src(:), tin(:,:)

        if (num_procs == 1) return
        $:GPU_UPDATE(host='[heat_rate, particle_dposdt, particle_dveldt, particle_vel, f_p, fqs_fluct, particle_seed, &
                     & fluid_vel_at_particle, density_at_particle]')
        call s_lag_reserve_send(n_lag_guest)
        allocate (dest(max(n_lag_guest, 1)), tag(2, max(n_lag_guest, 1)))
#ifdef MFC_MPI
        do g = 1, n_lag_guest
            k = n_el_particles_loc + g
            dest(g) = lag_guest_src(g); tag(:,g) = [lag_guest_home(g), 0]
            offset = (g - 1)*p_var_size; pos = 0
            call MPI_Pack(particle_seed(k), 1, MPI_INTEGER8, p_send_buff(offset), p_var_size, pos, MPI_COMM_WORLD, ierr)
            call MPI_Pack(particle_dposdt(k,1:3), 3, mpi_p, p_send_buff(offset), p_var_size, pos, MPI_COMM_WORLD, ierr)
            call MPI_Pack(particle_dveldt(k,1:3), 3, mpi_p, p_send_buff(offset), p_var_size, pos, MPI_COMM_WORLD, ierr)
            call MPI_Pack(f_p(k,1:3), 3, mpi_p, p_send_buff(offset), p_var_size, pos, MPI_COMM_WORLD, ierr)
            call MPI_Pack(fqs_fluct(k,1:3), 3, mpi_p, p_send_buff(offset), p_var_size, pos, MPI_COMM_WORLD, ierr)
            call MPI_Pack(fluid_vel_at_particle(k,1:3), 3, mpi_p, p_send_buff(offset), p_var_size, pos, MPI_COMM_WORLD, ierr)
            call MPI_Pack(density_at_particle(k), 1, mpi_p, p_send_buff(offset), p_var_size, pos, MPI_COMM_WORLD, ierr)
            if (particle_params%heat_transfer > 0) call MPI_Pack(heat_rate(k), 1, mpi_p, p_send_buff(offset), p_var_size, pos, &
                & MPI_COMM_WORLD, ierr)
            ! tracers: the committed velocity is the fluid's (a guest's own committed state is stale on a step's last stage)
            if (particle_params%vel_model == 1) call MPI_Pack(particle_vel(k,1:3,1), 3, mpi_p, p_send_buff(offset), p_var_size, &
                & pos, MPI_COMM_WORLD, ierr)
        end do
#endif
        call s_lag_entity_alltoall(n_lag_guest, dest, tag, nr, src, tin)
#ifdef MFC_MPI
        do g = 1, nr
            k = tin(1, g)
            offset = (g - 1)*p_var_size; pos = 0
            call MPI_Unpack(p_recv_buff(offset), p_var_size, pos, particle_seed(k), 1, MPI_INTEGER8, MPI_COMM_WORLD, ierr)
            call MPI_Unpack(p_recv_buff(offset), p_var_size, pos, particle_dposdt(k,1:3), 3, mpi_p, MPI_COMM_WORLD, ierr)
            call MPI_Unpack(p_recv_buff(offset), p_var_size, pos, particle_dveldt(k,1:3), 3, mpi_p, MPI_COMM_WORLD, ierr)
            call MPI_Unpack(p_recv_buff(offset), p_var_size, pos, f_p(k,1:3), 3, mpi_p, MPI_COMM_WORLD, ierr)
            call MPI_Unpack(p_recv_buff(offset), p_var_size, pos, fqs_fluct(k,1:3), 3, mpi_p, MPI_COMM_WORLD, ierr)
            call MPI_Unpack(p_recv_buff(offset), p_var_size, pos, fluid_vel_at_particle(k,1:3), 3, mpi_p, MPI_COMM_WORLD, ierr)
            call MPI_Unpack(p_recv_buff(offset), p_var_size, pos, density_at_particle(k), 1, mpi_p, MPI_COMM_WORLD, ierr)
            if (particle_params%heat_transfer > 0) call MPI_Unpack(p_recv_buff(offset), p_var_size, pos, heat_rate(k), 1, mpi_p, &
                & MPI_COMM_WORLD, ierr)
            if (particle_params%vel_model == 1) call MPI_Unpack(p_recv_buff(offset), p_var_size, pos, particle_vel(k,1:3,1), 3, &
                & mpi_p, MPI_COMM_WORLD, ierr)
        end do
#endif
        n_lag_guest = 0
        $:GPU_UPDATE(device='[heat_rate, particle_dposdt, particle_dveldt, particle_vel, f_p, fqs_fluct, particle_seed, &
                     & fluid_vel_at_particle, density_at_particle]')

    end subroutine s_particles_EL_return_guests

    !> Copy particle src's state into slot dest.
    subroutine s_copy_lag_particle(dest, src)

        $:GPU_ROUTINE(function_name='s_copy_lag_particle',parallelism='[seq]', cray_inline=True)

        integer, intent(in) :: dest, src

        #:for NAME, T, DIMS in PARTICLE_STATE
            #:for I in range(1, int(DIMS[0][2:]) + 1) if len(DIMS) > 0 else [0]
                #:for J in range(1, int(DIMS[1][2:]) + 1) if len(DIMS) > 1 else [0]
                    #:set COMPONENT = (', ' + str(I) if I else '') + (', ' + str(J) if J else '')
                    ${NAME}$(dest${COMPONENT}$) = ${NAME}$(src${COMPONENT}$)
                #:endfor
            #:endfor
        #:endfor
        lag_part_id(dest, 2) = dest

    end subroutine s_copy_lag_particle

    !> Array length for n particles: headroom for arrivals from neighbor ranks, capped at the global count.
    integer function f_particle_capacity(n) result(cap)

        integer, intent(in) :: n

        cap = max(n, min(n + n/2 + 16, particle_params%nParticles_glb))

    end function f_particle_capacity

    !> Allocate the per-particle arrays (host and device) with room for n particles.
    impure subroutine s_allocate_particle_arrays(n)

        integer, intent(in) :: n

        particle_cap = f_particle_capacity(n)
        #:for NAME, T, DIMS in PARTICLE_STATE + PARTICLE_SCRATCH
            @:ALLOCATE(${NAME}$(1:particle_cap${''.join(', ' + d for d in DIMS)}$))
        #:endfor
        call s_lag_own_alloc(particle_cap)

    end subroutine s_allocate_particle_arrays

    !> Deallocate the per-particle arrays (host and device).
    impure subroutine s_deallocate_particle_arrays()

        #:for NAME, T, DIMS in PARTICLE_STATE + PARTICLE_SCRATCH
            @:DEALLOCATE(${NAME}$)
        #:endfor

    end subroutine s_deallocate_particle_arrays

    !> If the per-particle arrays hold fewer than n_needed particles, grow them to n_grown, keeping the n_stored first (device
    !! data).
    impure subroutine s_reserve_particles(n_stored, n_needed, n_grown)

        integer, intent(in) :: n_stored, n_needed, n_grown

        if (n_needed <= particle_cap) return
        call s_copy_particle_state_to_host(n_stored)
        call s_grow_particle_arrays(n_grown)
        call s_copy_particle_state_to_device(n_stored)

    end subroutine s_reserve_particles

    !> Reallocate the per-particle arrays with room for n particles, keeping the state of the owned and halo particles. Host data:
    !! the caller updates the device.
    impure subroutine s_grow_particle_arrays(n)

        integer, intent(in) :: n
        integer             :: n_keep

        #:for NAME, T, DIMS in PARTICLE_STATE
            ${T}$, allocatable, dimension(${', '.join([':']*(len(DIMS) + 1))}$) :: ${NAME}$_old
        #:endfor

        n_keep = n_el_particles_loc + n_halo_particles + n_lag_guest
        #:for NAME, T, DIMS in PARTICLE_STATE
            ${NAME}$_old = ${NAME}$(1:n_keep${', :'*len(DIMS)}$)
        #:endfor
        call s_deallocate_particle_arrays()
        call s_allocate_particle_arrays(n)
        #:for NAME, T, DIMS in PARTICLE_STATE
            ${NAME}$(1:n_keep${', :'*len(DIMS)}$) = ${NAME}$_old
        #:endfor

    end subroutine s_grow_particle_arrays

    !> Deallocate the particle arrays.
    impure subroutine s_finalize_particles_EL_module()

        integer :: i

        do i = 1, part_q_idx%num
            @:DEALLOCATE(q_particles(i)%sf)
            @:DEALLOCATE(kahan_comp_particles(i)%sf)
        end do
        @:DEALLOCATE(q_particles)
        @:DEALLOCATE(kahan_comp_particles)

        do i = 1, part_field_idx%num
            @:DEALLOCATE(field_vars(i)%sf)
        end do
        @:DEALLOCATE(field_vars)

        if (particle_params%added_mass_force > 0) then
            do i = 1, eqn_idx%mom%end
                @:DEALLOCATE(rhs_old(i)%sf)
            end do
        end if
        @:DEALLOCATE(rhs_old)

        do i = 1, nWeights_interp
            @:DEALLOCATE(weights_x_interp(i)%sf)
        end do
        @:DEALLOCATE(weights_x_interp)

        do i = 1, nWeights_interp
            @:DEALLOCATE(weights_y_interp(i)%sf)
        end do
        @:DEALLOCATE(weights_y_interp)

        do i = 1, nWeights_interp
            @:DEALLOCATE(weights_z_interp(i)%sf)
        end do
        @:DEALLOCATE(weights_z_interp)

        call s_finalize_lag_gradient()
        call s_deallocate_particle_arrays()
        if (allocated(send_reals)) then
            @:DEALLOCATE(send_reals, send_ints, recv_reals, recv_ints)
        end if

    end subroutine s_finalize_particles_EL_module

end module m_particles_EL
