!>
!! @file
!! @brief Contains module m_boundary_primitives

!> @brief Per-cell noncharacteristic boundary condition primitives applied in the ghost cells
#:include 'case.fpp'
#:include 'macros.fpp'

module m_boundary_primitives

    use m_derived_types
    use m_global_parameters
    use m_constants
    use m_mpi_common

    implicit none

    type(scalar_field), dimension(:,:), allocatable :: bc_buffers
    $:GPU_DECLARE(create='[bc_buffers]')

    logical :: dirichlet_from_buffers = .false.
    $:GPU_DECLARE(create='[dirichlet_from_buffers]')

    !> Ghost pressure at a swirling 3D cylindrical wall in radial equilibrium; set where the ghosts hold primitive variables
    logical :: bc_wall_swirl_p = .false.
    $:GPU_DECLARE(create='[bc_wall_swirl_p]')

    !> f_vel_ramp per direction, applied to Dirichlet ghost velocities; set by the time stepper when a ramp is active
    real(wp), dimension(3) :: bc_vel_ramp = 1._wp
    $:GPU_DECLARE(create='[bc_vel_ramp]')

    public :: f_vel_ramp, bc_vel_ramp, bc_wall_swirl_p

    !> AMR: a Dirichlet (bc = -17) domain face's boundary data over the whole face at level-0 resolution, (variable, first and
    !! second transverse index, side), gathered by the simulation on every rank; a fine frame resting on the face reads it through
    !! amr_dfr_lo/amr_dfr_rl (s_dirichlet_amr), as the coarse cell under each fine cell (injection)
    real(wp), allocatable, dimension(:,:,:,:) :: amr_dpx, amr_dpy, amr_dpz
    !> AMR fine frame: level-L index of the frame's cell 0 per dim and the level's ratio amr_ref_ratio**L; amr_dfr_rl = 0 on the
    !! coarse grid
    integer :: amr_dfr_lo(3) = 0, amr_dfr_rl = 0
    $:GPU_DECLARE(create='[amr_dpx, amr_dpy, amr_dpz, amr_dfr_lo, amr_dfr_rl]')

contains

    !> Velocity scaling for a GRCBC inflow that is ramping up: unity unless `bc_[x,y,z]%vel_in_ramp` is set, so an unramped case is
    !! untouched. Takes the time as an argument: the callers pass the stage time `t_rhs`, on the device (GRCBC) or on the host
    !! (Dirichlet ghost velocities).
    pure function f_vel_ramp(tau, t0, frac0, t) result(f)

        $:GPU_ROUTINE(parallelism='[seq]')
        real(wp), intent(in) :: tau, t0, frac0, t
        real(wp)             :: f

        if (tau > 0._wp) then
            f = frac0 + (1._wp - frac0)*0.5_wp*(1._wp + tanh(6._wp*(t - t0)/tau - 3._wp))
        else
            f = 1._wp
        end if

    end function f_vel_ramp

    !> Pressure ghost at the curved wall r = R (3D cylindrical): radial equilibrium dp/dr = rho u_theta^2/r, integrated by the
    !! trapezoid rule from the source cell (k, ks, l) to the ghost (k, n + j, l), whose velocities and densities are already set.
    !! Exact for solid-body rotation. Primitive variables only (bc_wall_swirl_p): conservative ghosts keep the plain copy.
    subroutine s_wall_swirl_pressure(q_prim_vf, k, ks, l, j)

        $:GPU_ROUTINE(function_name='s_wall_swirl_pressure',parallelism='[seq]', cray_inline=True)
        type(scalar_field), dimension(sys_size), intent(inout) :: q_prim_vf
        integer, intent(in)                                    :: k, ks, l, j
        real(wp)                                               :: rho_s, rho_g, r_s, r_g
        integer                                                :: i

        rho_s = 0._wp; rho_g = 0._wp
        do i = eqn_idx%cont%beg, eqn_idx%cont%end
            rho_s = rho_s + q_prim_vf(i)%sf(k, ks, l)
            rho_g = rho_g + q_prim_vf(i)%sf(k, n + j, l)
        end do
        r_s = y_cc(ks); r_g = 2._wp*y_cb(n) - y_cc(n - (j - 1))
        q_prim_vf(eqn_idx%E)%sf(k, n + j, l) = q_prim_vf(eqn_idx%E)%sf(k, ks, l) + 0.5_wp*(rho_s*q_prim_vf(eqn_idx%mom%end)%sf(k, &
                  & ks, l)**2/r_s + rho_g*q_prim_vf(eqn_idx%mom%end)%sf(k, n + j, l)**2/r_g)*(r_g - r_s)

    end subroutine s_wall_swirl_pressure

    !> Fill ghost cells by copying the nearest boundary cell value along the specified direction.
    subroutine s_ghost_cell_extrapolation(q_prim_vf, bc_dir, bc_loc, k, l, q_T_sf)

        $:GPU_ROUTINE(function_name='s_ghost_cell_extrapolation', parallelism='[seq]', cray_inline=True)
        type(scalar_field), dimension(sys_size), intent(inout) :: q_prim_vf
        integer, intent(in)                                    :: bc_dir, bc_loc
        integer, intent(in)                                    :: k, l
        integer                                                :: j, i
        type(scalar_field), optional, intent(inout)            :: q_T_sf

        if (bc_dir == 1) then  !< x-direction
            if (bc_loc == -1) then  ! bc_x%beg
                do i = 1, sys_size
                    do j = 1, buff_size
                        q_prim_vf(i)%sf(-j, k, l) = q_prim_vf(i)%sf(0, k, l)
                    end do
                end do
                if ((chemistry .or. heat_conduction) .and. present(q_T_sf)) then
                    do j = 1, buff_size
                        q_T_sf%sf(-j, k, l) = q_T_sf%sf(0, k, l)
                    end do
                end if
            else  !< bc_x%end
                do i = 1, sys_size
                    do j = 1, buff_size
                        q_prim_vf(i)%sf(m + j, k, l) = q_prim_vf(i)%sf(m, k, l)
                    end do
                end do
                if ((chemistry .or. heat_conduction) .and. present(q_T_sf)) then
                    do j = 1, buff_size
                        q_T_sf%sf(m + j, k, l) = q_T_sf%sf(m, k, l)
                    end do
                end if
            end if
        else if (bc_dir == 2) then  !< y-direction
            if (bc_loc == -1) then  !< bc_y%beg
                do i = 1, sys_size
                    do j = 1, buff_size
                        q_prim_vf(i)%sf(k, -j, l) = q_prim_vf(i)%sf(k, 0, l)
                    end do
                end do

                if ((chemistry .or. heat_conduction) .and. present(q_T_sf)) then
                    do j = 1, buff_size
                        q_T_sf%sf(k, -j, l) = q_T_sf%sf(k, 0, l)
                    end do
                end if
            else  !< bc_y%end
                do i = 1, sys_size
                    do j = 1, buff_size
                        q_prim_vf(i)%sf(k, n + j, l) = q_prim_vf(i)%sf(k, n, l)
                    end do
                end do
                if ((chemistry .or. heat_conduction) .and. present(q_T_sf)) then
                    do j = 1, buff_size
                        q_T_sf%sf(k, n + j, l) = q_T_sf%sf(k, n, l)
                    end do
                end if
            end if
        else if (bc_dir == 3) then  !< z-direction
            if (bc_loc == -1) then  !< bc_z%beg
                do i = 1, sys_size
                    do j = 1, buff_size
                        q_prim_vf(i)%sf(k, l, -j) = q_prim_vf(i)%sf(k, l, 0)
                    end do
                end do
                if ((chemistry .or. heat_conduction) .and. present(q_T_sf)) then
                    do j = 1, buff_size
                        q_T_sf%sf(k, l, -j) = q_T_sf%sf(k, l, 0)
                    end do
                end if
            else  !< bc_z%end
                do i = 1, sys_size
                    do j = 1, buff_size
                        q_prim_vf(i)%sf(k, l, p + j) = q_prim_vf(i)%sf(k, l, p)
                    end do
                end do
                if ((chemistry .or. heat_conduction) .and. present(q_T_sf)) then
                    do j = 1, buff_size
                        q_T_sf%sf(k, l, p + j) = q_T_sf%sf(k, l, p)
                    end do
                end if
            end if
        end if

    end subroutine s_ghost_cell_extrapolation

    !> Apply reflective (symmetry) boundary conditions by mirroring primitive variables and flipping the normal velocity component.
    subroutine s_symmetry(q_prim_vf, bc_dir, bc_loc, k, l, pb_in, mv_in, q_T_sf)

        $:GPU_ROUTINE(parallelism='[seq]')
        type(scalar_field), dimension(sys_size), intent(inout)                                               :: q_prim_vf
        real(stp), optional, dimension(idwbuff(1)%beg:,idwbuff(2)%beg:,idwbuff(3)%beg:,1:,1:), intent(inout) :: pb_in, mv_in
        integer, intent(in)                                                                                  :: bc_dir, bc_loc
        integer, intent(in)                                                                                  :: k, l
        integer                                                                                              :: j, q, i
        type(scalar_field), optional, intent(inout)                                                          :: q_T_sf

        if (bc_dir == 1) then  !< x-direction
            if (bc_loc == -1) then  !< bc_x%beg
                do j = 1, buff_size
                    do i = 1, eqn_idx%cont%end
                        q_prim_vf(i)%sf(-j, k, l) = q_prim_vf(i)%sf(j - 1, k, l)
                    end do

                    q_prim_vf(eqn_idx%mom%beg)%sf(-j, k, l) = -q_prim_vf(eqn_idx%mom%beg)%sf(j - 1, k, l)

                    do i = eqn_idx%mom%beg + 1, sys_size
                        q_prim_vf(i)%sf(-j, k, l) = q_prim_vf(i)%sf(j - 1, k, l)
                    end do

                    if ((chemistry .or. heat_conduction) .and. present(q_T_sf)) then
                        q_T_sf%sf(-j, k, l) = q_T_sf%sf(j - 1, k, l)
                    end if

                    if (hypoelasticity) then
                        do i = 1, shear_BC_flip_num
                            q_prim_vf(shear_BC_flip_indices(1, i))%sf(-j, k, l) = -q_prim_vf(shear_BC_flip_indices(1, &
                                      & i))%sf(j - 1, k, l)
                        end do
                    end if
                end do

                if (qbmm .and. .not. polytropic .and. present(pb_in) .and. present(mv_in)) then
                    do i = 1, nb
                        do q = 1, nnode
                            do j = 1, buff_size
                                pb_in(-j, k, l, q, i) = pb_in(j - 1, k, l, q, i)
                                mv_in(-j, k, l, q, i) = mv_in(j - 1, k, l, q, i)
                            end do
                        end do
                    end do
                end if
            else  !< bc_x%end
                do j = 1, buff_size
                    do i = 1, eqn_idx%cont%end
                        q_prim_vf(i)%sf(m + j, k, l) = q_prim_vf(i)%sf(m - (j - 1), k, l)
                    end do

                    q_prim_vf(eqn_idx%mom%beg)%sf(m + j, k, l) = -q_prim_vf(eqn_idx%mom%beg)%sf(m - (j - 1), k, l)

                    do i = eqn_idx%mom%beg + 1, sys_size
                        q_prim_vf(i)%sf(m + j, k, l) = q_prim_vf(i)%sf(m - (j - 1), k, l)
                    end do

                    if ((chemistry .or. heat_conduction) .and. present(q_T_sf)) then
                        q_T_sf%sf(m + j, k, l) = q_T_sf%sf(m - (j - 1), k, l)
                    end if

                    if (hypoelasticity) then
                        do i = 1, shear_BC_flip_num
                            q_prim_vf(shear_BC_flip_indices(1, i))%sf(m + j, k, l) = -q_prim_vf(shear_BC_flip_indices(1, &
                                      & i))%sf(m - (j - 1), k, l)
                        end do
                    end if
                end do
                if (qbmm .and. .not. polytropic .and. present(pb_in) .and. present(mv_in)) then
                    do i = 1, nb
                        do q = 1, nnode
                            do j = 1, buff_size
                                pb_in(m + j, k, l, q, i) = pb_in(m - (j - 1), k, l, q, i)
                                mv_in(m + j, k, l, q, i) = mv_in(m - (j - 1), k, l, q, i)
                            end do
                        end do
                    end do
                end if
            end if
        else if (bc_dir == 2) then  !< y-direction
            if (bc_loc == -1) then  !< bc_y%beg
                do j = 1, buff_size
                    do i = 1, eqn_idx%mom%beg
                        q_prim_vf(i)%sf(k, -j, l) = q_prim_vf(i)%sf(k, j - 1, l)
                    end do

                    q_prim_vf(eqn_idx%mom%beg + 1)%sf(k, -j, l) = -q_prim_vf(eqn_idx%mom%beg + 1)%sf(k, j - 1, l)

                    do i = eqn_idx%mom%beg + 2, sys_size
                        q_prim_vf(i)%sf(k, -j, l) = q_prim_vf(i)%sf(k, j - 1, l)
                    end do

                    if ((chemistry .or. heat_conduction) .and. present(q_T_sf)) then
                        q_T_sf%sf(k, -j, l) = q_T_sf%sf(k, j - 1, l)
                    end if

                    if (hypoelasticity) then
                        do i = 1, shear_BC_flip_num
                            q_prim_vf(shear_BC_flip_indices(2, i))%sf(k, -j, l) = -q_prim_vf(shear_BC_flip_indices(2, i))%sf(k, &
                                      & j - 1, l)
                        end do
                    end if
                end do

                if (qbmm .and. .not. polytropic .and. present(pb_in) .and. present(mv_in)) then
                    do i = 1, nb
                        do q = 1, nnode
                            do j = 1, buff_size
                                pb_in(k, -j, l, q, i) = pb_in(k, j - 1, l, q, i)
                                mv_in(k, -j, l, q, i) = mv_in(k, j - 1, l, q, i)
                            end do
                        end do
                    end do
                end if
            else  !< bc_y%end
                do j = 1, buff_size
                    do i = 1, eqn_idx%mom%beg
                        q_prim_vf(i)%sf(k, n + j, l) = q_prim_vf(i)%sf(k, n - (j - 1), l)
                    end do

                    q_prim_vf(eqn_idx%mom%beg + 1)%sf(k, n + j, l) = -q_prim_vf(eqn_idx%mom%beg + 1)%sf(k, n - (j - 1), l)

                    do i = eqn_idx%mom%beg + 2, sys_size
                        q_prim_vf(i)%sf(k, n + j, l) = q_prim_vf(i)%sf(k, n - (j - 1), l)
                    end do

                    ! The curved wall r = R: mirror u_theta/r, so that the shear stress r d(u_theta/r)/dr vanishes there
                    if (grid_geometry == 3) then
                        q_prim_vf(eqn_idx%mom%end)%sf(k, n + j, l) = q_prim_vf(eqn_idx%mom%end)%sf(k, n + j, &
                                  & l)*(2._wp*y_cb(n)/y_cc(n - (j - 1)) - 1._wp)
                        if (bc_wall_swirl_p) call s_wall_swirl_pressure(q_prim_vf, k, n - (j - 1), l, j)
                    end if

                    if ((chemistry .or. heat_conduction) .and. present(q_T_sf)) then
                        q_T_sf%sf(k, n + j, l) = q_T_sf%sf(k, n - (j - 1), l)
                    end if

                    if (hypoelasticity) then
                        do i = 1, shear_BC_flip_num
                            q_prim_vf(shear_BC_flip_indices(2, i))%sf(k, n + j, l) = -q_prim_vf(shear_BC_flip_indices(2, &
                                      & i))%sf(k, n - (j - 1), l)
                        end do
                    end if
                end do

                if (qbmm .and. .not. polytropic .and. present(pb_in) .and. present(mv_in)) then
                    do i = 1, nb
                        do q = 1, nnode
                            do j = 1, buff_size
                                pb_in(k, n + j, l, q, i) = pb_in(k, n - (j - 1), l, q, i)
                                mv_in(k, n + j, l, q, i) = mv_in(k, n - (j - 1), l, q, i)
                            end do
                        end do
                    end do
                end if
            end if
        else if (bc_dir == 3) then  !< z-direction
            if (bc_loc == -1) then  !< bc_z%beg
                do j = 1, buff_size
                    do i = 1, eqn_idx%mom%beg + 1
                        q_prim_vf(i)%sf(k, l, -j) = q_prim_vf(i)%sf(k, l, j - 1)
                    end do

                    q_prim_vf(eqn_idx%mom%end)%sf(k, l, -j) = -q_prim_vf(eqn_idx%mom%end)%sf(k, l, j - 1)

                    do i = eqn_idx%E, sys_size
                        q_prim_vf(i)%sf(k, l, -j) = q_prim_vf(i)%sf(k, l, j - 1)
                    end do

                    if ((chemistry .or. heat_conduction) .and. present(q_T_sf)) then
                        q_T_sf%sf(k, l, -j) = q_T_sf%sf(k, l, j - 1)
                    end if

                    if (hypoelasticity) then
                        do i = 1, shear_BC_flip_num
                            q_prim_vf(shear_BC_flip_indices(3, i))%sf(k, l, -j) = -q_prim_vf(shear_BC_flip_indices(3, i))%sf(k, &
                                      & l, j - 1)
                        end do
                    end if
                end do

                if (qbmm .and. .not. polytropic .and. present(pb_in) .and. present(mv_in)) then
                    do i = 1, nb
                        do q = 1, nnode
                            do j = 1, buff_size
                                pb_in(k, l, -j, q, i) = pb_in(k, l, j - 1, q, i)
                                mv_in(k, l, -j, q, i) = mv_in(k, l, j - 1, q, i)
                            end do
                        end do
                    end do
                end if
            else  !< bc_z%end
                do j = 1, buff_size
                    do i = 1, eqn_idx%mom%beg + 1
                        q_prim_vf(i)%sf(k, l, p + j) = q_prim_vf(i)%sf(k, l, p - (j - 1))
                    end do

                    q_prim_vf(eqn_idx%mom%end)%sf(k, l, p + j) = -q_prim_vf(eqn_idx%mom%end)%sf(k, l, p - (j - 1))

                    do i = eqn_idx%E, sys_size
                        q_prim_vf(i)%sf(k, l, p + j) = q_prim_vf(i)%sf(k, l, p - (j - 1))
                    end do

                    if ((chemistry .or. heat_conduction) .and. present(q_T_sf)) then
                        q_T_sf%sf(k, l, p + j) = q_T_sf%sf(k, l, p - (j - 1))
                    end if

                    if (hypoelasticity) then
                        do i = 1, shear_BC_flip_num
                            q_prim_vf(shear_BC_flip_indices(3, i))%sf(k, l, p + j) = -q_prim_vf(shear_BC_flip_indices(3, &
                                      & i))%sf(k, l, p - (j - 1))
                        end do
                    end if
                end do

                if (qbmm .and. .not. polytropic .and. present(pb_in) .and. present(mv_in)) then
                    do i = 1, nb
                        do q = 1, nnode
                            do j = 1, buff_size
                                pb_in(k, l, p + j, q, i) = pb_in(k, l, p - (j - 1), q, i)
                                mv_in(k, l, p + j, q, i) = mv_in(k, l, p - (j - 1), q, i)
                            end do
                        end do
                    end do
                end if
            end if
        end if

    end subroutine s_symmetry

    !> Apply periodic boundary conditions by copying values from the opposite domain boundary.
    subroutine s_periodic(q_prim_vf, bc_dir, bc_loc, k, l, pb_in, mv_in, q_T_sf)

        $:GPU_ROUTINE(parallelism='[seq]')
        type(scalar_field), dimension(sys_size), intent(inout)                                               :: q_prim_vf
        real(stp), optional, dimension(idwbuff(1)%beg:,idwbuff(2)%beg:,idwbuff(3)%beg:,1:,1:), intent(inout) :: pb_in, mv_in
        integer, intent(in)                                                                                  :: bc_dir, bc_loc
        integer, intent(in)                                                                                  :: k, l
        integer                                                                                              :: j, q, i
        type(scalar_field), optional, intent(inout)                                                          :: q_T_sf

        if (bc_dir == 1) then  !< x-direction
            if (bc_loc == -1) then  !< bc_x%beg
                do i = 1, sys_size
                    do j = 1, buff_size
                        q_prim_vf(i)%sf(-j, k, l) = q_prim_vf(i)%sf(m - (j - 1), k, l)
                    end do
                end do

                if ((chemistry .or. heat_conduction) .and. present(q_T_sf)) then
                    do j = 1, buff_size
                        q_T_sf%sf(-j, k, l) = q_T_sf%sf(m - (j - 1), k, l)
                    end do
                end if

                if (qbmm .and. .not. polytropic .and. present(pb_in) .and. present(mv_in)) then
                    do i = 1, nb
                        do q = 1, nnode
                            do j = 1, buff_size
                                pb_in(-j, k, l, q, i) = pb_in(m - (j - 1), k, l, q, i)
                                mv_in(-j, k, l, q, i) = mv_in(m - (j - 1), k, l, q, i)
                            end do
                        end do
                    end do
                end if
            else  !< bc_x%end
                do i = 1, sys_size
                    do j = 1, buff_size
                        q_prim_vf(i)%sf(m + j, k, l) = q_prim_vf(i)%sf(j - 1, k, l)
                    end do
                end do

                if ((chemistry .or. heat_conduction) .and. present(q_T_sf)) then
                    do j = 1, buff_size
                        q_T_sf%sf(m + j, k, l) = q_T_sf%sf(j - 1, k, l)
                    end do
                end if

                if (qbmm .and. .not. polytropic .and. present(pb_in) .and. present(mv_in)) then
                    do i = 1, nb
                        do q = 1, nnode
                            do j = 1, buff_size
                                pb_in(m + j, k, l, q, i) = pb_in(j - 1, k, l, q, i)
                                mv_in(m + j, k, l, q, i) = mv_in(j - 1, k, l, q, i)
                            end do
                        end do
                    end do
                end if
            end if
        else if (bc_dir == 2) then  !< y-direction
            if (bc_loc == -1) then  !< bc_y%beg
                do i = 1, sys_size
                    do j = 1, buff_size
                        q_prim_vf(i)%sf(k, -j, l) = q_prim_vf(i)%sf(k, n - (j - 1), l)
                    end do
                end do

                if ((chemistry .or. heat_conduction) .and. present(q_T_sf)) then
                    do j = 1, buff_size
                        q_T_sf%sf(k, -j, l) = q_T_sf%sf(k, n - (j - 1), l)
                    end do
                end if

                if (qbmm .and. .not. polytropic .and. present(pb_in) .and. present(mv_in)) then
                    do i = 1, nb
                        do q = 1, nnode
                            do j = 1, buff_size
                                pb_in(k, -j, l, q, i) = pb_in(k, n - (j - 1), l, q, i)
                                mv_in(k, -j, l, q, i) = mv_in(k, n - (j - 1), l, q, i)
                            end do
                        end do
                    end do
                end if
            else  !< bc_y%end
                do i = 1, sys_size
                    do j = 1, buff_size
                        q_prim_vf(i)%sf(k, n + j, l) = q_prim_vf(i)%sf(k, j - 1, l)
                    end do
                end do

                if ((chemistry .or. heat_conduction) .and. present(q_T_sf)) then
                    do j = 1, buff_size
                        q_T_sf%sf(k, n + j, l) = q_T_sf%sf(k, j - 1, l)
                    end do
                end if

                if (qbmm .and. .not. polytropic .and. present(pb_in) .and. present(mv_in)) then
                    do i = 1, nb
                        do q = 1, nnode
                            do j = 1, buff_size
                                pb_in(k, n + j, l, q, i) = pb_in(k, (j - 1), l, q, i)
                                mv_in(k, n + j, l, q, i) = mv_in(k, (j - 1), l, q, i)
                            end do
                        end do
                    end do
                end if
            end if
        else if (bc_dir == 3) then  !< z-direction
            if (bc_loc == -1) then  !< bc_z%beg
                do i = 1, sys_size
                    do j = 1, buff_size
                        q_prim_vf(i)%sf(k, l, -j) = q_prim_vf(i)%sf(k, l, p - (j - 1))
                    end do
                end do

                if ((chemistry .or. heat_conduction) .and. present(q_T_sf)) then
                    do j = 1, buff_size
                        q_T_sf%sf(k, l, -j) = q_T_sf%sf(k, l, p - (j - 1))
                    end do
                end if

                if (qbmm .and. .not. polytropic .and. present(pb_in) .and. present(mv_in)) then
                    do i = 1, nb
                        do q = 1, nnode
                            do j = 1, buff_size
                                pb_in(k, l, -j, q, i) = pb_in(k, l, p - (j - 1), q, i)
                                mv_in(k, l, -j, q, i) = mv_in(k, l, p - (j - 1), q, i)
                            end do
                        end do
                    end do
                end if
            else  !< bc_z%end
                do i = 1, sys_size
                    do j = 1, buff_size
                        q_prim_vf(i)%sf(k, l, p + j) = q_prim_vf(i)%sf(k, l, j - 1)
                    end do
                end do

                if ((chemistry .or. heat_conduction) .and. present(q_T_sf)) then
                    do j = 1, buff_size
                        q_T_sf%sf(k, l, p + j) = q_T_sf%sf(k, l, j - 1)
                    end do
                end if

                if (qbmm .and. .not. polytropic .and. present(pb_in) .and. present(mv_in)) then
                    do i = 1, nb
                        do q = 1, nnode
                            do j = 1, buff_size
                                pb_in(k, l, p + j, q, i) = pb_in(k, l, j - 1, q, i)
                                mv_in(k, l, p + j, q, i) = mv_in(k, l, j - 1, q, i)
                            end do
                        end do
                    end do
                end if
            end if
        end if

    end subroutine s_periodic

    !> Apply axis boundary conditions for cylindrical coordinates by reflecting values across the axis with azimuthal phase shift.
    subroutine s_axis(q_prim_vf, pb_in, mv_in, k, l, q_T_sf)

        $:GPU_ROUTINE(parallelism='[seq]')
        type(scalar_field), dimension(sys_size), intent(inout)                                               :: q_prim_vf
        real(stp), dimension(idwbuff(1)%beg:,idwbuff(2)%beg:,idwbuff(3)%beg:,1:,1:), optional, intent(inout) :: pb_in, mv_in
        integer, intent(in)                                                                                  :: k, l
        integer                                                                                              :: j, q, i, l_opp
        type(scalar_field), optional, intent(inout)                                                          :: q_T_sf

        do j = 1, buff_size
            if (z_cc(l) < pi) then
                do i = 1, eqn_idx%mom%beg
                    q_prim_vf(i)%sf(k, -j, l) = q_prim_vf(i)%sf(k, j - 1, l + ((p + 1)/2))
                end do

                q_prim_vf(eqn_idx%mom%beg + 1)%sf(k, -j, l) = -q_prim_vf(eqn_idx%mom%beg + 1)%sf(k, j - 1, l + ((p + 1)/2))

                q_prim_vf(eqn_idx%mom%end)%sf(k, -j, l) = -q_prim_vf(eqn_idx%mom%end)%sf(k, j - 1, l + ((p + 1)/2))

                do i = eqn_idx%E, sys_size
                    q_prim_vf(i)%sf(k, -j, l) = q_prim_vf(i)%sf(k, j - 1, l + ((p + 1)/2))
                end do
            else
                do i = 1, eqn_idx%mom%beg
                    q_prim_vf(i)%sf(k, -j, l) = q_prim_vf(i)%sf(k, j - 1, l - ((p + 1)/2))
                end do

                q_prim_vf(eqn_idx%mom%beg + 1)%sf(k, -j, l) = -q_prim_vf(eqn_idx%mom%beg + 1)%sf(k, j - 1, l - ((p + 1)/2))

                q_prim_vf(eqn_idx%mom%end)%sf(k, -j, l) = -q_prim_vf(eqn_idx%mom%end)%sf(k, j - 1, l - ((p + 1)/2))

                do i = eqn_idx%E, sys_size
                    q_prim_vf(i)%sf(k, -j, l) = q_prim_vf(i)%sf(k, j - 1, l - ((p + 1)/2))
                end do
            end if
        end do

        ! Temperature is a scalar, so it crosses the axis like the scalars above: same half-turn partner, no sign flip.
        if ((chemistry .or. heat_conduction) .and. present(q_T_sf)) then
            l_opp = l + ((p + 1)/2)
            if (z_cc(l) >= pi) l_opp = l - ((p + 1)/2)
            do j = 1, buff_size
                q_T_sf%sf(k, -j, l) = q_T_sf%sf(k, j - 1, l_opp)
            end do
        end if

        if (qbmm .and. .not. polytropic .and. present(pb_in) .and. present(mv_in)) then
            do i = 1, nb
                do q = 1, nnode
                    do j = 1, buff_size
                        if (z_cc(l) < pi) then
                            pb_in(k, -j, l, q, i) = pb_in(k, j - 1, l + ((p + 1)/2), q, i)
                            mv_in(k, -j, l, q, i) = mv_in(k, j - 1, l + ((p + 1)/2), q, i)
                        else
                            pb_in(k, -j, l, q, i) = pb_in(k, j - 1, l - ((p + 1)/2), q, i)
                            mv_in(k, -j, l, q, i) = mv_in(k, j - 1, l - ((p + 1)/2), q, i)
                        end if
                    end do
                end do
            end do
        end if

    end subroutine s_axis

    !> Apply slip wall boundary conditions by extrapolating scalars and reflecting the wall-normal velocity component.
    subroutine s_slip_wall(q_prim_vf, bc_dir, bc_loc, k, l, q_T_sf)

        $:GPU_ROUTINE(function_name='s_slip_wall',parallelism='[seq]', cray_inline=True)
        type(scalar_field), dimension(sys_size), intent(inout) :: q_prim_vf
        integer, intent(in)                                    :: bc_dir, bc_loc
        integer, intent(in)                                    :: k, l
        integer                                                :: j, i
        type(scalar_field), optional, intent(inout)            :: q_T_sf

        if (bc_dir == 1) then  !< x-direction
            if (bc_loc == -1) then  !< bc_x%beg
                do i = 1, sys_size
                    do j = 1, buff_size
                        if (i == eqn_idx%mom%beg) then
                            q_prim_vf(i)%sf(-j, k, l) = -q_prim_vf(i)%sf(j - 1, k, l) + 2._wp*bc_x%vb1
                        else
                            q_prim_vf(i)%sf(-j, k, l) = q_prim_vf(i)%sf(0, k, l)
                        end if
                    end do
                end do

                if ((chemistry .or. heat_conduction) .and. present(q_T_sf)) then
                    if (bc_x%isothermal_in) then
                        do j = 1, buff_size
                            q_T_sf%sf(-j, k, l) = 2._wp*bc_x%Twall_in - q_T_sf%sf(j - 1, k, l)
                        end do
                    else
                        do j = 1, buff_size
                            q_T_sf%sf(-j, k, l) = q_T_sf%sf(0, k, l)
                        end do
                    end if
                end if
            else  !< bc_x%end
                do i = 1, sys_size
                    do j = 1, buff_size
                        if (i == eqn_idx%mom%beg) then
                            q_prim_vf(i)%sf(m + j, k, l) = -q_prim_vf(i)%sf(m - (j - 1), k, l) + 2._wp*bc_x%ve1
                        else
                            q_prim_vf(i)%sf(m + j, k, l) = q_prim_vf(i)%sf(m, k, l)
                        end if
                    end do
                end do

                if ((chemistry .or. heat_conduction) .and. present(q_T_sf)) then
                    if (bc_x%isothermal_out) then
                        do j = 1, buff_size
                            q_T_sf%sf(m + j, k, l) = 2._wp*bc_x%Twall_out - q_T_sf%sf(m - (j - 1), k, l)
                        end do
                    else
                        do j = 1, buff_size
                            q_T_sf%sf(m + j, k, l) = q_T_sf%sf(m, k, l)
                        end do
                    end if
                end if
            end if
        else if (bc_dir == 2) then  !< y-direction
            if (bc_loc == -1) then  !< bc_y%beg
                do i = 1, sys_size
                    do j = 1, buff_size
                        if (i == eqn_idx%mom%beg + 1) then
                            q_prim_vf(i)%sf(k, -j, l) = -q_prim_vf(i)%sf(k, j - 1, l) + 2._wp*bc_y%vb2
                        else
                            q_prim_vf(i)%sf(k, -j, l) = q_prim_vf(i)%sf(k, 0, l)
                        end if
                    end do
                end do

                if ((chemistry .or. heat_conduction) .and. present(q_T_sf)) then
                    if (bc_y%isothermal_in) then
                        do j = 1, buff_size
                            q_T_sf%sf(k, -j, l) = 2._wp*bc_y%Twall_in - q_T_sf%sf(k, j - 1, l)
                        end do
                    else
                        do j = 1, buff_size
                            q_T_sf%sf(k, -j, l) = q_T_sf%sf(k, 0, l)
                        end do
                    end if
                end if
            else  !< bc_y%end
                do i = 1, sys_size
                    do j = 1, buff_size
                        if (i == eqn_idx%mom%beg + 1) then
                            q_prim_vf(i)%sf(k, n + j, l) = -q_prim_vf(i)%sf(k, n - (j - 1), l) + 2._wp*bc_y%ve2
                        else
                            q_prim_vf(i)%sf(k, n + j, l) = q_prim_vf(i)%sf(k, n, l)
                        end if
                    end do
                end do

                ! The curved wall r = R: extrapolate u_theta/r, so that the shear stress r d(u_theta/r)/dr vanishes there
                if (grid_geometry == 3) then
                    do j = 1, buff_size
                        q_prim_vf(eqn_idx%mom%end)%sf(k, n + j, l) = q_prim_vf(eqn_idx%mom%end)%sf(k, n, &
                                  & l)*(2._wp*y_cb(n) - y_cc(n - (j - 1)))/y_cc(n)
                        if (bc_wall_swirl_p) call s_wall_swirl_pressure(q_prim_vf, k, n, l, j)
                    end do
                end if

                if ((chemistry .or. heat_conduction) .and. present(q_T_sf)) then
                    if (bc_y%isothermal_out) then
                        do j = 1, buff_size
                            q_T_sf%sf(k, n + j, l) = 2._wp*bc_y%Twall_out - q_T_sf%sf(k, n - (j - 1), l)
                        end do
                    else
                        do j = 1, buff_size
                            q_T_sf%sf(k, n + j, l) = q_T_sf%sf(k, n, l)
                        end do
                    end if
                end if
            end if
        else if (bc_dir == 3) then  !< z-direction
            if (bc_loc == -1) then  !< bc_z%beg
                do i = 1, sys_size
                    do j = 1, buff_size
                        if (i == eqn_idx%mom%end) then
                            q_prim_vf(i)%sf(k, l, -j) = -q_prim_vf(i)%sf(k, l, j - 1) + 2._wp*bc_z%vb3
                        else
                            q_prim_vf(i)%sf(k, l, -j) = q_prim_vf(i)%sf(k, l, 0)
                        end if
                    end do
                end do

                if ((chemistry .or. heat_conduction) .and. present(q_T_sf)) then
                    if (bc_z%isothermal_in) then
                        do j = 1, buff_size
                            q_T_sf%sf(k, l, -j) = 2._wp*bc_z%Twall_in - q_T_sf%sf(k, l, j - 1)
                        end do
                    else
                        do j = 1, buff_size
                            q_T_sf%sf(k, l, -j) = q_T_sf%sf(k, l, 0)
                        end do
                    end if
                end if
            else  !< bc_z%end
                do i = 1, sys_size
                    do j = 1, buff_size
                        if (i == eqn_idx%mom%end) then
                            q_prim_vf(i)%sf(k, l, p + j) = -q_prim_vf(i)%sf(k, l, p - (j - 1)) + 2._wp*bc_z%ve3
                        else
                            q_prim_vf(i)%sf(k, l, p + j) = q_prim_vf(i)%sf(k, l, p)
                        end if
                    end do
                end do

                if ((chemistry .or. heat_conduction) .and. present(q_T_sf)) then
                    if (bc_z%isothermal_out) then
                        do j = 1, buff_size
                            q_T_sf%sf(k, l, p + j) = 2._wp*bc_z%Twall_out - q_T_sf%sf(k, l, p - (j - 1))
                        end do
                    else
                        do j = 1, buff_size
                            q_T_sf%sf(k, l, p + j) = q_T_sf%sf(k, l, p)
                        end do
                    end if
                end if
            end if
        end if

    end subroutine s_slip_wall

    !> Apply no-slip wall boundary conditions by reflecting and negating all velocity components at the wall.
    subroutine s_no_slip_wall(q_prim_vf, bc_dir, bc_loc, k, l, q_T_sf)

        $:GPU_ROUTINE(function_name='s_no_slip_wall',parallelism='[seq]', cray_inline=True)

        type(scalar_field), dimension(sys_size), intent(inout) :: q_prim_vf
        integer, intent(in)                                    :: bc_dir, bc_loc
        integer, intent(in)                                    :: k, l
        integer                                                :: j, i
        type(scalar_field), optional, intent(inout)            :: q_T_sf

        if (bc_dir == 1) then  !< x-direction
            if (bc_loc == -1) then  !< bc_x%beg
                do i = 1, sys_size
                    do j = 1, buff_size
                        if (i == eqn_idx%mom%beg) then
                            q_prim_vf(i)%sf(-j, k, l) = -q_prim_vf(i)%sf(j - 1, k, l) + 2._wp*bc_x%vb1
                        else if (i == eqn_idx%mom%beg + 1 .and. num_dims > 1) then
                            q_prim_vf(i)%sf(-j, k, l) = -q_prim_vf(i)%sf(j - 1, k, l) + 2._wp*bc_x%vb2
                        else if (i == eqn_idx%mom%beg + 2 .and. num_dims > 2) then
                            q_prim_vf(i)%sf(-j, k, l) = -q_prim_vf(i)%sf(j - 1, k, l) + 2._wp*bc_x%vb3
                        else
                            q_prim_vf(i)%sf(-j, k, l) = q_prim_vf(i)%sf(0, k, l)
                        end if
                    end do
                end do

                if ((chemistry .or. heat_conduction) .and. present(q_T_sf)) then
                    if (bc_x%isothermal_in) then
                        do j = 1, buff_size
                            q_T_sf%sf(-j, k, l) = 2._wp*bc_x%Twall_in - q_T_sf%sf(j - 1, k, l)
                        end do
                    else
                        do j = 1, buff_size
                            q_T_sf%sf(-j, k, l) = q_T_sf%sf(0, k, l)
                        end do
                    end if
                end if
            else  !< bc_x%end
                do i = 1, sys_size
                    do j = 1, buff_size
                        if (i == eqn_idx%mom%beg) then
                            q_prim_vf(i)%sf(m + j, k, l) = -q_prim_vf(i)%sf(m - (j - 1), k, l) + 2._wp*bc_x%ve1
                        else if (i == eqn_idx%mom%beg + 1 .and. num_dims > 1) then
                            q_prim_vf(i)%sf(m + j, k, l) = -q_prim_vf(i)%sf(m - (j - 1), k, l) + 2._wp*bc_x%ve2
                        else if (i == eqn_idx%mom%beg + 2 .and. num_dims > 2) then
                            q_prim_vf(i)%sf(m + j, k, l) = -q_prim_vf(i)%sf(m - (j - 1), k, l) + 2._wp*bc_x%ve3
                        else
                            q_prim_vf(i)%sf(m + j, k, l) = q_prim_vf(i)%sf(m, k, l)
                        end if
                    end do
                end do

                if ((chemistry .or. heat_conduction) .and. present(q_T_sf)) then
                    if (bc_x%isothermal_out) then
                        do j = 1, buff_size
                            q_T_sf%sf(m + j, k, l) = 2._wp*bc_x%Twall_out - q_T_sf%sf(m - (j - 1), k, l)
                        end do
                    else
                        do j = 1, buff_size
                            q_T_sf%sf(m + j, k, l) = q_T_sf%sf(m, k, l)
                        end do
                    end if
                end if
            end if
        else if (bc_dir == 2) then  !< y-direction
            if (bc_loc == -1) then  !< bc_y%beg
                do i = 1, sys_size
                    do j = 1, buff_size
                        if (i == eqn_idx%mom%beg) then
                            q_prim_vf(i)%sf(k, -j, l) = -q_prim_vf(i)%sf(k, j - 1, l) + 2._wp*bc_y%vb1
                        else if (i == eqn_idx%mom%beg + 1 .and. num_dims > 1) then
                            q_prim_vf(i)%sf(k, -j, l) = -q_prim_vf(i)%sf(k, j - 1, l) + 2._wp*bc_y%vb2
                        else if (i == eqn_idx%mom%beg + 2 .and. num_dims > 2) then
                            q_prim_vf(i)%sf(k, -j, l) = -q_prim_vf(i)%sf(k, j - 1, l) + 2._wp*bc_y%vb3
                        else
                            q_prim_vf(i)%sf(k, -j, l) = q_prim_vf(i)%sf(k, 0, l)
                        end if
                    end do
                end do
                if ((chemistry .or. heat_conduction) .and. present(q_T_sf)) then
                    if (bc_y%isothermal_in) then
                        do j = 1, buff_size
                            q_T_sf%sf(k, -j, l) = 2._wp*bc_y%Twall_in - q_T_sf%sf(k, j - 1, l)
                        end do
                    else
                        do j = 1, buff_size
                            q_T_sf%sf(k, -j, l) = q_T_sf%sf(k, 0, l)
                        end do
                    end if
                end if
            else  !< bc_y%end
                do i = 1, sys_size
                    do j = 1, buff_size
                        if (i == eqn_idx%mom%beg) then
                            q_prim_vf(i)%sf(k, n + j, l) = -q_prim_vf(i)%sf(k, n - (j - 1), l) + 2._wp*bc_y%ve1
                        else if (i == eqn_idx%mom%beg + 1 .and. num_dims > 1) then
                            q_prim_vf(i)%sf(k, n + j, l) = -q_prim_vf(i)%sf(k, n - (j - 1), l) + 2._wp*bc_y%ve2
                        else if (i == eqn_idx%mom%beg + 2 .and. num_dims > 2) then
                            q_prim_vf(i)%sf(k, n + j, l) = -q_prim_vf(i)%sf(k, n - (j - 1), l) + 2._wp*bc_y%ve3
                        else
                            q_prim_vf(i)%sf(k, n + j, l) = q_prim_vf(i)%sf(k, n, l)
                        end if
                    end do
                end do
                if (grid_geometry == 3 .and. bc_wall_swirl_p) then
                    do j = 1, buff_size
                        call s_wall_swirl_pressure(q_prim_vf, k, n, l, j)
                    end do
                end if
                if ((chemistry .or. heat_conduction) .and. present(q_T_sf)) then
                    if (bc_y%isothermal_out) then
                        do j = 1, buff_size
                            q_T_sf%sf(k, n + j, l) = 2._wp*bc_y%Twall_out - q_T_sf%sf(k, n - (j - 1), l)
                        end do
                    else
                        do j = 1, buff_size
                            q_T_sf%sf(k, n + j, l) = q_T_sf%sf(k, n, l)
                        end do
                    end if
                end if
            end if
        else if (bc_dir == 3) then  !< z-direction
            if (bc_loc == -1) then  !< bc_z%beg
                do i = 1, sys_size
                    do j = 1, buff_size
                        if (i == eqn_idx%mom%beg) then
                            q_prim_vf(i)%sf(k, l, -j) = -q_prim_vf(i)%sf(k, l, j - 1) + 2._wp*bc_z%vb1
                        else if (i == eqn_idx%mom%beg + 1 .and. num_dims > 1) then
                            q_prim_vf(i)%sf(k, l, -j) = -q_prim_vf(i)%sf(k, l, j - 1) + 2._wp*bc_z%vb2
                        else if (i == eqn_idx%mom%beg + 2 .and. num_dims > 2) then
                            q_prim_vf(i)%sf(k, l, -j) = -q_prim_vf(i)%sf(k, l, j - 1) + 2._wp*bc_z%vb3
                        else
                            q_prim_vf(i)%sf(k, l, -j) = q_prim_vf(i)%sf(k, l, 0)
                        end if
                    end do
                end do
                if ((chemistry .or. heat_conduction) .and. present(q_T_sf)) then
                    if (bc_z%isothermal_in) then
                        do j = 1, buff_size
                            q_T_sf%sf(k, l, -j) = 2._wp*bc_z%Twall_in - q_T_sf%sf(k, l, j - 1)
                        end do
                    else
                        do j = 1, buff_size
                            q_T_sf%sf(k, l, -j) = q_T_sf%sf(k, l, 0)
                        end do
                    end if
                end if
            else  !< bc_z%end
                do i = 1, sys_size
                    do j = 1, buff_size
                        if (i == eqn_idx%mom%beg) then
                            q_prim_vf(i)%sf(k, l, p + j) = -q_prim_vf(i)%sf(k, l, p - (j - 1)) + 2._wp*bc_z%ve1
                        else if (i == eqn_idx%mom%beg + 1 .and. num_dims > 1) then
                            q_prim_vf(i)%sf(k, l, p + j) = -q_prim_vf(i)%sf(k, l, p - (j - 1)) + 2._wp*bc_z%ve2
                        else if (i == eqn_idx%mom%beg + 2 .and. num_dims > 2) then
                            q_prim_vf(i)%sf(k, l, p + j) = -q_prim_vf(i)%sf(k, l, p - (j - 1)) + 2._wp*bc_z%ve3
                        else
                            q_prim_vf(i)%sf(k, l, p + j) = q_prim_vf(i)%sf(k, l, p)
                        end if
                    end do
                end do
                if ((chemistry .or. heat_conduction) .and. present(q_T_sf)) then
                    if (bc_z%isothermal_out) then
                        do j = 1, buff_size
                            q_T_sf%sf(k, l, p + j) = 2._wp*bc_z%Twall_out - q_T_sf%sf(k, l, p - (j - 1))
                        end do
                    else
                        do j = 1, buff_size
                            q_T_sf%sf(k, l, p + j) = q_T_sf%sf(k, l, p)
                        end do
                    end if
                end if
            end if
        end if

    end subroutine s_no_slip_wall

    !> Apply Dirichlet boundary conditions by prescribing ghost cell values from stored boundary buffers.
    subroutine s_dirichlet(q_prim_vf, bc_dir, bc_loc, k, l, q_T_sf)

        $:GPU_ROUTINE(function_name='s_dirichlet',parallelism='[seq]', cray_inline=True)
        type(scalar_field), dimension(sys_size), intent(inout) :: q_prim_vf
        integer, intent(in)                                    :: bc_dir, bc_loc
        integer, intent(in)                                    :: k, l
        integer                                                :: j, i
        type(scalar_field), optional, intent(inout)            :: q_T_sf

        if (.not. dirichlet_from_buffers) then
            call s_ghost_cell_extrapolation(q_prim_vf, bc_dir, bc_loc, k, l, q_T_sf)
            return
        end if
        if (amr_dfr_rl > 0) then
            call s_dirichlet_amr(q_prim_vf, bc_dir, bc_loc, k, l, q_T_sf)
            return
        end if

        if (bc_dir == 1) then  !< x-direction
            if (bc_loc == -1) then  ! bc_x%beg
                do i = 1, sys_size
                    do j = 1, buff_size
                        q_prim_vf(i)%sf(-j, k, l) = bc_buffers(1, 1)%sf(i, k, l)*f_dir_vel(i, 1)
                    end do
                end do
                if ((chemistry .or. heat_conduction) .and. present(q_T_sf)) then
                    do j = 1, buff_size
                        q_T_sf%sf(-j, k, l) = bc_buffers(1, 1)%sf(sys_size + 1, k, l)
                    end do
                end if
            else  !< bc_x%end
                do i = 1, sys_size
                    do j = 1, buff_size
                        q_prim_vf(i)%sf(m + j, k, l) = bc_buffers(1, 2)%sf(i, k, l)*f_dir_vel(i, 1)
                    end do
                end do
                if ((chemistry .or. heat_conduction) .and. present(q_T_sf)) then
                    do j = 1, buff_size
                        q_T_sf%sf(m + j, k, l) = bc_buffers(1, 2)%sf(sys_size + 1, k, l)
                    end do
                end if
            end if
        else if (bc_dir == 2) then  !< y-direction
            #:if not MFC_CASE_OPTIMIZATION or num_dims > 1
                if (bc_loc == -1) then  !< bc_y%beg
                    do i = 1, sys_size
                        do j = 1, buff_size
                            q_prim_vf(i)%sf(k, -j, l) = bc_buffers(2, 1)%sf(k, i, l)*f_dir_vel(i, 2)
                        end do
                    end do
                    if ((chemistry .or. heat_conduction) .and. present(q_T_sf)) then
                        do j = 1, buff_size
                            q_T_sf%sf(k, -j, l) = bc_buffers(2, 1)%sf(k, sys_size + 1, l)
                        end do
                    end if
                else  !< bc_y%end
                    do i = 1, sys_size
                        do j = 1, buff_size
                            q_prim_vf(i)%sf(k, n + j, l) = bc_buffers(2, 2)%sf(k, i, l)*f_dir_vel(i, 2)
                        end do
                    end do
                    if ((chemistry .or. heat_conduction) .and. present(q_T_sf)) then
                        do j = 1, buff_size
                            q_T_sf%sf(k, n + j, l) = bc_buffers(2, 2)%sf(k, sys_size + 1, l)
                        end do
                    end if
                end if
            #:endif
        else if (bc_dir == 3) then  !< z-direction
            #:if not MFC_CASE_OPTIMIZATION or num_dims > 2
                if (bc_loc == -1) then  !< bc_z%beg
                    do i = 1, sys_size
                        do j = 1, buff_size
                            q_prim_vf(i)%sf(k, l, -j) = bc_buffers(3, 1)%sf(k, l, i)*f_dir_vel(i, 3)
                        end do
                    end do
                    if ((chemistry .or. heat_conduction) .and. present(q_T_sf)) then
                        do j = 1, buff_size
                            q_T_sf%sf(k, l, -j) = bc_buffers(3, 1)%sf(k, l, sys_size + 1)
                        end do
                    end if
                else  !< bc_z%end
                    do i = 1, sys_size
                        do j = 1, buff_size
                            q_prim_vf(i)%sf(k, l, p + j) = bc_buffers(3, 2)%sf(k, l, i)*f_dir_vel(i, 3)
                        end do
                    end do
                    if ((chemistry .or. heat_conduction) .and. present(q_T_sf)) then
                        do j = 1, buff_size
                            q_T_sf%sf(k, l, p + j) = bc_buffers(3, 2)%sf(k, l, sys_size + 1)
                        end do
                    end if
                end if
            #:endif
        end if

    end subroutine s_dirichlet

    !> Ramp factor for variable i of a Dirichlet ghost cell on a dir-normal face: bc_vel_ramp(dir) for velocities, else 1
    pure function f_dir_vel(i, dir) result(f)

        $:GPU_ROUTINE(parallelism='[seq]')
        integer, intent(in) :: i, dir
        real(wp)            :: f

        f = merge(bc_vel_ramp(dir), 1._wp, i >= eqn_idx%mom%beg .and. i <= eqn_idx%mom%end)

    end function f_dir_vel

    !> Dirichlet ghosts of an AMR fine frame resting on the face: the boundary data of the level-0 cell under each fine boundary
    !! cell (amr_dpx..z; transverse indices clamped into the face), as s_dirichlet fills them from bc_buffers on the coarse grid.
    subroutine s_dirichlet_amr(q_prim_vf, bc_dir, bc_loc, k, l, q_T_sf)

        $:GPU_ROUTINE(function_name='s_dirichlet_amr',parallelism='[seq]', cray_inline=True)
        type(scalar_field), dimension(sys_size), intent(inout) :: q_prim_vf
        integer, intent(in)                                    :: bc_dir, bc_loc
        integer, intent(in)                                    :: k, l
        type(scalar_field), optional, intent(inout)            :: q_T_sf
        integer                                                :: j, i, ka, kb, sd, g

        sd = merge(1, 2, bc_loc == -1)
        if (bc_dir == 1) then
            ka = min(max(amr_dfr_lo(2) + k, 0)/amr_dfr_rl, ubound(amr_dpx, 2))
            kb = min(max(amr_dfr_lo(3) + l, 0)/amr_dfr_rl, ubound(amr_dpx, 3))
            do j = 1, buff_size
                g = merge(-j, m + j, bc_loc == -1)
                do i = 1, sys_size
                    q_prim_vf(i)%sf(g, k, l) = amr_dpx(i, ka, kb, sd)*f_dir_vel(i, 1)
                end do
                if ((chemistry .or. heat_conduction) .and. present(q_T_sf)) q_T_sf%sf(g, k, l) = amr_dpx(sys_size + 1, ka, kb, sd)
            end do
        else if (bc_dir == 2) then
            ka = min(max(amr_dfr_lo(1) + k, 0)/amr_dfr_rl, ubound(amr_dpy, 2))
            kb = min(max(amr_dfr_lo(3) + l, 0)/amr_dfr_rl, ubound(amr_dpy, 3))
            do j = 1, buff_size
                g = merge(-j, n + j, bc_loc == -1)
                do i = 1, sys_size
                    q_prim_vf(i)%sf(k, g, l) = amr_dpy(i, ka, kb, sd)*f_dir_vel(i, 2)
                end do
                if ((chemistry .or. heat_conduction) .and. present(q_T_sf)) q_T_sf%sf(k, g, l) = amr_dpy(sys_size + 1, ka, kb, sd)
            end do
        else
            ka = min(max(amr_dfr_lo(1) + k, 0)/amr_dfr_rl, ubound(amr_dpz, 2))
            kb = min(max(amr_dfr_lo(2) + l, 0)/amr_dfr_rl, ubound(amr_dpz, 3))
            do j = 1, buff_size
                g = merge(-j, p + j, bc_loc == -1)
                do i = 1, sys_size
                    q_prim_vf(i)%sf(k, l, g) = amr_dpz(i, ka, kb, sd)*f_dir_vel(i, 3)
                end do
                if ((chemistry .or. heat_conduction) .and. present(q_T_sf)) q_T_sf%sf(k, l, g) = amr_dpz(sys_size + 1, ka, kb, sd)
            end do
        end if

    end subroutine s_dirichlet_amr

    !> Extrapolate QBMM bubble pressure and mass-vapor variables into ghost cells by copying boundary values.
    subroutine s_qbmm_extrapolation(bc_dir, bc_loc, k, l, pb_in, mv_in)

        $:GPU_ROUTINE(parallelism='[seq]')
        real(stp), optional, dimension(idwbuff(1)%beg:,idwbuff(2)%beg:,idwbuff(3)%beg:,1:,1:), intent(inout) :: pb_in, mv_in
        integer, intent(in)                                                                                  :: bc_dir, bc_loc
        integer, intent(in)                                                                                  :: k, l
        integer                                                                                              :: j, q, i

        if (bc_dir == 1) then  !< x-direction
            if (bc_loc == -1) then  ! bc_x%beg
                do i = 1, nb
                    do q = 1, nnode
                        do j = 1, buff_size
                            pb_in(-j, k, l, q, i) = pb_in(0, k, l, q, i)
                            mv_in(-j, k, l, q, i) = mv_in(0, k, l, q, i)
                        end do
                    end do
                end do
            else  !< bc_x%end
                do i = 1, nb
                    do q = 1, nnode
                        do j = 1, buff_size
                            pb_in(m + j, k, l, q, i) = pb_in(m, k, l, q, i)
                            mv_in(m + j, k, l, q, i) = mv_in(m, k, l, q, i)
                        end do
                    end do
                end do
            end if
        else if (bc_dir == 2) then  !< y-direction
            if (bc_loc == -1) then  !< bc_y%beg
                do i = 1, nb
                    do q = 1, nnode
                        do j = 1, buff_size
                            pb_in(k, -j, l, q, i) = pb_in(k, 0, l, q, i)
                            mv_in(k, -j, l, q, i) = mv_in(k, 0, l, q, i)
                        end do
                    end do
                end do
            else  !< bc_y%end
                do i = 1, nb
                    do q = 1, nnode
                        do j = 1, buff_size
                            pb_in(k, n + j, l, q, i) = pb_in(k, n, l, q, i)
                            mv_in(k, n + j, l, q, i) = mv_in(k, n, l, q, i)
                        end do
                    end do
                end do
            end if
        else if (bc_dir == 3) then  !< z-direction
            if (bc_loc == -1) then  !< bc_z%beg
                do i = 1, nb
                    do q = 1, nnode
                        do j = 1, buff_size
                            pb_in(k, l, -j, q, i) = pb_in(k, l, 0, q, i)
                            mv_in(k, l, -j, q, i) = mv_in(k, l, 0, q, i)
                        end do
                    end do
                end do
            else  !< bc_z%end
                do i = 1, nb
                    do q = 1, nnode
                        do j = 1, buff_size
                            pb_in(k, l, p + j, q, i) = pb_in(k, l, p, q, i)
                            mv_in(k, l, p + j, q, i) = mv_in(k, l, p, q, i)
                        end do
                    end do
                end do
            end if
        end if

    end subroutine s_qbmm_extrapolation

    !> Apply periodic boundary conditions to the color function and its divergence fields.
    subroutine s_color_function_periodic(c_divs, bc_dir, bc_loc, k, l)

        $:GPU_ROUTINE(function_name='s_color_function_periodic', parallelism='[seq]', cray_inline=True)
        type(scalar_field), dimension(num_dims + 1), intent(inout) :: c_divs
        integer, intent(in)                                        :: bc_dir, bc_loc
        integer, intent(in)                                        :: k, l
        integer                                                    :: j, i

        if (bc_dir == 1) then  !< x-direction
            if (bc_loc == -1) then  ! bc_x%beg
                do i = 1, num_dims + 1
                    do j = 1, buff_size
                        c_divs(i)%sf(-j, k, l) = c_divs(i)%sf(m - (j - 1), k, l)
                    end do
                end do
            else  !< bc_x%end
                do i = 1, num_dims + 1
                    do j = 1, buff_size
                        c_divs(i)%sf(m + j, k, l) = c_divs(i)%sf(j - 1, k, l)
                    end do
                end do
            end if
        else if (bc_dir == 2) then  !< y-direction
            if (bc_loc == -1) then  !< bc_y%beg
                do i = 1, num_dims + 1
                    do j = 1, buff_size
                        c_divs(i)%sf(k, -j, l) = c_divs(i)%sf(k, n - (j - 1), l)
                    end do
                end do
            else  !< bc_y%end
                do i = 1, num_dims + 1
                    do j = 1, buff_size
                        c_divs(i)%sf(k, n + j, l) = c_divs(i)%sf(k, j - 1, l)
                    end do
                end do
            end if
        else if (bc_dir == 3) then  !< z-direction
            if (bc_loc == -1) then  !< bc_z%beg
                do i = 1, num_dims + 1
                    do j = 1, buff_size
                        c_divs(i)%sf(k, l, -j) = c_divs(i)%sf(k, l, p - (j - 1))
                    end do
                end do
            else  !< bc_z%end
                do i = 1, num_dims + 1
                    do j = 1, buff_size
                        c_divs(i)%sf(k, l, p + j) = c_divs(i)%sf(k, l, j - 1)
                    end do
                end do
            end if
        end if

    end subroutine s_color_function_periodic

    !> Mirror a field into the ghost cells, times sgn: about the domain face (off = 1, a symmetry plane or ghost-cell wall) or about
    !! the boundary cell's center (off = 0, where a characteristic wall sits)
    subroutine s_mirror_into_ghost_cells(sf, bc_dir, bc_loc, k, l, sgn, off)

        $:GPU_ROUTINE(function_name='s_mirror_into_ghost_cells', parallelism='[seq]', cray_inline=True)
        type(scalar_field), intent(inout) :: sf
        integer, intent(in)               :: bc_dir, bc_loc, k, l, off
        real(wp), intent(in)              :: sgn
        integer                           :: j

        do j = 1, buff_size
            if (bc_dir == 1) then
                if (bc_loc == -1) then
                    sf%sf(-j, k, l) = sgn*sf%sf(j - off, k, l)
                else
                    sf%sf(m + j, k, l) = sgn*sf%sf(m - j + off, k, l)
                end if
            else if (bc_dir == 2) then
                if (bc_loc == -1) then
                    sf%sf(k, -j, l) = sgn*sf%sf(k, j - off, l)
                else
                    sf%sf(k, n + j, l) = sgn*sf%sf(k, n - j + off, l)
                end if
            else
                if (bc_loc == -1) then
                    sf%sf(k, l, -j) = sgn*sf%sf(k, l, j - off)
                else
                    sf%sf(k, l, p + j) = sgn*sf%sf(k, l, p - j + off)
                end if
            end if
        end do

    end subroutine s_mirror_into_ghost_cells

    !> Reflect the color function's gradient and its magnitude into the ghost cells (a 90 degree contact angle): the wall-normal
    !! component changes sign. off as in s_mirror_into_ghost_cells.
    subroutine s_color_function_reflective(c_divs, bc_dir, bc_loc, k, l, off)

        $:GPU_ROUTINE(function_name='s_color_function_reflective', parallelism='[seq]', cray_inline=True)
        type(scalar_field), dimension(num_dims + 1), intent(inout) :: c_divs
        integer, intent(in)                                        :: bc_dir, bc_loc, k, l, off
        integer                                                    :: i

        do i = 1, num_dims + 1
            if (i == bc_dir) then
                call s_mirror_into_ghost_cells(c_divs(i), bc_dir, bc_loc, k, l, sgn=-1._wp, off=off)
            else
                call s_mirror_into_ghost_cells(c_divs(i), bc_dir, bc_loc, k, l, sgn=1._wp, off=off)
            end if
        end do

    end subroutine s_color_function_reflective

    !> 3D cylindrical axis: the color gradient's ghost rows from the half-turn partner across the axis, as s_axis. e_r and e_theta
    !! reverse there, so the r (2) and theta (3) components change sign; the axial component and the magnitude do not.
    subroutine s_color_function_axis(c_divs, k, l)

        $:GPU_ROUTINE(function_name='s_color_function_axis', parallelism='[seq]', cray_inline=True)
        type(scalar_field), dimension(num_dims + 1), intent(inout) :: c_divs
        integer, intent(in)                                        :: k, l
        integer                                                    :: i, j, l_opp
        real(wp)                                                   :: sgn

        l_opp = l + ((p + 1)/2)
        if (z_cc(l) >= pi) l_opp = l - ((p + 1)/2)
        do i = 1, num_dims + 1
            sgn = 1._wp
            if (i == 2 .or. i == 3) sgn = -1._wp
            do j = 1, buff_size
                c_divs(i)%sf(k, -j, l) = sgn*c_divs(i)%sf(k, j - 1, l_opp)
            end do
        end do

    end subroutine s_color_function_axis

    !> Extrapolate the color function and its divergence into ghost cells by copying boundary values.
    subroutine s_color_function_ghost_cell_extrapolation(c_divs, bc_dir, bc_loc, k, l)

        $:GPU_ROUTINE(function_name='s_color_function_ghost_cell_extrapolation', parallelism='[seq]', cray_inline=True)
        type(scalar_field), dimension(num_dims + 1), intent(inout) :: c_divs
        integer, intent(in)                                        :: bc_dir, bc_loc
        integer, intent(in)                                        :: k, l
        integer                                                    :: j, i

        if (bc_dir == 1) then  !< x-direction
            if (bc_loc == -1) then  ! bc_x%beg
                do i = 1, num_dims + 1
                    do j = 1, buff_size
                        c_divs(i)%sf(-j, k, l) = c_divs(i)%sf(0, k, l)
                    end do
                end do
            else  !< bc_x%end
                do i = 1, num_dims + 1
                    do j = 1, buff_size
                        c_divs(i)%sf(m + j, k, l) = c_divs(i)%sf(m, k, l)
                    end do
                end do
            end if
        else if (bc_dir == 2) then  !< y-direction
            if (bc_loc == -1) then  !< bc_y%beg
                do i = 1, num_dims + 1
                    do j = 1, buff_size
                        c_divs(i)%sf(k, -j, l) = c_divs(i)%sf(k, 0, l)
                    end do
                end do
            else  !< bc_y%end
                do i = 1, num_dims + 1
                    do j = 1, buff_size
                        c_divs(i)%sf(k, n + j, l) = c_divs(i)%sf(k, n, l)
                    end do
                end do
            end if
        else if (bc_dir == 3) then  !< z-direction
            if (bc_loc == -1) then  !< bc_z%beg
                do i = 1, num_dims + 1
                    do j = 1, buff_size
                        c_divs(i)%sf(k, l, -j) = c_divs(i)%sf(k, l, 0)
                    end do
                end do
            else  !< bc_z%end
                do i = 1, num_dims + 1
                    do j = 1, buff_size
                        c_divs(i)%sf(k, l, p + j) = c_divs(i)%sf(k, l, p)
                    end do
                end do
            end if
        end if

    end subroutine s_color_function_ghost_cell_extrapolation

    !> Apply periodic boundary conditions to a scalar field by copying values from the opposite domain boundary.
    subroutine s_scalar_periodic(scalar_sf, bc_dir, bc_loc, k, l)

        $:GPU_ROUTINE(function_name='s_scalar_periodic', parallelism='[seq]', cray_inline=True)
        type(scalar_field), dimension(1:), intent(inout) :: scalar_sf
        integer, intent(in)                              :: bc_dir, bc_loc
        integer, intent(in)                              :: k, l
        integer                                          :: j

        if (bc_dir == 1) then
            if (bc_loc == -1) then
                do j = 1, buff_size
                    scalar_sf(1)%sf(-j, k, l) = scalar_sf(1)%sf(m - j + 1, k, l)
                end do
            else
                do j = 1, buff_size
                    scalar_sf(1)%sf(m + j, k, l) = scalar_sf(1)%sf(j - 1, k, l)
                end do
            end if
        else if (bc_dir == 2) then
            if (bc_loc == -1) then
                do j = 1, buff_size
                    scalar_sf(1)%sf(k, -j, l) = scalar_sf(1)%sf(k, n - j + 1, l)
                end do
            else
                do j = 1, buff_size
                    scalar_sf(1)%sf(k, n + j, l) = scalar_sf(1)%sf(k, j - 1, l)
                end do
            end if
        else
            if (bc_loc == -1) then
                do j = 1, buff_size
                    scalar_sf(1)%sf(k, l, -j) = scalar_sf(1)%sf(k, l, p - j + 1)
                end do
            else
                do j = 1, buff_size
                    scalar_sf(1)%sf(k, l, p + j) = scalar_sf(1)%sf(k, l, j - 1)
                end do
            end if
        end if

    end subroutine s_scalar_periodic

    !> Apply reflective boundary conditions to a scalar field by mirroring values across the boundary.
    subroutine s_scalar_reflective(scalar_sf, bc_dir, bc_loc, k, l)

        $:GPU_ROUTINE(function_name='s_scalar_reflective', parallelism='[seq]', cray_inline=True)
        type(scalar_field), dimension(1:), intent(inout) :: scalar_sf
        integer, intent(in)                              :: bc_dir, bc_loc
        integer, intent(in)                              :: k, l
        integer                                          :: j

        if (bc_dir == 1) then
            if (bc_loc == -1) then
                do j = 1, buff_size
                    scalar_sf(1)%sf(-j, k, l) = scalar_sf(1)%sf(j - 1, k, l)
                end do
            else
                do j = 1, buff_size
                    scalar_sf(1)%sf(m + j, k, l) = scalar_sf(1)%sf(m - (j - 1), k, l)
                end do
            end if
        else if (bc_dir == 2) then
            if (bc_loc == -1) then
                do j = 1, buff_size
                    scalar_sf(1)%sf(k, -j, l) = scalar_sf(1)%sf(k, j - 1, l)
                end do
            else
                do j = 1, buff_size
                    scalar_sf(1)%sf(k, n + j, l) = scalar_sf(1)%sf(k, n - (j - 1), l)
                end do
            end if
        else
            if (bc_loc == -1) then
                do j = 1, buff_size
                    scalar_sf(1)%sf(k, l, -j) = scalar_sf(1)%sf(k, l, j - 1)
                end do
            else
                do j = 1, buff_size
                    scalar_sf(1)%sf(k, l, p + j) = scalar_sf(1)%sf(k, l, p - (j - 1))
                end do
            end if
        end if

    end subroutine s_scalar_reflective

    !> Extrapolate a scalar field into ghost cells by copying boundary values.
    subroutine s_scalar_ghost_cell_extrapolation(scalar_sf, bc_dir, bc_loc, k, l)

        $:GPU_ROUTINE(function_name='s_scalar_ghost_cell_extrapolation', parallelism='[seq]', cray_inline=True)
        type(scalar_field), dimension(1:), intent(inout) :: scalar_sf
        integer, intent(in)                              :: bc_dir, bc_loc
        integer, intent(in)                              :: k, l
        integer                                          :: j

        if (bc_dir == 1) then
            if (bc_loc == -1) then
                do j = 1, buff_size
                    scalar_sf(1)%sf(-j, k, l) = scalar_sf(1)%sf(0, k, l)
                end do
            else
                do j = 1, buff_size
                    scalar_sf(1)%sf(m + j, k, l) = scalar_sf(1)%sf(m, k, l)
                end do
            end if
        else if (bc_dir == 2) then
            if (bc_loc == -1) then
                do j = 1, buff_size
                    scalar_sf(1)%sf(k, -j, l) = scalar_sf(1)%sf(k, 0, l)
                end do
            else
                do j = 1, buff_size
                    scalar_sf(1)%sf(k, n + j, l) = scalar_sf(1)%sf(k, n, l)
                end do
            end if
        else
            if (bc_loc == -1) then
                do j = 1, buff_size
                    scalar_sf(1)%sf(k, l, -j) = scalar_sf(1)%sf(k, l, 0)
                end do
            else
                do j = 1, buff_size
                    scalar_sf(1)%sf(k, l, p + j) = scalar_sf(1)%sf(k, l, p)
                end do
            end if
        end if

    end subroutine s_scalar_ghost_cell_extrapolation

    subroutine s_beta_periodic(q_beta, kahan_comp, bc_dir, bc_loc, k, l, nvar)

        $:GPU_ROUTINE(function_name='s_beta_periodic', parallelism='[seq]', cray_inline=True)
        type(scalar_field), dimension(*), intent(inout) :: q_beta
        type(scalar_field), dimension(*), intent(inout) :: kahan_comp
        integer, intent(in)                             :: bc_dir, bc_loc
        integer, intent(in)                             :: k, l
        integer, intent(in)                             :: nvar
        integer                                         :: j, i
        real(wp)                                        :: y_kahan, t_kahan

        if (bc_dir == 1) then  !< x-direction
            if (bc_loc == -1) then  ! bc%x%beg
                do i = 1, nvar
                    do j = -mapCells - 1, mapCells
                        ! Kahan-compensated addition of ghost to interior
                        y_kahan = real(q_beta(beta_vars(i))%sf(m + j + 1, k, l), &
                                       & kind=wp) + kahan_comp(beta_vars(i))%sf(m + j + 1, k, l) - kahan_comp(beta_vars(i))%sf(j, &
                                       & k, l)
                        t_kahan = real(q_beta(beta_vars(i))%sf(j, k, l), kind=wp) + y_kahan
                        kahan_comp(beta_vars(i))%sf(j, k, l) = (t_kahan - q_beta(beta_vars(i))%sf(j, k, l)) - y_kahan
                        q_beta(beta_vars(i))%sf(j, k, l) = t_kahan
                    end do
                end do
            else
                do i = 1, nvar
                    do j = -mapcells, mapcells + 1
                        q_beta(beta_vars(i))%sf(m + j, k, l) = q_beta(beta_vars(i))%sf(j - 1, k, l)
                        kahan_comp(beta_vars(i))%sf(m + j, k, l) = kahan_comp(beta_vars(i))%sf(j - 1, k, l)
                    end do
                end do
            end if
        else if (bc_dir == 2) then  !< y-direction
            if (bc_loc == -1) then  !< bc%y%beg
                do i = 1, nvar
                    do j = -mapcells - 1, mapcells
                        y_kahan = real(q_beta(beta_vars(i))%sf(k, n + j + 1, l), kind=wp) + kahan_comp(beta_vars(i))%sf(k, &
                                       & n + j + 1, l) - kahan_comp(beta_vars(i))%sf(k, j, l)
                        t_kahan = real(q_beta(beta_vars(i))%sf(k, j, l), kind=wp) + y_kahan
                        kahan_comp(beta_vars(i))%sf(k, j, l) = (t_kahan - q_beta(beta_vars(i))%sf(k, j, l)) - y_kahan
                        q_beta(beta_vars(i))%sf(k, j, l) = t_kahan
                    end do
                end do
            else
                do i = 1, nvar
                    do j = -mapcells, mapcells + 1
                        q_beta(beta_vars(i))%sf(k, n + j, l) = q_beta(beta_vars(i))%sf(k, j - 1, l)
                        kahan_comp(beta_vars(i))%sf(k, n + j, l) = kahan_comp(beta_vars(i))%sf(k, j - 1, l)
                    end do
                end do
            end if
        else if (bc_dir == 3) then  !< z-direction
            if (bc_loc == -1) then  !< bc%z%beg
                do i = 1, nvar
                    do j = -mapcells - 1, mapcells
                        y_kahan = real(q_beta(beta_vars(i))%sf(k, l, p + j + 1), kind=wp) + kahan_comp(beta_vars(i))%sf(k, l, &
                                       & p + j + 1) - kahan_comp(beta_vars(i))%sf(k, l, j)
                        t_kahan = real(q_beta(beta_vars(i))%sf(k, l, j), kind=wp) + y_kahan
                        kahan_comp(beta_vars(i))%sf(k, l, j) = (t_kahan - q_beta(beta_vars(i))%sf(k, l, j)) - y_kahan
                        q_beta(beta_vars(i))%sf(k, l, j) = t_kahan
                    end do
                end do
            else
                do i = 1, nvar
                    do j = -mapcells, mapcells + 1
                        q_beta(beta_vars(i))%sf(k, l, p + j) = q_beta(beta_vars(i))%sf(k, l, j - 1)
                        kahan_comp(beta_vars(i))%sf(k, l, p + j) = kahan_comp(beta_vars(i))%sf(k, l, j - 1)
                    end do
                end do
            end if
        end if

    end subroutine s_beta_periodic

    subroutine s_beta_extrapolation(q_beta, bc_dir, bc_loc, k, l, nvar)

        $:GPU_ROUTINE(function_name='s_beta_extrapolation', parallelism='[seq]', cray_inline=True)
        type(scalar_field), dimension(*), intent(inout) :: q_beta
        integer, intent(in)                             :: bc_dir, bc_loc
        integer, intent(in)                             :: k, l
        integer, intent(in)                             :: nvar
        integer                                         :: j, i

        if (bc_dir == 1) then  !< x-direction
            if (bc_loc == -1) then  ! bc%x%beg
                do i = 1, nvar
                    do j = 1, buff_size
                        q_beta(beta_vars(i))%sf(-j, k, l) = 0._wp
                    end do
                end do
            else
                do i = 1, nvar
                    do j = 1, buff_size
                        q_beta(beta_vars(i))%sf(m + j, k, l) = 0._wp
                    end do
                end do
            end if
        else if (bc_dir == 2) then  !< y-direction
            if (bc_loc == -1) then  !< bc%y%beg
                do i = 1, nvar
                    do j = 1, buff_size
                        q_beta(beta_vars(i))%sf(k, -j, l) = 0._wp
                    end do
                end do
            else
                do i = 1, nvar
                    do j = 1, buff_size
                        q_beta(beta_vars(i))%sf(k, n + j, l) = 0._wp
                    end do
                end do
            end if
        else if (bc_dir == 3) then  !< z-direction
            if (bc_loc == -1) then  !< bc%z%beg
                do i = 1, nvar
                    do j = 1, buff_size
                        q_beta(beta_vars(i))%sf(k, l, -j) = 0._wp
                    end do
                end do
            else  !< bc%z%end
                do i = 1, nvar
                    do j = 1, buff_size
                        q_beta(beta_vars(i))%sf(k, l, p + j) = 0._wp
                    end do
                end do
            end if
        end if

    end subroutine s_beta_extrapolation

    subroutine s_beta_reflective(q_beta, kahan_comp, bc_dir, bc_loc, k, l, nvar)

        $:GPU_ROUTINE(function_name='s_beta_reflective', parallelism='[seq]', cray_inline=True)
        type(scalar_field), dimension(*), intent(inout) :: q_beta
        type(scalar_field), dimension(*), intent(inout) :: kahan_comp
        integer, intent(in)                             :: bc_dir, bc_loc
        integer, intent(in)                             :: k, l
        integer, intent(in)                             :: nvar
        integer                                         :: j, i
        real(wp)                                        :: y_kahan, t_kahan

        ! Reflective BC for void fraction: 1) Fold ghost-cell contributions back onto their mirror interior cells (Kahan) 2) Set
        ! ghost cells = mirror of (now-folded) interior values

        if (bc_dir == 1) then  !< x-direction
            if (bc_loc == -1) then  ! bc%x%beg
                do i = 1, nvar
                    do j = 1, mapCells + 1
                        y_kahan = real(q_beta(beta_vars(i))%sf(-j, k, l), kind=wp) + kahan_comp(beta_vars(i))%sf(-j, k, &
                                       & l) - kahan_comp(beta_vars(i))%sf(j - 1, k, l)
                        t_kahan = real(q_beta(beta_vars(i))%sf(j - 1, k, l), kind=wp) + y_kahan
                        kahan_comp(beta_vars(i))%sf(j - 1, k, l) = (t_kahan - q_beta(beta_vars(i))%sf(j - 1, k, l)) - y_kahan
                        q_beta(beta_vars(i))%sf(j - 1, k, l) = t_kahan
                    end do
                    do j = 1, mapCells + 1
                        q_beta(beta_vars(i))%sf(-j, k, l) = q_beta(beta_vars(i))%sf(j - 1, k, l)
                        kahan_comp(beta_vars(i))%sf(-j, k, l) = kahan_comp(beta_vars(i))%sf(j - 1, k, l)
                    end do
                end do
            else  !< bc%x%end
                do i = 1, nvar
                    do j = 1, mapCells + 1
                        y_kahan = real(q_beta(beta_vars(i))%sf(m + j, k, l), kind=wp) + kahan_comp(beta_vars(i))%sf(m + j, k, &
                                       & l) - kahan_comp(beta_vars(i))%sf(m - (j - 1), k, l)
                        t_kahan = real(q_beta(beta_vars(i))%sf(m - (j - 1), k, l), kind=wp) + y_kahan
                        kahan_comp(beta_vars(i))%sf(m - (j - 1), k, l) = (t_kahan - q_beta(beta_vars(i))%sf(m - (j - 1), k, &
                                   & l)) - y_kahan
                        q_beta(beta_vars(i))%sf(m - (j - 1), k, l) = t_kahan
                    end do
                    do j = 1, mapCells + 1
                        q_beta(beta_vars(i))%sf(m + j, k, l) = q_beta(beta_vars(i))%sf(m - (j - 1), k, l)
                        kahan_comp(beta_vars(i))%sf(m + j, k, l) = kahan_comp(beta_vars(i))%sf(m - (j - 1), k, l)
                    end do
                end do
            end if
        else if (bc_dir == 2) then  !< y-direction
            if (bc_loc == -1) then  !< bc%y%beg
                do i = 1, nvar
                    do j = 1, mapCells + 1
                        y_kahan = real(q_beta(beta_vars(i))%sf(k, -j, l), kind=wp) + kahan_comp(beta_vars(i))%sf(k, -j, &
                                       & l) - kahan_comp(beta_vars(i))%sf(k, j - 1, l)
                        t_kahan = real(q_beta(beta_vars(i))%sf(k, j - 1, l), kind=wp) + y_kahan
                        kahan_comp(beta_vars(i))%sf(k, j - 1, l) = (t_kahan - q_beta(beta_vars(i))%sf(k, j - 1, l)) - y_kahan
                        q_beta(beta_vars(i))%sf(k, j - 1, l) = t_kahan
                    end do
                    do j = 1, mapCells + 1
                        q_beta(beta_vars(i))%sf(k, -j, l) = q_beta(beta_vars(i))%sf(k, j - 1, l)
                        kahan_comp(beta_vars(i))%sf(k, -j, l) = kahan_comp(beta_vars(i))%sf(k, j - 1, l)
                    end do
                end do
            else  !< bc%y%end
                do i = 1, nvar
                    do j = 1, mapCells + 1
                        y_kahan = real(q_beta(beta_vars(i))%sf(k, n + j, l), kind=wp) + kahan_comp(beta_vars(i))%sf(k, n + j, &
                                       & l) - kahan_comp(beta_vars(i))%sf(k, n - (j - 1), l)
                        t_kahan = real(q_beta(beta_vars(i))%sf(k, n - (j - 1), l), kind=wp) + y_kahan
                        kahan_comp(beta_vars(i))%sf(k, n - (j - 1), l) = (t_kahan - q_beta(beta_vars(i))%sf(k, n - (j - 1), &
                                   & l)) - y_kahan
                        q_beta(beta_vars(i))%sf(k, n - (j - 1), l) = t_kahan
                    end do
                    do j = 1, mapCells + 1
                        q_beta(beta_vars(i))%sf(k, n + j, l) = q_beta(beta_vars(i))%sf(k, n - (j - 1), l)
                        kahan_comp(beta_vars(i))%sf(k, n + j, l) = kahan_comp(beta_vars(i))%sf(k, n - (j - 1), l)
                    end do
                end do
            end if
        else if (bc_dir == 3) then  !< z-direction
            if (bc_loc == -1) then  !< bc%z%beg
                do i = 1, nvar
                    do j = 1, mapCells + 1
                        y_kahan = real(q_beta(beta_vars(i))%sf(k, l, -j), kind=wp) + kahan_comp(beta_vars(i))%sf(k, l, &
                                       & -j) - kahan_comp(beta_vars(i))%sf(k, l, j - 1)
                        t_kahan = real(q_beta(beta_vars(i))%sf(k, l, j - 1), kind=wp) + y_kahan
                        kahan_comp(beta_vars(i))%sf(k, l, j - 1) = (t_kahan - q_beta(beta_vars(i))%sf(k, l, j - 1)) - y_kahan
                        q_beta(beta_vars(i))%sf(k, l, j - 1) = t_kahan
                    end do
                    do j = 1, mapCells + 1
                        q_beta(beta_vars(i))%sf(k, l, -j) = q_beta(beta_vars(i))%sf(k, l, j - 1)
                        kahan_comp(beta_vars(i))%sf(k, l, -j) = kahan_comp(beta_vars(i))%sf(k, l, j - 1)
                    end do
                end do
            else  !< bc%z%end
                do i = 1, nvar
                    do j = 1, mapCells + 1
                        y_kahan = real(q_beta(beta_vars(i))%sf(k, l, p + j), kind=wp) + kahan_comp(beta_vars(i))%sf(k, l, &
                                       & p + j) - kahan_comp(beta_vars(i))%sf(k, l, p - (j - 1))
                        t_kahan = real(q_beta(beta_vars(i))%sf(k, l, p - (j - 1)), kind=wp) + y_kahan
                        kahan_comp(beta_vars(i))%sf(k, l, p - (j - 1)) = (t_kahan - q_beta(beta_vars(i))%sf(k, l, &
                                   & p - (j - 1))) - y_kahan
                        q_beta(beta_vars(i))%sf(k, l, p - (j - 1)) = t_kahan
                    end do
                    do j = 1, mapCells + 1
                        q_beta(beta_vars(i))%sf(k, l, p + j) = q_beta(beta_vars(i))%sf(k, l, p - (j - 1))
                        kahan_comp(beta_vars(i))%sf(k, l, p + j) = kahan_comp(beta_vars(i))%sf(k, l, p - (j - 1))
                    end do
                end do
            end if
        end if

    end subroutine s_beta_reflective

end module m_boundary_primitives
