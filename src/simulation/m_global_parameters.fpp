!>
!! @file
!! @brief Contains module m_global_parameters

#:include 'case.fpp'
#:include 'macros.fpp'

!> @brief Global parameters for the computational domain, fluid properties, and simulation algorithm configuration
module m_global_parameters

#ifdef MFC_MPI
    use mpi
#endif

    use m_derived_types
    use m_helper_basic
    ! Shared state: generated_decls, generated_case_opt_decls, sys_size, eqn_idx, chemistry, shear_*
    use m_global_parameters_common

    implicit none

    real(wp) :: wall_time = 0
    real(wp) :: wall_time_avg = 0

    ! Logistics
    integer :: num_procs  !< Number of processors
    ! Computational Domain Parameters
    integer :: proc_rank  !< Rank of the local processor
    $:GPU_DECLARE(create='[num_procs, proc_rank]')

    !> @name Max and min number of cells in a direction of each combination of x-,y-, and z-
    type(cell_num_bounds) :: cells_bounds

    !> @name Global number of cells in each direction
    !> @{
    integer :: m_glb, n_glb, p_glb
    !> @}

    !> @name Cylindrical coordinates (either axisymmetric or full 3D)
    !> @{
    integer :: grid_geometry
    !> @}
    $:GPU_DECLARE(create='[grid_geometry]')

    !> @name Cell-boundary (CB) locations in the x-, y- and z-directions, respectively
    !> @{
    real(wp), target, allocatable, dimension(:) :: x_cb, y_cb, z_cb
    type(bounds_info), dimension(3)             :: glb_bounds
    !> @}

    !> @name Cell-center (CC) locations in the x-, y- and z-directions, respectively
    !> @{
    real(wp), target, allocatable, dimension(:) :: x_cc, y_cc, z_cc
    !> @}
    !> @name Cell-width distributions in the x-, y- and z-directions, respectively
    !> @{
    real(wp), target, allocatable, dimension(:) :: dx, dy, dz
    !> @}

    $:GPU_DECLARE(create='[x_cb, y_cb, z_cb, x_cc, y_cc, z_cc, dx, dy, dz]')

    ! dt, m, n, p, cfl_target: GPU-declared via generated_decls.fpp (registered params)
    $:GPU_DECLARE(create='[glb_bounds]')

    logical :: cfl_dt
    ! Simulation Algorithm Parameters (generated_case_opt_decls.fpp) live in m_global_parameters_common

    !> Hypoelastic NC velocity-coupling mode; exactly one value, derived from riemann_solver + hypo_hll_interface_rhs.
    integer, parameter :: hypo_nc_mode_none = 0         !< no hypoelastic NC velocity coupling
    integer, parameter :: hypo_nc_mode_finite_diff = 1  !< velocity gradients by finite difference (HLL without interface RHS)
    !> interface-velocity export for the velocity-gradient tensor (HLL Method 2, HLLC)
    integer, parameter :: hypo_nc_mode_interface = 2
    integer, parameter :: hypo_nc_mode_dual_pass = 3  !< anchored dual-pass HLLD; all NC terms stay in the Riemann flux
    integer            :: hypo_nc_mode
    !> NC volume-fraction advection export mode; exactly one value, derived from riemann_solver + hll_u_interface.
    integer, parameter :: adv_src_mode_unset = 0        !< not yet derived
    integer, parameter :: adv_src_mode_alpha_iface = 1  !< flux_src exports per-fluid interface alpha
    integer, parameter :: adv_src_mode_vel_iface = 2    !< flux_src exports shared face-normal interface velocity
    integer, parameter :: adv_src_mode_none = 3         !< flux_src exports no NC advection quantity
    integer            :: adv_src_mode
    logical            :: use_nc_iface_vel              !< nc_iface_vel exports interface velocities needed outside flux_src
    ! chemistry: in m_global_parameters_common
    logical                :: shear_stress  !< Shear stresses
    logical                :: bulk_stress   !< Bulk stresses
    logical                :: bodyForces
    real(wp), dimension(3) :: accel_bf
    real(wp), dimension(3) :: mpg_force     !< Mean-pressure-gradient momentum source, -dP/dx
    real(wp)               :: mts_qdot      !< Mean gas heat source per volume (thermostat)
    $:GPU_DECLARE(create='[accel_bf, mpg_force, mts_qdot]')

    !> Source fields for the spatially supported body force. `spatial_bf` and
    !> `bf_spatial_support` are auto-generated in generated_decls.fpp.
    real(wp), allocatable, dimension(:,:,:) :: spbf_source_x
    real(wp), allocatable, dimension(:,:,:) :: spbf_source_y
    $:GPU_DECLARE(create='[spbf_source_x, spbf_source_y]')

    ! Synthetic turbulence (scalars auto-generated in generated_decls.fpp; their
    ! GPU_DECLARE lines live in m_global_parameters_common)
    integer, dimension(num_synth_shells_max)     :: synth_n_waves_per_shell
    real(wp), dimension(num_synth_shells_max)    :: synth_k_shell, synth_amp_shell
    real(wp), dimension(num_turb_sources_max, 3) :: turb_pos, synth_L
    $:GPU_DECLARE(create='[synth_n_waves_per_shell, synth_k_shell, synth_amp_shell]')
    $:GPU_DECLARE(create='[turb_pos, synth_L]')

    integer :: cpu_start, cpu_end, cpu_rate

    $:GPU_DECLARE(create='[shear_stress, bulk_stress]')
    $:GPU_DECLARE(create='[hypo_nc_mode]')

    logical               :: bc_io
    logical, dimension(3) :: periodic_bc
    !> @name Boundary conditions (BC) in the x-, y- and z-directions, respectively
    !> @{
    type(int_bounds_info) :: bc_x, bc_y, bc_z
    type(bc_xyz_info)     :: bc
    !> @}
    !> @name Original boundary conditions preserved for immersed boundary code
    !> (bc_x/y/z get overwritten with MPI neighbor ranks during decomposition)
    !> @{
    type(int_bounds_info) :: ib_bc_x, ib_bc_y, ib_bc_z
    !> @}
#if defined(MFC_OpenACC)
    $:GPU_DECLARE(create='[bc_x%vb1, bc_x%vb2, bc_x%vb3, bc_x%ve1, bc_x%ve2, bc_x%ve3]')
    $:GPU_DECLARE(create='[bc_y%vb1, bc_y%vb2, bc_y%vb3, bc_y%ve1, bc_y%ve2, bc_y%ve3]')
    $:GPU_DECLARE(create='[bc_z%vb1, bc_z%vb2, bc_z%vb3, bc_z%ve1, bc_z%ve2, bc_z%ve3]')
    $:GPU_DECLARE(create='[bc_x%vel_in_ramp, bc_x%vel_in_t0, bc_x%vel_in_frac0]')
    $:GPU_DECLARE(create='[bc_y%vel_in_ramp, bc_y%vel_in_t0, bc_y%vel_in_frac0]')
    $:GPU_DECLARE(create='[bc_z%vel_in_ramp, bc_z%vel_in_t0, bc_z%vel_in_frac0]')
    $:GPU_DECLARE(create='[ib_bc_x%beg, ib_bc_x%end, ib_bc_y%beg, ib_bc_y%end, ib_bc_z%beg, ib_bc_z%end]')
#elif defined(MFC_OpenMP)
    $:GPU_DECLARE(create='[bc_x, bc_y, bc_z]')
    $:GPU_DECLARE(create='[ib_bc_x, ib_bc_y, ib_bc_z]')
#endif
    $:GPU_DECLARE(create='[bc]')
    type(bounds_info) :: neighbor_domain_x, neighbor_domain_y, neighbor_domain_z
    integer           :: num_gbl_ibs, num_local_ibs
    $:GPU_DECLARE(create='[neighbor_domain_x, neighbor_domain_y, neighbor_domain_z, num_gbl_ibs]')

    ! proc_coords, start_idx, mpiiofs, mpi_info_int: in m_global_parameters_common
    ! down_sample: GPU-declared via generated_decls.fpp (registered param)

    !> @name MPI domain-decomposition state for Lagrangian-bubble exchange (#1290)
    !> @{
    type(bounds_info), allocatable, dimension(:) :: pcomm_coords    !< Local rank physical domain bounds
    type(int_bounds_info), dimension(3)          :: nidx            !< Neighbor index offsets per direction
    integer, allocatable, dimension(:,:,:)       :: neighbor_ranks  !< MPI ranks of neighbors
    $:GPU_DECLARE(create='[pcomm_coords]')
    !> @}
    type(mpi_io_var), public               :: MPI_IO_DATA
    type(mpi_io_ib_var), public            :: MPI_IO_IB_DATA
    type(mpi_io_airfoil_ib_var), public    :: MPI_IO_airfoil_IB_DATA
    type(mpi_io_levelset_var), public      :: MPI_IO_levelset_DATA
    type(mpi_io_levelset_norm_var), public :: MPI_IO_levelsetnorm_DATA

    ! sys_size and eqn_idx: in m_global_parameters_common (GPU_DECLARE there too)
    type(qbmm_idx_info) :: qbmm_idx  !< QBMM moment index mappings (allocatable; GPU-managed separately).

    ! Cell Indices for the (local) interior points (O-m, O-n, 0-p). Stands for "InDices With INTerior".
    type(int_bounds_info) :: idwint(1:3)
    $:GPU_DECLARE(create='[idwint]')

    ! Cell Indices for the entire (local) domain. In simulation and post_process, this includes the buffer region. idwbuff and
    ! idwint are the same otherwise. Stands for "InDices With BUFFer".
    type(int_bounds_info) :: idwbuff(1:3)
    $:GPU_DECLARE(create='[idwbuff]')
    !> ALLOCATION bounds for the solver working set, as distinct from the RUNTIME bounds in idwbuff: the AMR fine advance rewrites
    !! m/idwint/idwbuff to a block but the arrays stay as allocated, so they must hold the largest grid seen (coarse subdomain or
    !! refined block). Equal to idwbuff unless amr_max_grid_size pins a cap larger than the subdomain.
    type(int_bounds_info) :: idwbuff_alloc(1:3)

    !> Interior allocation extents, the m/n/p counterpart of idwbuff_alloc, for scratch sized on bare m/n/p (m_riemann_solvers,
    !! m_weno, the x/y/z_cb family). Equal to m/n/p unless amr_max_grid_size pins a cap larger than the subdomain.
    integer :: m_alloc, n_alloc, p_alloc

    !> @name Non-Newtonian viscosity (Herschel-Bulkley or Carreau-Yasuda): per-fluid flags and parameter arrays.
    !> @{
    logical                             :: any_non_newtonian  !< .true. if any fluid is non-Newtonian
    logical, allocatable, dimension(:)  :: is_non_newtonian   !< per-fluid NN flag
    integer, allocatable, dimension(:)  :: nn_model_arr       !< per-fluid model: 1 = Herschel-Bulkley, 2 = Carreau-Yasuda
    real(wp), allocatable, dimension(:) :: hb_tau0, hb_K, hb_nn, hb_m_arr
    real(wp), allocatable, dimension(:) :: hb_mu_min, hb_mu_max
    real(wp), allocatable, dimension(:) :: cy_mu0_arr, cy_muinf_arr, cy_lambda_arr, cy_a_arr, cy_n_arr
    !> Per-fluid worst-case (maximum) viscosity over all shear rates, used as a conservative CFL/output bound in place of a per-cell
    !! re-evaluation: hb_mu_max for Herschel-Bulkley (an explicit clamp), max(cy_mu0, cy_muinf) for Carreau-Yasuda (its two plateaus
    !! bound mu_eff regardless of whether cy_n is above or below 1).
    real(wp), allocatable, dimension(:) :: nn_mu_max_arr
    real(wp), allocatable, dimension(:) :: fluid_inv_re  !< per-fluid Newtonian inverse-Re
    !> @}

    $:GPU_DECLARE(create='[any_non_newtonian, is_non_newtonian, nn_model_arr, hb_tau0, hb_K, hb_nn, hb_m_arr, hb_mu_min, &
                  & hb_mu_max, cy_mu0_arr, cy_muinf_arr, cy_lambda_arr, cy_a_arr, cy_n_arr, nn_mu_max_arr, fluid_inv_re]')

    !> Cap on the VCFL of the adaptive step: the measured SSP-RK3 limit of the viscous stencil in num_dims dimensions with a margin
    !! (s_set_visc_dt_cap); visc_dt_stencil names the stencil for messages
    real(wp)          :: visc_dt_cap
    character(len=40) :: visc_dt_stencil
    $:GPU_DECLARE(create='[visc_dt_cap]')

    ! WENO averaging flag: use arithmetic mean or unaltered WENO-reconstructed cell-boundary values
    !> @{
    real(wp) :: wa_flg
    !> @}

    $:GPU_DECLARE(create='[wa_flg]')

    !> @name The coordinate direction indexes and flags (flg), respectively, for which the configurations will be determined with
    !! respect to a working direction and that will be used to isolate the contributions, in that direction, in the dimensionally
    !! split system of equations. Declared here rather than in m_global_parameters_common so the hot dimensionally-split kernels
    !! (Riemann solvers) read them from their own module: use-associating them from common causes heavy register spill on AMD OpenMP
    !! offload. Common code takes the mapping as explicit arguments instead.
    !> @{
    integer, dimension(3)  :: dir_idx
    real(wp), dimension(3) :: dir_flg
    integer, dimension(3)  :: dir_idx_tau  !< (nn, nt, nt2) stress indices for wave speeds and momentum flux
    integer, dimension(6)  :: stress_perm  !< Full tensor permutation: local basis -> physical storage index
    !> @}

    $:GPU_DECLARE(create='[dir_idx, dir_flg, dir_idx_tau, stress_perm]')

    integer :: buff_size  !< Number of ghost cells for boundary condition storage
    integer :: gp_layers  !< Depth of the solid shell the IBM fills with ghost points
    $:GPU_DECLARE(create='[buff_size, gp_layers]')

    ! shear_num, shear_indices, shear_BC_flip_num, shear_BC_flip_indices: in m_global_parameters_common

    ! END: Simulation Algorithm Parameters

    ! Fluids Physical Parameters fluid_pp, bub_pp: auto-generated in generated_decls.fpp

    integer :: fd_number  !< Finite-difference half-stencil size: MAX(1, fd_order/2)
    $:GPU_DECLARE(create='[fd_number]')

    !> @name Centered finite-difference coefficients in x-, y- and z-coordinate directions
    !> @{
    real(wp), allocatable, dimension(:,:) :: fd_coeff_x
    real(wp), allocatable, dimension(:,:) :: fd_coeff_y
    real(wp), allocatable, dimension(:,:) :: fd_coeff_z
    !> @}
    $:GPU_DECLARE(create='[fd_coeff_x, fd_coeff_y, fd_coeff_z]')

    ! probe: auto-generated in generated_decls.fpp

    !> @name Reference density and pressure for Tait EOS
    !> @{
    !> @name Immersed Boundaries
    !> patch_ib, ib_airfoil, stl_models, particle_cloud: auto-generated in generated_decls.fpp
    !> @{
    integer, allocatable, dimension(:) :: local_ib_patch_ids  !< lookup table of IBs in the local compute domain
    integer, allocatable, dimension(:,:,:) :: ib_neighbor_ranks  !< MPI ranks of neighborhood domains, indexed (-N:N,-N:N,-N:N)
    type(ib_airfoil_grid), dimension(num_ib_airfoils_max) :: ib_airfoil_grids  !< Per-airfoil computed surface grids

    $:GPU_DECLARE(create='[ib_airfoil_grids]')
    !> @}

    !> @name Bubble modeling
    !> @{
    #:if MFC_CASE_OPTIMIZATION
        integer, parameter :: nb = ${nb}$  !< Number of eq. bubble sizes
    #:else
        integer :: nb
    #:endif

    real(wp) :: Eu  !< Euler number
    $:GPU_DECLARE(create='[Eu]')

    real(wp), dimension(:), allocatable :: weight  !< Simpson quadrature weights
    real(wp), dimension(:), allocatable :: R0      !< Bubble sizes
    $:GPU_DECLARE(create='[weight, R0]')

    real(wp), allocatable, dimension(:,:,:) :: ptil  !< Pressure modification
    $:GPU_DECLARE(create='[ptil]')

    integer, parameter :: nmom = 6  !< Number of carried moments per R0 location
    integer            :: nmomsp    !< Number of moments required by ensemble-averaging
    integer            :: nmomtot   !< Total number of carried moments moments/transport equations
    $:GPU_DECLARE(create='[nmomsp, nmomtot]')

    #:if not MFC_CASE_OPTIMIZATION
        $:GPU_DECLARE(create='[nb]')
    #:endif

    type(scalar_field), allocatable, dimension(:)     :: mom_sp
    type(scalar_field), allocatable, dimension(:,:,:) :: mom_3d
    $:GPU_DECLARE(create='[mom_sp, mom_3d]')
    !> @}

    ! chem_params: auto-generated in generated_decls.fpp

    !> @name Physical bubble parameters (see Ando 2010, Preston 2007)
    !> @{
    real(wp) :: phi_vg, phi_gv, Pe_c, Tw, k_vl, k_gl
    $:GPU_DECLARE(create='[phi_vg, phi_gv, Pe_c, Tw, k_vl, k_gl]')

    real(wp), dimension(:), allocatable :: pb0, mass_g0, mass_v0, Pe_T, k_v, k_g
    real(wp), dimension(:), allocatable :: Re_trans_T, Re_trans_c, Im_trans_T, Im_trans_c, omegaN
    $:GPU_DECLARE(create='[pb0, mass_g0, mass_v0, Pe_T, k_v, k_g]')
    $:GPU_DECLARE(create='[Re_trans_T, Re_trans_c, Im_trans_T, Im_trans_c, omegaN]')

    real(wp) :: gam, gam_m
    $:GPU_DECLARE(create='[gam, gam_m]')

    real(wp) :: p0ref, rho0ref, T0ref, ss, pv, vd, mu_l, mu_v, mu_g, gam_v, gam_g, M_v, M_g, cp_v, cp_g, R_v, R_g
    $:GPU_DECLARE(create='[p0ref, rho0ref, T0ref, ss, pv, vd, mu_l, mu_v, mu_g, gam_v, gam_g, M_v, M_g, cp_v, cp_g, R_v, R_g]')
    !> @}

    ! acoustic: auto-generated in generated_decls.fpp

    !> @name Surface tension parameters
    !> @{
    !> @}

    real(wp)                                    :: mytime  !< Current simulation time (start of the step)
    real(wp)                                    :: t_rhs   !< Time of the state the current RHS evaluates (its RK stage time)
    type(pres_field), allocatable, dimension(:) :: pb_ts
    !> AMR fields per block: sys_size conserved variables, then with non-polytropic QBMM each R0 bin's pb then mv node values
    !! (amr_npb columns, in the pb/mv file order). Store, patch, waves and restart move amr_nst; reflux and diagnostics sys_size.
    integer                                     :: amr_npb = 0, amr_nst = 0
    type(pres_field), allocatable, dimension(:) :: mv_ts

    $:GPU_DECLARE(create='[t_rhs, pb_ts, mv_ts]')
    $:GPU_DECLARE(create='[amr_npb, amr_nst]')

    !> @name lagrangian subgrid bubble parameters
    !> lag_params: auto-generated in generated_decls.fpp
    !> @{!
    ! lag_params (decl + GPU_DECLARE) auto-generated in generated_decls.fpp; bubbles_lagrange GPU-declared in
    ! m_global_parameters_common
    integer :: n_el_bubs_loc, n_el_bubs_glb  !< Number of Lagrangian bubbles (local and global)
    logical :: moving_lag_bubbles
    logical :: lag_pressure_force
    ! subcycled AMR advance state (amr_subcycle)
    logical  :: amr_sub_on = .false.     !< a subcycled step is in progress (flux captures accumulate rk3_w * the level dt)
    logical  :: amr_sub_first = .false.  !< the fine substep is its parent step's first (stage 1 restarts the fine registers)
    integer  :: amr_adv_level = 0        !< the level the batched fine advance is restricted to (0: every refined level)
    real(wp) :: amr_par_theta = 1._wp    !< subcycled level>=2 fills read (1-theta)*parent backup + theta*parent (1: current only)
    logical  :: lag_gravity_force
    integer  :: lag_vel_model, lag_drag_model
    $:GPU_DECLARE(create='[n_el_bubs_loc, n_el_bubs_glb]')
    $:GPU_DECLARE(create='[moving_lag_bubbles, lag_vel_model, lag_drag_model]')
    type(bub_q_idx_info) :: bub_q_idx  !< Lagrangian bubble projected-field indices
    $:GPU_DECLARE(create='[bub_q_idx]')
    $:GPU_DECLARE(create='[lag_pressure_force, lag_gravity_force]')
    !> @}

    integer :: n_el_particles_loc, n_el_particles_glb  !< Number of Lagrangian solid particles (local and global)
    $:GPU_DECLARE(create='[n_el_particles_loc, n_el_particles_glb]')
    type(part_q_idx_info)     :: part_q_idx      !< Lagrangian particle projected-field indices
    type(part_field_idx_info) :: part_field_idx  !< Lagrangian particle cell-field indices
    $:GPU_DECLARE(create='[part_q_idx, part_field_idx]')

    !> @name Continuum damage model parameters
    !> @{!
    !> @}

    !> @name MHD Hyperbolic cleaning parameters
    !> @{!
    !> @}

    !> Coarse CONS ghosts at internal faces are already valid for this stage (the AMR cons halo ran before the coarse RHS), so
    !! s_compute_rhs converts over the buffered domain and skips the PRIM MPI exchange (byte-identical: the conversion is
    !! pointwise).
    logical :: amr_cons_ghosts_valid = .false.
    !> true on the current block's single owner rank: amr_block_owner(amr_cur) == proc_rank; kept by s_set_amr_fine_geometry
    logical :: amr_rank_owns_block = .true.

    !> Current AMR fine-block box in level-0 cell indices (kept by s_set_amr_fine_geometry); lives here so m_amr_registers can read
    !! it without a use-cycle through m_amr.
    integer :: amr_region_lo(3) = 0, amr_region_hi(3) = 0
    !> The active dimensions, and this rank's coarse subdomain origin and extent padded to 3-vectors (0 in collapsed dims), so
    !! per-dimension geometry is one masked vector expression.
    logical :: amr_dim(3) = .true.
    integer :: amr_sidx(3) = 0, amr_ext(3) = 0

    !> The block's coarse footprint driving the coarse<->fine gather/scatter, per dim (collapsed dims 0:0): the entire block on its
    !! owner, empty (lo > hi) elsewhere. Level-dependent frame: a level-1 block records global level-0 cell indices; a level>=2
    !! owner records its parent's fine-cell frame, amr_ref_ratio*(region - parent_region_lo). Local fine index 0 maps to footprint
    !! cell amr_isect_lo. Kept by s_set_amr_fine_geometry.
    integer :: amr_isect_lo(3) = 0, amr_isect_hi(3) = 0

    !> Number of active AMR fine-block slots (>= 1) and the working slot index selecting which one the per-block machinery operates
    !! on. Lives here so m_amr and m_amr_registers share it without a use-cycle.
    integer :: amr_num_blocks = 1, amr_cur = 1

    !> Per-slot mirrors (allocated 1:amr_max_blocks by m_amr): region box, rank intersection and ownership flag of every block.
    !! s_set_amr_fine_geometry writes the current slot's entry; s_amr_select_slot copies a slot's entry into the working mirrors.
    integer, allocatable :: amr_region_lo_all(:,:), amr_region_hi_all(:,:)
    !> Spacing ratio of the finest cell over each coarse cell (1 where uncovered), and the powers of it by which that cell's
    !! inviscid, diffusive and capillary CFL numbers exceed the coarse cell's (a subcycled level also takes dt/ratio). Rebuilt by
    !! s_amr_build_cfl_map whenever the block set changes.
    real(wp), allocatable :: amr_cfl_rf(:,:,:)
    real(wp)              :: amr_cfl_pow(3) = 0._wp
    $:GPU_DECLARE(create='[amr_cfl_rf]')
    integer, allocatable :: amr_isect_lo_all(:,:), amr_isect_hi_all(:,:)
    logical, allocatable :: amr_owns_all(:)
    !> Refinement level of each active block (1..amr_max_level) and the deepest level populated. A level-l block refines a
    !! level-(l-1) region (L0 for l==1); regions stay in L0 cell indices at every level (fine extent per dim is amr_ref_ratio**level
    !! * region-width - 1).
    integer, allocatable :: amr_block_level(:)
    integer              :: amr_num_levels = 1

    !> Fine-level distribution map: SFC/work-balanced single-owner rank per active block, giving amr_rank_owns_block =
    !! (amr_block_owner(amr_cur) == proc_rank).
    integer, allocatable :: amr_block_owner(:)

    !> Monotone mesh epoch, incremented wherever amr_seam_pairs_dirty is set and at the end of each slot reconciliation (exchange
    !! plans bake local slot indices). The boolean cannot serve as plan staleness: the first lazy seam-cache rebuild consumes it and
    !! ownership can change with no regrid. Lives here so m_amr_registers can key on it without a use-cycle.
    integer(8) :: amr_mesh_epoch = 0

    !> Participation-local flux-register index (m_amr_registers): global block slot -> dense register slot, 0 when this rank neither
    !! owns block g, owns g's parent, nor reflux-face-participates in it. The flux-register arrays are sized by amr_reg_n, not
    !! amr_num_blocks. Rebuilt by s_amr_reg_prepare on every mesh-epoch change. Host-only.
    integer, allocatable :: amr_reg_of(:)
    integer              :: amr_reg_n = 0
    !> Dense register slot of the working block (amr_reg_of(amr_cur), 0 if unmapped); kept by s_amr_select_slot
    integer :: amr_reg_cur = 0
    !> Batched fine advance: amr_bat_n members (0 outside a batch), their block ids, shared extents, the stacking dimension (the
    !! last active one) and the stack stride (block width + two ghost shells). Member i sits at offset amr_bat_off(:, i) =
    !! (i-1)*amr_bat_w along amr_bat_sd in the bridge and every solver scratch array. amr_bat_lim = members per batch, amr_bat_max =
    !! table capacity.
    integer, parameter :: amr_bat_max = 256
    integer            :: amr_bat_lim = 8
    integer            :: amr_bat_n = 0, amr_bat_blk(amr_bat_max) = 0, amr_bat_ext(3) = 0, amr_bat_sd = 3, amr_bat_w = 0
    !> A block may join a batch led by a larger block when padding it to the leader's extent wastes at most amr_bat_pad of its own
    !! cells. amr_bat_mext holds each member's own extents: the bridge load clamps to its buffered region, and the RK update and
    !! flux capture touch only its own cells.
    real(wp), parameter :: amr_bat_pad = 0.1_wp
    integer             :: amr_bat_mext(3, amr_bat_max) = 0, amr_bat_off(3, amr_bat_max) = 0
    $:GPU_DECLARE(create='[amr_bat_mext, amr_bat_off]')
    !> For the IB face forces on a fine frame: each batch member's origin minus the leader's (members read the leader's coordinate
    !! arrays), and the boxes of the frame's cells that a finer level covers (lo(1:3), hi(1:3) in the frame's indices), where the
    !! finer level takes the faces. The coarse frame uses the cell map amr_cfl_rf instead.
    real(wp)             :: amr_bat_xsh(3, amr_bat_max) = 0._wp
    integer              :: amr_cov_n = 0
    integer, allocatable :: amr_cov_box(:,:)
    $:GPU_DECLARE(create='[amr_bat_xsh, amr_cov_box]')

contains

    !> Make block slot islot the working slot: set amr_cur and copy its stored mirrors (region, intersection, ownership) into the
    !! working globals the per-block machinery reads.
    subroutine s_amr_select_slot(islot)

        integer, intent(in) :: islot

        amr_cur = islot
        amr_region_lo = amr_region_lo_all(:,islot); amr_region_hi = amr_region_hi_all(:,islot)
        amr_isect_lo = amr_isect_lo_all(:,islot); amr_isect_hi = amr_isect_hi_all(:,islot)
        amr_rank_owns_block = amr_owns_all(islot)
        if (allocated(amr_reg_of)) amr_reg_cur = amr_reg_of(islot)

    end subroutine s_amr_select_slot

    !> Time at the fraction c of the step of length dt_step that starts at mytime. A fixed dt uses the t_step*dt form a restart
    !! resumes from (m_start_up), so a restarted run sees bitwise the same times.
    pure function f_step_time(c, t_step, dt_step) result(t)

        real(wp), intent(in) :: c, dt_step
        integer, intent(in)  :: t_step
        real(wp)             :: t

        if (cfl_dt) then
            t = mytime + c*dt_step
        else
            t = (t_step + c)*dt_step
        end if

    end function f_step_time

    !> Assigns default values to the user inputs before reading them in. This enables for an easier consistency check of these
    !! parameters once they are read from the input file.
    impure subroutine s_assign_default_values_to_user_inputs

        integer :: i, j  !< Generic loop iterator

        ! Shared defaults (case_dir, m/n/p, cyl_coord, cfl flags, model_eqns, BC blocks,
        ! recon/weno/muscl/num_fluids/igr/mhd/relativity under case-opt guard, Tait EOS, bubble flags,
        ! IB flags, parallel I/O flags, fft_wrt)

        call s_assign_common_defaults

        ! Boundary conditions (bc_x/y/z are per-target declarations, not visible in common)
        bc_x%beg = dflt_int; bc_x%end = dflt_int
        bc_y%beg = dflt_int; bc_y%end = dflt_int
        bc_z%beg = dflt_int; bc_z%end = dflt_int

        #:for DIM in ['x', 'y', 'z']
            #:for DIR in [1, 2, 3]
                bc_${DIM}$%vb${DIR}$ = 0._wp
                bc_${DIM}$%ve${DIR}$ = 0._wp
            #:endfor
        #:endfor

        #:for dir in ['x', 'y', 'z']
            bc_${dir}$%isothermal_in = .false.
            bc_${dir}$%isothermal_out = .false.
            bc_${dir}$%Twall_in = dflt_real
            bc_${dir}$%Twall_out = dflt_real
        #:endfor

        call s_update_cell_bounds(cells_bounds, m, n, p)

        ! Logistics (sim-specific)
        run_time_info = .false.
        t_step_old = dflt_int

        ! Computational domain parameters (sim-specific)
        dt = dflt_real
        cfl_dt = .false.
        cfl_target = dflt_real
        ramp_ratio = dflt_real

        t_step_stop = dflt_int
        t_step_save = dflt_int
        t_step_print = 1

        t_stop = dflt_real
        t_save = dflt_real

        ! NVIDIA UVM options
        nv_uvm_out_of_core = .false.
        nv_uvm_igr_temps_on_gpu = 3  ! => jac, jac_rhs, and jac_old on GPU (default)
        nv_uvm_pref_gpu = .false.

        ! Simulation algorithm parameters (sim-specific)
        mpp_lim = .false.
        time_stepper = dflt_int
        muscl_eps = dflt_real
        weno_eps = dflt_real
        teno_CT = dflt_real
        mp_weno = .false.
        weno_avg = .false.
        weno_Re_flux = .false.
        weno_Re_flux_compact = .true.
        riemann_hypo_ADC = .false.
        ADC_kappa = 1.0_wp
        hll_u_interface = .false.
        hypo_hll_interface_rhs = .false.
        hypo_nc_mode = hypo_nc_mode_none
        adv_src_mode = adv_src_mode_unset
        use_nc_iface_vel = .false.
        low_Mach = 0
        wave_speeds = dflt_int
        null_weights = .false.
        precision = 2
        palpha_eps = dflt_real
        ptgalpha_eps = dflt_real
        int_comp = 0
        face_bound = 0
        ic_eps = dflt_ic_eps
        ic_beta = dflt_ic_beta
        rdma_mpi = .false.
        shear_stress = .false.
        bulk_stress = .false.
        any_non_newtonian = .false.
        num_igr_iters = dflt_num_igr_iters
        num_igr_warm_start_iters = dflt_num_igr_warm_start_iters
        alf_factor = dflt_alf_factor

        #:if not MFC_CASE_OPTIMIZATION
            mapped_weno = .false.
            wenoz = .false.
            teno = .false.
            wenoz_q = dflt_real
            igr_order = dflt_int
            igr_pres_lim = .false.
            igr_iter_solver = 1
        #:endif

        chem_params%diffusion = .false.
        chem_params%reactions = .false.
        chem_params%gamma_method = 1
        chem_params%transport_model = 1

        chem_params%reaction_substeps = 0
        chem_params%adap_substeps = .false.
        chem_params%reaction_substeps_max = 0
        chem_params%transport_dt = .false.

        call s_assign_ic_patch_defaults

        num_bc_patches = 0
        bc_io = .false.
        periodic_bc = .false.

        ! bc_x/y/z (incl. vb/ve loop) already defaulted above; glb_bounds is #1290's grid-derived global extent
        glb_bounds(1)%beg = dflt_real; glb_bounds(1)%end = dflt_real
        glb_bounds(2)%beg = dflt_real; glb_bounds(2)%end = dflt_real
        glb_bounds(3)%beg = dflt_real; glb_bounds(3)%end = dflt_real

        bf_spatial_support = .false.
        spatial_bf%amp = 0._wp
        spatial_bf%x_centroid = 0._wp
        spatial_bf%y_centroid = 0._wp
        spatial_bf%conv_vel = 0._wp
        spatial_bf%sigma = 0._wp
        do i = 1, 8
            spatial_bf%freq(i) = 0._wp
            spatial_bf%phase(i) = 0._wp
        end do

        ! Fluids physical parameters (sim-specific; Re(:) and Ca_inv=0._wp differ from post)
        do i = 1, num_fluids_max
            fluid_pp(i)%eos = eos_stiffened_gas
            fluid_pp(i)%mg_rho0 = dflt_real
            fluid_pp(i)%mg_c0 = dflt_real
            fluid_pp(i)%mg_s = dflt_real
            fluid_pp(i)%mg_gruneisen = dflt_real
            fluid_pp(i)%mg_gruneisen_a = 0._wp
            fluid_pp(i)%mg_t0 = 0._wp
            fluid_pp(i)%mg_s2 = 0._wp
            fluid_pp(i)%mg_s3 = 0._wp
            fluid_pp(i)%jwl_a = dflt_real
            fluid_pp(i)%jwl_b = dflt_real
            fluid_pp(i)%jwl_r1 = dflt_real
            fluid_pp(i)%jwl_r2 = dflt_real
            fluid_pp(i)%jwl_omega = dflt_real
            fluid_pp(i)%jwl_rho0 = dflt_real
            fluid_pp(i)%jwl_t0 = 0._wp
            fluid_pp(i)%vinet_k0 = dflt_real
            fluid_pp(i)%vinet_k0p = dflt_real
            fluid_pp(i)%vinet_rho0 = dflt_real
            fluid_pp(i)%vinet_gruneisen = dflt_real
            fluid_pp(i)%vinet_gruneisen_a = 0._wp
            fluid_pp(i)%vinet_t0 = 0._wp
            fluid_pp(i)%gamma = dflt_real
            fluid_pp(i)%pi_inf = dflt_real
            fluid_pp(i)%cv = 0._wp
            fluid_pp(i)%qv = 0._wp
            fluid_pp(i)%qvp = 0._wp
            fluid_pp(i)%Re(:) = dflt_real
            fluid_pp(i)%k_therm = 0._wp
            fluid_pp(i)%Ca_inv = 0._wp
            fluid_pp(i)%Ca_inv_2 = 0._wp
            fluid_pp(i)%non_newtonian = .false.
            fluid_pp(i)%K = dflt_real
            fluid_pp(i)%nn = dflt_real
            fluid_pp(i)%tau0 = 0._wp
            fluid_pp(i)%hb_m = dflt_real
            fluid_pp(i)%mu_min = dflt_real
            fluid_pp(i)%mu_max = dflt_real
            fluid_pp(i)%non_newtonian_model = 1
            fluid_pp(i)%cy_mu0 = dflt_real
            fluid_pp(i)%cy_muinf = dflt_real
            fluid_pp(i)%cy_lambda = dflt_real
            fluid_pp(i)%cy_a = dflt_real
            fluid_pp(i)%cy_n = dflt_real
        end do

        ! Subgrid bubble parameters (bub_pp struct + scalar companions; scalar companions are
        ! per-target manual declarations not in m_global_parameters_common scope)
        bub_pp%R0ref = dflt_real; R0ref = dflt_real
        bub_pp%p0ref = dflt_real; p0ref = dflt_real
        bub_pp%rho0ref = dflt_real; rho0ref = dflt_real
        bub_pp%T0ref = dflt_real; T0ref = dflt_real
        bub_pp%ss = dflt_real; ss = dflt_real
        bub_pp%pv = dflt_real; pv = dflt_real
        bub_pp%vd = dflt_real; vd = dflt_real
        bub_pp%mu_l = dflt_real; mu_l = dflt_real
        bub_pp%mu_v = dflt_real; mu_v = dflt_real
        bub_pp%mu_g = dflt_real; mu_g = dflt_real
        bub_pp%gam_v = dflt_real; gam_v = dflt_real
        bub_pp%gam_g = dflt_real; gam_g = dflt_real
        bub_pp%M_v = dflt_real; M_v = dflt_real
        bub_pp%M_g = dflt_real; M_g = dflt_real
        bub_pp%k_v = dflt_real
        bub_pp%k_g = dflt_real
        bub_pp%cp_v = dflt_real; cp_v = dflt_real
        bub_pp%cp_g = dflt_real; cp_g = dflt_real
        bub_pp%R_v = dflt_real; R_v = dflt_real
        bub_pp%R_g = dflt_real; R_g = dflt_real

        ! Subgrid particle physical parameters
        particle_pp%rho0ref_particle = dflt_real

        ! Lagrangian particle solver parameters
        particle_params%coupling = dflt_int
        particle_params%write_void_evol = .false.
        particle_params%write_particles = .false.
        particle_params%nparticles_glb = dflt_int
        particle_params%vel_model = dflt_int
        particle_params%qs_force = dflt_int
        particle_params%qs_fluct_force = .false.
        particle_params%pressure_gradient_force = .false.
        particle_params%added_mass_force = dflt_int
        particle_params%mu_ref = dflt_real
        particle_params%suth = dflt_real
        particle_params%interpolation_order = dflt_int
        particle_params%input_path = 'input/particles.dat'
        particle_params%charwidth = dflt_real
        particle_params%valmaxvoid = dflt_real

        ! Immersed Boundaries (sim-specific extras)
        ib_neighborhood_radius = 0
        num_local_ibs_max = 30000
        collision_model = 0
        collision_temporal_resolution = 0
        coefficient_of_restitution = dflt_real
        collision_time = dflt_real
        coefficient_of_friction = 0._wp
        ib_friction_slip_eps = 0._wp
        ib_state_wrt = .false.
        rank_time_wrt = .false.
        amr = .false.
        amr_block_beg(:) = 0
        amr_block_end(:) = 0
        amr_regrid_int = 0
        amr_tag_eps = 0.1_wp
        amr_tag_abs = .false.
        amr_tag_var = 1
        amr_tag_species = 1
        amr_place_owner = .false.
        amr_buf = 3
        amr_snap = 0
        amr_device_pack = .false.
        amr_subcycle = .false.
        amr_prolong = 1
        ! A small default would cap the global box count and silently truncate the refined region. amr_max_blocks sizes replicated
        ! metadata only (slots are allocated lazily for owned blocks), so a large pool is cheap.
        amr_max_blocks = 1024
        amr_max_grid_size = 0  ! 0 = derive the cap from the decomposition (rank-dependent)
        amr_max_level = 1
        amr_cluster_eff = 0.7_wp
        ! 4, not 1: at 1 the bisection does not converge on its own and splits until amr_max_blocks stops it, which blocks scoped
        ! clustering; 4 is the smallest value that stops the saturation (8/16 would distort small test grids)
        amr_blocking_factor = 4
        amr_ref_ratio = 2
        ib_force_wrt = .false.
        ib_surface_wrt = .false.
        ib_heat_wrt = .false.
        ib_force_stride = 1
        many_ib_patch_parallelism = .false.
        ib_second_order_vel = .false.
        ib_ip_min_dist = 0._wp
        ib_flux_wall = .false.
        ib_slip_ccst = .false.
        ib_ip_interp = -1  ! auto (s_initialize_ibm_module): 2, or 1 with ib_second_order_vel
        ib_wall_order = -1  ! auto (s_initialize_ibm_module): 2, or 1 with ib_second_order_vel
        ib_mass_relax = -1
        wall_column_dt_frac = 0.1_wp
        ib_visc_compact = .true.
        ib_uncover_fill = .false.

        ! Bubble modeling (sim-specific)
        bubble_model = 1
        polytropic = .true.
        thermal = dflt_int

        #:if not MFC_CASE_OPTIMIZATION
            nb = 1
            muscl_lim = dflt_int
        #:endif

        adv_n = .false.
        adap_dt = .false.
        adap_dt_tol = dflt_adap_dt_tol
        adap_dt_max_iters = dflt_adap_dt_max_iters

        pi_fac = 1._wp

        Eu = dflt_real
        Ca = dflt_real
        Re_inv = dflt_real
        Web = dflt_real

        ! Acoustic source
        acoustic_source = .false.
        num_source = dflt_int

        bodyForces = .false.
        bf_x = .false.; bf_y = .false.; bf_z = .false.
        mean_dpdx = 0._wp
        mean_mflux = dflt_real
        mean_dpdx_gain = dflt_real
        mean_qdot = 0._wp
        mean_temp = dflt_real
        mean_temp_gain = dflt_real
        mean_temp_wall = dflt_real
        !> amplitude, frequency, and phase shift sinusoid in each direction
        #:for dir in ['x', 'y', 'z']
            #:for param in ['k', 'w', 'p', 'g']
                ${param}$_${dir}$ = dflt_real
            #:endfor
        #:endfor

        synthetic_turbulence = .false.
        synth_seed = 1234
        synth_n_shells = dflt_int
        num_turbulent_sources = 0
        synth_U_inf = dflt_real
        synth_n_waves_per_shell = 0
        synth_k_shell = dflt_real
        synth_amp_shell = dflt_real
        turb_pos = dflt_real
        synth_L = dflt_real

        do j = 1, num_probes_max
            acoustic(j)%pulse = dflt_int
            acoustic(j)%support = dflt_int
            acoustic(j)%dipole = .false.
            do i = 1, 3
                acoustic(j)%loc(i) = dflt_real
            end do
            acoustic(j)%mag = dflt_real
            acoustic(j)%length = dflt_real
            acoustic(j)%height = dflt_real
            acoustic(j)%wavelength = dflt_real
            acoustic(j)%frequency = dflt_real
            acoustic(j)%gauss_sigma_dist = dflt_real
            acoustic(j)%gauss_sigma_time = dflt_real
            acoustic(j)%npulse = dflt_real
            acoustic(j)%dir = dflt_real
            acoustic(j)%delay = dflt_real
            acoustic(j)%foc_length = dflt_real
            acoustic(j)%aperture = dflt_real
            acoustic(j)%element_spacing_angle = dflt_real
            acoustic(j)%element_polygon_ratio = dflt_real
            acoustic(j)%rotate_angle = dflt_real
            acoustic(j)%num_elements = dflt_int
            acoustic(j)%element_on = dflt_int
            acoustic(j)%bb_num_freq = dflt_int
            acoustic(j)%bb_lowest_freq = dflt_real
            acoustic(j)%support_width = dflt_real
            acoustic(j)%bb_bandwidth = dflt_real
        end do

        fd_order = dflt_int
        probe_wrt = .false.
        num_probes = dflt_int

        do i = 1, num_probes_max
            probe(i)%x = dflt_real
            probe(i)%y = dflt_real
            probe(i)%z = dflt_real
        end do

        ! GRCBC flags
        #:for dir in ['x', 'y', 'z']
            bc_${dir}$%grcbc_in = .false.
            bc_${dir}$%grcbc_out = .false.
            bc_${dir}$%grcbc_vel_out = .false.
            bc_${dir}$%vel_in_ramp = 0._wp
            bc_${dir}$%vel_in_t0 = 0._wp
            bc_${dir}$%vel_in_frac0 = 0._wp
        #:endfor

        ! Lagrangian subgrid bubble model
        lag_params%coupling = dflt_int
        lag_params%cluster_type = dflt_int
        lag_params%pressure_corrector = .false.
        lag_params%smooth_type = dflt_int
        lag_params%heatTransfer_model = .false.
        lag_params%massTransfer_model = .false.
        lag_params%write_bubbles = .false.
        lag_params%write_bubbles_stats = .false.
        lag_params%write_void_evol = .false.
        lag_params%nBubs_glb = dflt_int
        lag_params%vel_model = dflt_int
        lag_params%drag_model = dflt_int
        lag_params%pressure_force = .true.
        lag_params%gravity_force = .false.
        lag_params%kahan_summation = .true.
        lag_params%epsilonb = 1._wp
        lag_params%charwidth = dflt_real
        lag_params%charNz = dflt_int
        lag_params%valmaxvoid = dflt_real
        lag_params%input_path = 'input/lag_bubbles.dat'
        moving_lag_bubbles = .false.
        lag_vel_model = dflt_int

        ! Continuum damage model
        tau_star = dflt_real
        cont_damage_s = dflt_real
        alpha_bar = dflt_real

        ! MHD (sim-specific extras beyond common Bx0)
        hyper_cleaning_speed = dflt_real
        hyper_cleaning_tau = dflt_real

        do i = 1, num_ib_airfoils_max
            ib_airfoil(i)%c = dflt_real
            ib_airfoil(i)%p = dflt_real
            ib_airfoil(i)%t = dflt_real
            ib_airfoil(i)%m = dflt_real
            ib_airfoil_grids(i)%Np = 0
        end do

        num_particle_clouds = 0
        do i = 1, num_particle_clouds_max
            particle_cloud(i)%x_centroid = 0._wp
            particle_cloud(i)%y_centroid = 0._wp
            particle_cloud(i)%z_centroid = 0._wp
            particle_cloud(i)%length_x = dflt_real
            particle_cloud(i)%length_y = dflt_real
            particle_cloud(i)%length_z = dflt_real
            particle_cloud(i)%num_particles = 0
            particle_cloud(i)%radius = dflt_real
            particle_cloud(i)%mass = dflt_real
            particle_cloud(i)%min_spacing = 0._wp
            particle_cloud(i)%shell_inner_radius = dflt_real
            particle_cloud(i)%shell_outer_radius = dflt_real
            particle_cloud(i)%moving_ibm = 0
            particle_cloud(i)%seed = 0
            particle_cloud(i)%cloud_geometry = 1
            particle_cloud(i)%shell_axis = 3
            particle_cloud(i)%packing_method = dflt_int
            particle_cloud(i)%periodic = 0
        end do

        do i = 1, num_ib_patches_max_namelist
            patch_ib(i)%gbl_patch_id = i
            patch_ib(i)%geometry = dflt_int
            patch_ib(i)%x_centroid = 0._wp
            patch_ib(i)%y_centroid = 0._wp
            patch_ib(i)%z_centroid = 0._wp
            patch_ib(i)%length_x = dflt_real
            patch_ib(i)%length_y = dflt_real
            patch_ib(i)%length_z = dflt_real
            patch_ib(i)%radius = dflt_real
            patch_ib(i)%airfoil_id = 0
            patch_ib(i)%model_id = 0
            patch_ib(i)%slip = .false.

            patch_ib(i)%thermal_bc = 0
            patch_ib(i)%Twall = 0._wp
            patch_ib(i)%thermal_layer = 0._wp
            patch_ib(i)%rho_solid = 0._wp
            patch_ib(i)%cp_solid = 0._wp
            patch_ib(i)%emissivity = 0._wp
            patch_ib(i)%T_rad = 0._wp
            patch_ib(i)%heat_power = 0._wp
            patch_ib(i)%wall_column = .false.
            patch_ib(i)%wall_column_len = 0._wp
            patch_ib(i)%surface_reaction = 0

            patch_ib(i)%v_blow = 0._wp
            patch_ib(i)%inj_species = 0
            patch_ib(i)%burn_rate_exp = 0._wp
            patch_ib(i)%mass_bank = 0._wp
            patch_ib(i)%burn_rate_pref = 0._wp

            ! Variables to handle moving immersed boundaries, defaulting to no movement
            patch_ib(i)%moving_ibm = 0
            patch_ib(i)%vel(:) = 0._wp
            patch_ib(i)%angles(:) = 0._wp
            patch_ib(i)%angular_vel(:) = 0._wp
            patch_ib(i)%kin_model = 0
            patch_ib(i)%kin_hinge(:) = 0._wp
            patch_ib(i)%kin_offset(:) = 0._wp
            patch_ib(i)%kin_phi0 = 0._wp
            patch_ib(i)%kin_theta0 = 0._wp
            patch_ib(i)%kin_theta_mean = 0._wp
            patch_ib(i)%kin_freq = 0._wp
            patch_ib(i)%kin_phase = 0._wp
            patch_ib(i)%kin_t0 = 0._wp
            patch_ib(i)%kin_ramp = 0._wp
            patch_ib(i)%kin_pitch_rate = 0._wp
            patch_ib(i)%kin_smooth = 0._wp
            patch_ib(i)%mass = dflt_real
            patch_ib(i)%moment = dflt_real
            patch_ib(i)%centroid_offset(:) = 0._wp

            ! sets values of a rotation matrix which can be used when calculating rotations
            patch_ib(i)%rotation_matrix = 0._wp
            patch_ib(i)%rotation_matrix(1, 1) = 1._wp
            patch_ib(i)%rotation_matrix(2, 2) = 1._wp
            patch_ib(i)%rotation_matrix(3, 3) = 1._wp
            patch_ib(i)%rotation_matrix_inverse = patch_ib(i)%rotation_matrix
        end do

        num_stl_models = 0

        do i = 1, num_stl_models_max
            stl_models(i)%model_filepath(:) = dflt_char
            stl_models(i)%model_translate(:) = 0._wp
            stl_models(i)%model_scale(:) = 1._wp
            stl_models(i)%model_threshold = ray_tracing_threshold
        end do

    end subroutine s_assign_default_values_to_user_inputs

    !> Initialize the global parameters module
    impure subroutine s_initialize_global_parameters_module

        integer :: i, j, k
        integer :: fac

        #:if not MFC_CASE_OPTIMIZATION
            ! Determining the degree of the WENO polynomials
            if (recon_type == recon_type_weno) then
                weno_polyn = (weno_order - 1)/2
                if (teno) then
                    weno_num_stencils = weno_order - 3
                else
                    weno_num_stencils = weno_polyn
                end if
            else if (recon_type == recon_type_muscl) then
                muscl_polyn = muscl_order
            end if
            $:GPU_UPDATE(device='[weno_polyn, muscl_polyn]')
            $:GPU_UPDATE(device='[weno_num_stencils]')
            $:GPU_UPDATE(device='[nb]')
            $:GPU_UPDATE(device='[num_dims, num_vels, num_fluids]')
            $:GPU_UPDATE(device='[igr, igr_order, igr_iter_solver]')
        #:endif

        ! muscl_eps: use per-limiter defaults when user did not set it
        if (f_is_default(muscl_eps)) then
            if (muscl_lim <= 2) then
                muscl_eps = 1e-9_wp  ! minmod, MC
            else
                muscl_eps = 1e-6_wp  ! Van Albada, Van Leer, SUPERBEE
            end if
        end if

        ! Initialize counts: viscous fluids, surface-tension interfaces, curvature interfaces
        Re_size = 0
        Re_size_max = 0

        ! Populate eqn_idx, sys_size, shear_* (shared logic)
        call s_initialize_eqn_idx(nmom, nb, six_eqn_alf_is_advected=.true.)
        if (bubbles_lagrange) call s_initialize_bubble_idx()
        if (particles_lagrange) call s_initialize_particle_idx()

        ! sim-only: GPU update for shear state after s_initialize_eqn_idx populated it
        if (model_eqns == model_eqns_5eq .or. model_eqns == model_eqns_6eq) then
            if (hypoelasticity) then
                $:GPU_UPDATE(device='[shear_num, shear_indices, shear_BC_flip_num, shear_BC_flip_indices]')
            end if
        end if

        ! Per-target (sim): nmomsp/nmomtot for qbmm, qbmm_idx alloc/fill, gam, Re_idx
        if (model_eqns == model_eqns_5eq .and. bubbles_euler) then
            if (qbmm) then
                nmomsp = 4  ! number of special moments
                if (nnode == 4) nmomtot = nmom*nb
            end if

            @:ALLOCATE(qbmm_idx%rs(nb), qbmm_idx%vs(nb))
            @:ALLOCATE(qbmm_idx%ps(nb), qbmm_idx%ms(nb))

            gam = bub_pp%gam_g

            if (qbmm) then
                @:ALLOCATE(qbmm_idx%moms(nb, nmom))
                ! fullmom: read by the patch routines that fill AMR blocks
                @:ALLOCATE(qbmm_idx%fullmom(nb, 0:nmom, 0:nmom))
                do i = 1, nb
                    do j = 1, nmom
                        qbmm_idx%moms(i, j) = eqn_idx%bub%beg + (j - 1) + (i - 1)*nmom
                    end do
                    qbmm_idx%fullmom(i, 0, 0) = qbmm_idx%moms(i, 1)
                    qbmm_idx%fullmom(i, 1, 0) = qbmm_idx%moms(i, 2)
                    qbmm_idx%fullmom(i, 0, 1) = qbmm_idx%moms(i, 3)
                    qbmm_idx%fullmom(i, 2, 0) = qbmm_idx%moms(i, 4)
                    qbmm_idx%fullmom(i, 1, 1) = qbmm_idx%moms(i, 5)
                    qbmm_idx%fullmom(i, 0, 2) = qbmm_idx%moms(i, 6)
                    qbmm_idx%rs(i) = qbmm_idx%moms(i, 2)
                    qbmm_idx%vs(i) = qbmm_idx%moms(i, 3)
                end do
            else
                do i = 1, nb
                    if (.not. polytropic) then
                        fac = 4
                    else
                        fac = 2
                    end if

                    qbmm_idx%rs(i) = eqn_idx%bub%beg + (i - 1)*fac
                    qbmm_idx%vs(i) = qbmm_idx%rs(i) + 1

                    if (.not. polytropic) then
                        qbmm_idx%ps(i) = qbmm_idx%vs(i) + 1
                        qbmm_idx%ms(i) = qbmm_idx%ps(i) + 1
                    end if
                end do
            end if
        end if

        ! sim-only: Re_idx (non-gamma-law models only)
        if (model_eqns /= model_eqns_gamma_law) then
            ! Count fluids with non-negligible viscous effects (Re > 0)
            do i = 1, num_fluids
                if (fluid_pp(i)%Re(1) > 0) Re_size(1) = Re_size(1) + 1
                if (fluid_pp(i)%Re(2) > 0) Re_size(2) = Re_size(2) + 1
            end do

            if (Re_size(1) > 0._wp) shear_stress = .true.
            if (Re_size(2) > 0._wp) bulk_stress = .true.

            Re_size_max = maxval(Re_size)

            $:GPU_UPDATE(device='[Re_size, Re_size_max, shear_stress, bulk_stress]')

            ! Bookkeeping the indexes of any viscous fluids
            ! always allocated: named by the HLLC kernels under present:allocatable (see m_riemann_solvers)
            @:ALLOCATE(Re_idx(1:2, 1:max(1, Re_size_max)))
            if (viscous) then
                k = 0
                do i = 1, num_fluids
                    if (fluid_pp(i)%Re(1) > 0) then
                        k = k + 1; Re_idx(1, k) = i
                    end if
                end do

                k = 0
                do i = 1, num_fluids
                    if (fluid_pp(i)%Re(2) > 0) then
                        k = k + 1; Re_idx(2, k) = i
                    end if
                end do
            end if
        end if
        ! weno_Re_flux_compact (default T) applies to Cartesian weno_Re_flux runs only
        weno_Re_flux_compact = weno_Re_flux_compact .and. weno_Re_flux .and. .not. cyl_coord
        ! ib_visc_compact (default T) applies to Cartesian viscous weno_Re_flux runs with a body: the wide WENO gradient would read
        ! solid cells past the filled ghost layers, which hold the frozen wall velocity, not the ghost fill (#2041)
        ib_visc_compact = ib_visc_compact .and. ib .and. viscous .and. weno_Re_flux .and. .not. cyl_coord
        ! Without it and without weno_Re_flux_compact (cylindrical, or both opted out) the WENO-chain face-normal viscous gradient
        ! reads 2*weno_polyn + 2 cells into the solid: fill them all
        gp_layers = 3
        if (ib .and. viscous .and. weno_Re_flux .and. .not. (ib_visc_compact .or. weno_Re_flux_compact)) then
            gp_layers = max(gp_layers, 2*weno_polyn + 2)
        end if
        call s_set_visc_dt_cap()

        ! Non-Newtonian viscosity (Herschel-Bulkley or Carreau-Yasuda): gather per-fluid parameters into device arrays
        @:ALLOCATE(is_non_newtonian(1:num_fluids), nn_model_arr(1:num_fluids))
        @:ALLOCATE(hb_tau0(1:num_fluids), hb_K(1:num_fluids), hb_nn(1:num_fluids), hb_m_arr(1:num_fluids))
        @:ALLOCATE(hb_mu_min(1:num_fluids), hb_mu_max(1:num_fluids))
        @:ALLOCATE(cy_mu0_arr(1:num_fluids), cy_muinf_arr(1:num_fluids), cy_lambda_arr(1:num_fluids))
        @:ALLOCATE(cy_a_arr(1:num_fluids), cy_n_arr(1:num_fluids))
        @:ALLOCATE(nn_mu_max_arr(1:num_fluids))
        @:ALLOCATE(fluid_inv_re(1:num_fluids))

        any_non_newtonian = .false.
        do i = 1, num_fluids
            is_non_newtonian(i) = fluid_pp(i)%non_newtonian
            if (is_non_newtonian(i)) any_non_newtonian = .true.
            nn_model_arr(i) = fluid_pp(i)%non_newtonian_model
            hb_tau0(i) = fluid_pp(i)%tau0
            hb_K(i) = fluid_pp(i)%K
            hb_nn(i) = fluid_pp(i)%nn
            hb_m_arr(i) = fluid_pp(i)%hb_m
            hb_mu_min(i) = fluid_pp(i)%mu_min
            hb_mu_max(i) = fluid_pp(i)%mu_max
            cy_mu0_arr(i) = fluid_pp(i)%cy_mu0
            cy_muinf_arr(i) = fluid_pp(i)%cy_muinf
            cy_lambda_arr(i) = fluid_pp(i)%cy_lambda
            cy_a_arr(i) = fluid_pp(i)%cy_a
            cy_n_arr(i) = fluid_pp(i)%cy_n
            if (is_non_newtonian(i) .and. nn_model_arr(i) == 2) then
                nn_mu_max_arr(i) = max(cy_mu0_arr(i), cy_muinf_arr(i))
            else
                nn_mu_max_arr(i) = hb_mu_max(i)
            end if
            if (fluid_pp(i)%Re(1) > 0._wp) then
                fluid_inv_re(i) = 1._wp/fluid_pp(i)%Re(1)
            else
                fluid_inv_re(i) = 0._wp
            end if
        end do
        $:GPU_UPDATE(device='[any_non_newtonian, is_non_newtonian, nn_model_arr, hb_tau0, hb_K, hb_nn, hb_m_arr, hb_mu_min, &
                     & hb_mu_max, cy_mu0_arr, cy_muinf_arr, cy_lambda_arr, cy_a_arr, cy_n_arr, nn_mu_max_arr, fluid_inv_re]')

        if (bubbles_euler .and. qbmm .and. .not. polytropic) then
            allocate (MPI_IO_DATA%view(1:sys_size + 2*nb*nnode))
            allocate (MPI_IO_DATA%var(1:sys_size + 2*nb*nnode))
        else if (euler_lagrange) then
            allocate (MPI_IO_DATA%view(1:sys_size + 1))
            allocate (MPI_IO_DATA%var(1:sys_size + 1))
        else
            allocate (MPI_IO_DATA%view(1:sys_size))
            allocate (MPI_IO_DATA%var(1:sys_size))
        end if
        if (ib) allocate (local_ib_patch_ids(num_local_ibs_max))

        ! Configure WENO averaging flag (arithmetic mean vs. unaltered values)
        wa_flg = 0._wp; if (weno_avg) wa_flg = 1._wp
        $:GPU_UPDATE(device='[wa_flg]')

        ! Resort to default WENO-JS if no other WENO scheme is selected
        #:if not MFC_CASE_OPTIMIZATION
            wenojs = .not. (mapped_weno .or. wenoz .or. teno)
        #:endif

        ! hyperelasticity belongs here as much as hypoelasticity does: m_hyperelastic.fpp recovers the deformation gradient
        ! from the reference map with a finite-difference stencil of half-width fd_number, sizes fd_coeff_*_hyper from it, and
        ! derives its ghost margin from it. The validator already demands fd_order for exactly that reason. Left off this list,
        ! a case with hyperelasticity but no hypoelasticity, IB, probe or MHD reached that module with fd_number undefined.
        if (hypoelasticity .or. hyperelasticity .or. mhd .or. probe_wrt .or. ib .or. euler_lagrange) then
            fd_number = max(1, fd_order/2)
        end if

        hypo_nc_mode = hypo_nc_mode_none
        if (hypoelasticity) then
            if (riemann_solver == 1) then
                if (hypo_hll_interface_rhs) then
                    hypo_nc_mode = hypo_nc_mode_interface
                else
                    hypo_nc_mode = hypo_nc_mode_finite_diff
                end if
            else if (riemann_solver == 2) then
                hypo_nc_mode = hypo_nc_mode_interface
            else if (riemann_solver == 4) then
                hypo_nc_mode = hypo_nc_mode_dual_pass
            end if
        end if

        ! flux_src: choose exactly one export mode (adv_src_mode) for the NC volume fraction advection term.
        if (riemann_solver == 1 .and. .not. hll_u_interface) then
            ! HLL Method 1 (alpha-interface): flux_src(adv_idx%beg:adv_idx%end) carries interface alpha_k per fluid.
            adv_src_mode = adv_src_mode_alpha_iface
        else if ((riemann_solver == 1 .and. hll_u_interface) .or. riemann_solver == 2 .or. riemann_solver == 3 &
                 & .or. riemann_solver == 5) then
            ! HLLC, HLL Method 2 (u-interface), exact, LF: flux_src(adv_idx%beg) carries one shared face-normal velocity.
            adv_src_mode = adv_src_mode_vel_iface
        else if (riemann_solver == 4) then
            ! MHD HLLD: single species, no volume fraction to advect. Hypo HLLD: the dual-pass keeps all NC terms in the flux.
            adv_src_mode = adv_src_mode_none
        end if

        call s_configure_coordinate_bounds(recon_type, weno_polyn, muscl_polyn, igr_order, buff_size, idwint, idwbuff, viscous, &
                                           & euler_lagrange, m, n, p, num_dims, igr, ib, fd_number, gp_layers)
        $:GPU_UPDATE(device='[idwint, idwbuff]')

        ! Allocation bounds: the coarse subdomain, widened to hold a refined block when amr_max_grid_size pins one larger than it.
        ! A pinned cap of C coarse cells is amr_ref_ratio*C - 1 fine cells plus the same ghost shell.
        idwbuff_alloc = idwbuff
        if (amr .and. amr_max_grid_size > 0) then
            do i = 1, num_dims
                idwbuff_alloc(i)%end = max(idwbuff(i)%end, amr_ref_ratio*amr_max_grid_size - 1 - idwbuff(i)%beg)
            end do
        end if

        if (amr) then
            ! the batched fine advance runs one s_compute_rhs over up to amr_bat_lim same-extent blocks stacked along the last
            ! active dimension, each with its ghost shell: the scratch must hold that slab. A block is bounded by amr_maxc_fit
            ! (m_amr), bounded in turn by this rank's half-extent, so the slab is sized from it without the reduction.
            block
                integer :: sd, cap
                sd = num_dims
                select case (sd)
                case (1); cap = m
                case (2); cap = n
                case default; cap = p
                end select
                cap = (cap + 1)/amr_ref_ratio
                if (amr_max_grid_size > 0) cap = min(cap, amr_max_grid_size)
                idwbuff_alloc(sd)%end = max(idwbuff_alloc(sd)%end, amr_bat_lim*(amr_ref_ratio*cap + 2*buff_size) - buff_size - 1)
            end block
        end if

        ! inverts idwbuff's definition (end = m - beg): the interior extent the allocation bound implies (0 for a collapsed dim)
        m_alloc = idwbuff_alloc(1)%end + idwbuff_alloc(1)%beg
        n_alloc = idwbuff_alloc(2)%end + idwbuff_alloc(2)%beg
        p_alloc = idwbuff_alloc(3)%end + idwbuff_alloc(3)%beg

        ! Configuring Coordinate Direction Indexes
        if (bubbles_euler) then
            @:ALLOCATE(ptil( idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, &
                       & idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end))
        end if

        $:GPU_UPDATE(device='[fd_order, fd_number]')

        if (cyl_coord .neqv. .true.) then  ! Cartesian grid
            grid_geometry = 1
        else if (cyl_coord .and. p == 0) then  ! Axisymmetric cylindrical grid
            grid_geometry = 2
        else
            grid_geometry = 3
        end if

        ! nc_iface_vel: use_nc_iface_vel enables a second export channel. Use it when the Riemann solver must expose interface
        ! velocities beyond what flux_src already provides:
        !
        ! 1. adv_src_mode_alpha_iface + alt_soundspeed: face-normal velocity only, for the KdivU correction (flux_src already
        ! carries alpha in this mode) 2. hypo_nc_mode_interface: all components for the hypoelastic velocity-gradient tensor
        ! 3. hypo_nc_mode_dual_pass + axisym: anchored radial face traces for the cylindrical completion (both velocity
        ! components are exported per face; the completion consumes the radial one from each pass)
        use_nc_iface_vel = hypo_nc_mode == hypo_nc_mode_interface .or. (hypo_nc_mode == hypo_nc_mode_dual_pass &
            & .and. grid_geometry == 2) .or. (adv_src_mode == adv_src_mode_alpha_iface .and. alt_soundspeed)

        $:GPU_UPDATE(device='[sys_size, buff_size, gp_layers, eqn_idx, adv_n, adap_dt, pi_fac, adap_dt_tol, adap_dt_max_iters]')
        $:GPU_UPDATE(device='[cfl_target, m, n, p]')

        $:GPU_UPDATE(device='[alt_soundspeed, acoustic_source, num_source]')
        $:GPU_UPDATE(device='[dt, sys_size, buff_size, eqn_idx, mpp_lim, bubbles_euler, hypoelasticity, alt_soundspeed, &
                     & avg_state, model_eqns, mixture_err, grid_geometry, cyl_coord, mp_weno, weno_eps, teno_CT, low_Mach, ib]')
        $:GPU_UPDATE(device='[riemann_hypo_ADC, ADC_kappa, hll_u_interface, hypo_hll_interface_rhs, hypo_nc_mode]')

        $:GPU_UPDATE(device='[Bx0, amr_tag_var, amr_tag_species, amr_tag_abs]')

        $:GPU_UPDATE(device='[chem_params]')

        $:GPU_UPDATE(device='[rburn]')

        $:GPU_UPDATE(device='[cont_damage, tau_star, cont_damage_s, alpha_bar]')

        $:GPU_UPDATE(device='[hyper_cleaning, hyper_cleaning_speed, hyper_cleaning_tau]')

        #:if not MFC_CASE_OPTIMIZATION
            $:GPU_UPDATE(device='[wenojs, mapped_weno, wenoz, teno]')
            $:GPU_UPDATE(device='[wenoz_q]')
            $:GPU_UPDATE(device='[mhd, relativity]')
            $:GPU_UPDATE(device='[muscl_order, muscl_lim]')
            $:GPU_UPDATE(device='[igr, igr_order]')
            $:GPU_UPDATE(device='[num_fluids, num_dims, viscous, num_vels, nb, muscl_lim]')
        #:endif

        $:GPU_UPDATE(device='[int_comp, ic_eps, ic_beta]')
        $:GPU_UPDATE(device='[muscl_eps]')
        $:GPU_UPDATE(device='[dir_idx, dir_flg, dir_idx_tau, stress_perm]')

        $:GPU_UPDATE(device='[relax, relax_model, palpha_eps, ptgalpha_eps]')

        accel_bf = 0._wp
        mpg_force = -mean_dpdx
        mts_qdot = mean_qdot
        $:GPU_UPDATE(device='[accel_bf, mpg_force, mts_qdot]')

        if (synthetic_turbulence) then
            $:GPU_UPDATE(device='[synthetic_turbulence, num_turbulent_sources]')
            $:GPU_UPDATE(device='[synth_U_inf, synth_n_waves_per_shell, synth_k_shell, synth_amp_shell]')
            $:GPU_UPDATE(device='[turb_pos, synth_L]')
        end if

        ! Allocating grid variables for the x-, y- and z-directions. Sized on *_alloc: s_amr_swap_to_fine writes a block's
        ! coordinates into these arrays, so they must hold the largest block.
        @:ALLOCATE(x_cb(-1 - buff_size:m_alloc + buff_size))
        @:ALLOCATE(x_cc(-buff_size:m_alloc + buff_size))
        @:ALLOCATE(dx(-buff_size:m_alloc + buff_size))
        @:PREFER_GPU(x_cb)
        @:PREFER_GPU(x_cc)
        @:PREFER_GPU(dx)

        if (n == 0) return
        @:ALLOCATE(y_cb(-1 - buff_size:n_alloc + buff_size))
        @:ALLOCATE(y_cc(-buff_size:n_alloc + buff_size))
        @:ALLOCATE(dy(-buff_size:n_alloc + buff_size))
        @:PREFER_GPU(y_cb)
        @:PREFER_GPU(y_cc)
        @:PREFER_GPU(dy)

        if (p == 0) return
        @:ALLOCATE(z_cb(-1 - buff_size:p_alloc + buff_size))
        @:ALLOCATE(z_cc(-buff_size:p_alloc + buff_size))
        @:ALLOCATE(dz(-buff_size:p_alloc + buff_size))
        @:PREFER_GPU(z_cb)
        @:PREFER_GPU(z_cc)
        @:PREFER_GPU(dz)

    end subroutine s_initialize_global_parameters_module

    !> visc_dt_cap: about 0.9 of the largest VCFL, (4/3 mu + mu_b)/rho*dt*sum(dx_d^-2), measured stable with SSP-RK3 (periodic box,
    !! seeded noise, uniform grid, no bulk viscosity) for the stencil in 1D/2D/3D. Bulk viscosity raises the VCFL faster than the
    !! stiffest mode's rate, so the cap stays conservative with it. chem_params%transport_dt and igr keep their own limits (no cap).
    impure subroutine s_set_visc_dt_cap()

        real(wp), dimension(3), parameter :: cap_face = [0.56_wp, 0.61_wp, 0.64_wp]  !< weno_Re_flux = F or compact
        real(wp), dimension(3), parameter :: cap_ibvc = [0.56_wp, 0.67_wp, 0.72_wp]  !< ib_visc_compact (needs 2D+)
        ! WENO chain of weno_Re_flux: stable to about 1.6 (2D), capped at 1 to stay within run_time_info's VCFL <= 1 abort
        real(wp), dimension(3), parameter :: cap_weno = [1._wp, 1._wp, 1._wp]

        if (.not. weno_Re_flux .or. weno_Re_flux_compact) then
            visc_dt_cap = cap_face(num_dims); visc_dt_stencil = 'the face-difference viscous gradient'
        else if (ib_visc_compact) then
            visc_dt_cap = cap_ibvc(num_dims); visc_dt_stencil = 'ib_visc_compact'
        else
            visc_dt_cap = cap_weno(num_dims); visc_dt_stencil = 'the weno_Re_flux viscous gradient'
        end if
        if (igr .or. chem_params%transport_dt) visc_dt_cap = huge(1._wp)
        $:GPU_UPDATE(device='[visc_dt_cap]')

    end subroutine s_set_visc_dt_cap

    !> Initialize the Lagrangian bubble projected-field indices (bub_q_idx).
    impure subroutine s_initialize_bubble_idx

        bub_q_idx%alphaf = 1
        bub_q_idx%dbetadt = 2
        bub_q_idx%src_tmp = 3
        bub_q_idx%dsrc_tmp = 0
        bub_q_idx%beta_dbetadt = 0
        bub_q_idx%num = bub_q_idx%src_tmp

        if (lag_params%coupling == coupling_two_way) then
            bub_q_idx%num = bub_q_idx%num + 1
            bub_q_idx%dsrc_tmp = bub_q_idx%num
        end if

        if (lag_params%cluster_type >= 4) then
            bub_q_idx%num = bub_q_idx%num + 1
            bub_q_idx%beta_dbetadt = bub_q_idx%num
        end if

        $:GPU_UPDATE(device='[bub_q_idx]')

    end subroutine s_initialize_bubble_idx

    !> Initialize the Lagrangian particle field indices (part_q_idx and part_field_idx), each vector spanning num_dims. Only the
    !! fields the enabled models use get an index: absent vectors are empty ranges, absent scalars are 0.
    impure subroutine s_initialize_particle_idx

        logical :: two_way, qs_fluct, added_mass

        two_way = particle_params%coupling /= coupling_one_way  ! four-way also projects sources onto the fluid
        qs_fluct = particle_params%qs_fluct_force
        added_mass = particle_params%added_mass_force > 0

        ! Projected particle fields: volume fraction, particle velocity moments, two-way momentum and energy sources
        part_q_idx%alphaf = 1
        part_q_idx%num = 1
        call s_next_idx_range(part_q_idx%alpha_p_up, two_way .or. qs_fluct, num_dims, part_q_idx%num)
        call s_next_idx_range(part_q_idx%alpha_p_up_squared, qs_fluct, num_dims, part_q_idx%num)
        call s_next_idx_range(part_q_idx%Sm, two_way, num_dims, part_q_idx%num)
        part_q_idx%SE = merge(part_q_idx%num + 1, 0, two_way)
        part_q_idx%num = max(part_q_idx%num, part_q_idx%SE)

        ! Cell fields for the particle forces and sources
        part_field_idx%num = 0
        call s_next_idx_range(part_field_idx%dP, particle_params%pressure_gradient_force .or. added_mass, num_dims, &
                              & part_field_idx%num)
        call s_next_idx_range(part_field_idx%drho, added_mass, num_dims, part_field_idx%num)
        call s_next_idx_range(part_field_idx%du, added_mass, num_dims**2, part_field_idx%num)
        call s_next_idx_range(part_field_idx%dalphaf, two_way, num_dims, part_field_idx%num)
        call s_next_idx_range(part_field_idx%dalpha_p_up, two_way, num_dims, part_field_idx%num)
        part_field_idx%src_tmp = merge(part_field_idx%num + 1, 0, two_way)
        part_field_idx%dsrc_tmp = merge(part_field_idx%num + 2, 0, two_way)
        part_field_idx%num = max(part_field_idx%num, part_field_idx%dsrc_tmp)

        $:GPU_UPDATE(device='[part_q_idx, part_field_idx]')

    contains

        !> Next len indices after num when used, else the empty range after num; advances num.
        subroutine s_next_idx_range(bounds, used, len, num)

            type(idx_bounds_info), intent(out) :: bounds
            logical, intent(in)                :: used
            integer, intent(in)                :: len
            integer, intent(inout)             :: num

            bounds%beg = num + 1
            bounds%end = num + merge(len, 0, used)
            num = bounds%end

        end subroutine s_next_idx_range

    end subroutine s_initialize_particle_idx

    !> Initializes parallel infrastructure
    impure subroutine s_initialize_parallel_io

        ! proc_coords/start_idx/mpiiofs/mpi_info_int setup moved into the shared routine
        call s_initialize_parallel_io_common

        ! #1290: per-rank physical comm-domain bounds for Lagrangian-bubble exchange
        @:ALLOCATE(pcomm_coords(1:num_dims))

    end subroutine s_initialize_parallel_io

    !> Module deallocation and/or disassociation procedures
    impure subroutine s_finalize_global_parameters_module

        ! Deallocating the variables bookkeeping the indexes of any viscous fluids and any pairs of fluids whose interfaces
        ! supported effects of surface tension

        if (allocated(Re_idx)) then
            @:DEALLOCATE(Re_idx)
        end if

        ! Non-Newtonian viscosity arrays (always allocated)
        @:DEALLOCATE(is_non_newtonian, nn_model_arr)
        @:DEALLOCATE(hb_tau0, hb_K, hb_nn, hb_m_arr)
        @:DEALLOCATE(hb_mu_min, hb_mu_max)
        @:DEALLOCATE(cy_mu0_arr, cy_muinf_arr, cy_lambda_arr, cy_a_arr, cy_n_arr)
        @:DEALLOCATE(nn_mu_max_arr)
        @:DEALLOCATE(fluid_inv_re)

        if (bubbles_euler) then
            @:DEALLOCATE(ptil)
            @:DEALLOCATE(qbmm_idx%rs, qbmm_idx%vs, qbmm_idx%ps, qbmm_idx%ms)
            if (qbmm) then
                @:DEALLOCATE(qbmm_idx%moms, qbmm_idx%fullmom)
            end if
        end if

        @:DEALLOCATE(pcomm_coords)

        ! Shared: deallocate proc_coords and start_idx
        call s_finalize_global_parameters_common

        deallocate (MPI_IO_DATA%var, MPI_IO_DATA%view)

        if (ib) MPI_IO_IB_DATA%var%sf => null()
        if (allocated(local_ib_patch_ids)) deallocate (local_ib_patch_ids)

        if (allocated(neighbor_ranks)) then
            @:DEALLOCATE(neighbor_ranks)
        end if

        ! Deallocating grid variables for the x-, y- and z-directions
        @:DEALLOCATE(x_cb, x_cc, dx)

        if (n == 0) return
        @:DEALLOCATE(y_cb, y_cc, dy)

        if (p == 0) return
        @:DEALLOCATE(z_cb, z_cc, dz)

    end subroutine s_finalize_global_parameters_module

end module m_global_parameters
