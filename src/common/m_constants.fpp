!>
!! @file
!! @brief Contains constant values used throughout the code(s).

!> @brief Compile-time constant parameters: default values, tolerances, and physical constants
module m_constants

    use m_precision_select

    character, parameter :: dflt_char = ' '             !< Default string value
    real(wp), parameter  :: dflt_real = -1.e6_wp        !< Default real value
    real(wp), parameter  :: sgm_eps = 1.e-16_wp         !< Segmentation tolerance
    real(wp), parameter  :: Chem_Tolerance = 1.e-16_wp  !< Speed of Sound Tolerance in Chemistry
    real(wp), parameter  :: small_alf = 1.e-11_wp       !< Small alf tolerance
    real(wp), parameter  :: pi = 3.141592653589793_wp   !< Pi
    real(wp), parameter  :: verysmall = 1.e-12_wp       !< Very small number
    !> Residual modulus fraction below which a damaged state's elastic energy is dropped (cont_damage)
    real(wp), parameter :: damage_energy_cutoff = 1.e-3_wp
    !> Temperature window the immersed-boundary reacting-surface state is kept inside. It is the range the NASA polynomials behind
    !! the thermodynamic evaluations are fitted over -- 200 K is the T_low of every species in the mechanisms shipped with the
    !! reacting-surface example -- so it is where those fits mean anything. Shared by the surface Newton solve, which searches
    !! inside it, the ghost reconstruction, which will not extrapolate out of it, and the case checker, which rejects a prescribed
    !! wall temperature outside it.
    real(wp), parameter :: T_surface_min = 200._wp
    real(wp), parameter :: T_surface_max = 5000._wp
    real(wp), parameter :: sigma_sb = 5.670374419e-8_wp  !< Stefan-Boltzmann constant [W/m^2/K^4]
    real(wp), parameter :: T_cond_unset = -huge(1._wp)   !< ghost_point%T_cond of a ghost whose conduction uses its own T

    !> Reals per IB in restart_data/ib_state: time, force(3), torque(3), vel(3), angular_vel(3), angles(3), centroid(3), radius,
    !! Twall, ib_mass_relax bank. Twall carries a thermal_bc = 3 body's evolving temperature across a restart; the bank is the
    !! body's unreturned gas mass (patch_ib%mass_bank, held by the owner).
    integer, parameter :: ib_state_nfields = 22
    !> Radius cutoff to avoid division by zero for 3D spherical harmonic patch (geometry 14)
    real(wp), parameter :: small_radius = 1.e-32_wp
    integer, parameter  :: num_stcls_min = 5    !< Minimum # of stencils
    integer, parameter  :: path_len = 400       !< Maximum path length
    integer, parameter  :: name_len = 50        !< Maximum name length
    integer, parameter  :: dflt_int = -100      !< Default integer value
    integer, parameter  :: fourier_rings = 5    !< Fourier filter ring limit
    integer, parameter  :: num_fluids_max = 10  !< Maximum number of fluids in the simulation
    integer, parameter  :: num_dims_max = 3     !< Maximum number of spatial dimensions

    ! amdflang cannot size locals/dummies of device routines with runtime bounds (num_fluids, num_dims, nb), and IGC on Intel
    ! GPUs miscompiles them, so the FIXED_BOUNDS branches without case optimization fall back to these fixed extents.
    ! Exceeding them under-sizes the arrays.
    integer, parameter :: amd_num_fluids_max = 3   !< num_fluids extent of FIXED_BOUNDS arrays without case optimization
    integer, parameter :: amd_nb_max = 3           !< nb (bubble bin) extent of FIXED_BOUNDS arrays without case optimization
    integer, parameter :: num_probes_max = 64      !< Maximum number of flow probes in the simulation
    integer, parameter :: num_patches_max = 10     !< Maximum number of IC patches
    integer, parameter :: num_ib_airfoils_max = 5  !< Maximum number of ib_airfoil instances
    !> Immersed-boundary geometry ids (patch_ib%geometry). They differ from the patch_icpp ids (e.g. 4 is the airfoil here and the
    !! swept line there).
    integer, parameter :: ib_circle = 2, ib_rectangle = 3, ib_airfoil_2d = 4, ib_model_2d = 5, ib_ellipse = 6
    integer, parameter :: ib_sphere = 8, ib_cuboid = 9, ib_cylinder = 10, ib_airfoil_3d = 11, ib_model_3d = 12, ib_ellipsoid = 13
    !> Initial-condition patch geometry ids (patch_icpp%geometry)
    integer, parameter :: icpp_line_segment = 1, icpp_circle = 2, icpp_rectangle = 3, icpp_sweep_line = 4, icpp_ellipse = 5
    integer, parameter :: icpp_isentropic_vortex = 6  !< retired
    integer, parameter :: icpp_sphere = 8, icpp_cuboid = 9, icpp_cylinder = 10, icpp_sweep_plane = 11, icpp_ellipsoid = 12
    integer, parameter :: icpp_2d_modal = 13, icpp_spherical_harmonic = 14, icpp_bubble_pulse = 16, icpp_spiral = 17
    integer, parameter :: icpp_varcircle = 18, icpp_3d_varcircle = 19, icpp_taylor_green = 20, icpp_model = 21, icpp_airfoil = 22
    integer, parameter :: icpp_retired(3) = [icpp_isentropic_vortex, 7, 15]
    !> Geometries whose boundary can be smoothed (smoothen)
    integer, parameter :: icpp_smoothable(11) = [icpp_circle, icpp_rectangle, icpp_sweep_line, icpp_ellipse, icpp_sphere, &
                                          & icpp_cuboid, icpp_cylinder, icpp_sweep_plane, icpp_ellipsoid, icpp_2d_modal, &
                                          & icpp_spherical_harmonic]
    integer, parameter :: num_stl_models_max = 10
    !> Maximum number of immersed boundary patches (legacy, not used for patch_ib sizing)
    !> Fixed capacity of patch_ib (namelist patches + local particle bed subset after reduction)
    integer, parameter  :: num_ib_patches_max_namelist = 810000
    integer, parameter  :: num_particle_clouds_max = 10        !< Maximum number of particle bed patch specifications
    integer, parameter  :: num_radius_classes_max = 5          !< Maximum number of particle-cloud size classes
    integer, parameter  :: num_bc_patches_max = 10             !< Maximum number of boundary condition patches
    integer, parameter  :: max_2d_fourier_modes = 10           !< Max Fourier mode index for 2D modal patch (geometry 13)
    integer, parameter  :: max_sph_harm_degree = 5             !< Max degree L for 3D spherical harmonic patch (geometry 14)
    integer, parameter  :: pathlen_max = 400                   !< Maximum path length for STL/OBJ model files
    integer, parameter  :: nnode = 4                           !< Number of QBMM nodes
    integer, parameter  :: dflt_num_igr_iters = 2              !< number of iterations for IGR elliptic solve
    integer, parameter  :: dflt_num_igr_warm_start_iters = 50  !< default number of iterations for IGR elliptic solve
    real(wp), parameter :: dflt_alf_factor = 10._wp            !< scaling factor for IGR alpha
    real(wp), parameter :: K_ib = 2._wp                        !< AMR block-owner cost per IB cell, relative to a fluid cell
    !> AMR fine-level restart per-block header: region box (6) + amr_block_level (1); the writer and both readers share it.
    integer, parameter :: amr_restart_blk_hdr_ints = 7
    !> AMR restart per-block ownership record [owner + 1, m, n, p]; owner + 1 keeps rank 0 distinct from an unwritten slot under
    !! MAX.
    integer, parameter :: amr_restart_blk_own_ints = 4
    !> color function gradient magnitude at which to apply the surface tension fluxes
    real(wp), parameter :: capillary_cutoff = 1.e-6
    !> Volume fraction below which a phase counts as absent for the capillary time-step limit
    real(wp), parameter :: capillary_alpha_min = 1.e-3_wp
    !> Spatial support width of acoustic source, used in s_source_spatial
    real(wp), parameter :: acoustic_spatial_support_width = 2.5_wp
    real(wp), parameter :: dflt_vcfl_dt = 100._wp  !< value of vcfl_dt when viscosity is off for computing adaptive timestep size
    !> The constant to scale the spectral level at the lower frequency bound
    real(wp), parameter :: broadband_spectral_level_constant = 20._wp
    !> The spectral level constant to correct the magnitude at each frequency to ensure the source is overall broadband
    real(wp), parameter :: broadband_spectral_level_growth_rate = 10._wp
    ! Interface compression (THINC)
    real(wp), parameter :: dflt_ic_eps = 1e-4_wp        !< Ensure compression is only applied to surface cells in THINC
    real(wp), parameter :: dflt_ic_beta = 1.6_wp        !< Sharpness parameter's default value used in THINC
    real(wp), parameter :: moncon_cutoff = 1e-8_wp      !< Monotonicity constraint's limiter to prevent extremas in THINC
    real(wp), parameter :: mthinc_align_tol = 1.e-8_wp  !< Grid aligned snap tolerance for MTHINC normals
    ! Chemistry
    real(wp), parameter :: dflt_T_guess = 1200._wp  !< Default guess for temperature (when a previous value is not available)

    ! IBM+STL interpolation constants
    integer, parameter  :: num_ray = 20                        !< Default number of rays traced per cell
    real(wp), parameter :: ray_tracing_threshold = 0.9_wp      !< Threshold above which the cell is marked as the model patch
    real(wp), parameter :: threshold_vector_zero = 1.e-10_wp   !< Threshold to treat the component of a vector to be zero
    real(wp), parameter :: threshold_edge_zero = 1.e-10_wp     !< Threshold to treat two edges to be overlapped
    real(wp), parameter :: initial_distance_buffer = 1.e12_wp  !< Initialized levelset distance for the shortest path pair algorithm
    ! Lagrange bubbles constants
    integer, parameter  :: mapCells = 3  !< Number of cells around the bubble where the smoothening function will have effect
    real(wp), parameter :: R_uni = 8314._wp  !< Universal gas constant - J/kmol/K
    integer, parameter  :: lag_io_vars = 21  !< Number of variables per particle for MPI_IO
    integer, parameter  :: num_lag_bubble_input_vars = 8  !< Columns per bubble in the EL bubble input file
    integer, parameter  :: num_lag_particle_input_vars = 7  !< Columns per particle in the EL particle input file

    ! Lagrange particles constants
    integer, parameter :: Ncells_proj = 3                     !< Cells per direction the Gaussian kernel projects onto
    integer, parameter :: mapCells_loc = (Ncells_proj - 1)/2  !< Gaussian kernel half-width M
    !> Gaussian kernel decay rate, so the kernel falls to 1e-4 at M + 1 cells
    real(wp), parameter :: kernel_alpha = 4._wp*log(10._wp)/real(mapCells_loc + 1, wp)**2
    integer, parameter  :: seed_kind = selected_int_kind(18)  !< 64-bit state of s_prng_splitmix32
    real(wp), parameter :: tiny_positive = 1.e-30_wp          !< Keeps divisions and log() finite for vanishing arguments
    real(wp), parameter :: node_coincidence_tol = 1.e-10_wp   !< Distance, in cell widths, at which a particle sits on a node
    !> Volume-fraction cap in the radial distribution, below its singularity at 0.64356
    real(wp), parameter :: phi_chi_max = 0.64_wp
    !> Force terms reported when a particle force is not finite, indexed by the force_status of s_get_particle_force
    character(len=*), parameter :: force_term_names(5) = [character(len=24)::'quasi-steady drag','pressure gradient', &
              & 'added mass', 'drag fluctuation', 'heat transfer']

    ! Strang Splitting constants
    real(wp), parameter :: dflt_adap_dt_tol = 1.e-4_wp   !< Default tolerance for adaptive step size
    integer, parameter  :: dflt_adap_dt_max_iters = 100  !< Default max iteration for adaptive step size
    ! Constants of the algorithm described by Heirer, E. Hairer, S. P.Norsett, G. Wanner, Solving Ordinary Differential Equations I,
    ! Chapter II.4 to choose the initial time step size for the adaptive time stepping routine
    real(wp), parameter :: threshold_first_guess = 1.e-5_wp    !< Threshold for initial step size estimate
    real(wp), parameter :: threshold_second_guess = 1.e-15_wp  !< Threshold for refined step size estimate
    real(wp), parameter :: scale_first_guess = 1.e-3_wp        !< Scale factor for initial step size
    real(wp), parameter :: scale_guess = 1.e-2_wp              !< Scale factor for step size adjustment
    real(wp), parameter :: small_guess = 1.e-6_wp              !< Minimum initial step size

    ! Relativity
    !> Max Newton-Raphson iterations for relativistic primitive recovery
    integer, parameter :: relativity_cons_to_prim_max_iter = 100

    ! Linear congruential pseudo-random number generator parameters
    integer, parameter  :: modulus = 2**30 - 1     !< PRNG modulus
    integer, parameter  :: multiplier = 1664525    !< PRNG multiplier
    integer, parameter  :: increment = 1013904223  !< PRNG increment
    integer, parameter  :: amplifier = 3**13       !< PRNG amplifier for mixing
    real(wp), parameter :: decimal_trim = 1.e5_wp  !< PRNG decimal truncation factor

    ! System constants
    integer, parameter :: CASE_FILE_ERROR_CODE = 22  !< Exit code for case file validation errors
    !> Coarsening factor per direction for down-sampled restart data. Fixed at 3 by the 3x3x3 averaging stencil in s_downsample_data
    !! and the interpolation in s_upsample_data, so changing it alone is not enough.
    integer, parameter :: down_sample_factor = 3

    ! Boundary condition enumeration Abbreviations CHAR - Characteristic NR - Non-reflecting SUB - subsonic SUP - supersonic FF -
    ! Force-free CP - Constant pressure
    integer, parameter :: BC_PERIODIC = -1
    integer, parameter :: BC_REFLECTIVE = -2
    integer, parameter :: BC_GHOST_EXTRAP = -3
    integer, parameter :: BC_RIEMANN_EXTRAP = -4
    integer, parameter :: BC_CHAR_SLIP_WALL = -5
    integer, parameter :: BC_CHAR_NR_SUB_BUFFER = -6
    integer, parameter :: BC_CHAR_NR_SUB_INFLOW = -7
    integer, parameter :: BC_CHAR_NR_SUB_OUTFLOW = -8
    integer, parameter :: BC_CHAR_FF_SUB_OUTFLOW = -9
    integer, parameter :: BC_CHAR_CP_SUB_OUTFLOW = -10
    integer, parameter :: BC_CHAR_SUP_INFLOW = -11
    integer, parameter :: BC_CHAR_SUP_OUTFLOW = -12
    integer, parameter :: BC_NULL = -13
    integer, parameter :: BC_AXIS = -14
    integer, parameter :: BC_SLIP_WALL = -15
    integer, parameter :: BC_NO_SLIP_WALL = -16
    integer, parameter :: BC_DIRICHLET = -17

    !> Equation of state per fluid (eos_stiffened_gas, eos_ideal_gas, eos_mie_gruneisen, eos_jwl, eos_vinet) is generated from
    !! EOS_FAMILIES in toolchain/mfc/params/eos_families.py; see generated_constants.fpp below.
    integer, parameter  :: eos_rk4_steps = 8  !< fixed-step RK4 along a phasic isentrope or a reference temperature
    integer, parameter  :: ode_isentrope = 1, ode_reference_temperature = 2  !< the two ODEs s_rk4 integrates
    integer, parameter  :: eos_isentrope_max_iter = 16  !< Newton cap for a density on a phasic isentrope
    real(wp), parameter :: eos_isentrope_rtol = 1.e4_wp*epsilon(1._wp)  !< relative density step at which that Newton stops

    ! Projection method
    real(wp), parameter :: proj_ramp_default = 1.1_wp  !< Growth cap for the projection's adaptive step when ramp_ratio is unset
    ! Projection-method multigrid (m_multigrid*)
    integer, parameter  :: mg_maxlev = 24                  !< Max multigrid levels
    integer, parameter  :: mg_bottom_max = 128             !< Max cells of a densely factored bottom level
    real(wp), parameter :: mg_kcycle_skip_ratio = 0.25_wp  !< K-cycle skips its second step once the residual falls by this
    !> Helmholtz-to-Laplacian ratio that halves the coarse-correction scale's excess
    real(wp), parameter :: mg_omega_ratio_half = 0.02_wp
    real(wp), parameter :: mg_res_floor = 1.e2_wp*epsilon(1._wp)  !< PCG residual round-off floor, relative to the right-hand side
    real(wp), parameter :: mg_bottom_cg_tol = 1.e-12_wp           !< CG bottom-solve tolerance, relative to its right-hand side
    ! What a multigrid side does in a ghost exchange
    integer, parameter :: mg_side_none = 0    !< No neighbor
    integer, parameter :: mg_side_pack = 1    !< Pack for another rank
    integer, parameter :: mg_side_unpack = 2  !< Unpack from another rank (a packed side, on unpack)
    integer, parameter :: mg_side_self = 3    !< Periodic seam this rank owns alone, copied in place
    ! Planes normal to a direction in the projection's plane_bounds
    integer, parameter :: proj_plane_ghost_lo = -1  !< Ghost before the first cell
    integer, parameter :: proj_plane_first = 0      !< First cell
    integer, parameter :: proj_plane_last = 1       !< Last cell
    integer, parameter :: proj_plane_ghost_hi = 2   !< Ghost past the last cell

    ! Synthetic turbulence array size limits
    integer, parameter :: num_synth_shells_max = 50  !< Max energy shells for synthetic turbulence
    integer, parameter :: num_turb_sources_max = 10  !< Max Gaussian forcing zones for synthetic turbulence

    ! Named values for enumerated case parameters (e.g. riemann_solver_hllc).
    ! AUTO-GENERATED from "names" in toolchain/mfc/params/definitions.py.
    #:include 'generated_constants.fpp'
end module m_constants
