"""
Parameter Descriptions.

Manual descriptions for simple parameters + pattern-based auto-generation for indexed params.
Descriptions extracted from docs/documentation/case.md where available.
"""

import re

# Manual descriptions for simple parameters (from docs/documentation/case.md)
DESCRIPTIONS = {
    # Computational domain
    "m": "Number of grid cells in the x-direction",
    "n": "Number of grid cells in the y-direction",
    "p": "Number of grid cells in the z-direction",
    "x_domain%beg": "Beginning of the x-direction domain",
    "x_domain%end": "End of the x-direction domain",
    "y_domain%beg": "Beginning of the y-direction domain",
    "y_domain%end": "End of the y-direction domain",
    "z_domain%beg": "Beginning of the z-direction domain",
    "z_domain%end": "End of the z-direction domain",
    "cyl_coord": "Enable cylindrical coordinates (2D: axisymmetric, 3D: cylindrical)",
    "stretch_x": "Enable grid stretching in the x-direction",
    "stretch_y": "Enable grid stretching in the y-direction",
    "stretch_z": "Enable grid stretching in the z-direction",
    "a_x": "Rate of grid stretching in the x-direction",
    "a_y": "Rate of grid stretching in the y-direction",
    "a_z": "Rate of grid stretching in the z-direction",
    "x_a": "Start of stretching in negative x-direction",
    "x_b": "Start of stretching in positive x-direction",
    "y_a": "Start of stretching in negative y-direction",
    "y_b": "Start of stretching in positive y-direction",
    "z_a": "Start of stretching in negative z-direction",
    "z_b": "Start of stretching in positive z-direction",
    "loops_x": "Number of times to apply grid stretching in x",
    "loops_y": "Number of times to apply grid stretching in y",
    "loops_z": "Number of times to apply grid stretching in z",
    # Time stepping
    "dt": "Time step size",
    "t_step_start": "Starting time step index",
    "t_step_stop": "Ending time step index",
    "t_step_save": "Time step interval for saving data",
    "t_step_print": "Time step interval for printing info",
    "t_stop": "Simulation stop time",
    "t_save": "Time interval for saving data",
    "time_stepper": "Time integration scheme",
    "cfl_adap_dt": "Enable adaptive time stepping based on CFL",
    "cfl_const_dt": "Use constant CFL for time stepping",
    "cfl_target": "Target CFL number for adaptive time stepping",
    "adap_dt": "Enable adaptive time stepping",
    "adap_dt_tol": "Tolerance for adaptive time stepping",
    "adap_dt_max_iters": "Maximum iterations for adaptive time stepping",
    # Model equations
    "model_eqns": "Model equations",
    "num_fluids": "Number of fluid components",
    "num_patches": "Number of initial condition patches",
    "mpp_lim": "Clip volume fractions to [0, 1] in the mixture EOS (breaks interface pressure equilibrium)",
    "mixture_err": "Enable mixture error checking",
    "alt_soundspeed": "Use alternative sound speed formulation",
    # WENO reconstruction
    "weno_order": "Order of WENO reconstruction",
    "weno_eps": "WENO epsilon parameter for smoothness",
    "mapped_weno": "Enable mapped WENO scheme",
    "wenoz": "Enable WENO-Z scheme",
    "wenoz_q": "WENO-Z power parameter",
    "teno": "Enable TENO scheme",
    "teno_CT": "TENO cutoff parameter",
    "mp_weno": "Enable monotonicity-preserving WENO",
    "weno_Re_flux": "Enable WENO for viscous fluxes",
    "weno_Re_flux_compact": "With weno_Re_flux, take the face-normal viscous velocity gradient as the difference across the face (default T in Cartesian coordinates)",
    "weno_avg": "Enable WENO averaging",
    "null_weights": "Allow null WENO weights",
    # MUSCL reconstruction
    "recon_type": "Reconstruction type",
    "muscl_order": "Order of MUSCL reconstruction",
    "muscl_lim": "MUSCL limiter type",
    "muscl_char": "Limit MUSCL slopes of pressure, normal velocity and partial densities in characteristic variables",
    # Riemann solver
    "riemann_solver": "Riemann solver",
    "wave_speeds": "Wave speed estimates",
    "avg_state": "Average state for Riemann solver",
    "low_Mach": "Low Mach number correction",
    "surface_tension_model": "Surface tension model: capillary stress (1) or balanced-force CSF (2)",
    "curvature_cap": "Largest interface curvature times the local cell width; the capillary force is capped above it",
    # Boundary conditions
    "bc_x%beg": "Boundary condition at x-begin (-1=periodic, -2=reflective, -3=symmetric, etc.)",
    "bc_x%end": "Boundary condition at x-end",
    "bc_y%beg": "Boundary condition at y-begin",
    "bc_y%end": "Boundary condition at y-end",
    "bc_z%beg": "Boundary condition at z-begin",
    "bc_z%end": "Boundary condition at z-end",
    "num_bc_patches": "Number of boundary condition patches",
    # Physics models
    "bubbles_euler": "Enable Euler-Euler bubble model",
    "bubbles_lagrange": "Enable Lagrangian bubble tracking",
    "particles_lagrange": "Enable Lagrangian particle tracking",
    "bubble_model": "Bubble dynamics model",
    "polytropic": "Enable polytropic gas behavior for bubbles",
    "polydisperse": "Enable polydisperse bubble distribution",
    "nb": "Number of bubble bins for polydisperse model",
    "qbmm": "Enable quadrature-based moment method",
    "R0ref": "Reference bubble radius",
    "Ca": "Cavitation number",
    "Web": "Weber number",
    "Re_inv": "Inverse Reynolds number",
    "viscous": "Enable viscous effects",
    "hypoelasticity": "Enable hypoelastic model",
    "riemann_hypo_ADC": "Enable hypo anti-diffusion correction for HLLC/HLLD",
    "ADC_kappa": "ADC sensor scaling parameter",
    "hypo_hll_interface_rhs": "HLL uses interface-consistent hypo RHS",
    "hll_u_interface": "HLL Method 2 (u-interface) selector",
    "surface_tension": "Enable surface tension effects",
    "chemistry": "Enable chemical reactions",
    "reactive_burn": "Enable condensed-phase reactive burn (programmed pressure burn on the multi-fluid model)",
    "mhd": "Enable magnetohydrodynamics",
    "hyper_cleaning": "Enable hyperbolic divergence cleaning for MHD",
    "hyper_cleaning_speed": "Wave speed for hyperbolic divergence cleaning",
    "hyper_cleaning_tau": "Damping time constant for hyperbolic divergence cleaning",
    "relativity": "Enable special relativity",
    # Output
    "run_time_info": "Output run-time information",
    "prim_vars_wrt": "Write primitive variables",
    "rank_time_wrt": "Print the per-phase wall-time budget of the AMR step and the AMR instrument reports",
    "amr": "Block-structured AMR: refined blocks (ratio 2 or 4, one or more levels) with gradient-based dynamic regrid and conservative coupling with refluxing.",
    "amr_block_beg": "Refined-block start cell index per axis (level-0 index space; 0-based, inclusive). Required when amr = T",
    "amr_block_end": "Refined-block end cell index per axis (level-0 index space; 0-based, inclusive; block covers beg..end). Required when amr = T",
    "amr_regrid_int": "Steps between AMR regrid events (0 = static block)",
    "amr_place_owner": "Place each refined block on the rank owning most of the coarse cells under it (load-capped at 5% above the mean) instead of the cost-weighted SFC cut",
    "amr_tag_abs": "Tag on the largest absolute density face jump (AMReX/PeleC dengrad) instead of the relative central difference; amr_tag_eps is then a density",
    "amr_tag_var": "Tags on: 1 density, 2 volume fraction of fluid 1, 3 speed, 4 pressure, 5 vorticity times dx, 6 temperature, 7 mass fraction of species amr_tag_species (3, 7 need amr_tag_abs)",
    "amr_tag_species": "Species index (1 to the mechanism's species count) whose mass fraction is tagged with amr_tag_var = 7",
    "amr_tag_eps": "Density-gradient tagging threshold: a cell is tagged when max over axes of |rho(i+1)-rho(i-1)|/(2 rho_i) exceeds it (dimensionless; halves per grid-doubling for a smooth field)",
    "amr_buf": "Coarse-cell padding around tagged cells when regridding",
    "amr_snap": "Regrid hysteresis in coarse cells per face: a new box this close to a live same-level block takes its box (0 = off)",
    "amr_subcycle": "Time subcycling: each refined level takes amr_ref_ratio steps per step of its parent (dt is the level-0 step); default F advances every level at dt",
    "amr_prolong": "Fine ghost and regrid-seed prolongation: 1 (default) minmod-limited linear, 2 conservative quartic with an MC-limited linear fallback near discontinuities",
    "amr_device_pack": "Pack/unpack the per-stage coarse-patch gather (F1/F2) as ONE fused device kernel per family per stage over the plan's flat transfer list, not one launch per transfer",
    "amr_max_blocks": "Number of fixed refined-block slots preallocated for multi-block AMR (each sized max-block; N slots ~ N x device memory)",
    "amr_max_grid_size": "Absolute cap on a refined block's coarse-cell extent per dim; 0 (default): half the rank subdomain, tiled at regrid (down to 16) to one block per rank",
    "amr_max_level": "Maximum AMR refinement depth (refined levels above L0); >= 1, default 1. Static (amr_regrid_int=0): one block per level, any depth (2 with ib); dynamic regrid (>0): any depth",
    "amr_cluster_eff": "Berger-Rigoutsos min tag efficiency (tagged/total) a clustered block box must reach before splitting stops (0 < eff <= 1)",
    "amr_blocking_factor": "Minimum block-box extent in coarse cells the Berger-Rigoutsos bisection may produce; stops over-generation (>= 1, default 1 = none)",
    "amr_ref_ratio": "AMR refinement ratio between coarse and fine levels (2 or 4; default 2; 4 needs amr_prolong = 1)",
    "cons_vars_wrt": "Write conservative variables",
    "probe_wrt": "Write probe data",
    "parallel_io": "Enable parallel I/O",
    "file_per_process": "Write separate file per MPI process",
    "format": "Output format",
    "precision": "Output precision",
    "schlieren_wrt": "Write schlieren images",
    "rho_wrt": "Write density field",
    "pres_wrt": "Write pressure field",
    "vel_wrt": "Write velocity field",
    "E_wrt": "Write energy field",
    "gamma_wrt": "Write gamma field",
    "alpha_wrt": "Write volume fraction field",
    "alpha_rho_wrt": "Write partial density field",
    "c_wrt": "Write sound speed field",
    "T_wrt": "Write each fluid's temperature (needs cv > 0)",
    "omega_wrt": "Write vorticity field",
    "cf_wrt": "Write color function field",
    # Immersed boundaries
    "ib": "Enable immersed boundary method",
    "ib_force_wrt": "Record the immersed-boundary force history to D/ib_forces.dat (default off)",
    "ib_heat_wrt": "Record each immersed body's mass loss and heat exchange rates to D/ib_heat.dat (default off)",
    "ib_surface_wrt": "Write per-surface-point wall temperature and gasified mass flux of the non-injecting IBs of a chemistry run to D/ib_surface_<rank>_<save>.dat (default off)",
    "ib_force_stride": "Write the per-step immersed-boundary force record every N steps (default 1)",
    "num_ibs": "Number of immersed boundary patches",
    "num_stl_models": "Number of STL/OBJ model entries in the stl_models array",
    "num_particle_clouds": "Number of particle cloud specifications to generate immersed boundaries or Euler-Lagrange bubbles from",
    "ib_neighborhood_radius": "Neighborhood radius in ranks for IB awareness",
    "num_local_ibs_max": "Capacity of the per-rank immersed-boundary arrays (owned plus neighboring bodies, default 30000)",
    "many_ib_patch_parallelism": "Parallelize over IB patches instead of grid cells (better for many small patches)",
    "ib_second_order_vel": "Extrapolate IB ghost-point velocity linearly through the boundary intercept (second order)",
    "ib_ip_min_dist": "Minimum boundary-to-image-point distance in local cell widths for ib_second_order_vel",
    "ib_flux_wall": "Fixed immersed boundaries: fluid|body face mass, species and energy fluxes are the wall's own (surface rates; none for a no-slip, non-blowing inert body)",
    "ib_mass_relax": "Immersed-boundary mass conservation: N > 0 returns each body's spurious gas mass over about N steps; 0 off; -1 (default) auto: 30 for a moving body, else 0",
    "ib_slip_ccst": "Slip immersed boundaries: isentropic ghost density and total-enthalpy tangential speed (curvature-corrected symmetry technique)",
    "ib_wall_order": "Immersed-boundary wall treatment: 1 wall-value ghost fill, 2 two-probe quadratic wall-normal ghost velocity at no-slip walls (default; 1 with ib_second_order_vel)",
    "ib_visc_compact": "Compact velocity gradients on the viscous faces next to an immersed body when weno_Re_flux is on (default T)",
    "ib_uncover_fill": "A cell a moving immersed boundary uncovers takes the mean density, species and pressure of its fluid neighbours instead of its stale ghost state (off by default)",
    "wall_column_dt_frac": "Wall columns: largest fraction of a near-wall cell's heat span one step's column drain may take (time-step limit WCOL; default 0.1)",
    "ib_ip_interp": "Image-point interpolation: 1 inverse-distance weights over 2x2(x2) cells, 2 triangular-shaped-cloud weights over 3x3(x3) cells (default; 1 with ib_second_order_vel)",
    # Acoustic sources
    "acoustic_source": "Enable acoustic source terms",
    "num_source": "Number of acoustic sources",
    # Probes
    "num_probes": "Number of probe points",
    # MPI/GPU
    "rdma_mpi": "Enable RDMA for MPI communication (GPUs)",
    # Misc
    "case_dir": "Case directory path",
    "files_dir": "The relative path to the directory containing the extrusion IC files",
    "file_extension": "The last 6 digits of the extrusion files prim.XX.YY.123456.dat",
    "cantera_file": "Cantera mechanism file for chemistry",
    "surface_cantera_file": "Cantera mechanism file for heterogeneous surface chemistry",
    "surface_phase": "Cantera interface phase name for heterogeneous surface chemistry",
    "old_grid": "Use grid from previous simulation",
    "old_ic": "Use initial conditions from previous simulation",
    "t_step_old": "Time step to restart from",
    "fd_order": "Finite difference order for gradients",
    # Additional simple params
    "thermal": "Thermal model selection",
    "relax_model": "Relaxation model type",
    "igr_order": "Implicit gradient reconstruction order",
    "poly_sigma": "Polydisperse distribution standard deviation",
    "sigma": "Surface tension coefficient",
    "Bx0": "Background magnetic field in x-direction",
    "relax": "Enable relaxation terms",
    "adv_n": "Enable advection of number density",
    "cont_damage": "Enable continuum damage model",
    "igr": "Enable implicit gradient reconstruction",
    "proj_method": "Enable the all-Mach pressure projection, which removes the acoustic time-step limit",
    "proj_tol": "Projection pressure-solve tolerance, relative to the initial residual",
    "proj_max_iters": "Maximum iterations of the projection pressure solve",
    "proj_mg_omega": "Multigrid coarse-grid correction scale of the projection pressure solve at low Mach; eased toward 1 per level as compressibility dominates",
    "proj_mg_sweeps": "Symmetric red-black smoothing sweeps per multigrid level in the projection pressure solve",
    "proj_mg_kcycle": "Pressure-solve multigrid levels between Krylov (K-cycle) coarse corrections; 0 for V-cycles, -1 V-cycles when truncated, else by rank count",
    "proj_mg_k_ranks": "Rank count at and above which proj_mg_kcycle = -1 uses K-cycles (every 2 levels) in untruncated solves",
    "proj_mg_bottom": "Pressure-solve multigrid bottom solve: 1 exact, 2 V-cycle, -1 by rank count",
    "proj_mg_cg_ranks": "Largest rank count proj_mg_bottom = -1 solves exactly, with V-cycles",
    "proj_mg_trunc": "Stop the pressure-solve multigrid at the first level whose spacing spans this many screening lengths (c*dt); 0 never",
    "proj_lag_corr": "Projection stage-lag correction: 0 off, 1 partial densities and volume fractions, 2 also momentum",
    "proj_woods_modulus": "Six-equation model under the projection: solve with Wood's (relaxed) modulus instead of the frozen sum(alpha_k K_k)",
    "proj_max_acfl": "Cap on the CFL-derived projection time step, as a multiple of the explicit acoustic one (0: no cap)",
    "down_sample": "Enable output downsampling",
    "perturb_flow_fluid": "Fluid index for flow perturbation",
    "perturb_sph_fluid": "Fluid index for spherical perturbation",
    "dist_type": "Distribution type for polydisperse bubbles",
    "mixlayer_perturb_nk": "Number of perturbation modes for mixing layer",
    "elliptic_smoothing_iters": "Number of elliptic smoothing iterations",
    "mixlayer_vel_coef": "Velocity coefficient for mixing layer",
    "mixlayer_perturb_k0": "Base wavenumber for mixing layer perturbation",
    "perturb_flow_mag": "Magnitude of flow perturbation",
    "fluid_rho": "Reference fluid density",
    "sigR": "Bubble radius standard deviation",
    "sigV": "Bubble velocity standard deviation",
    "rhoRV": "Bubble radius-velocity correlation",
    "mixlayer_vel_profile": "Enable mixing layer velocity profile",
    "mixlayer_perturb": "Enable mixing layer perturbation",
    "perturb_flow": "Enable flow perturbation",
    "perturb_sph": "Enable spherical perturbation",
    "cfl_dt": "Enable CFL-based time stepping",
    "elliptic_smoothing": "Enable elliptic smoothing",
    "simplex_perturb": "Enable simplex noise perturbation",
    "n_start_old": "Starting index from previous simulation",
    "palpha_eps": "Volume fraction epsilon for pressure relaxation",
    "ptgalpha_eps": "Volume fraction epsilon for PTG relaxation",
    "pi_fac": "Pi infinity factor",
    "n_start": "Starting time step index",
    "tau_star": "Non-dimensional relaxation time",
    "cont_damage_s": "Continuum damage shape parameter",
    "alpha_bar": "Average volume fraction",
    "alf_factor": "Artificial viscosity factor",
    "ic_eps": "Interface compression epsilon",
    "ic_beta": "Interface compression beta",
    "igr_pres_lim": "Enable IGR pressure limiting",
    "int_comp": "Interface compression: 0=off, 1=THINC, 2=MTHINC",
    "face_bound": "Positivity bound on reconstructed face states: 0=off, 1=primitive bound (5-equation model), 2=Zhang-Shu bound (5- and 6-equation models)",
    "nv_uvm_out_of_core": "Enable NVIDIA UVM out-of-core",
    "nv_uvm_pref_gpu": "Prefer GPU for NVIDIA UVM",
    "nv_uvm_igr_temps_on_gpu": "Store IGR temporaries on GPU",
    "num_igr_iters": "Number of IGR iterations",
    "num_igr_warm_start_iters": "Number of IGR warm-start iterations",
    "igr_iter_solver": "IGR iterative solver type",
    "schlieren_alpha": "Schlieren alpha coefficient",
    "flux_lim": "Flux limiter type",
    "heat_ratio_wrt": "Write heat capacity ratio field",
    "pi_inf_wrt": "Write pi_inf field",
    "pres_inf_wrt": "Write reference pressure field",
    "qm_wrt": "Write Q-criterion field",
    "liutex_wrt": "Write Liutex vortex field",
    "sim_data": "Enable simulation data output",
    "output_partial_domain": "Enable partial domain output",
    "fft_wrt": "Enable FFT output",
    "lag_header": "Enable Lagrangian output header",
    "chem_wrt_T": "Write temperature field for chemistry",
    # Body force parameters
    "bf_x": "Enable body force in x-direction",
    "bf_y": "Enable body force in y-direction",
    "bf_z": "Enable body force in z-direction",
    "g_x": "Body force magnitude in x-direction",
    "g_y": "Body force magnitude in y-direction",
    "g_z": "Body force magnitude in z-direction",
    "k_x": "Body force wavenumber in x-direction",
    "k_y": "Body force wavenumber in y-direction",
    "k_z": "Body force wavenumber in z-direction",
    "w_x": "Body force frequency in x-direction",
    "w_y": "Body force frequency in y-direction",
    "w_z": "Body force frequency in z-direction",
    "p_x": "Body force phase in x-direction",
    "p_y": "Body force phase in y-direction",
    "p_z": "Body force phase in z-direction",
    "mean_dpdx_gain": "Gain of the mean-pressure-gradient controller (0 < G < 4/3)",
    "mean_qdot": "Uniform volumetric heat source in fluid cells [W/m^3] (initial value if mean_temp is set)",
    "mean_temp": "Target mass-averaged fluid temperature, or the mixing-cup T_m with mean_temp_wall (enables the mean_qdot controller; chemistry only)",
    "mean_temp_gain": "Gain of the mean gas temperature controller (0 < G < 4/3)",
    "mean_temp_wall": "Wall temperature T_s of a thermally developed (self-similar) state; makes the mean_temp source local",
    "bf_spatial_support": "Enable spatially supported body force (Wei & Freund, JFM 2005)",
    "spatial_bf%amp": "Spatially supported body force amplitude",
    "spatial_bf%x_centroid": "Streamwise center of the spatial forcing envelope",
    "spatial_bf%y_centroid": "Cross-stream center of the spatial forcing envelope",
    "spatial_bf%conv_vel": "Convective velocity advecting the streamwise forcing (conv_vel*t)",
    "spatial_bf%sigma": "Gaussian envelope coefficient in exp(-sigma*r^2) of the spatial forcing (larger = narrower)",
    "spatial_bf%freq": "Spatial forcing frequency ladder (per mode, 1:8)",
    "spatial_bf%phase": "Spatial forcing phase offsets (per mode, 1:8)",
    # Synthetic turbulence
    "synthetic_turbulence": "Enable synthetic turbulence forcing",
    "synth_seed": "Random seed for wave vector generation",
    "synth_n_shells": "Number of energy shells for synthetic turbulence",
    "num_turbulent_sources": "Number of Gaussian forcing zones",
    "synth_U_inf": "Advection velocity for synthetic turbulence field",
    # Output flags
    "mom_wrt": "Write momentum to database",
    "flux_wrt": "Write flux data",
    "ib_state_wrt": "Write IB state and loads data",
    # Lagrangian bubble output flags
    "lag_txt_wrt": "Write Lagrangian bubble data to text files",
    "lag_db_wrt": "Write Lagrangian bubble data to database",
    "lag_id_wrt": "Write bubble global ID",
    "lag_pos_wrt": "Write bubble position",
    "lag_pos_prev_wrt": "Write previous bubble position",
    "lag_vel_wrt": "Write bubble velocity",
    "lag_rad_wrt": "Write bubble radius",
    "lag_rvel_wrt": "Write bubble radial velocity",
    "lag_r0_wrt": "Write bubble initial radius",
    "lag_rmax_wrt": "Write bubble maximum radius",
    "lag_rmin_wrt": "Write bubble minimum radius",
    "lag_dphidt_wrt": "Write bubble volume change rate",
    "lag_pres_wrt": "Write bubble pressure",
    "lag_mv_wrt": "Write bubble vapor mass",
    "lag_mg_wrt": "Write bubble gas mass",
    "lag_betaT_wrt": "Write bubble heat transfer coefficient",
    "lag_betaC_wrt": "Write bubble mass transfer coefficient",
    "lag_voidfrac_wrt": "Write Lagrangian particle volume fraction in the host cell",
    "lag_temp_wrt": "Write Lagrangian particle temperature in K",
    # Interfacial flow parameters
    "interface_file": "Path to interface geometry data file",
    "normFac": "Offset added to the interface data (hcid 304/305)",
    "normMag": "Scale factor applied to the interface data (hcid 304/305)",
    "g0_ic": "Gravitational acceleration for the interfacial IC pressure field (hcid 304/305)",
    "p0_ic": "Reference pressure at the interface (hcid 304/305)",
    # IB collision parameters
    "coefficient_of_restitution": "Real number describing the elasticity of collisions from 0 (perfectly ineleastic) to 1 (perfectly elastic)",
    "collision_model": "Integer selecting the collision model being used. 0 for no collision. 1 for soft-sphere collisions",
    "collision_temporal_resolution": "Minimum number of adaptive time steps used to resolve collision_time while collisions are occurring",
    "collision_time": "Amount of simulation time each collision will take to resolve",
    "ramp_ratio": "Maximum factor by which the adaptive time step may grow from one time step to the next",
    "coefficient_of_friction": "coefficient of friction used in collisions",
    "ib_friction_slip_eps": "Slip speed below which collision friction ramps linearly to zero (0 = off)",
}

# Patterns for auto-generating descriptions of indexed parameters
PATTERNS = [
    # patch_icpp patterns
    (r"patch_icpp\((\d+)\)%geometry", "Geometry type for initial condition patch {0}"),
    (r"patch_icpp\((\d+)\)%x_centroid", "X-coordinate of centroid for patch {0}"),
    (r"patch_icpp\((\d+)\)%y_centroid", "Y-coordinate of centroid for patch {0}"),
    (r"patch_icpp\((\d+)\)%z_centroid", "Z-coordinate of centroid for patch {0}"),
    (r"patch_icpp\((\d+)\)%length_x", "X-dimension length for patch {0}"),
    (r"patch_icpp\((\d+)\)%length_y", "Y-dimension length for patch {0}"),
    (r"patch_icpp\((\d+)\)%length_z", "Z-dimension length for patch {0}"),
    (r"patch_icpp\((\d+)\)%radius", "Radius for patch {0}"),
    (r"patch_icpp\((\d+)\)%radii\((\d+)\)", "Radius component {1} for patch {0}"),
    (r"patch_icpp\((\d+)\)%normal\((\d+)\)", "Normal component {1} for patch {0}"),
    (r"patch_icpp\((\d+)\)%vel\((\d+)\)", "Velocity component {1} for patch {0}"),
    (r"patch_icpp\((\d+)\)%alpha\((\d+)\)", "Volume fraction of fluid {1} for patch {0}"),
    (r"patch_icpp\((\d+)\)%alpha_rho\((\d+)\)", "Partial density of fluid {1} for patch {0}"),
    (r"patch_icpp\((\d+)\)%pres", "Pressure for patch {0}"),
    (r"patch_icpp\((\d+)\)%rho", "Density for patch {0}"),
    (r"patch_icpp\((\d+)\)%gamma", "Specific heat ratio for patch {0}"),
    (r"patch_icpp\((\d+)\)%pi_inf", "Stiffness pressure for patch {0}"),
    (r"patch_icpp\((\d+)\)%smoothen", "Enable smoothing for patch {0}"),
    (r"patch_icpp\((\d+)\)%smooth_patch_id", "Patch ID to smooth against for patch {0}"),
    (r"patch_icpp\((\d+)\)%smooth_coeff", "Smoothing coefficient for patch {0}"),
    (r"patch_icpp\((\d+)\)%alter_patch\((\d+)\)", "Alter patch {1} with patch {0}"),
    (r"patch_icpp\((\d+)\)%alter_patch", "Enable patch alteration for patch {0}"),
    (r"patch_icpp\((\d+)\)%Y\((\d+)\)", "Mass fraction of species {1} for patch {0}"),
    (r"patch_icpp\((\d+)\)%tau_e\((\d+)\)", "Elastic stress component {1} for patch {0}"),
    (r"patch_icpp\((\d+)\)%Bx", "X-component of magnetic field for patch {0}"),
    (r"patch_icpp\((\d+)\)%By", "Y-component of magnetic field for patch {0}"),
    (r"patch_icpp\((\d+)\)%Bz", "Z-component of magnetic field for patch {0}"),
    (r"patch_icpp\((\d+)\)%epsilon", "Interface thickness for patch {0}"),
    (r"patch_icpp\((\d+)\)%beta", "Shape parameter beta for patch {0}"),
    (r"patch_icpp\((\d+)\)%a\((\d+)\)", "Shape coefficient a({1}) for patch {0}"),
    (r"patch_icpp\((\d+)\)%cf_val", "Color function value for patch {0}"),
    (r"patch_icpp\((\d+)\)%cv", "Specific heat at constant volume for patch {0}"),
    (r"patch_icpp\((\d+)\)%qv", "Heat of formation for patch {0}"),
    (r"patch_icpp\((\d+)\)%qvp", "Heat of formation prime for patch {0}"),
    (r"patch_icpp\((\d+)\)%hcid", "Hard-coded patch ID for patch {0}"),
    (r"patch_icpp\((\d+)\)%model_id", "Index into  stl_models array for STL/OBJ geometry patch {0}"),
    (r"patch_icpp\((\d+)\)%airfoil_id", "Index into ib_airfoil array for NACA airfoil patch {0}"),
    (r"patch_icpp\((\d+)\)%r0", "Initial bubble radius for patch {0}"),
    (r"patch_icpp\((\d+)\)%v0", "Initial bubble velocity for patch {0}"),
    (r"patch_icpp\((\d+)\)%p0", "Initial bubble pressure for patch {0}"),
    (r"patch_icpp\((\d+)\)%m0", "Initial bubble mass for patch {0}"),
    (r"patch_icpp\((\d+)\)%vel", "Velocity magnitude for patch {0}"),
    (r"patch_icpp\((\d+)\)%alpha", "Volume fraction for patch {0}"),
    (r"patch_icpp\((\d+)\)%alpha_rho", "Partial density for patch {0}"),
    (r"patch_icpp\((\d+)\)%radii", "Radii for patch {0}"),
    (r"patch_icpp\((\d+)\)%normal", "Normal direction for patch {0}"),
    (r"patch_icpp\((\d+)\)%fourier_cos\((\d+)\)", "Fourier cos mode {1} for 2D modal patch {0}"),
    (r"patch_icpp\((\d+)\)%fourier_sin\((\d+)\)", "Fourier sin mode {1} for 2D modal patch {0}"),
    (r"patch_icpp\((\d+)\)%modal_clip_r_to_min", "Clip boundary radius R(theta) to modal_r_min for 2D modal patch {0}"),
    (r"patch_icpp\((\d+)\)%modal_r_min", "Min r when clipping for 2D modal patch {0}"),
    (r"patch_icpp\((\d+)\)%modal_use_exp_form", "Use exp form for 2D modal patch {0}"),
    (r"patch_icpp\((\d+)\)%sph_har_coeff\((\d+),(-?\d+)\)", "Spherical harmonic coeff (l={1}, m={2}) for patch {0}"),
    # fluid_pp patterns
    (r"fluid_pp\((\d+)\)%eos", "Equation of state selector for fluid {0}"),
    (r"fluid_pp\((\d+)\)%gamma", "Specific heat ratio for fluid {0}"),
    (r"fluid_pp\((\d+)\)%pi_inf", "Stiffness pressure for fluid {0}"),
    (r"fluid_pp\((\d+)\)%G", "Shear modulus for fluid {0}"),
    (r"fluid_pp\((\d+)\)%cv", "Specific heat at constant volume for fluid {0}"),
    (r"fluid_pp\((\d+)\)%k_therm", "Thermal conductivity for fluid {0}"),
    (r"fluid_pp\((\d+)\)%qv", "Heat of formation for fluid {0}"),
    (r"fluid_pp\((\d+)\)%qvp", "Heat of formation prime for fluid {0}"),
    (r"fluid_pp\((\d+)\)%Re\((\d+)\)", "Reynolds number component {1} for fluid {0}"),
    (r"fluid_pp\((\d+)\)%non_newtonian", "Enable Herschel-Bulkley non-Newtonian viscosity for fluid {0}"),
    (r"fluid_pp\((\d+)\)%K", "HB consistency index for fluid {0}"),
    (r"fluid_pp\((\d+)\)%nn", "HB flow behavior index for fluid {0}"),
    (r"fluid_pp\((\d+)\)%tau0", "HB yield stress for fluid {0}"),
    (r"fluid_pp\((\d+)\)%hb_m", "Papanastasiou regularization parameter for fluid {0}"),
    (r"fluid_pp\((\d+)\)%mu_min", "Lower viscosity clamp for fluid {0}"),
    (r"fluid_pp\((\d+)\)%mu_max", "Upper viscosity clamp for fluid {0}"),
    (r"fluid_pp\((\d+)\)%mu_bulk", "Bulk viscosity (non-Newtonian) for fluid {0}"),
    (r"fluid_pp\((\d+)\)%mg_rho0", "Mie-Gruneisen reference density for fluid {0}"),
    (r"fluid_pp\((\d+)\)%mg_c0", "Mie-Gruneisen bulk sound speed c0 for fluid {0}"),
    (r"fluid_pp\((\d+)\)%mg_s", "Mie-Gruneisen Hugoniot slope s for fluid {0}"),
    (r"fluid_pp\((\d+)\)%mg_s2", "Mie-Gruneisen quadratic Hugoniot term s2 for fluid {0} (optional)"),
    (r"fluid_pp\((\d+)\)%mg_s3", "Mie-Gruneisen cubic Hugoniot term s3 for fluid {0} (optional)"),
    (r"fluid_pp\((\d+)\)%mg_gruneisen", "Mie-Gruneisen coefficient Gamma0 for fluid {0}"),
    (r"fluid_pp\((\d+)\)%mg_gruneisen_a", "Mie-Gruneisen density slope a of Gamma for fluid {0} (optional)"),
    (r"fluid_pp\((\d+)\)%mg_t0", "Mie-Gruneisen reference temperature for fluid {0} (optional)"),
    (r"fluid_pp\((\d+)\)%jwl_a", "JWL coefficient A for fluid {0}"),
    (r"fluid_pp\((\d+)\)%jwl_b", "JWL coefficient B for fluid {0}"),
    (r"fluid_pp\((\d+)\)%jwl_r1", "JWL exponent R1 for fluid {0} (R1 > R2 > 0)"),
    (r"fluid_pp\((\d+)\)%jwl_r2", "JWL exponent R2 for fluid {0} (R1 > R2 > 0)"),
    (r"fluid_pp\((\d+)\)%jwl_omega", "JWL Gruneisen coefficient omega for fluid {0}"),
    (r"fluid_pp\((\d+)\)%jwl_rho0", "JWL reference density for fluid {0}"),
    (r"fluid_pp\((\d+)\)%jwl_t0", "JWL reference temperature for fluid {0} (optional)"),
    (r"fluid_pp\((\d+)\)%vinet_k0", "Vinet bulk modulus K0 for fluid {0}"),
    (r"fluid_pp\((\d+)\)%vinet_k0p", "Vinet pressure derivative of bulk modulus K0' for fluid {0} (> 1)"),
    (r"fluid_pp\((\d+)\)%vinet_rho0", "Vinet reference density for fluid {0}"),
    (r"fluid_pp\((\d+)\)%vinet_gruneisen", "Vinet Gruneisen coefficient Gamma0 for fluid {0}"),
    (r"fluid_pp\((\d+)\)%vinet_gruneisen_a", "Vinet density slope a of Gamma for fluid {0} (optional)"),
    (r"fluid_pp\((\d+)\)%vinet_t0", "Vinet reference temperature for fluid {0} (optional)"),
    # patch_ib patterns
    (r"patch_ib\((\d+)\)%geometry", "Geometry type for immersed boundary {0}"),
    (r"patch_ib\((\d+)\)%x_centroid", "X-coordinate of centroid for IB patch {0}"),
    (r"patch_ib\((\d+)\)%y_centroid", "Y-coordinate of centroid for IB patch {0}"),
    (r"patch_ib\((\d+)\)%z_centroid", "Z-coordinate of centroid for IB patch {0}"),
    (r"patch_ib\((\d+)\)%length_x", "X-dimension length for IB patch {0}"),
    (r"patch_ib\((\d+)\)%length_y", "Y-dimension length for IB patch {0}"),
    (r"patch_ib\((\d+)\)%length_z", "Z-dimension length for IB patch {0}"),
    (r"patch_ib\((\d+)\)%radius", "Radius for IB patch {0}"),
    (r"patch_ib\((\d+)\)%c", "Shape parameter c for IB patch {0}"),
    (r"patch_ib\((\d+)\)%p", "Shape parameter p for IB patch {0}"),
    (r"patch_ib\((\d+)\)%t", "Shape parameter t for IB patch {0}"),
    (r"patch_ib\((\d+)\)%m", "Shape parameter m for IB patch {0}"),
    (r"patch_ib\((\d+)\)%mass", "Mass for IB patch {0}"),
    (r"patch_ib\((\d+)\)%vel\((\d+)\)", "Velocity component {1} for IB patch {0}"),
    (r"patch_ib\((\d+)\)%angular_vel\((\d+)\)", "Angular velocity component {1} for IB patch {0}"),
    (r"patch_ib\((\d+)\)%angles\((\d+)\)", "Orientation angle {1} for IB patch {0}"),
    (r"patch_ib\((\d+)\)%slip", "Enable slip condition for IB patch {0}"),
    (r"patch_ib\((\d+)\)%moving_ibm", "Enable moving boundary for IB patch {0}"),
    (r"patch_ib\((\d+)\)%kin_model", "Prescribed kinematics model for IB patch {0} (0 off, 1 hinged roll+pitch flapping, 2 smoothed pitch ramp)"),
    (r"patch_ib\((\d+)\)%kin_hinge\((\d+)\)", "Hinge point component {1} for IB patch {0} kinematics"),
    (r"patch_ib\((\d+)\)%kin_offset\((\d+)\)", "Body-frame hinge-to-centroid offset component {1} for IB patch {0}"),
    (r"patch_ib\((\d+)\)%kin_phi0", "Roll amplitude (rad) for IB patch {0} kinematics"),
    (r"patch_ib\((\d+)\)%kin_theta0", "Pitch amplitude (rad) for IB patch {0} kinematics"),
    (r"patch_ib\((\d+)\)%kin_theta_mean", "Mean pitch angle (rad) for IB patch {0} kinematics"),
    (r"patch_ib\((\d+)\)%kin_freq", "Flapping frequency for IB patch {0} kinematics"),
    (r"patch_ib\((\d+)\)%kin_phase", "Pitch phase lead (rad) relative to roll for IB patch {0} kinematics"),
    (r"patch_ib\((\d+)\)%kin_t0", "Onset time for IB patch {0} kinematics"),
    (r"patch_ib\((\d+)\)%kin_ramp", "Duration of the raised-cosine amplitude ramp after onset for IB patch {0}"),
    (r"patch_ib\((\d+)\)%kin_pitch_rate", "Nominal pitch rate (rad per unit time) of the smoothed pitch ramp for IB patch {0} (kin_model = 2)"),
    (r"patch_ib\((\d+)\)%kin_smooth", "Smoothing parameter a of the Eldredge log-cosh pitch ramp for IB patch {0} (kin_model = 2)"),
    (r"patch_ib\((\d+)\)%airfoil_id", "Index into ib_airfoil array for NACA airfoil IB patch {0}"),
    (r"patch_ib\((\d+)\)%thermal_bc", "Thermal BC for IB patch {0} (0 zero-gradient, 1 fixed Twall, 2 reacting, 3 lumped)"),
    (r"patch_ib\((\d+)\)%Twall", "Wall temperature [K] for IB patch {0} (1 prescribed, 2 initial gas-layer reference when thermal_layer > 0, 3 initial solid temperature)"),
    (r"patch_ib\((\d+)\)%thermal_layer", "Initial conductive layer thickness [m] around circle or sphere IB patch {0} with chemistry and thermal_bc = 1, 2 or 3 (0 = none)"),
    (r"patch_ib\((\d+)\)%rho_solid", "Solid density [kg/m^3] for lumped-solid IB patch {0} (thermal_bc = 3)"),
    (r"patch_ib\((\d+)\)%cp_solid", "Solid heat capacity [J/kg/K] for lumped-solid IB patch {0} (thermal_bc = 3)"),
    (r"patch_ib\((\d+)\)%emissivity", "Surface emissivity for IB patch {0} (thermal_bc = 2 or 3; 0 = no radiation)"),
    (r"patch_ib\((\d+)\)%T_rad", "Radiative surroundings temperature [K] for IB patch {0} (thermal_bc = 2 or 3)"),
    (r"patch_ib\((\d+)\)%heat_power", "Heat supplied to IB patch {0} [W; W/m in 2D] (thermal_bc = 3)"),
    (r"patch_ib\((\d+)\)%wall_column", "Enable sub-grid wall conduction columns for IB patch {0} (thermal_bc = 1)"),
    (r"patch_ib\((\d+)\)%wall_column_len", "Wall conduction column length [m] for IB patch {0} (0 = 0.15 radius)"),
    (r"patch_ib\((\d+)\)%surface_reaction", "Enable heterogeneous surface reactions for IB patch {0} (0 off, 1 on)"),
    (r"patch_ib\((\d+)\)%v_blow", "Wall-normal blowing speed out of IB patch {0} (0 = impermeable)"),
    (r"patch_ib\((\d+)\)%inj_species", "Species whose pure state fills the ghost points of IB patch {0} (0 = ambient)"),
    (r"patch_ib\((\d+)\)%inj_fluid", "Fluid injected by IB patch {0} without chemistry (0 = ambient)"),
    (r"patch_ib\((\d+)\)%inj_rho", "Density of the fluid injected by IB patch {0}"),
    (r"patch_ib\((\d+)\)%inj_radius", "Radius of the injection port of IB patch {0} (0 = the whole surface)"),
    (r"patch_ib\((\d+)\)%inj_profile", "Blowing profile across the port of IB patch {0} (0 uniform, 1 parabolic, 2 one-seventh power law)"),
    (r"patch_ib\((\d+)\)%inj_swirl", "Swirl speed at the port edge of IB patch {0}, about the outward normal (3D)"),
    (r"patch_ib\((\d+)\)%inj_tau", "Relaxation time of the port mass-flow control of IB patch {0} (ib_flux_wall; 0 = off)"),
    (r"patch_ib\((\d+)\)%inj_center\((\d+)\)", "Component {1} of the injection-port centre of IB patch {0} (body frame, from the centroid)"),
    (r"patch_ib\((\d+)\)%burn_rate_exp", "Vieille's-law exponent n of pressure-coupled blowing for IB patch {0}"),
    (r"patch_ib\((\d+)\)%burn_rate_pref", "Vieille's-law reference pressure for IB patch {0} (0 = constant v_blow)"),
    (r"ib_airfoil\((\d+)\)%c", "NACA chord length for airfoil {0}"),
    (r"ib_airfoil\((\d+)\)%t", "NACA thickness for airfoil {0}"),
    (r"ib_airfoil\((\d+)\)%m", "NACA maximum camber for airfoil {0}"),
    (r"ib_airfoil\((\d+)\)%p", "NACA location of maximum camber for airfoil {0}"),
    (r"particle_cloud\((\d+)\)%([xyz])_centroid", "{1}-centre of the region for particle cloud {0}"),
    (r"particle_cloud\((\d+)\)%length_([xyz])", "{1}-extent of the box region for particle cloud {0} (cloud_geometry = 1)"),
    (r"particle_cloud\((\d+)\)%num_particles", "Number of particles to place in particle cloud {0}"),
    (r"particle_cloud\((\d+)\)%radius", "Radius of every particle in particle cloud {0}"),
    (r"particle_cloud\((\d+)\)%mass", "Mass of every particle in particle cloud {0}"),
    (r"particle_cloud\((\d+)\)%min_spacing", "Minimum surface-to-surface gap between particles in cloud {0}"),
    (r"particle_cloud\((\d+)\)%cloud_geometry", "Region shape for particle cloud {0} (1 box, 2 hemisphere shell)"),
    (r"particle_cloud\((\d+)\)%shell_inner_radius", "Inner shell radius for particle cloud {0} (cloud_geometry = 2)"),
    (r"particle_cloud\((\d+)\)%shell_outer_radius", "Outer shell radius for particle cloud {0} (cloud_geometry = 2)"),
    (r"particle_cloud\((\d+)\)%shell_axis", "Axis the shell opens toward for particle cloud {0} (1 x, 2 y, 3 z)"),
    (r"particle_cloud\((\d+)\)%moving_ibm", "Motion flag (as patch_ib moving_ibm) for every particle in cloud {0}"),
    (r"particle_cloud\((\d+)\)%seed", "Random placement seed for particle cloud {0} (packing_method = 1)"),
    (r"particle_cloud\((\d+)\)%packing_method", "Placement algorithm for particle cloud {0} (1 rejection, 2 lattice)"),
    (r"particle_cloud\((\d+)\)%periodic", "Periodic wrap of the box for particle cloud {0} (0 off, 1 on; rejection only)"),
    (r"patch_ib\((\d+)\)%model_id", "Index into stl_models array for STL/OBJ geometry IB patch {0}"),
    (r"stl_models\((\d+)\)%model_filepath", "STL model file path for STL model {0}"),
    (r"stl_models\((\d+)\)%model_threshold", "Inside/outside winding number threshold for STL model {0}"),
    (r"stl_models\((\d+)\)%model_translate\((\d+)\)", "Translation component {1} for STL model {0}"),
    (r"stl_models\((\d+)\)%model_scale\((\d+)\)", "Scale component {1} for STL model {0}"),
    # bc patterns
    (r"bc_([xyz])%vel_in\((\d+)\)", "Inlet velocity component {1} at {0}-boundary"),
    (r"bc_([xyz])%vel_out\((\d+)\)", "Outlet velocity component {1} at {0}-boundary"),
    (r"bc_([xyz])%alpha_rho_in\((\d+)\)", "Inlet partial density of fluid {1} at {0}-boundary"),
    (r"bc_([xyz])%alpha_in\((\d+)\)", "Inlet volume fraction of fluid {1} at {0}-boundary"),
    (r"bc_([xyz])%vel_in_ramp", "Duration of the smooth inflow velocity start-up at {0}-boundary (0 = none)"),
    (r"bc_([xyz])%vel_in_t0", "Time at which the inflow velocity ramp begins at {0}-boundary"),
    (r"bc_([xyz])%vel_in_frac0", "Fraction of final inflow velocity held before the ramp at {0}-boundary"),
    (r"bc_([xyz])%pres_in", "Inlet pressure at {0}-boundary"),
    (r"bc_([xyz])%pres_out", "Outlet pressure at {0}-boundary"),
    (r"bc_([xyz])%vb(\d+)", "Boundary velocity component {1} at {0}-begin"),
    (r"bc_([xyz])%ve(\d+)", "Boundary velocity component {1} at {0}-end"),
    (r"bc_([xyz])%grcbc_in", "Enable GRCBC at {0}-inlet"),
    (r"bc_([xyz])%grcbc_out", "Enable GRCBC at {0}-outlet"),
    (r"bc_([xyz])%grcbc_vel_out", "Enable GRCBC velocity at {0}-outlet"),
    (r"bc_([xyz])%isothermal_in", "Enable isothermal wall at {0}-inlet"),
    (r"bc_([xyz])%isothermal_out", "Enable isothermal wall at {0}-outlet"),
    (r"bc_([xyz])%Twall_in", "Wall temperature at {0}-inlet"),
    (r"bc_([xyz])%Twall_out", "Wall temperature at {0}-outlet"),
    # patch_bc patterns
    (r"patch_bc\((\d+)\)%geometry", "Geometry type for BC patch {0}"),
    (r"patch_bc\((\d+)\)%type", "BC type for patch {0}"),
    (r"patch_bc\((\d+)\)%dir", "Direction for BC patch {0}"),
    (r"patch_bc\((\d+)\)%loc", "Location for BC patch {0}"),
    (r"patch_bc\((\d+)\)%centroid\((\d+)\)", "Centroid component {1} for BC patch {0}"),
    (r"patch_bc\((\d+)\)%length\((\d+)\)", "Length component {1} for BC patch {0}"),
    (r"patch_bc\((\d+)\)%radius", "Radius for BC patch {0}"),
    # acoustic patterns
    (r"acoustic\((\d+)\)%loc\((\d+)\)", "Location component {1} for acoustic source {0}"),
    (r"acoustic\((\d+)\)%mag", "Magnitude for acoustic source {0}"),
    (r"acoustic\((\d+)\)%pulse", "Pulse type for acoustic source {0}"),
    (r"acoustic\((\d+)\)%support", "Support type for acoustic source {0}"),
    (r"acoustic\((\d+)\)%frequency", "Frequency for acoustic source {0}"),
    (r"acoustic\((\d+)\)%wavelength", "Wavelength for acoustic source {0}"),
    (r"acoustic\((\d+)\)%length", "Length for acoustic source {0}"),
    (r"acoustic\((\d+)\)%height", "Height for acoustic source {0}"),
    (r"acoustic\((\d+)\)%delay", "Delay for acoustic source {0}"),
    (r"acoustic\((\d+)\)%dipole", "Enable dipole for acoustic source {0}"),
    (r"acoustic\((\d+)\)%dir", "Direction for acoustic source {0}"),
    (r"acoustic\((\d+)\)%npulse", "Number of pulses for acoustic source {0}"),
    (r"acoustic\((\d+)\)%gauss_sigma_dist", "Gaussian spatial width for acoustic source {0}"),
    (r"acoustic\((\d+)\)%gauss_sigma_time", "Gaussian temporal width for acoustic source {0}"),
    (r"acoustic\((\d+)\)%num_elements", "Number of array elements for acoustic source {0}"),
    (r"acoustic\((\d+)\)%element_on", "Active element index for acoustic source {0}"),
    (r"acoustic\((\d+)\)%element_spacing_angle", "Element spacing angle for acoustic source {0}"),
    (r"acoustic\((\d+)\)%element_polygon_ratio", "Element polygon ratio for acoustic source {0}"),
    (r"acoustic\((\d+)\)%foc_length", "Focal length for acoustic source {0}"),
    (r"acoustic\((\d+)\)%aperture", "Aperture for acoustic source {0}"),
    (r"acoustic\((\d+)\)%rotate_angle", "Rotation angle for acoustic source {0}"),
    (r"acoustic\((\d+)\)%bb_num_freq", "Number of broadband frequencies for source {0}"),
    (r"acoustic\((\d+)\)%bb_bandwidth", "Broadband bandwidth for acoustic source {0}"),
    (r"acoustic\((\d+)\)%bb_lowest_freq", "Lowest broadband frequency for source {0}"),
    (r"acoustic\((\d+)\)%support_width", "Spatial kernel width of source {0} in cells (base-grid cells with AMR; default 2.5); when set, the kernel is cell-averaged"),
    # probe patterns
    (r"probe\((\d+)\)%x", "X-coordinate of probe {0}"),
    (r"probe\((\d+)\)%y", "Y-coordinate of probe {0}"),
    (r"probe\((\d+)\)%z", "Z-coordinate of probe {0}"),
    # bub_pp patterns
    (r"bub_pp%R0ref", "Reference bubble radius"),
    (r"bub_pp%p0ref", "Reference pressure for bubbles"),
    (r"bub_pp%rho0ref", "Reference density for bubbles"),
    (r"bub_pp%T0ref", "Reference temperature for bubbles"),
    (r"bub_pp%ss", "Surface tension between host and gas (bubble)"),
    (r"bub_pp%pv", "Vapor pressure of host fluid"),
    (r"bub_pp%vd", "Vapor diffusion coefficient"),
    (r"bub_pp%mu_l", "Viscosity of host in liquid state"),
    (r"bub_pp%mu_v", "Viscosity of host in vapor state"),
    (r"bub_pp%mu_g", "Viscosity of gas (bubble)"),
    (r"bub_pp%gam_v", "Specific heat ratio of host in vapor state"),
    (r"bub_pp%gam_g", "Specific heat ratio of gas (bubble)"),
    (r"bub_pp%M_v", "Molecular weight of host vapor"),
    (r"bub_pp%M_g", "Molecular weight of gas (bubble)"),
    (r"bub_pp%k_v", "Thermal conductivity of host in vapor state"),
    (r"bub_pp%k_g", "Thermal conductivity of gas (bubble)"),
    (r"bub_pp%cp_v", "Specific heat (const. pressure) of host vapor"),
    (r"bub_pp%cp_g", "Specific heat (const. pressure) of gas (bubble)"),
    (r"bub_pp%R_v", "Gas constant of host in vapor state"),
    (r"bub_pp%R_g", "Gas constant of gas (bubble)"),
    (r"bub_pp%(\w+)", "Bubble parameter: {0}"),
    # Output array patterns
    (r"schlieren_alpha\((\d+)\)", "Schlieren coefficient for fluid {0}"),
    (r"alpha_rho_wrt\((\d+)\)", "Write partial density for fluid {0}"),
    (r"alpha_wrt\((\d+)\)", "Write volume fraction for fluid {0}"),
    (r"alpha_rho_e_wrt\((\d+)\)", "Write partial energy for fluid {0}"),
    (r"mean_dpdx\((\d+)\)", "Imposed mean pressure gradient dP/dx in direction {0} (initial value if controlled)"),
    (r"mean_mflux\((\d+)\)", "Target fluid-averaged bulk mass flux in direction {0} (enables the controller)"),
    (r"mom_wrt\((\d+)\)", "Write momentum component {0}"),
    (r"vel_wrt\((\d+)\)", "Write velocity component {0}"),
    (r"flux_wrt\((\d+)\)", "Write flux component {0}"),
    (r"omega_wrt\((\d+)\)", "Write vorticity component {0}"),
    (r"chem_wrt_Y\((\d+)\)", "Write mass fraction of species {0}"),
    # Lagrangian output patterns - specific fields first
    (r"lag_pos_wrt", "Write Lagrangian bubble position"),
    (r"lag_pos_prev_wrt", "Write Lagrangian bubble previous position"),
    (r"lag_vel_wrt", "Write Lagrangian bubble velocity"),
    (r"lag_rvel_wrt", "Write Lagrangian bubble radial velocity"),
    (r"lag_rad_wrt", "Write Lagrangian bubble radius"),
    (r"lag_r0_wrt", "Write Lagrangian initial bubble radius"),
    (r"lag_rmax_wrt", "Write Lagrangian max bubble radius"),
    (r"lag_rmin_wrt", "Write Lagrangian min bubble radius"),
    (r"lag_pres_wrt", "Write Lagrangian bubble pressure"),
    (r"lag_mv_wrt", "Write Lagrangian vapor mass"),
    (r"lag_mg_wrt", "Write Lagrangian gas mass"),
    (r"lag_db_wrt", "Write Lagrangian bubble diameter"),
    (r"lag_dphidt_wrt", "Write Lagrangian void fraction time derivative"),
    (r"lag_betaT_wrt", "Write Lagrangian thermal beta coefficient"),
    (r"lag_betaC_wrt", "Write Lagrangian concentration beta coefficient"),
    (r"lag_id_wrt", "Write Lagrangian bubble ID"),
    (r"lag_txt_wrt", "Write Lagrangian data to text files"),
    (r"lag_(\w+)_wrt", "Write Lagrangian {0} field"),
    # Body force patterns
    (r"([kgwp])_([xyz])", "Body force parameter {0} in {1}-direction"),
    (r"bf_([xyz])", "Enable body force in {0}-direction"),
    # spatial body force patterns
    (r"spatial_bf%freq\((\d+)\)", "Forcing frequency of spatial body force mode {0}"),
    (r"spatial_bf%phase\((\d+)\)", "Phase offset of spatial body force mode {0}"),
    # AMR patterns
    (r"amr_block_beg\((\d+)\)", "Initial refined-block start cell index in direction {0} (level 0, inclusive)"),
    (r"amr_block_end\((\d+)\)", "Initial refined-block end cell index in direction {0} (level 0, inclusive)"),
    # synthetic turbulence patterns
    (r"synth_n_waves_per_shell\((\d+)\)", "Number of random wave vectors in synthetic turbulence shell {0}"),
    (r"synth_k_shell\((\d+)\)", "Wave-number magnitude of synthetic turbulence shell {0}"),
    (r"synth_amp_shell\((\d+)\)", "Forcing amplitude of synthetic turbulence shell {0}"),
    (r"turb_pos\((\d+),\s*(\d+)\)", "Centre coordinate {1} of synthetic turbulence forcing zone {0}"),
    (r"synth_L\((\d+),\s*(\d+)\)", "Full extent in direction {1} of synthetic turbulence forcing zone {0}"),
    # simplex patterns
    (r"simplex_params%perturb_dens\((\d+)\)", "Enable density perturbation for fluid {0}"),
    (r"simplex_params%perturb_dens_freq\((\d+)\)", "Density perturbation frequency for fluid {0}"),
    (r"simplex_params%perturb_dens_scale\((\d+)\)", "Density perturbation scale for fluid {0}"),
    (r"simplex_params%perturb_dens_offset\((\d+),\s*(\d+)\)", "Density perturbation offset ({1}) for fluid {0}"),
    (r"simplex_params%perturb_vel\((\d+)\)", "Enable velocity perturbation for direction {0}"),
    (r"simplex_params%perturb_vel_freq\((\d+)\)", "Velocity perturbation frequency for direction {0}"),
    (r"simplex_params%perturb_vel_scale\((\d+)\)", "Velocity perturbation scale for direction {0}"),
    (r"simplex_params%perturb_vel_offset\((\d+),(\d+)\)", "Velocity perturbation offset ({1}) for direction {0}"),
    # lag_params patterns - specific fields first
    (r"lag_params%coupling", "Euler-Lagrange coupling (one_way or two_way)"),
    (r"lag_params%cluster_type", "Cluster model for pressure at infinity"),
    (r"lag_params%pressure_corrector", "Enable cell pressure correction for Lagrangian bubbles"),
    (r"lag_params%smooth_type", "Smoothing function type (1=Gaussian, 2=Delta 3x3)"),
    (r"lag_params%heatTransfer_model", "Enable heat transfer at bubble-liquid interface"),
    (r"lag_params%massTransfer_model", "Enable mass transfer at bubble-liquid interface"),
    (r"lag_params%write_bubbles", "Write bubble evolution data each time step"),
    (r"lag_params%write_bubbles_stats", "Write max/min radius statistics for bubbles"),
    (r"lag_params%write_void_evol", "Write void fraction evolution data"),
    (r"lag_params%nBubs_glb", "Global number of Lagrangian bubbles"),
    (r"lag_params%epsilonb", "Standard deviation scaling for Gaussian smoothing"),
    (r"lag_params%charwidth", "Domain virtual depth for 2D simulations"),
    (r"lag_params%charNz", "Number of cells in virtual depth"),
    (r"lag_params%valmaxvoid", "Maximum permitted void fraction"),
    (r"lag_params%vel_model", "Model for translational motion"),
    (r"lag_params%drag_model", "Drag model for translational motion"),
    (r"lag_params%pressure_force", "Enable pressure force for Newton's 2nd law force model"),
    (r"lag_params%gravity_force", "Enable gravity force for Newton's 2nd law force model"),
    (r"lag_params%input_path", "Path to input file for Lagrangian bubbles"),
    (r"lag_params%kahan_summation", "Use Kahan summation for void fraction accumulation"),
    (r"lag_params%(\w+)", "Lagrangian tracking parameter: {0}"),
    # particle_params / particle_pp patterns (Euler-Lagrange solid particles)
    (r"particle_pp%cp_particle", "Particle specific heat in J/(kg K)"),
    (r"particle_pp%T0_particle", "Initial particle temperature in K"),
    (r"particle_params%Pr", "Gas Prandtl number for particle heat transfer (default 0.7)"),
    (r"particle_params%heat_transfer", "Particle heat transfer: 0 off, 1 Stokes, 2 Ranz-Marshall, 3 Gunn, 4 Fox, 5 Sun"),
    (r"particle_pp%rho0ref_particle", "Particle material density"),
    (r"particle_params%nparticles_glb", "Global number of Lagrangian particles"),
    (r"particle_params%coupling", "Particle-fluid coupling"),
    (r"particle_params%vel_model", "Particle motion: 0 fixed, 1 tracer, 2 Newton's second law"),
    (r"particle_params%interpolation_order", "Even order (2 to 8) of the fluid-to-particle interpolation"),
    (r"particle_params%input_path", "Path to the particle input file (default input/particles.dat)"),
    (r"particle_params%qs_force", "Quasi-steady drag: 0 off, 1 Gidaspow, 2 Parmar, 3 Osnes"),
    (r"particle_params%qs_fluct_force", "Enable quasi-steady drag fluctuation force (needs qs_force > 0)"),
    (r"particle_params%pressure_gradient_force", "Enable pressure-gradient force on particles"),
    (r"particle_params%load_balance", "Place and move the rank cuts by the particle load (needs parallel_io; not with amr, proj_method, file_per_process, boundary patches or Dirichlet boundaries)"),
    (r"particle_params%added_mass_force", "Added-mass force on particles: 0 off, 1 on (needs two-way coupling)"),
    (r"particle_params%mu_ref\((\d+)\)", "Reference viscosity of fluid {0} for the particle drag (inviscid cases)"),
    (r"particle_params%suth\((\d+)\)", "Sutherland constant of fluid {0} for the particle drag (optional)"),
    (r"particle_params%charwidth", "Domain virtual depth (z direction) for 2D particle simulations"),
    (r"particle_params%valmaxvoid", "Maximum particle volume fraction permitted"),
    (r"particle_params%write_particles", "Write particle evolution to D/lag_particle_evol_<rank>.dat"),
    (r"particle_params%write_void_evol", "Write particle volume fraction evolution over time"),
    # chem_params patterns - specific fields first
    (r"chem_params%diffusion", "Enable species diffusion for chemistry"),
    (r"chem_params%reactions", "Enable chemical reactions"),
    (r"chem_params%gamma_method", "Gamma calculation method (1=formulation, 2=cp/cv ratio)"),
    (r"chem_params%transport_model", "Transport model selection for chemistry"),
    (r"chem_params%transport_dt", "Limit the adaptive dt by the local chemistry transport (viscous, thermal, species diffusivities)"),
    (r"chem_params%(\w+)", "Chemistry parameter: {0}"),
    # rburn (reactive-burn) patterns - specific fields first
    (r"rburn%k", "Reactive-burn rate coefficient [1/s]"),
    (r"rburn%pign", "Reactive-burn ignition pressure threshold [Pa]"),
    (r"rburn%pref", "Reactive-burn reference pressure for the pressure drive [Pa]"),
    (r"rburn%n", "Reactive-burn pressure-drive exponent"),
    (r"rburn%ta", "Reactive-burn activation temperature [K] (0 = pure pressure-driven; >0 adds an Arrhenius exp(-ta/T) factor)"),
    (r"rburn%(\w+)", "Reactive-burn parameter: {0}"),
    # fluid_rho patterns
    (r"fluid_rho\((\d+)\)", "Reference density for fluid {0}"),
]


def get_description(param_name: str) -> str:
    """Get the best available description for a parameter.

    Priority: hand-curated DESCRIPTIONS > PATTERNS > naming-convention inference.
    (param.description in REGISTRY is now populated from this function at registration
    time, so it can be read directly without calling this function again.)
    """
    if param_name in DESCRIPTIONS:
        return DESCRIPTIONS[param_name]
    for pattern, template in PATTERNS:
        match = re.fullmatch(pattern, param_name)
        if match:
            return template.format(*match.groups())
    return _infer_from_naming(param_name)


def _infer_from_naming(param_name: str) -> str:
    """Infer description from naming conventions."""
    name = param_name

    # Handle nested params (e.g., simplex_params%perturb_dens_offset)
    if "%" in name:
        parts = name.split("%")
        prefix = parts[0]
        suffix = parts[1]

        # Extract prefix context
        prefix_map = {
            "simplex_params": "Simplex noise",
            "lag_params": "Lagrangian tracking",
            "chem_params": "Chemistry",
            "rburn": "Reactive burn",
            "bub_pp": "Bubble",
            "x_output": "X-direction output",
            "y_output": "Y-direction output",
            "z_output": "Z-direction output",
        }

        # Remove index from prefix if present
        base_prefix = re.sub(r"\(\d+\)", "", prefix)
        context = prefix_map.get(base_prefix, "")

        # Handle common suffix patterns
        if suffix.endswith("_wrt"):
            field = suffix[:-4].replace("_", " ")
            return f"Write {field} output" + (f" ({context})" if context else "")

        if "offset" in suffix:
            return "Offset parameter" + (f" for {context}" if context else "")

        if context:
            # Clean up suffix for display
            clean_suffix = re.sub(r"\(\d+\)", "", suffix).replace("_", " ")
            return f"{context} {clean_suffix} parameter"

    # Handle *_wrt patterns (write flags)
    if name.endswith("_wrt"):
        field = name[:-4].replace("_", " ")
        return f"Write {field} to output"

    # Handle num_* patterns
    if name.startswith("num_"):
        thing = name[4:].replace("_", " ")
        return f"Number of {thing}"

    # Handle *_order patterns
    if name.endswith("_order"):
        thing = name[:-6].replace("_", " ")
        return f"Order of {thing}"

    # Handle *_model patterns
    if name.endswith("_model"):
        thing = name[:-6].replace("_", " ")
        return f"{thing.title()} model selection"

    # Handle *_tol patterns
    if name.endswith("_tol"):
        thing = name[:-4].replace("_", " ")
        return f"Tolerance for {thing}"

    # Handle *_eps patterns
    if name.endswith("_eps"):
        thing = name[:-4].replace("_", " ")
        return f"Epsilon parameter for {thing}"

    # Handle *_coef or *_coeff patterns
    if name.endswith("_coef") or name.endswith("_coeff"):
        thing = name.rsplit("_", 1)[0].replace("_", " ")
        return f"Coefficient for {thing}"

    # Handle *_max / *_min patterns
    if name.endswith("_max"):
        thing = name[:-4].replace("_", " ")
        return f"Maximum {thing}"
    if name.endswith("_min"):
        thing = name[:-4].replace("_", " ")
        return f"Minimum {thing}"

    # Handle *%beg / *%end patterns
    if name.endswith("%beg"):
        thing = name[:-4].replace("_", " ").replace("%", " ")
        return f"Beginning value for {thing}"
    if name.endswith("%end"):
        thing = name[:-4].replace("_", " ").replace("%", " ")
        return f"End value for {thing}"

    return ""


def get_pattern_description(pattern_name: str) -> str:
    """Get description for a collapsed pattern like patch_icpp(N)%geometry."""
    # Convert pattern back to example: patch_icpp(N)%geometry -> patch_icpp(1)%geometry
    # Use different placeholder values so we can distinguish them later
    example = pattern_name.replace("(N)", "(1)").replace("(M)", "(2)").replace("(K)", "(3)")
    desc = get_description(example)

    if desc:
        # Replace specific index values with generic labels
        # First, handle the secondary index (2 -> M)
        desc = re.sub(r"(species|fluid|component|direction) 2", r"\1 M", desc)
        desc = re.sub(r"component 2", "component M", desc)
        # Then handle primary index (1 -> N)
        desc = re.sub(r"(patch|fluid|IB patch|source|probe|region|species|direction|component) 1", r"\1 N", desc)
        # Generic fallback for space-separated indices
        desc = re.sub(r" 1([,\s]|$)", r" N\1", desc)
        desc = re.sub(r" 2([,\s]|$)", r" M\1", desc)
        desc = re.sub(r" 3([,\s]|$)", r" K\1", desc)
        # Handle parenthesized indices (e.g., "a(2)" -> "a(M)")
        desc = re.sub(r"\(1\)", "(N)", desc)
        desc = re.sub(r"\(2\)", "(M)", desc)
        desc = re.sub(r"\(3\)", "(K)", desc)

    return desc


def get_math_symbol(param_name: str) -> str:
    """Get the LaTeX math symbol for a parameter, if one is defined.

    Looks up the math_symbol field from the parameter registry (single source of truth).
    Symbols are defined via math= in the _r() calls in definitions.py.
    """
    from . import REGISTRY

    param = REGISTRY.all_params.get(param_name)
    return param.math_symbol if param else ""


# Feature group descriptions (for display purposes)
# The actual parameter-to-tag mapping is in definitions.py (single source of truth)
FEATURE_DESCRIPTIONS = {
    "mhd": "Magnetohydrodynamics parameters",
    "bubbles": "Bubble dynamics and cavitation",
    "viscosity": "Viscous flow parameters",
    "weno": "WENO reconstruction scheme",
    "time": "Time stepping and integration",
    "output": "Output and visualization",
    "chemistry": "Chemical reactions and species transport",
    "hypoelasticity": "Hypoelastic materials",
    "acoustic": "Acoustic sources and wave generation",
    "ib": "Immersed boundary method",
    "grid": "Computational grid and domain",
    "bc": "Boundary conditions",
    "riemann": "Riemann solver settings",
    "probes": "Probe points",
    "surface_tension": "Surface tension and interface",
    "relativity": "Special relativity",
}
