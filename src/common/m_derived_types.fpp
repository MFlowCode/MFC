!>
!! @file
!! @brief Contains module m_derived_types

#:include "macros.fpp"

!> @brief Shared derived types for field data, patch geometry, bubble dynamics, and MPI I/O structures
module m_derived_types

    use m_constants
    use m_precision_select
    use m_thermochem, only: num_species

    implicit none

    !> Derived type adding the field position (fp) as an attribute
    type field_position
        real(stp), allocatable, dimension(:,:,:) :: fp  !< Field position
    end type field_position

    !> Derived type annexing a scalar field (SF)
    type scalar_field
        real(stp), pointer, dimension(:,:,:) :: sf => null()
    end type scalar_field

    !> Derived type for bubble variables pb and mv at quadrature nodes (qbmm)
    type pres_field
        real(stp), pointer, dimension(:,:,:,:,:) :: sf => null()
    end type pres_field

    !> Derived type annexing an integer scalar field (SF)
    type integer_field
        ! Patch encodings, GPU atomics and MPI_INTEGER I/O require default-width integer metadata.
        integer, pointer, dimension(:,:,:) :: sf => null()
    end type integer_field

    !> Derived type for one multigrid level's storage, 3-D arrays over its cells and ghosts
    type mg_level
        real(wp), pointer, contiguous, dimension(:,:,:) :: diag => null()
        real(wp), pointer, contiguous, dimension(:,:,:) :: cond_x => null()
        real(wp), pointer, contiguous, dimension(:,:,:) :: cond_y => null()
        real(wp), pointer, contiguous, dimension(:,:,:) :: cond_z => null()
        real(wp), pointer, contiguous, dimension(:,:,:) :: corr => null()
        real(wp), pointer, contiguous, dimension(:,:,:) :: rhs => null()
        real(wp), pointer, contiguous, dimension(:,:,:) :: res => null()
        real(wp), pointer, contiguous, dimension(:,:,:) :: k_rhs => null()   !< K-cycle right-hand side (coarse levels)
        real(wp), pointer, contiguous, dimension(:,:,:) :: k_dir => null()   !< K-cycle first preconditioned direction
        real(wp), pointer, contiguous, dimension(:,:,:) :: k_Adir => null()  !< and its image under the level operator
    end type mg_level

    !> Derived type for one host-side multigrid bottom level, a cell list with a 6-neighbor stencil
    type mg_bottom_level
        integer                               :: ncells
        integer, dimension(3)                 :: dims    !< rank-grid dimensions
        real(wp), allocatable, dimension(:)   :: diag
        real(wp), allocatable, dimension(:,:) :: cond    !< cond(q, i): conductance across side q of cell i
        integer, allocatable, dimension(:,:)  :: nbr     !< nbr(q, i): neighbor on this level, 0 for none
        integer, allocatable, dimension(:)    :: parent  !< cell of the next level that cell i aggregates to
        real(wp), allocatable, dimension(:)   :: x
        real(wp), allocatable, dimension(:)   :: rhs
    end type mg_bottom_level

    !> Derived type for levelset
    type levelset_field
        real(stp), pointer, dimension(:,:,:,:) :: sf => null()
    end type levelset_field

    !> Derived type for levelset norm
    type levelset_norm_field
        real(stp), pointer, dimension(:,:,:,:,:) :: sf => null()
    end type levelset_norm_field

    type mpi_io_var
        integer, allocatable, dimension(:)            :: view
        type(scalar_field), allocatable, dimension(:) :: var
    end type mpi_io_var

    type mpi_io_ib_var
        integer             :: view
        type(integer_field) :: var
    end type mpi_io_ib_var

    type mpi_io_levelset_var
        integer              :: view
        type(levelset_field) :: var
    end type mpi_io_levelset_var

    type mpi_io_levelset_norm_var
        integer                   :: view
        type(levelset_norm_field) :: var
    end type mpi_io_levelset_norm_var

    !> Derived type annexing a vector field (VF)
    type vector_field
        type(scalar_field), allocatable, dimension(:) :: vf  !< Vector field
    end type vector_field

    !> Generic 3-component vector (e.g., spatial coordinates or field components) Named _dt (derived types: x,y,z) to differentiate
    !! from t_vec3 (3-component vector)
    type vec3_dt  ! dt for derived types
        real(wp) :: x
        real(wp) :: y
        real(wp) :: z
    end type vec3_dt

    !> Left and right Riemann states
    type riemann_states
        real(wp) :: L
        real(wp) :: R
    end type riemann_states

    !> Left and right Riemann states for 3-component vectors
    type riemann_states_vec3
        real(wp) :: L(3)
        real(wp) :: R(3)
    end type riemann_states_vec3

    !> Lightweight beg/end pair for equation index ranges (no BC payload).
    type idx_bounds_info
        integer :: beg
        integer :: end
    end type idx_bounds_info

    !> Integer bounds for variables
    type int_bounds_info
        integer                             :: beg
        integer                             :: end
        real(wp)                            :: vb1
        real(wp)                            :: vb2
        real(wp)                            :: vb3
        real(wp)                            :: ve1
        real(wp)                            :: ve2
        real(wp)                            :: ve3
        real(wp)                            :: pres_in, pres_out
        real(wp), dimension(3)              :: vel_in, vel_out
        real(wp), dimension(num_fluids_max) :: alpha_rho_in, alpha_in
        logical                             :: grcbc_in, grcbc_out, grcbc_vel_out
        !> Smooth start-up of a GRCBC inflow: the inflow velocity is scaled by f(t) = vel_in_frac0 + (1 - vel_in_frac0) (1 + tanh(6
        !! (t - t0)/tau - 3))/2, so f(t0) ~ vel_in_frac0 and f(t0 + tau) ~ 1 (within 0.25%). Inactive when the ramp duration is
        !! zero.
        real(wp) :: vel_in_ramp, vel_in_t0, vel_in_frac0
        logical  :: isothermal_in, isothermal_out
        real(wp) :: Twall_in, Twall_out
    end type int_bounds_info

    !> Groups the x, y, z boundary condition begin/end codes for passing as a single argument.
    type bc_xyz_info
        type(int_bounds_info) :: x, y, z
    end type bc_xyz_info

    !> QBMM moment index mappings - separate from bub beg/end so eqn_idx contains no allocatables.
    type qbmm_idx_info
        integer, dimension(:), allocatable     :: rs       !< R moment indices per bubble bin
        integer, dimension(:), allocatable     :: vs       !< V moment indices per bubble bin
        integer, dimension(:), allocatable     :: ps       !< Pressure moment indices per bubble bin
        integer, dimension(:), allocatable     :: ms       !< Mass moment indices per bubble bin
        integer, dimension(:,:), allocatable   :: moms     !< Moment indices for qbmm
        integer, dimension(:,:,:), allocatable :: fullmom  !< Full moment indices for qbmm
    end type qbmm_idx_info

    !> All conserved-variable equation indices, computed at startup from model_eqns and enabled features.
    !> Range indices (beg/end) use int_bounds_info; scalar indices are plain integers (0 = inactive).
    !> Contains no allocatable members - safe for GPU_DECLARE as a single struct.
    type eqn_idx_info
        type(idx_bounds_info) :: cont     !< Partial densities (continuity equations)
        type(idx_bounds_info) :: mom      !< Momentum components
        type(idx_bounds_info) :: adv      !< Volume fractions (advection equations)
        type(idx_bounds_info) :: bub      !< Bubble equation range (beg/end only)
        type(idx_bounds_info) :: stress   !< Stress tensor components
        type(idx_bounds_info) :: B        !< Magnetic field components
        type(idx_bounds_info) :: int_en   !< Internal energy equations
        type(idx_bounds_info) :: species  !< Chemistry species equations
        integer               :: E        !< Energy/pressure equation
        integer               :: n        !< Number density equation
        integer               :: alf      !< Void fraction (scalar, model_eqns=4)
        integer               :: gamma    !< Specific heat ratio function (model_eqns=1)
        integer               :: pi_inf   !< Liquid stiffness function (model_eqns=1)
        integer               :: c        !< Color function equation
        integer               :: damage   !< Damage variable equation
        integer               :: psi      !< Psi variable equation
    end type eqn_idx_info

    !> Indices of the projected Lagrangian particle fields (q_particles); vector ranges span num_dims
    type part_q_idx_info
        integer               :: alphaf              !< Fluid volume fraction
        type(idx_bounds_info) :: alpha_p_up          !< Particle volume fraction times velocity, alpha_p u_p
        type(idx_bounds_info) :: alpha_p_up_squared  !< alpha_p u_p^2
        type(idx_bounds_info) :: Sm                  !< Momentum sources (two-way coupling)
        integer               :: SE                  !< Energy source (two-way coupling)
        integer               :: num                 !< Number of fields for the coupling mode
    end type part_q_idx_info

    !> Indices of the projected Lagrangian bubble fields (q_beta); absent fields are 0
    type bub_q_idx_info
        integer :: alphaf        !< Void fraction beta while smearing, then the liquid volume fraction 1 - beta
        integer :: dbetadt       !< Time derivative of the void fraction
        integer :: src_tmp       !< Scratch for the pressure gradient and p u_l in the source terms
        integer :: dsrc_tmp      !< Scratch for the derivative of p u_l (two-way coupling)
        integer :: beta_dbetadt  !< Smeared V_b dV_b/dt, not the product of the alphaf and dbetadt fields (cluster_type >= 4)
        integer :: num           !< Number of fields
    end type bub_q_idx_info

    !> Indices of the cell fields used for the Lagrangian particle forces and sources (field_vars)
    type part_field_idx_info
        type(idx_bounds_info) :: dP           !< Pressure gradient
        type(idx_bounds_info) :: drho         !< Density gradient
        type(idx_bounds_info) :: du           !< Velocity gradient; du_i/dx_j at du%beg + num_dims*(i - 1) + j - 1
        type(idx_bounds_info) :: dalphaf      !< Fluid volume fraction gradient
        type(idx_bounds_info) :: dalpha_p_up  !< Gradient of alpha_p u_p
        integer               :: src_tmp      !< Scratch for p u_l in the pressure source terms
        integer               :: dsrc_tmp     !< Scratch for the derivatives in the pressure source terms
        integer               :: num          !< Number of fields
    end type part_field_idx_info

    !> Initial-condition state assembled by pre_process: working primitive and
    !> conservative fields, temperature, boundary-condition types, and the
    !> patch-identity bookkeeping array.
    type ic_context
        type(scalar_field), allocatable, dimension(:)    :: q_prim_vf    !< Primitive variables
        type(scalar_field), allocatable, dimension(:)    :: q_cons_vf    !< Conservative variables
        type(scalar_field)                               :: q_T_sf       !< Temperature field
        type(integer_field), allocatable, dimension(:,:) :: bc_type      !< Boundary-condition type fields
        integer(pid_kind), allocatable, dimension(:,:,:) :: patch_id_fp  !< Patch identities bookkeeping
    end type ic_context

    !> Finite-difference state for post_process: density gradient magnitude for
    !> numerical Schlieren and centered FD coefficients in x-, y-, and z-directions.
    type fd_context
        real(wp), allocatable, dimension(:,:,:) :: gm_rho_sf   !< Density gradient magnitude for numerical Schlieren
        real(wp), allocatable, dimension(:,:)   :: fd_coeff_x  !< FD coefficients in the x-direction
        real(wp), allocatable, dimension(:,:)   :: fd_coeff_y  !< FD coefficients in the y-direction
        real(wp), allocatable, dimension(:,:)   :: fd_coeff_z  !< FD coefficients in the z-direction
    end type fd_context

    !> Output workspace for post_process: flow variable buffers, VisIt extents/offsets,
    !> directory paths, Silo/Binary file handles, and variable count.
    type output_context
        ! Flow variable storage; q_root_sf gathers to rank 0 in 1D parallel runs
        real(wp), allocatable, dimension(:,:,:) :: q_sf       !< Working flow variable field (public)
        real(wp), allocatable, dimension(:,:,:) :: q_root_sf  !< Gathered 1D flow variable field (rank 0 only)
        real(wp), allocatable, dimension(:,:,:) :: cyl_q_sf   !< Cylindrical-geometry reordered field
        ! Single precision storage for flow variables
        real(sp), allocatable, dimension(:,:,:) :: q_sf_s       !< Single-precision working field (public)
        real(sp), allocatable, dimension(:,:,:) :: q_root_sf_s  !< Single-precision gathered 1D field
        real(sp), allocatable, dimension(:,:,:) :: cyl_q_sf_s   !< Single-precision cylindrical reordered field
        ! Spatial and data extents for VisIt visualization (Silo only)
        real(wp), allocatable, dimension(:,:) :: spatial_extents  !< Spatial extents per process
        real(wp), allocatable, dimension(:,:) :: data_extents     !< Data extents per process
        ! Ghost zone layer sizes (lo/hi) for subdomain connectivity in VisIt (Silo only)
        integer, allocatable, dimension(:) :: lo_offset  !< Ghost zone lo sizes per active direction
        integer, allocatable, dimension(:) :: hi_offset  !< Ghost zone hi sizes per active direction
        ! Cell-boundary count per active coordinate direction (Silo only)
        integer, allocatable, dimension(:) :: dims  !< Cell-boundary counts per active direction
        ! Formatted database directory paths
        character(LEN=path_len + name_len)   :: dbdir          !< Base database directory
        character(LEN=path_len + 2*name_len) :: proc_rank_dir  !< Per-rank subdirectory
        character(LEN=path_len + 2*name_len) :: rootdir        !< Root subdirectory
        ! Formatted database file handles
        integer :: dbroot   !< Master/root file handle
        integer :: dbfile   !< Slave/local file handle
        integer :: optlist  !< Silo options list handle (per-call scratch)
        ! Variable count for Binary format
        integer :: dbvars  !< Total flow variables to write
    end type output_context

    type bc_patch_parameters
        integer                :: geometry
        integer                :: type
        integer                :: dir
        integer                :: loc
        real(wp), dimension(3) :: centroid
        real(wp), dimension(3) :: length
        real(wp)               :: radius
    end type bc_patch_parameters

    !> Derived type adding beginning (beg) and end bounds info as attributes
    type bounds_info
        real(wp) :: beg
        real(wp) :: end
    end type bounds_info

    !> Grid the initial condition patches are evaluated on
    type ic_grid
        integer :: m, n, p                                       !< Last cell index in each direction
        real(wp), allocatable, dimension(:) :: x_cc, y_cc, z_cc  !< Cell centers, from index 0
        real(wp) :: dx_min, dy_min, dz_min                       !< Smallest cell widths (sets the smoothing width)
        real(wp) :: dx_cell, dy_cell, dz_cell                    !< The frame's own cell widths: dx, dy, dz in analytic patches
        logical :: hardcoded = .false.                           !< The pre_process grid that hard-coded patches (hcid) assume
    end type ic_grid

    !> Defines parameters for a Model Patch
    type ic_model_parameters
        character(LEN=pathlen_max) :: filepath   !< Path the STL file relative to case_dir.
        real(wp), dimension(1:3)   :: translate  !< Translation of the STL object.
        real(wp), dimension(1:3)   :: scale      !< Scale factor for the STL object.
        real(wp), dimension(1:3)   :: rotate     !< Angle to rotate the STL object along each cartesian coordinate axis, in radians.
        integer                    :: spc        !< Number of samples per cell to use when discretizing the STL object.
        real(wp)                   :: threshold  !< Threshold to turn on smoothen STL patch.
    end type ic_model_parameters

    type :: t_triangle
        real(wp), dimension(1:3,1:3) :: v  !< Vertices of the triangle
        real(wp), dimension(1:3)     :: n  !< Normal vector
    end type t_triangle

    type :: t_bbox
        real(wp), dimension(1:3) :: min  !< Minimum coordinates
        real(wp), dimension(1:3) :: max  !< Maximum coordinates
    end type t_bbox

    type :: t_model
        integer                       :: ntrs    !< Number of triangles
        type(t_triangle), allocatable :: trs(:)  !< Triangles
    end type t_model

    type :: t_model_array
        ! Original CPU-side fields (unchanged)
        type(t_model), allocatable              :: model                !< STL/OBJ geometry model
        real(wp), allocatable, dimension(:,:,:) :: boundary_v           !< Boundary vertices
        integer                                 :: boundary_edge_count  !< Number of boundary edges

        ! GPU-friendly flattened arrays
        integer                                 :: ntrs   !< Copy of model%ntrs
        real(wp), allocatable, dimension(:,:,:) :: trs_v  !< Triangle vertices (3, 3, ntrs)
        real(wp), allocatable, dimension(:,:)   :: trs_n  !< Triangle normals (3, ntrs)
    end type t_model_array

    !> Derived type adding initial condition (ic) patch parameters as attributes NOTE: The requirements for the specification of the
    !! above parameters are strongly dependent on both the choice of the multicomponent flow model as well as the choice of the
    !! patch geometry.
    type ic_patch_parameters

        integer :: geometry  !< Type of geometry for the patch
        real(wp) :: x_centroid, y_centroid, z_centroid  !< Geometric center coordinates of the patch
        real(wp) :: length_x, length_y, length_z  !< Dimensions of the patch. x,y,z Lengths.
        real(wp) :: radius  !< Dimensions of the patch. radius.
        real(wp), dimension(3) :: radii  !< Elliptical/ellipsoidal patch radii in x, y, z
        real(wp) :: epsilon, beta  !< The isentropic vortex parameters for the amplitude of the disturbance and domain of influence.
        real(wp), dimension(2:9) :: a  !< Used by hardcoded IC and as temporary variables.

        ! Geometry 13 (2D modal Fourier): fourier_cos(n), fourier_sin(n) for mode n
        real(wp), dimension(1:max_2d_fourier_modes) :: fourier_cos, fourier_sin
        !> When true, clip boundary radius: R(theta) = max(R(theta), modal_r_min) (Non-exp form only)
        logical  :: modal_clip_r_to_min
        real(wp) :: modal_r_min         !< Minimum boundary radius when modal_clip_r_to_min is true (Non-exp form only)
        logical  :: modal_use_exp_form  !< When true, boundary = radius*exp(Fourier series)
        ! Geometry 14 (3D spherical harmonic): sph_har_coeff(l,m) for real Y_lm
        real(wp), dimension(0:max_sph_harm_degree,-max_sph_harm_degree:max_sph_harm_degree) :: sph_har_coeff
        real(wp), dimension(3) :: normal  !< Patch orientation normal vector (x, y, z)
        logical, dimension(0:num_patches_max - 1) :: alter_patch  !< Overwrite permissions for preceding patches
        logical :: smoothen  !< Whether patch boundaries are smoothed across cells
        integer :: smooth_patch_id  !< Identity (id) of the patch with which current patch is to get smoothed
        real(wp) :: smooth_coeff  !< Smoothing stencil size coefficient
        real(wp), dimension(num_fluids_max) :: alpha_rho
        real(wp) :: rho
        real(wp), dimension(3) :: vel
        real(wp) :: pres
        real(wp), dimension(num_fluids_max) :: alpha
        real(wp) :: gamma
        real(wp) :: pi_inf
        real(wp) :: cv
        real(wp) :: qv
        real(wp) :: qvp  !< Reference entropy per unit mass (SGEOS)
        real(wp) :: Bx, By, Bz  !< Magnetic field components; B%x is not used for 1D
        real(wp), dimension(6) :: tau_e  !< Elastic stresses added to primitive variables if hypoelasticity = True
        real(wp) :: R0  !< Bubble size
        real(wp) :: V0  !< Bubble velocity
        real(wp) :: p0  !< Bubble pressure
        real(wp) :: m0  !< Bubble mass
        integer :: hcid  !< Hardcoded initial condition ID
        real(wp) :: cf_val  !< Color function value
        real(wp) :: Y(1:num_species)  !< Species mass fractions

        ! STL/OBJ model patch: index into the shared stl_models(:) table
        integer :: model_id    !< index into stl_models(:) for STL/OBJ geometry patches
        integer :: airfoil_id  !< index into ib_airfoil(:) for NACA airfoil patches
    end type ic_patch_parameters

    !> User-input parameters for a NACA 4-digit airfoil (namelist-safe: scalars only)
    type ib_airfoil_parameters
        real(wp) :: c = dflt_real  !< chord length
        real(wp) :: p = dflt_real  !< maximum camber position (fraction of chord)
        real(wp) :: t = dflt_real  !< maximum thickness (fraction of chord)
        real(wp) :: m = dflt_real  !< maximum camber (fraction of chord)
    end type ib_airfoil_parameters

    !> Computed surface grid for a NACA airfoil (simulation-only, not in namelist)
    type ib_airfoil_grid
        integer               :: Np = 0        !< number of surface grid points per surface
        real(wp), allocatable :: upper(:,:,:)  !< upper segments (1:Np-1, vertex 1/vertex 2/normal, x/y), as STL boundary_v
        real(wp), allocatable :: lower(:,:,:)  !< lower segments (1:Np-1, vertex 1/vertex 2/normal, x/y), as STL boundary_v
    end type ib_airfoil_grid

    !> User-input parameters for an STL/OBJ immersed boundary model (namelist-safe: scalars + fixed arrays)
    type ib_stl_parameters
        character(LEN=pathlen_max) :: model_filepath   !< Path to the STL file relative to case_dir.
        real(wp), dimension(1:3)   :: model_translate  !< Translation of the STL object.
        real(wp), dimension(1:3)   :: model_scale      !< Scale factor for the STL object.
        real(wp)                   :: model_threshold  !< Threshold to turn on smooth STL patch.
    end type ib_stl_parameters

    type ib_patch_parameters
        integer  :: geometry  !< Type of geometry for the patch
        integer  :: gbl_patch_id
        integer  :: owner_rank  !< MPI rank whose subdomain holds the centroid; the only rank that sums this IB's force
        real(wp) :: x_centroid, y_centroid, z_centroid  !< Geometric center coordinates of the patch

        !> Centroid locations of intermediate steps in the time_stepper module
        real(wp)                 :: step_x_centroid, step_y_centroid, step_z_centroid
        real(wp), dimension(1:3) :: centroid_offset  !< offset of center of mass from computed cell center for odd-shaped IBs
        real(wp), dimension(1:3) :: angles
        real(wp), dimension(1:3) :: step_angles
        !> matrix that converts from IB reference frame to fluid reference frame
        real(wp), dimension(1:3,1:3) :: rotation_matrix
        !> matrix that converts from fluid reference frame to IB reference frame
        real(wp), dimension(1:3,1:3) :: rotation_matrix_inverse
        integer                      :: airfoil_id                    !< index into ib_airfoil(:) for airfoil geometry patches
        integer                      :: model_id                      !< index into stl_models(:) for STL/OBJ geometry patches
        real(wp)                     :: length_x, length_y, length_z  !< Dimensions of the patch. x,y,z Lengths.
        real(wp)                     :: radius                        !< Dimensions of the patch. radius.
        logical                      :: slip

        ! Thermal immersed-boundary condition
        !    0 = zero-normal-gradient temperature
        !    1 = prescribed wall temperature (Twall)
        !    2 = reacting surface energy balance
        !    3 = lumped solid: Twall evolves with the body's heat balance
        integer  :: thermal_bc
        real(wp) :: Twall
        real(wp) :: thermal_layer        !< Initial conductive-layer thickness around a thermal_bc = 1, 2 or 3 IB [m]; 0 = none
        real(wp) :: rho_solid, cp_solid  !< Solid density [kg/m^3] and heat capacity [J/kg/K] (thermal_bc = 3)
        real(wp) :: emissivity, T_rad    !< Surface emissivity and radiative surroundings temperature [K] (thermal_bc = 2 or 3)
        real(wp) :: heat_power           !< Heat supplied to the body, e.g. Joule heating [W; W/m per unit depth in 2D]
        logical  :: wall_column          !< Sub-grid wall-normal conduction column per first-layer ghost (m_ib_wall_column)
        real(wp) :: wall_column_len      !< Column length [m]; 0 = 0.15 radius

        ! Heterogeneous surface reaction    0 = none    1 = enabled
        integer :: surface_reaction
        integer :: moving_ibm  !< 0 for no moving, 1 for moving, 2 for moving on forced path
        real(wp) :: v_blow  !< Wall-normal surface blowing speed (burning/transpiring IB surface); 0 = impermeable
        integer :: inj_species  !< Injected species index at a blowing surface (chemistry); 0 = mirror ambient
        real(wp) :: burn_rate_exp  !< Pressure exponent n in v_blow*(p/p_ref)^n (Vieille's law); 0 = constant blowing
        real(wp) :: burn_rate_pref  !< Reference pressure p_ref for the pressure-coupled burn rate; 0 = coupling off
        integer :: inj_fluid  !< Fluid injected at a blowing surface (no chemistry); 0 = mirror ambient
        real(wp) :: inj_rho  !< Density of the injected fluid (inj_fluid > 0)
        real(wp) :: inj_radius  !< Radius of the injection port about inj_center; 0 = the whole surface blows
        real(wp), dimension(1:3) :: inj_center  !< Port centre, body frame, relative to the centroid
        integer :: inj_profile  !< Port blowing profile: 0 uniform, 1 parabolic, 2 one-seventh power law (v_blow at the centre)
        real(wp) :: inj_swirl  !< Swirl speed at the port edge, solid-body rotation about the outward normal (3D)
        real(wp) :: inj_tau  !< Relaxation time of the port's mass-flow control (ib_flux_wall); 0 = off
        real(wp) :: mass, moment  !< mass and moment of inertia of object used to compute forces in 2-way coupling
        !> Body-frame second moment about the centroid per unit mass (xx, yy, zz, xy, xz, yz), summed over the body's cells at
        !! set-up, for a moving body without an analytic moment of inertia
        real(wp), dimension(6)   :: inertia_b
        real(wp), dimension(1:3) :: force, torque  !< vectors for the computed force and torque values applied to an IB
        !> Last step's gasification rate and face mass out [kg/s], and fluid heat in [W] (ib_heat_wrt; per unit depth in 2D)
        real(wp) :: mdot, mdot_face, qdot
        !> ib_mass_relax bank: set from a restart, advanced by the owner rank, moved with the body at a handoff
        real(wp)                 :: mass_bank
        real(wp), dimension(1:3) :: vel
        real(wp), dimension(1:3) :: step_vel          !< velocity array used to store intermediate steps in the time_stepper module
        real(wp), dimension(1:3) :: angular_vel
        real(wp), dimension(1:3) :: step_angular_vel  !< velocity array used to store intermediate steps in the time_stepper module
        !> (vel - step_vel)/dt and its angular counterpart over the first stage; feed the ghost pressure
        real(wp), dimension(1:3) :: accel, angular_accel
        !> Prescribed kinematics (moving_ibm = 1 only): 0 = off; 1 = hinged flapping, roll about the lab x axis through the hinge
        !! and pitch about the body spanwise (y) axis through the hinge, R = Rx(phi) Ry(theta)
        integer :: kin_model
        real(wp), dimension(1:3) :: kin_hinge  !< hinge point
        real(wp), dimension(1:3) :: kin_offset  !< body-frame vector from the hinge to the patch centroid
        real(wp) :: kin_phi0, kin_theta0, kin_theta_mean  !< roll amplitude, pitch amplitude, mean pitch (rad)
        real(wp) :: kin_freq, kin_phase, kin_t0, kin_ramp  !< frequency, pitch phase lead (rad), onset time, ramp duration
        real(wp) :: kin_pitch_rate, kin_smooth  !< kin_model = 2: nominal pitch rate (rad/time) and Eldredge smoothing parameter a
    end type ib_patch_parameters

    type particle_cloud_parameters
        real(wp) :: x_centroid, y_centroid, z_centroid  !< Center of the particle bed region
        real(wp) :: length_x, length_y, length_z  !< Dimensions of the particle bed region
        integer :: num_particles  !< Number of particles to generate
        real(wp) :: radius  !< Particle radius, or the reference radius of a size distribution
        real(wp) :: mass  !< Particle mass, one for every particle (use density when sizes vary)
        real(wp) :: density  !< Particle density; each IB's mass follows from its own radius (per unit depth in 2D)
        real(wp) :: radius_sigma  !< Lognormal size spread, the standard deviation of ln(r/radius); unset is one size
        real(wp) :: radius_min, radius_max  !< Clip of the lognormal sizes (default radius*exp(-/+3 radius_sigma))
        real(wp), dimension(num_radius_classes_max) :: radius_ratio  !< Size classes: class k has r = radius*radius_ratio(k)
        real(wp), dimension(num_radius_classes_max) :: radius_fraction  !< Number fraction of each size class
        real(wp) :: min_spacing  !< Minimum surface-to-surface gap (particle centers are 2*radius + min_spacing apart)
        real(wp) :: shell_inner_radius  !< Inner radius for shell packing
        real(wp) :: shell_outer_radius  !< Outer radius for shell packing
        integer :: moving_ibm  !< Motion flag: 0=static, 1=prescribed path, 2=moving (forces)
        integer :: seed  !< Random seed for reproducible placement
        integer :: particle_type  !< PARTICLE_TYPE_IB, PARTICLE_TYPE_EL_BUBBLE or PARTICLE_TYPE_EL_PARTICLE
        integer :: cloud_geometry  !< Cloud region: GEOMETRY_BOX, an IB patch geometry number or hemisphere shell
        character(LEN=pathlen_max) :: filepath  !< Particle centres file for PACKING_METHOD_FILE
        real(wp) :: region_radius  !< Radius of a circle, sphere or cylinder region (radius is the particle's)
        real(wp), dimension(1:3) :: angles  !< Rotation of a patch-shaped region, as patch_ib%angles
        integer :: airfoil_id  !< ib_airfoil entry of an airfoil region
        integer :: model_id  !< stl_models entry of an STL region
        integer :: shell_axis  !< Axis the hemisphere shell opens toward: 1=x, 2=y, 3=z (2D ignores 3)
        integer :: packing_method  !< Packing algorithm: 1=rejection sampling, 2=lattice, 3=file
        integer :: periodic  !< Periodic overlap flag for box rejection packing: 0=off, 1=on
        real(wp) :: pdf  !< Numeric placement PDF, i.e. uniform; an analytic one is compiled in through case.fpp
    end type particle_cloud_parameters

    !> Lagrangian points of one cloud, independent of the particle type they become; rows of a particle cloud file
    type lagrangian_points
        integer                               :: num_particles       !< Number of points stored
        real(wp), allocatable, dimension(:,:) :: pos                 !< Centres, (1:3, 1:capacity)
        real(wp), allocatable, dimension(:,:) :: vel                 !< Initial velocities, (1:3, 1:capacity)
        real(wp), allocatable, dimension(:)   :: radius              !< Radius of each particle
        real(wp), allocatable, dimension(:)   :: interface_velocity  !< Initial bubble wall velocity; zero for IBs
    end type lagrangian_points

    !> Derived type annexing the physical parameters (PP) of the fluids. These include the specific heat ratio function and liquid
    !! stiffness function.
    type physical_parameters
        real(wp)               :: gamma              !< Sp. heat ratio
        real(wp)               :: pi_inf             !< Liquid stiffness
        real(wp), dimension(2) :: Re                 !< Reynolds number
        real(wp)               :: k_therm            !< Thermal conductivity (name avoids %K, the Herschel-Bulkley index)
        real(wp)               :: cv                 !< heat capacity
        real(wp)               :: qv                 !< reference energy per unit mass for SGEOS, q (see Le Metayer (2004))
        real(wp)               :: qvp                !< reference entropy per unit mass for SGEOS, q' (see Le Metayer (2004))
        real(wp)               :: G
        integer                :: eos                !< Equation of state selector (eos_* in m_constants)
        real(wp)               :: mg_rho0            !< Mie-Gruneisen reference density
        real(wp)               :: mg_c0              !< Mie-Gruneisen bulk sound speed at mg_rho0
        real(wp)               :: mg_s               !< Mie-Gruneisen linear Hugoniot slope, u_s = c0 + s u_p
        real(wp)               :: mg_gruneisen       !< Gruneisen coefficient Gamma_G (not the shear modulus G)
        real(wp)               :: mg_gruneisen_a     !< d(Gamma_G)/d(mu): Gamma_G = Gamma_0 + a mu, zero keeps it constant
        real(wp)               :: mg_t0              !< temperature at the reference density (for T output)
        real(wp)               :: mg_s2, mg_s3       !< u_s = c0 + s u_p + s2 u_p^2 + s3 u_p^3; zero keeps the fit linear
        real(wp)               :: jwl_a              !< JWL A
        real(wp)               :: jwl_b              !< JWL B
        real(wp)               :: jwl_r1             !< JWL R1
        real(wp)               :: jwl_r2             !< JWL R2
        real(wp)               :: jwl_omega          !< JWL omega (its Gruneisen coefficient)
        real(wp)               :: jwl_rho0           !< JWL reference density
        real(wp)               :: jwl_t0             !< temperature at the reference density (for T output)
        real(wp)               :: vinet_k0           !< Vinet bulk modulus at rho0
        real(wp)               :: vinet_k0p          !< Vinet pressure derivative of the bulk modulus
        real(wp)               :: vinet_rho0         !< Vinet reference density
        real(wp)               :: vinet_gruneisen    !< Gruneisen coefficient at rho0
        real(wp)               :: vinet_gruneisen_a  !< d(Gamma_G)/d(mu)
        real(wp)               :: vinet_t0           !< temperature at the reference density (for T output)
        logical                :: non_newtonian      !< Enable Herschel-Bulkley non-Newtonian viscosity
        real(wp)               :: K                  !< HB consistency index
        real(wp)               :: nn                 !< HB flow behavior index
        real(wp)               :: tau0               !< HB yield stress (0 => power-law)
        real(wp)               :: hb_m               !< Papanastasiou regularization parameter
        real(wp)               :: mu_min             !< Lower viscosity clamp (inactive sentinel = dflt_real)
        real(wp)               :: mu_max             !< Upper viscosity clamp (required when non_newtonian)
        real(wp)               :: mu_bulk            !< Bulk viscosity for NN (inactive sentinel = dflt_real)
    end type physical_parameters

    !> Derived type annexing the physical parameters required for sub-grid bubble models
    type subgrid_bubble_physical_parameters
        real(wp) :: R0ref    !< reference bubble radius
        real(wp) :: p0ref    !< reference pressure
        real(wp) :: rho0ref  !< reference density
        real(wp) :: T0ref    !< reference temperature
        real(wp) :: ss       !< surface tension between host and gas (bubble)
        real(wp) :: pv       !< vapor pressure of host
        real(wp) :: vd       !< vapor diffusivity in gas (bubble)
        real(wp) :: mu_l     !< viscosity of host in liquid state
        real(wp) :: mu_v     !< viscosity of host in vapor state
        real(wp) :: mu_g     !< viscosity of gas (bubble)
        real(wp) :: gam_v    !< specific heat ratio of host in vapor state
        real(wp) :: gam_g    !< specific heat ratio of gas (bubble)
        real(wp) :: M_v      !< Molecular weight of host
        real(wp) :: M_g      !< Molecular weight of gas (bubble)
        real(wp) :: k_v      !< thermal conductivity of host in vapor state
        real(wp) :: k_g      !< thermal conductivity of gas (bubble)
        real(wp) :: cp_v     !< specific heat capacity in constant pressure of host in vapor state
        real(wp) :: cp_g     !< specific heat capacity in constant pressure of gas (bubble)
        real(wp) :: R_v      !< gas constant of host in vapor state
        real(wp) :: R_g      !< gas constant of gas (bubble)
    end type subgrid_bubble_physical_parameters

    !> Physical parameters for Lagrangian solid particles
    type subgrid_particle_physical_parameters
        real(wp) :: cp_particle       !< Particle specific heat [J/(kg K)]
        real(wp) :: T0_particle       !< Initial particle temperature [K]
        real(wp) :: rho0ref_particle  !< Reference particle density
    end type subgrid_particle_physical_parameters

    type mpi_io_airfoil_ib_var
        integer, dimension(2)                    :: view
        type(vec3_dt), allocatable, dimension(:) :: var
    end type mpi_io_airfoil_ib_var

    !> Parameters for body force with spatial support
    type spbf_parameters
        real(wp)               :: amp
        real(wp)               :: x_centroid
        real(wp)               :: y_centroid
        real(wp)               :: conv_vel
        real(wp)               :: sigma
        real(wp), dimension(8) :: freq
        real(wp), dimension(8) :: phase
    end type spbf_parameters

    !> Acoustic source parameters
    type acoustic_parameters
        integer                :: pulse                  !< Type of pulse
        integer                :: support                !< Type of support
        logical                :: dipole                 !< Whether the source is a dipole or monopole
        real(wp), dimension(3) :: loc                    !< Physical location of acoustic source
        real(wp)               :: mag                    !< Acoustic pulse magnitude
        real(wp)               :: length                 !< Length of planar source (2D/3D)
        real(wp)               :: height                 !< Height of planar source (3D)
        real(wp)               :: wavelength             !< Wave length of pulse
        real(wp)               :: frequency              !< Frequency of pulse
        real(wp)               :: gauss_sigma_dist       !< sigma of Gaussian pulse multiplied by speed of sound
        real(wp)               :: gauss_sigma_time       !< sigma of Gaussian pulse
        real(wp)               :: npulse                 !< Number of cycles of pulse
        real(wp)               :: dir                    !< Direction of pulse
        real(wp)               :: delay                  !< Time-delay of pulse start
        real(wp)               :: foc_length             !< Focal length of transducer
        real(wp)               :: aperture               !< Aperture diameter of transducer
        real(wp)               :: element_spacing_angle  !< Spacing between aperture elements in 2D acoustic array
        !> Ratio of aperture element diameter to side length of polygon connecting their centers, in 3D acoustic array
        real(wp) :: element_polygon_ratio
        real(wp) :: rotate_angle    !< Angle of rotation of the entire circular 3D acoustic array
        real(wp) :: bb_bandwidth    !< Bandwidth of each frequency in broadband wave
        real(wp) :: bb_lowest_freq  !< The lower frequency bound of broadband wave
        real(wp) :: support_width   !< Spatial kernel width in cells (level-0 cells with AMR); set: the kernel is cell-averaged
        integer  :: num_elements    !< Number of elements in the acoustic array
        integer  :: element_on      !< Element in the acoustic array to turn on
        integer  :: bb_num_freq     !< Number of frequencies in the broadband wave
    end type acoustic_parameters

    !> Ghost Point for Immersed Boundaries
    type ghost_point
        integer, dimension(3)        :: loc            !< Physical location of the ghost point
        real(wp), dimension(3)       :: ip_loc         !< Physical location of the image point
        real(wp)                     :: ip_dist        !< Distance from the boundary intercept to the image point
        integer, dimension(3)        :: ip_grid        !< Top left grid point of IP
        integer, dimension(3)        :: ip_stencil     !< Lower corner of the interpolation stencil (ib_ip_width cells wide)
        real(wp), dimension(3, 3, 3) :: interp_coeffs  !< Interpolation coefficients of the image point, from ip_stencil
        logical                      :: interp_valid   !< .false. if every image point stencil cell lies inside an IB
        real(wp)                     :: T_cond         !< Temperature the wall conduction sees (chemistry); T_cond_unset = none
        real(wp)                     :: T_save         !< The ghost's own temperature while T_cond stands in for it
        integer                      :: ib_patch_id    !< ID of the IB Patch the ghost point is part of
        real(wp)                     :: levelset
        real(wp), dimension(1:3)     :: levelset_norm
        logical                      :: slip
        integer, dimension(3)        :: DB
        integer                      :: x_periodicity, y_periodicity, z_periodicity
    end type ghost_point

    !> Species parameters
    type species_parameters
        character(LEN=name_len) :: name  !< Name of species
    end type species_parameters

    !> Chemistry parameters
    type chemistry_parameters
        character(LEN=name_len) :: cantera_file  !< Path to Cantera file
        logical                 :: diffusion
        logical                 :: reactions

        !> Method of determining gamma.
        !> gamma_method = 1: Ref. Section 2.3.1 Formulation of doi:10.7907/ZKW8-ES97.
        !> gamma_method = 2: c_p / c_v where c_p, c_v are specific heats.
        integer :: gamma_method
        integer :: transport_model
        !> reaction_substeps > 0 integrates the reaction source with operator splitting: after the
        !> flow update, each cell's constant-(rho,e) reactor ODE is advanced with this many alpha-QSS
        !> sub-steps. Stabilizes stiff mechanisms (e.g. methane). 0 = off (reaction source is added to
        !> the RHS and integrated by the flow time stepper, the default behavior).
        integer :: reaction_substeps
        !> adap_substeps = T: adapt the alpha-QSS sub-step count per rank each step from a local
        !> stiffness estimate, ranging in [reaction_substeps (floor), reaction_substeps_max (ceiling)].
        !> Zero MPI: each rank sizes its own work from its own cells. Default F = fixed reaction_substeps.
        logical :: adap_substeps
        integer :: reaction_substeps_max
        !> Limit dt by the mixture's local viscous, thermal and species diffusivities rather than fluid_pp%Re.
        logical :: transport_dt
    end type chemistry_parameters

    !> Condensed-phase reactive-burn (programmed pressure detonation) parameters. The rate is
    !> dlambda/dt = k (1 - lambda) ((p - pign)/pref)^n, optionally scaled by exp(-ta/T) when ta > 0.
    type reactive_burn_parameters
        real(wp) :: k         !< Rate coefficient [1/s]
        real(wp) :: pign      !< Ignition pressure threshold [Pa]
        real(wp) :: pref      !< Reference pressure for the pressure drive [Pa]
        real(wp) :: n         !< Pressure-drive exponent
        real(wp) :: ta        !< Activation temperature [K] (0 = pure pressure-driven; > 0 adds exp(-ta/T))
        integer  :: substeps  !< Operator-split sub-steps per time step (0 = source added to the flow RHS)
    end type reactive_burn_parameters

    !> Coefficients of one fluid's equation of state, resolved once at init. Held as a record per fluid rather than as parallel
    !! arrays: every read wants several of these for a single fluid, so one base address serves them all, where fifteen arrays cost
    !! fifteen live descriptors in the Riemann kernels.
    type eos_coefficients
        real(wp) :: rho0, t0                 !< Reference density [kg/m^3] and temperature [K]
        real(wp) :: gruneisen0, gruneisen_a  !< Gruneisen closure Gamma_G = Gamma_0 + a mu
        real(wp) :: c0, s, s2, s3            !< Mie-Gruneisen Hugoniot u_s = c0 + s u_p + s2 u_p^2 + s3 u_p^3
        real(wp) :: mu_max                   !< Compression at which a cubic Hugoniot fit turns over
        real(wp) :: a, b, r1, r2             !< JWL principal isentrope p = A exp(-R1 V) + B exp(-R2 V)
        real(wp) :: k0, k0p                  !< Vinet bulk modulus and its pressure derivative
    end type eos_coefficients

    !> Lagrangian bubble parameters
    type bubbles_lagrange_parameters

        integer                    :: coupling  !< coupling_one_way or coupling_two_way
        integer                    :: cluster_type  !< Cluster model to find p_inf
        logical                    :: pressure_corrector  !< Cell pressure correction term
        integer                    :: smooth_type  !< Smoothing function. 1: Gaussian, 2:Delta 3x3
        logical                    :: heatTransfer_model  !< Activate HEAT transfer model at the bubble-liquid interface
        logical                    :: massTransfer_model  !< Activate MASS transfer model at the bubble-liquid interface
        logical                    :: write_void_evol  !< Write files to track evolution of void fraction at each time step
        logical                    :: write_bubbles  !< Write files to track the bubble evolution each time step
        logical                    :: write_bubbles_stats  !< Write the maximum and minimum radius of each bubble
        integer                    :: nBubs_glb  !< Global number of bubbles
        integer                    :: vel_model  !< Particle velocity model
        integer                    :: drag_model  !< Particle drag model
        logical                    :: pressure_force  !< Include pressure force translational motion
        logical                    :: gravity_force  !< Include gravity force in translational motion
        logical                    :: kahan_summation  !< Use Kahan summation for void fraction accumulation (improves precision)
        character(LEN=pathlen_max) :: input_path  !< Path to lag_bubbles.dat
        real(wp)                   :: epsilonb  !< Standard deviation scaling for the gaussian function
        real(wp)                   :: charwidth  !< Domain virtual depth (z direction, for 2D simulations)
        integer                    :: charNz  !< Number of grid cells in characteristic depth
        real(wp)                   :: valmaxvoid  !< Maximum void fraction permitted
    end type bubbles_lagrange_parameters

    type particle_lagrange_parameters

        integer                             :: coupling  !< coupling_one_way or coupling_two_way
        logical                             :: write_void_evol  !< Write files to track evolution of void fraction at each time step
        logical                             :: write_particles  !< Write files to track the particle evolution each time step
        integer                             :: nparticles_glb  !< Global number of particles
        integer                             :: vel_model  !< Particle motion. 0: fixed in space, 1: tracer, 2: Newton's second law
        integer                             :: heat_transfer  !< Quasi-steady heat transfer model (0 disables exchange)
        real(wp)                            :: Pr  !< Gas Prandtl number
        integer                             :: qs_force  !< Quasi-steady drag. 0: off, 1: Gidaspow, 2: Parmar, 3: Osnes
        logical                             :: qs_fluct_force  !< Quasi-steady fluctuation force
        logical                             :: pressure_gradient_force  !< Pressure gradient force
        integer                             :: added_mass_force  !< Particle added mass model
        real(wp), dimension(num_fluids_max) :: mu_ref  !< Sutherland reference viscosity per fluid
        real(wp), dimension(num_fluids_max) :: suth  !< Sutherland constant per fluid
        integer                             :: interpolation_order  !< Fluid-to-Particle barycentric interpolation order
        character(LEN=pathlen_max)          :: input_path  !< Path to the particle input file
        real(wp)                            :: charwidth  !< Domain virtual depth (z direction, for 2D simulations)
        real(wp)                            :: valmaxvoid  !< Maximum void fraction permitted
        logical                             :: load_balance  !< Place and move the rank cuts by the particle load
    end type particle_lagrange_parameters

    !> Max and min number of cells in a direction of each combination of x-,y-, and z-
    type cell_num_bounds
        integer :: mn_max, np_max, mp_max, mnp_max
        integer :: mn_min, np_min, mp_min, mnp_min
    end type cell_num_bounds

    type simplex_noise_params
        logical, dimension(3)                   :: perturb_vel
        real(wp), dimension(3)                  :: perturb_vel_freq
        real(wp), dimension(3)                  :: perturb_vel_scale
        real(wp), dimension(3, 3)               :: perturb_vel_offset
        logical, dimension(1:num_fluids_max)    :: perturb_dens
        real(wp), dimension(1:num_fluids_max)   :: perturb_dens_freq
        real(wp), dimension(1:num_fluids_max)   :: perturb_dens_scale
        real(wp), dimension(1:num_fluids_max,3) :: perturb_dens_offset
    end type simplex_noise_params

    !> An index-space rectangle in global cell indices. In v1, one t_box = one rank's subdomain. Flat leaf: no allocatable/pointer
    !! components, host-only, never namelist/broadcast.
    type t_box
        integer :: lo(3)  !< global low cell index per axis (x,y,z)
        integer :: hi(3)  !< global high cell index per axis
    end type t_box
end module m_derived_types
