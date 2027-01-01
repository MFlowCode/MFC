"""
MFC Case Parameter Constraint Validator

Validates inter-parameter dependencies and constraints before running
the Fortran codes. This catches configuration errors early and provides
user-friendly error messages.

Based on the constraints enforced in:
- src/common/m_checker_common.fpp
- src/pre_process/m_checker.fpp
- src/simulation/m_checker.fpp
- src/post_process/m_checker.fpp
"""

import fnmatch
import math
import re
from functools import lru_cache
from typing import Any, Dict, List, Set

from . import eos
from .common import MFCException
from .params.definitions import CONSTRAINTS, NAF, NB, NIB, NRC, NSM, NTS, NUM_PATCHES_MAX
from .params.eos_families import EOS_FAMILIES
from .params.namelist_parser import get_fortran_real_constants
from .state import CFG

# Above this the Ensemble-Averaged Bubble Model's O(alpha) expansion, which enters the closure as
# 1/(1 - alpha), is outside the dilute limit it is derived in (MFlowCode/MFC#1793).
DILUTE_VOID_FRACTION_MAX = 0.1

# Physics documentation for check methods.
# Each entry maps a check method name to metadata used by gen_physics_docs.py
# to auto-generate docs/documentation/physics_constraints.md.
# See the contributing guide for how to add entries.
PHYSICS_DOCS = {
    "check_inflow_ramp": {
        "title": "Inflow Ramp",
        "category": "Boundary Conditions",
        "math": r"f(t) = f_0 + (1 - f_0)\left[1 + \tanh\left(6 (t - t_0)/\tau - 3\right)\right]/2",
        "explanation": "A ramped inflow scales the inflow velocity from a fraction f_0 of its final value to "
        "that value over a duration tau. It requires an inflow to act on (grcbc_in, or a Dirichlet boundary or patch), "
        "a non-negative duration, and f_0 in [0, 1].",
    },
    # Thermodynamic Constraints
    "check_stiffened_eos": {
        "title": "Stiffened EOS Positivity",
        "category": "Thermodynamic Constraints",
        "math": r"\Gamma > 0, \quad \Pi_\infty \geq 0, \quad c_v \geq 0",
        "explanation": "The equation-of-state parameters must satisfy basic positivity requirements for thermodynamic stability.",
        "references": ["Wilfong26"],
    },
    "_check_initial_states_inside_eos": {
        "title": "Initial States Inside a State-Dependent Equation of State",
        "category": "Thermodynamic Constraints",
        "math": r"\rho e = \Gamma p + \Pi(\rho) > 0, \quad \Gamma c^2 = \frac{(\Gamma + 1) p + \Pi}{\rho} - \Pi' - p\,\Gamma' > 0",
        "explanation": (
            "A reference-curve EOS is only defined where the internal energy and the sound speed it implies are positive; "
            "outside that region the solver has no clamp and produces NaNs. Every patch is checked at the state it starts "
            "each state-dependent fluid in."
        ),
        "references": [],
    },
    "check_eos_selector": {
        "title": "Equation of State Selector",
        "category": "Thermodynamic Constraints",
        "math": r"\rho e = \Gamma\,p + \Pi(\rho), \quad \Gamma = 1/\Gamma_G, \quad \Pi(\rho) = \rho\, e_{\mathrm{ref}}(\rho) - p_{\mathrm{ref}}(\rho)/\Gamma_G",
        "explanation": (
            "Every backend supplies the same two coefficients, and a case may only set the parameters its backend reads: an "
            "ideal gas has no pi_inf, and a state-dependent fluid (mie_gruneisen, jwl, vinet) has neither gamma nor pi_inf; qv stays "
            "a formation energy shared by every family. A family's parameters are read only when that family is selected, and a "
            "temperature (T_wrt, or an Arrhenius burn rate) needs the reference temperature *_t0 as well as cv. The initial state "
            "of every patch must lie inside the equation of state (rho e > 0 and c^2 > 0). The features a state-dependent fluid "
            "is refused with still read stiffened-gas coefficients directly."
        ),
        "references": ["Wilfong26"],
    },
    "check_eos_parameter_sanity": {
        "title": "EOS Parameter Sanity (Transformed Gamma)",
        "category": "Thermodynamic Constraints",
        "math": r"\Gamma = \frac{1}{\gamma - 1}",
        "explanation": ("MFC uses the transformed stiffened gas parameter. A common mistake is entering the physical gamma (e.g., 1.4 for air) instead of the transformed value 1/(gamma-1) = 2.5."),
        "references": ["Wilfong26", "Allaire02"],
    },
    "check_patch_physics": {
        "title": "Patch Initial Condition Constraints",
        "category": "Thermodynamic Constraints",
        "math": r"p > 0, \quad \alpha_i \rho_i \geq 0, \quad 0 \leq \alpha_i \leq 1",
        "explanation": ("All initial patch pressures must be strictly positive. Partial densities must be non-negative. Volume fractions must be in [0,1]."),
    },
    # Mixture Constraints
    "check_volume_fraction_sum": {
        "title": "Volume Fraction Sum",
        "category": "Mixture Constraints",
        "math": r"\sum_{i=1}^{N_f} \alpha_i = 1",
        "explanation": "For multi-component models, volume fractions must satisfy the mixture constraint.",
        "exceptions": [
            "Single-fluid Euler-Euler bubble models (alpha represents void fraction)",
            "Lagrangian bubble models (Lagrangian phase not tracked on Euler grid)",
            "IBM cases (alpha acts as level-set indicator)",
            "Alter patches and hard-coded IC patches (values computed at runtime)",
            "Analytical expressions (cannot validate statically)",
        ],
    },
    "check_alpha_rho_consistency": {
        "title": "Alpha-Rho Consistency",
        "category": "Mixture Constraints",
        "math": r"\alpha_j = 0 \Rightarrow \alpha_j \rho_j = 0, \quad \alpha_j > 0 \Rightarrow \alpha_j \rho_j > 0",
        "explanation": ("Warns about physically inconsistent combinations: density assigned to an absent phase, or a present phase with zero density."),
    },
    # Domain and Geometry
    "check_domain_bounds": {
        "title": "Domain Bounds",
        "category": "Domain and Geometry",
        "math": r"x_{\mathrm{end}} > x_{\mathrm{beg}}, \quad y_{\mathrm{end}} > y_{\mathrm{beg}}, \quad z_{\mathrm{end}} > z_{\mathrm{beg}}",
        "explanation": "Each active spatial dimension must have positive extent.",
    },
    "check_simulation_domain": {
        "title": "Dimensionality",
        "category": "Domain and Geometry",
        "math": r"m > 0, \quad n \geq 0, \quad p \geq 0",
        "explanation": ("The x-direction must have cells. Cannot have z without y. Cylindrical coordinates require odd p."),
    },
    "check_domain_extents": {
        "title": "Domain Extents Specified",
        "category": "Domain and Geometry",
        "math": r"m > 0 \Rightarrow x_{\mathrm{beg}}, x_{\mathrm{end}} \ \mathrm{set}",
        "explanation": (
            "Every dimension that has cells needs its physical extents so that the grid can be generated. Skipped on restarts (old_grid = T), where the mesh is read from the existing grid files."
        ),
    },
    "check_patch_within_domain": {
        "title": "Patch Within Domain",
        "category": "Domain and Geometry",
        "explanation": ("For patches with centroid + length geometry, the bounding box must not be entirely outside the computational domain. Skipped when grid stretching is active."),
    },
    # Velocity and Dimensional Consistency
    "check_velocity_components": {
        "title": "Velocity Components in Inactive Dimensions",
        "category": "Velocity and Dimensional Consistency",
        "math": r"n = 0 \Rightarrow v_2 = 0, \quad p = 0 \Rightarrow v_3 = 0",
        "explanation": "Setting velocity components in dimensions that do not exist is almost certainly a mistake.",
        "exceptions": ["MHD simulations (transverse velocity couples to magnetic field in 1D)"],
    },
    # Model Equations
    "check_model_eqns_and_num_fluids": {
        "title": "Model Equation Selection",
        "category": "Model Equations",
        "explanation": ("Model 1: gamma-law single-fluid. Model 2: five-equation (Allaire). Model 3: six-equation (Saurel). Model 4: four-equation (single-component with bubbles)."),
        "references": ["Wilfong26", "Allaire02", "Saurel09"],
    },
    # Boundary Conditions
    "check_boundary_conditions": {
        "title": "Boundary Condition Compatibility",
        "category": "Boundary Conditions",
        "explanation": ("Periodicity must match on both ends. Valid BC values range from -1 to -17. Cylindrical coordinates have specific BC requirements at the axis."),
    },
    # Bubble Physics
    "check_bubbles_euler": {
        "title": "Euler-Euler Bubble Model",
        "category": "Bubble Physics",
        "math": r"\Gamma_l\,p_l = \frac{1}{1-\alpha}\left(E - \tfrac{1}{2}\rho|\mathbf{u}|^2\right) - \Pi_{\infty,l}",
        "explanation": (
            "Requires nb >= 1, positive reference quantities. Polydisperse requires odd nb > 1 and poly_sigma > 0. "
            "QBMM requires nnode = 4. The closure is written for a single carrier liquid, whose own coefficients "
            "enter undiluted with the void fraction appearing only as the 1/(1 - alpha) on the energy, so "
            "num_fluids <= 2 (the last advection slot being the void)."
        ),
        "references": ["Bryngelson21"],
    },
    "check_bubbles_euler_simulation": {
        "title": "Bubble Simulation Constraints",
        "category": "Bubble Physics",
        "explanation": ("Requires HLLC Riemann solver and arithmetic average. Five-equation model does not support Gilmore bubble_model."),
    },
    "check_bubbles_lagrange": {
        "title": "Euler-Lagrange Bubble Model",
        "category": "Bubble Physics",
        "explanation": (
            "2D/3D only. Requires polytropic = F and thermal = 3. Not compatible with model_eqns = 3. cluster_type = 1 requires fd_order = 2 or 4. "
            "coupling in {one_way, two_way}. Kahan summation not compatible with --mixed precision."
        ),
    },
    "check_particle_temperature_output": {
        "title": "Particle Temperature Output",
        "category": "Particle Physics",
        "explanation": "lag_temp_wrt requires particles_lagrange = T and particle_params%heat_transfer in the range 1 to 5.",
    },
    "check_particles_lagrange": {
        "title": "Euler-Lagrange Particle Model",
        "category": "Particle Physics",
        "explanation": (
            "2D/3D only, 5-equation model, stiffened-gas or ideal-gas EOS; not with bubbles_lagrange, bubbles_euler, ib, igr, "
            "cyl_coord, body forces, or bubble-only lag_*_wrt outputs. "
            "two_way and four_way coupling need pressure_gradient_force = T; four_way needs vel_model = 2 and collision_model > 0; "
            "collision_model needs ib or four_way particles; added_mass_force needs coupling = two_way or four_way; qs_fluct_force needs qs_force > 0; "
            "lag_voidfrac_wrt needs particles_lagrange; rho0ref_particle > 0. "
            "lag_db_wrt needs parallel_io = T. "
            "load_balance needs particles_lagrange and parallel_io = T, and is not supported with amr, proj_method, file_per_process, boundary patches or Dirichlet (-17) boundaries. "
            "coupling in {one_way, two_way, four_way}, qs_force in {0..3}, added_mass_force in {0, 1}, even interpolation_order > 0, "
            "fd_order = 2 or 4 (centered gradient stencil and halo width), interpolation_order/2 <= 4 (<= 2 + fd_order/2 with the "
            "pressure-gradient or added-mass force), charwidth > 0 in 2D, 0 < valmaxvoid < 1. "
            "heat_transfer in {0..5} (0 disables heat transfer). Heat transfer requires one nonreacting ideal gas and positive "
            "cp_particle, T0_particle, cv, gamma and Pr. "
            "Inviscid, non-chemistry QS drag or particle heat transfer needs mu_ref(l) > 0 per fluid; suth(l) is optional but positive if given."
        ),
    },
    "check_reactive_burn": {
        "title": "Condensed-Phase Reactive Burn",
        "category": "Combustion",
        "explanation": (
            "Programmed pressure-driven burn converting a reactant fluid to a product fluid on the multi-fluid model. "
            "Requires model_eqns = 2 or 3 and num_fluids = 2 (reactant, product) sharing the stiffened-gas EOS "
            "(equal gamma, pi_inf) with qv_reactant > qv_product. rburn%k (> 0), rburn%pign (> 0), rburn%pref (> 0), "
            "and rburn%n (>= 0) must all be set. rburn%ta (activation temperature [K]) is optional and must be >= 0; "
            ">0 adds an Arrhenius exp(-rburn%ta/T) factor and requires fluid_pp(1)%cv > 0."
        ),
    },
    # Numerical Schemes
    "check_weno": {
        "title": "WENO Reconstruction",
        "category": "Numerical Schemes",
        "explanation": ("weno_order must be 1, 3, 5, or 7. Grid must have enough cells. Only one of mapped_weno, wenoz, teno can be active."),
    },
    "check_mpp_lim": {
        "title": "Volume-Fraction Clipping (mpp_lim)",
        "category": "Numerical Schemes",
        "math": r"\alpha_i \leftarrow \min(\max(\alpha_i, 0), 1) \Big/ \textstyle\sum_j \min(\max(\alpha_j, 0), 1)",
        "explanation": (
            "mpp_lim clips the volume fractions (and partial densities) where the mixture equation of state is formed, "
            "and in the 6-equation model also in the conserved state, without changing the energy, so it breaks the "
            "pressure equilibrium of a moving material interface. A warning is issued when it is on, except with AMR "
            "(which requires it for num_fluids > 1) and Euler-Euler bubbles (where it selects the multi-component closure)."
        ),
    },
    "check_muscl": {
        "title": "MUSCL Reconstruction",
        "category": "Numerical Schemes",
        "explanation": "muscl_order must be 1 or 2. Second order requires muscl_lim in {0,1,2,3,4,5}.",
    },
    "check_time_stepping": {
        "title": "Time Stepping",
        "category": "Numerical Schemes",
        "explanation": ("time_stepper in {1,2,3}. Fixed dt must be positive. CFL-based modes require cfl_target in (0,1]."),
    },
    "check_viscosity": {
        "title": "Viscosity",
        "category": "Numerical Schemes",
        "math": r"\mathrm{Re}_1 > 0, \quad \mathrm{Re}_2 > 0",
        "explanation": (
            "Reynolds numbers must be positive. Not supported with model_eqns = 1. weno_Re_flux requires weno_avg = T: "
            "the cell gradient from a cell's own two WENO face values is not damped by the viscous operator once the "
            "WENO weights are nonlinear, so grid-scale noise grows at any time step."
        ),
    },
    "check_heat_conduction": {
        "title": "Fourier Heat Conduction",
        "category": "Numerical Schemes",
        "math": r"k_i \geq 0, \quad k = \sum_i \alpha_i k_i",
        "explanation": (
            "fluid_pp(i)%k_therm must be non-negative and, when positive, requires fluid_pp(i)%cv > 0 (the "
            "thermal-equilibrium mixture temperature is undefined without it). Only the stiffened-gas and "
            "ideal-gas equations of state are supported, and only model_eqns = 2 (5-equation) or 3 (6-equation): "
            "the mixture conductivity is weighted by the volume fractions those models carry, which model_eqns = 1 "
            "does not have. Not supported with igr or chemistry (which carries its own mixture-averaged conduction)."
        ),
    },
    # Feature Compatibility
    "check_mhd": {
        "title": "Magnetohydrodynamics (MHD)",
        "category": "Feature Compatibility",
        "explanation": (
            "Requires model_eqns = 2, num_fluids = 1, HLL or HLLD Riemann solver. No relativity with HLLD. "
            "The relativistic enthalpy h = 1 + (Gamma + 1)p/rho carries no stiffness, so relativity requires pi_inf = 0."
        ),
    },
    "check_surface_tension": {
        "title": "Surface Tension",
        "category": "Feature Compatibility",
        "explanation": (
            "Requires model_eqns 2 or 3, num_fluids = 2, and the HLLC solver. The balanced-force model (surface_tension_model = 2) "
            "requires model_eqns = 2 and wave_speeds = 1, and does not yet support 3D cylindrical coordinates, AMR or characteristic boundaries; "
            "with proj_method it acts on faces in the pressure solve instead, without those requirements."
        ),
    },
    "check_hypoelasticity": {
        "title": "Hypoelasticity",
        "category": "Feature Compatibility",
        "explanation": "Requires model_eqns = 2, HLL/HLLC/HLLD Riemann solver.",
    },
    "check_phase_change": {
        "title": "Phase Change",
        "category": "Feature Compatibility",
        "explanation": "Model 2: relax_model 5 or 6. Model 3: relax_model 1, 4, 5, or 6.",
    },
    "check_alt_soundspeed": {
        "title": "Alternative Sound Speed",
        "category": "Feature Compatibility",
        "explanation": "Requires model_eqns = 2, exactly two fluid components, HLL/HLLC/HLLD solver. Incompatible with bubbles.",
    },
    "check_igr": {
        "title": "Iterative Generalized Riemann (IGR)",
        "category": "Feature Compatibility",
        "explanation": ("Requires model_eqns = 2 and a 2D or 3D case. Incompatible with characteristic BCs, bubbles, MHD, and elastic models."),
    },
    "check_projection_simulation": {
        "title": "All-Mach Pressure Projection",
        "category": "Feature Compatibility",
        "explanation": (
            "Five-equation (Allaire, model_eqns = 2) or six-equation (model_eqns = 3) model on a Cartesian grid. The six-equation "
            "pressure solve uses the frozen modulus sum(alpha_k K_k), or Wood's modulus with proj_woods_modulus, and rebuilds the "
            "phase energies from the solved pressure, so interface compression (int_comp) is allowed with it and relax is not. "
            "Walls, periodic, extrapolation (pressure outlets with pres_out) "
            "and Dirichlet (-17) boundaries only; the pressure solve replaces the Riemann solver, so physics that feeds it "
            "(spatial or synthetic forcing, bubbles, elasticity, MHD, chemistry) is not yet supported. Immersed boundaries must be "
            "stationary, no-slip, adiabatic and inert, without amr: the solve closes the faces of their cells, a staircase wall, and the "
            "ghost cells set the velocity at the surface. "
            "Uniform body forces (bf_x/y/z) enter the face predictor, which keeps hydrostatic states at rest; viscosity "
            "(weno_Re_flux = F) and heat conduction are explicit; surface tension is either the capillary stress tensor or, with "
            "surface_tension_model = 2, a balanced-force CSF on faces."
        ),
    },
    "check_non_newtonian": {
        "title": "Non-Newtonian (Herschel-Bulkley) Viscosity",
        "category": "Feature Compatibility",
        "math": r"\tau = (\tau_0 + K \dot{\gamma}^n) \hat{e}, \quad \mu_{\rm eff} \in [\mu_{\min}, \mu_{\max}]",
        "explanation": (
            "Per-fluid Herschel-Bulkley shear-dependent viscosity. "
            "Requires viscous=T, model_eqns 2 or 3, riemann_solver 1 (HLL) or 2 (HLLC), "
            "and K, nn, mu_max to be set. "
            "When tau0 > 0, hb_m (Papanastasiou regularization) must also be set. "
            "K, nn, mu_max must be positive; mu_min and hb_m must be positive when set; tau0 must be non-negative. "
            "Re(2) and mu_bulk (bulk viscosity) are rejected for non-Newtonian fluids, "
            "and HB parameters are rejected on fluids without non_newtonian=T. "
            "Incompatible with igr."
        ),
        "references": ["Papanastasiou87"],
        "docs_section": "sec-non-newtonian",
    },
    # Adaptive Mesh Refinement
    "check_amr": {
        "title": "Adaptive Mesh Refinement (AMR)",
        "category": "Adaptive Mesh Refinement",
        "explanation": (
            "Block-structured AMR adds up to amr_max_blocks refined blocks at amr_ref_ratio:1 refinement "
            "(amr_ref_ratio = 2 or 4); amr_max_level > 1 nests blocks recursively and needs amr_max_blocks >= amr_max_level; "
            "static nesting with ib goes up to amr_max_level = 2. "
            "Requires WENO or MUSCL reconstruction (recon_type = 1 or 2) or IGR, SSP-RK (time_stepper = 1, 2 or 3; 2 or 3 with amr_subcycle) and "
            "model_eqns = 2 or 3; num_fluids > 1 additionally requires mpp_lim. Surface tension and acoustic sources run on any "
            "number of levels. Euler-Euler bubbles (QBMM included) need one fluid, amr_prolong = 1, no adap_dt and no ib. IGR needs "
            "num_procs = 1. Incompatible with 3D cylindrical coordinates, stretched grids, 2D/3D MHD and airfoil "
            "patches; characteristic boundaries are supported. Operator-split "
            "reaction and burn substeps also run on each block. No immersed body may have a reacting surface under ib_mass_relax; "
            "wall columns and ib_flux_wall need static blocks, and ib_flux_wall runs without ib_surface_wrt, ib_heat_wrt, thermal_bc = 3 or inj_tau. The "
            "isothermal wall (thermal_bc = 1), with or without chemistry, its thermal layer, the energy balance (thermal_bc = 2) and "
            "the lumped wall (thermal_bc = 3) are supported. amr_subcycle excludes force-driven particle clouds. Lagrangian bubbles and "
            "particles live under level-1 blocks in lock-step runs with amr_max_level = 1 and a fixed dt (particles without added "
            "mass or four-way coupling); otherwise the blocks are kept clear of the cloud. The pressure tag "
            "(amr_tag_var = 4) excludes relativity. Dynamic regrid (amr_regrid_int > 0) requires amr_tag_eps > 0 "
            "and amr_buf >= 1. Under MPI a block covers at most about half of a rank's subdomain per dimension unless "
            "amr_max_grid_size caps it explicitly. See docs/documentation/amr.md."
        ),
    },
    "check_amr_axisymmetric": {
        "title": "AMR in 2D Axisymmetric Coordinates",
        "category": "Adaptive Mesh Refinement",
        "explanation": (
            "With cyl_coord = T, AMR supports 2D axisymmetric runs (p = 0) on any number of levels with "
            "model_eqns = 2 and either amr_prolong. Blocks may rest on the axis. Restriction, prolongation and the reflux are weighted "
            "by the cell volume r dr, so the r dr-weighted mass, axial momentum and energy are conserved to round-off, "
            "the capillary flux included. 3D cylindrical runs (p > 0) take one refined level (amr_max_level = 1), a periodic "
            "azimuth and blocks spanning it (amr_block_beg(3) = 0, amr_block_end(3) = p), without surface_tension, viscous or "
            "heat conduction. Not with alt_soundspeed, chemistry, ib, bubbles_lagrange, hypoelasticity or "
            "acoustic_source. See "
            "docs/documentation/amr.md."
        ),
    },
    # Forcing
    "check_mean_pressure_gradient": {
        "title": "Mean Pressure Gradient Forcing",
        "category": "Feature Compatibility",
        "math": r"f_i^{n+1} = f_i^n + \frac{G}{\Delta t}\left(Q_i^\ast - 2Q_i^n + Q_i^{n-1}\right)",
        "explanation": (
            "mean_dpdx(i) or mean_mflux(i) requires direction i to be active and periodic on both ends, in Cartesian "
            "coordinates, without proj_method. A mean_mflux target requires mean_dpdx_gain G in (0, 4/3), the stable "
            "range of the controller; a gain without a target is rejected. With amr: no ib."
        ),
    },
    "check_mean_temperature_source": {
        "title": "Mean Gas Temperature Source",
        "category": "Feature Compatibility",
        "math": r"\dot q^{n+1} = \dot q^n + \frac{G\,\overline{\rho c_v}}{\Delta t}\left(T_b^\ast - 2T_b^n + T_b^{n-1}\right)",
        "explanation": (
            "mean_qdot or mean_temp requires chemistry, Cartesian coordinates, no proj_method, periodic x, and periodic or wall "
            "(-15, -16) boundaries in y and z. A mean_temp target requires mean_temp_gain G in (0, 4/3); a gain without a target is "
            "rejected. mean_temp_wall (positive) requires a mean_temp target and Newtonian fluids; with it the viscous "
            "dissipation is removed from the energy equation (the thermally developed state excludes it). With amr: no ib "
            "and no mean_temp_wall."
        ),
    },
    "check_synthetic_turbulence": {
        "title": "Synthetic Turbulence Forcing",
        "category": "Feature Compatibility",
        "explanation": (
            "num_turbulent_sources must be > 0 and <= num_turb_sources_max. Each active forcing zone i needs "
            "turb_pos(i,d) set and synth_L(i,d) > 0 for every active dimension d (d = 1..num_dims); components "
            "beyond num_dims are unused and not required."
        ),
    },
    # Acoustic Sources
    "check_acoustic_source": {
        "title": "Acoustic Sources",
        "category": "Acoustic Sources",
        "explanation": ("Dimension-specific support types. Pulse type in {1,2,3,4}. Non-planar sources require foc_length and aperture."),
    },
    # IC Extrusion
    "check_ic_extrusion": {
        "title": "IC Extrusion File Parameters",
        "category": "IC Extrusion",
        "explanation": "Extrusion hcids (170, 270, 271, 272, 370, 371) read initial condition data from files. Both files_dir and file_extension must be set.",
    },
    # Post-Processing
    "check_vorticity": {
        "title": "Vorticity Output",
        "category": "Post-Processing",
        "explanation": "omega_wrt requires at least 2D (n > 0). 3D components require p > 0. Requires fd_order.",
    },
    "check_fft": {
        "title": "FFT Output",
        "category": "Post-Processing",
        "explanation": ("Requires 3D with all periodic boundaries. Global dimensions must be even. Incompatible with cylindrical coordinates."),
    },
}


@lru_cache(maxsize=1)
def _get_logical_params_from_registry() -> Set[str]:
    """
    Get all LOG-type parameter names from the registry.

    This replaces the hardcoded logical_params list with a dynamic lookup,
    ensuring all LOG parameters are validated without manual maintenance.

    Returns:
        Set of parameter names that have LOG type.
    """
    from .params import REGISTRY
    from .params.schema import ParamType

    return {name for name, param in REGISTRY.all_params.items() if param.param_type == ParamType.LOG}


class CaseConstraintError(MFCException):
    """Exception raised when case parameters violate constraints"""


# Initial-condition and runtime switches with no effect on the fine advance.
AMR_INERT_FLAGS = (
    "elliptic_smoothing",
    "mixlayer_*",
    "old_grid",
    "old_ic",
    "patch_icpp(*)%*",
    "perturb_flow",
    "perturb_sph",
    "simplex_*",
    "down_sample",
    "nv_uvm_*",
    "rdma_mpi",
)

# Logical switches AMR accepts (fnmatch patterns over the case's keys). AMR fails closed: a switch set true and absent here is
# rejected, so new physics must first satisfy the grid-swap contract (docs/documentation/amr_implementation.md) and be added.
AMR_VETTED_FLAGS = (
    "amr*",
    "acoustic_source",
    "acoustic(*)%dipole",
    "adap_dt",
    "alt_soundspeed",
    "bc_[xyz]%isothermal_*",
    "bc_[xyz]%grcbc_*",
    "bf_[xyz]",
    "bf_spatial_support",
    "synthetic_turbulence",
    "bubbles_lagrange",
    "lag_params%*",
    "particles_lagrange",
    "particle_params%*",
    "cfl_adap_dt",
    "cfl_const_dt",
    "cfl_dt",
    "chemistry",
    "chem_params%*",
    "cont_damage",
    "cyl_coord",
    "fluid_pp(*)%non_newtonian",
    "hll_u_interface",
    "mhd",
    "hypoelasticity",
    "hypo_hll_interface_rhs",
    "riemann_hypo_ADC",
    "ib",
    "ib_flux_wall",
    "ib_second_order_vel",
    "ib_slip_ccst",
    "ib_uncover_fill",
    "ib_visc_compact",
    "many_ib_patch_parallelism",
    "patch_ib(*)%slip",
    "patch_ib(*)%wall_column",
    "igr",
    "igr_pres_lim",
    "mapped_weno",
    "mp_weno",
    "null_weights",
    "teno",
    "wenoz",
    "weno_avg",
    "weno_Re_flux",
    "weno_Re_flux_compact",
    "mixture_err",
    "mpp_lim",
    "reactive_burn",
    "relativity",
    "viscous",
    "polytropic",
    "qbmm",
    "polydisperse",
    "adv_n",
    "bubbles_euler",
    "relax",
    "surface_tension",
    *AMR_INERT_FLAGS,
)

# Vetted switches no AMR test sets true yet. A lint keeps this list exact, so it can only shrink: add an AMR test, drop the entry.
AMR_UNTESTED_FLAGS = ("cfl_dt",)


def amr_unvetted_flags(params: Dict[str, Any], logical_names: Set[str]) -> List[str]:
    """Logical, non-output switches set true in params that AMR_VETTED_FLAGS does not cover."""
    return sorted(k for k, v in params.items() if k in logical_names and v in ("T", True) and not any(fnmatch.fnmatchcase(k, p) for p in AMR_VETTED_FLAGS))


@lru_cache(maxsize=1)
def _logical_switch_names() -> frozenset:
    """Registry names of LOG parameters that are not output selectors."""
    from .params import REGISTRY
    from .params.schema import ParamType

    return frozenset(n for n, p in REGISTRY.all_params.items() if p.param_type == ParamType.LOG and "output" not in (p.tags or set()))


class CaseValidator:
    """Validates MFC case parameter constraints"""

    def __init__(self, params: Dict[str, Any]):
        self.params = params
        self.errors: List[str] = []
        self.warnings: List[str] = []

    def get(self, key: str, default=None):
        """Get parameter value with default"""
        return self.params.get(key, default)

    def is_set(self, key: str) -> bool:
        """Check if parameter is set (not None and present)"""
        return key in self.params and self.params[key] is not None

    def prohibit(self, condition: bool, message: str):
        """Assert that condition is False, otherwise add error"""
        if condition:
            self.errors.append(message)

    def warn(self, condition: bool, message: str):
        """Add a non-fatal warning if condition is True"""
        if condition:
            self.warnings.append(message)

    def _validate_logical(self, key: str):
        """Validate that a parameter is a valid Fortran logical ('T' or 'F')."""
        val = self.get(key)
        if val is not None and val not in ("T", "F"):
            self.errors.append(f"{key} must be 'T' or 'F', got '{val}'")

    def _check_order_fits_grid(self, order: int, param_name: str) -> None:
        """Prohibit reconstruction order that exceeds grid cell count in any active dimension."""
        m = self.get("m", 0)
        n = self.get("n", 0) or 0
        p = self.get("p", 0) or 0
        self.prohibit(m + 1 < order, f"m must be at least {param_name} - 1 (= {order - 1})")
        self.prohibit(n > 0 and n + 1 < order, f"For 2D: n must be at least {param_name} - 1 (= {order - 1})")
        self.prohibit(p > 0 and p + 1 < order, f"For 3D: p must be at least {param_name} - 1 (= {order - 1})")

    def _get_recon_type(self) -> int:
        return self.get("recon_type", 1)

    def _characteristic_bcs(self) -> list:
        """Names of the boundaries set to a characteristic BC, BC_CHAR_SLIP_WALL (-5) to BC_CHAR_SUP_OUTFLOW (-12)"""
        names = [f"bc_{d}%{b}" for d in ["x", "y", "z"] for b in ["beg", "end"]]
        return [name for name in names if self.get(name) is not None and -12 <= self.get(name) <= -5]

    def check_parameter_types(self):
        """Validate parameter types before other checks.

        This catches invalid values early with clear error messages,
        rather than letting them cause confusing failures later.

        LOG parameters are discovered dynamically from the registry,
        eliminating the need to maintain a hardcoded list.
        """
        # Validate all LOG-type parameters from registry
        logical_params = _get_logical_params_from_registry()
        for param in logical_params:
            if param in self.params:  # Only validate params that are set
                self._validate_logical(param)

        _recon_constraint = CONSTRAINTS["recon_type"]
        _recon_choices = _recon_constraint["choices"]
        _recon_by_value = {v: n for n, v in _recon_constraint.get("names", {}).items()}
        _recon_shown = ", ".join(f"{c} ({_recon_by_value[c]})" if c in _recon_by_value else str(c) for c in _recon_choices)
        self.prohibit(
            self.get("recon_type", 1) not in _recon_choices,
            f"recon_type must be one of {_recon_shown}",
        )

    # Common Checks (All Stages)

    def check_simulation_domain(self):
        """Checks constraints on dimensionality and number of cells"""
        m = self.get("m")
        n = self.get("n", 0)
        p = self.get("p", 0)
        cyl_coord = self.get("cyl_coord", "F") == "T"

        self.prohibit(m is None, "m must be set")
        self.prohibit(m is not None and m <= 0, "m must be positive")
        self.prohibit(n is not None and n < 0, "n must be non-negative")
        self.prohibit(p is not None and p < 0, "p must be non-negative")
        self.prohibit(cyl_coord and p is not None and p > 0 and p % 2 == 0, "p must be odd for cylindrical coordinates")
        self.prohibit(n is not None and p is not None and n == 0 and p > 0, "p must be 0 if n = 0")

    def check_model_eqns_and_num_fluids(self):
        """Checks constraints on model equations and number of fluids"""
        model_eqns = self.get("model_eqns")
        num_fluids = self.get("num_fluids")
        mpp_lim = self.get("mpp_lim", "F") == "T"
        cyl_coord = self.get("cyl_coord", "F") == "T"
        p = self.get("p", 0)

        self.prohibit(model_eqns is not None and model_eqns not in [1, 2, 3], "model_eqns must be 1, 2, or 3")
        self.prohibit(num_fluids is not None and num_fluids < 1, "num_fluids must be positive")
        self.prohibit(model_eqns == 1 and num_fluids is not None, "num_fluids is not supported for model_eqns = 1")
        self.prohibit(model_eqns == 2 and num_fluids is None, "5-equation model (model_eqns = 2) requires num_fluids to be set")
        self.prohibit(model_eqns == 3 and num_fluids is None, "6-equation model (model_eqns = 3) requires num_fluids to be set")
        self.prohibit(model_eqns == 1 and mpp_lim, "model_eqns = 1 does not support mpp_lim")
        self.prohibit(num_fluids == 1 and mpp_lim, "num_fluids = 1 does not support mpp_lim")
        self.prohibit(model_eqns == 3 and cyl_coord and p != 0, "6-equation model (model_eqns = 3) does not support cylindrical coordinates (cyl_coord = T and p != 0)")

    def check_igr(self):
        """Checks constraints regarding IGR order"""
        igr = self.get("igr", "F") == "T"
        igr_pres_lim = self.get("igr_pres_lim", "F") == "T"

        self.prohibit(igr_pres_lim and not igr, "igr_pres_lim requires igr to be enabled")

        if not igr:
            return

        self.prohibit(self.get("n", 0) == 0, "igr requires a 2D or 3D case (n > 0); m_igr has no 1D path")

        # m_igr.fpp discards qv (qv_igr), so a nonzero value would be silently dropped from
        # the pressure rather than applied.
        num_fluids = self.get("num_fluids")
        if num_fluids is not None:
            for i in range(1, num_fluids + 1):
                qv = self.get(f"fluid_pp({i})%qv")
                self.prohibit(qv is not None and qv != 0, f"igr does not support fluid_pp({i})%qv (heat of formation); it is discarded")

        igr_order = self.get("igr_order")
        self.prohibit(igr_order not in [None, 3, 5], "igr_order must be 3 or 5")
        if igr_order:
            self._check_order_fits_grid(igr_order, "igr_order")

    def check_weno(self):
        """Checks constraints regarding WENO order"""
        if self._get_recon_type() != 1:
            return

        for param in ["muscl_order", "muscl_lim"]:
            self.prohibit(self.is_set(param), f"recon_type = 1 (WENO) is not compatible with {param}")

        weno_order = self.get("weno_order")
        if weno_order is None:
            return

        self.prohibit(weno_order not in [1, 3, 5, 7], "weno_order must be 1, 3, 5, or 7")
        self._check_order_fits_grid(weno_order, "weno_order")

    def check_muscl(self):
        """Check constraints regarding MUSCL order"""
        if self._get_recon_type() != 2:
            return

        for param in ["mapped_weno", "wenoz", "teno", "mp_weno", "weno_avg", "null_weights", "weno_Re_flux"]:
            self.prohibit(self.get(param) == "T", f"recon_type = 2 (MUSCL) is not compatible with {param} = T")
        for param in ["wenoz_q", "teno_CT", "weno_eps"]:
            self.prohibit(self.is_set(param), f"recon_type = 2 (MUSCL) is not compatible with {param}")

        weno_order = self.get("weno_order")
        self.prohibit(weno_order is not None and weno_order != 0, f"recon_type = 2 (MUSCL) requires weno_order unset or 0, but got {weno_order}")

        muscl_order = self.get("muscl_order")
        if muscl_order is None:
            return

        self.prohibit(muscl_order not in [1, 2], "muscl_order must be 1 or 2")
        self._check_order_fits_grid(muscl_order, "muscl_order")

    def check_interface_compression(self):
        """Check constraints regarding interface compression"""
        int_comp = self.get("int_comp", 0)
        n = self.get("n", 0)
        num_fluids = self.get("num_fluids", 0)
        model_eqns = self.get("model_eqns", 2)
        self.prohibit(int_comp not in [0, 1, 2], "int_comp must be 0 (off), 1 (THINC), or 2 (MTHINC)")
        self.prohibit(int_comp == 2 and n == 0, "int_comp = 2 (MTHINC) requires at least 2D (n > 0)")
        self.prohibit(self.get("face_bound", 0) == 1 and model_eqns != 2, "face_bound = 1 requires model_eqns = 2")
        if self.get("face_bound", 0) == 2:
            self.prohibit(model_eqns not in [2, 3], "face_bound = 2 requires model_eqns = 2 or 3")
            self.prohibit(self.get("chemistry", "F") == "T", "face_bound = 2 does not support chemistry (use face_bound = 1 with chemistry)")
            for flag in ["bubbles_euler", "mhd", "hypoelasticity", "relativity", "igr", "cont_damage"]:
                self.prohibit(self.get(flag, "F") == "T", f"face_bound = 2 does not support {flag}")
            self.prohibit(self._get_recon_type() == 1 and self.get("weno_order", 0) == 1, "face_bound = 2 has no effect with weno_order = 1: first-order faces equal the cell state")
            state_dependent = {f.value for f in EOS_FAMILIES if f.state_dependent}
            for i in range(1, (num_fluids or 0) + 1):
                self.prohibit(self.get(f"fluid_pp({i})%eos") in state_dependent, "face_bound = 2 requires stiffened-gas fluids: its bounds are linear in the volume fractions")
        self.prohibit(int_comp != 0 and num_fluids != 2, "int_comp > 0 requires num_fluids = 2")
        self.prohibit(
            # The projection never transports the phase energies, only rebuilds them from the solved pressure
            int_comp != 0 and model_eqns == 3 and self.get("proj_method", "F") != "T",
            "int_comp > 0 is not supported with model_eqns = 3: THINC does not update per-fluid internal energies, leaving thermodynamically inconsistent face states",
        )

        recon_type = self.get("recon_type", 1)
        if recon_type == 1:  # WENO
            weno_order = self.get("weno_order")
            self.prohibit(weno_order == 1 and int_comp != 0, "int_comp must be 0 (off) when weno_order = 1")
        elif recon_type == 2:  # MUSCL
            muscl_order = self.get("muscl_order")
            self.prohibit(muscl_order == 1 and int_comp != 0, "int_comp must be 0 (off) when muscl_order = 1")

    def check_boundary_conditions(self):
        """Checks constraints on boundary conditions"""
        cyl_coord = self.get("cyl_coord", "F") == "T"
        m = self.get("m", 0)
        n = self.get("n", 0)
        p = self.get("p", 0)

        for dir, var in [("x", "m"), ("y", "n"), ("z", "p")]:
            var_val = {"m": m, "n": n, "p": p}[var]

            for bound in ["beg", "end"]:
                bc_key = f"bc_{dir}%{bound}"
                bc_val = self.get(bc_key)

                self.prohibit(var_val is not None and var_val == 0 and bc_val is not None, f"{bc_key} is not supported for {var} = 0")
                self.prohibit(var_val is not None and var_val > 0 and bc_val is None, f"{var} != 0 but {bc_key} is not set")

            # Check periodicity matches
            beg_bc = self.get(f"bc_{dir}%beg")
            end_bc = self.get(f"bc_{dir}%end")
            if beg_bc is not None and end_bc is not None:
                self.prohibit((beg_bc == -1 and end_bc != -1) or (end_bc == -1 and beg_bc != -1), f"bc_{dir}%beg and bc_{dir}%end must be both periodic (= -1) or both non-periodic")

            # Range check (skip for cylindrical y/z)
            skip_check = cyl_coord and dir in ["y", "z"]
            for bound in ["beg", "end"]:
                bc_key = f"bc_{dir}%{bound}"
                bc_val = self.get(bc_key)

                if not skip_check and bc_val is not None:
                    self.prohibit(bc_val > -1 or bc_val < -17, f"{bc_key} must be between -1 and -17")
                    self.prohibit(bc_val == -14 and not cyl_coord, f"{bc_key} must not be -14 (BC_AXIS) for non-cylindrical coordinates")

        # Check BC_NULL is not used
        for dir in ["x", "y", "z"]:
            for bound in ["beg", "end"]:
                bc_val = self.get(f"bc_{dir}%{bound}")
                self.prohibit(bc_val == -13, "Boundary condition -13 (BC_NULL) is not supported")

        # Cylindrical specific checks
        if cyl_coord:
            self.prohibit(n is not None and n == 0, "n must be positive (2D or 3D) for cylindrical coordinates")
            bc_y_beg = self.get("bc_y%beg")
            bc_y_end = self.get("bc_y%end")
            bc_z_beg = self.get("bc_z%beg")
            bc_z_end = self.get("bc_z%end")

            self.prohibit(p is not None and p == 0 and bc_y_beg != -2, "bc_y%beg must be -2 (BC_REFLECTIVE) for 2D cylindrical coordinates (p = 0)")
            self.prohibit(p is not None and p > 0 and bc_y_beg != -14, "bc_y%beg must be -14 (BC_AXIS) for 3D cylindrical coordinates (p > 0)")

            if bc_y_end is not None:
                self.prohibit(bc_y_end > -1 or bc_y_end < -17, "bc_y%end must be between -1 and -17")
                self.prohibit(bc_y_end == -14, "bc_y%end must not be -14 (BC_AXIS)")

            # 3D cylindrical
            if p is not None and p > 0:
                # s_axis and the azimuthal filter take the partner cell at theta + pi, so theta must be a full periodic turn and r must start at the axis (#2591)
                self.prohibit(bc_z_beg != -1 or bc_z_end != -1, "bc_z%beg and bc_z%end must be -1 (periodic) for 3D cylindrical coordinates")
                z_beg = self.get("z_domain%beg")
                z_end = self.get("z_domain%end")
                y_beg = self.get("y_domain%beg")
                if self._is_numeric(z_beg) and self._is_numeric(z_end):
                    self.prohibit(
                        not (math.isclose(z_beg, 0.0, abs_tol=1e-6) and math.isclose(z_end, 2 * math.pi, rel_tol=1e-3)),
                        "z_domain must be [0, 2*pi] for 3D cylindrical coordinates",
                    )
                if self._is_numeric(y_beg):
                    self.prohibit(not math.isclose(y_beg, 0.0, abs_tol=1e-12), "y_domain%beg must be 0 (the axis) for 3D cylindrical coordinates; annular domains are not supported")

    def check_bubbles_euler(self):
        """Checks constraints on bubble parameters"""
        bubbles_euler = self.get("bubbles_euler", "F") == "T"

        if not bubbles_euler:
            return

        nb = self.get("nb")
        polydisperse = self.get("polydisperse", "F") == "T"
        thermal = self.get("thermal")
        model_eqns = self.get("model_eqns")
        cyl_coord = self.get("cyl_coord", "F") == "T"
        num_fluids = self.get("num_fluids", 1)

        self.prohibit(nb is None or nb < 1, "The Ensemble-Averaged Bubble Model requires nb >= 1")
        self.prohibit(polydisperse and nb == 1, "Polydisperse bubble dynamics requires nb > 1")
        self.prohibit(polydisperse and nb is not None and nb % 2 == 0, "nb must be odd for polydisperse bubbles")
        self.prohibit(thermal is not None and thermal > 3, "thermal must be <= 3")
        self.prohibit(model_eqns == 3, "Bubble models untested with 6-equation model (model_eqns = 3)")
        self.prohibit(model_eqns == 1, "Bubble models untested with pi-gamma model (model_eqns = 1)")
        self.prohibit(cyl_coord, "Bubble models untested in cylindrical coordinates")
        # The ensemble-averaged closure is written for one carrier liquid: the void fraction occupies
        # the last advection slot and the liquid keeps its own coefficients, undiluted. Above two
        # fluids the mixture rule has no derivation behind it (MFlowCode/MFC#1786).
        self.prohibit(
            num_fluids is not None and num_fluids > 2,
            "The Ensemble-Averaged Bubble Model is derived for a single carrier liquid; num_fluids must be <= 2",
        )

        # The subgrid void fraction enters the closure as 1/(1 - alpha), an O(alpha) expansion that only
        # holds in the dilute limit. Outside it the Euler-Euler model is not recommended, so warn rather
        # than refuse (MFlowCode/MFC#1793).
        void_idx = num_fluids if num_fluids else 1
        num_patches = self.get("num_patches", 0) or 0
        for i in range(1, num_patches + 1):
            alpha = self.get(f"patch_icpp({i})%alpha({void_idx})")
            self.warn(
                alpha is not None and alpha > DILUTE_VOID_FRACTION_MAX,
                f"patch_icpp({i})%alpha({void_idx}) = {alpha} is not a dilute void fraction; the "
                f"Ensemble-Averaged Bubble Model is an O(alpha) expansion and is not recommended above "
                f"{DILUTE_VOID_FRACTION_MAX}",
            )

        # BUBBLE PHYSICS PARAMETERS
        # Validate bubble reference parameters (bub_pp%)
        R0ref = self.get("bub_pp%R0ref")
        p0ref = self.get("bub_pp%p0ref")
        rho0ref = self.get("bub_pp%rho0ref")
        T0ref = self.get("bub_pp%T0ref")

        if R0ref is not None:
            self.prohibit(R0ref <= 0, "bub_pp%R0ref (reference bubble radius) must be positive")
        if p0ref is not None:
            self.prohibit(p0ref <= 0, "bub_pp%p0ref (reference pressure) must be positive")
        if rho0ref is not None:
            self.prohibit(rho0ref <= 0, "bub_pp%rho0ref (reference density) must be positive")
        if T0ref is not None:
            self.prohibit(T0ref <= 0, "bub_pp%T0ref (reference temperature) must be positive")

        # Viscosities must be non-negative
        mu_l = self.get("bub_pp%mu_l")
        mu_g = self.get("bub_pp%mu_g")
        mu_v = self.get("bub_pp%mu_v")

        if mu_l is not None:
            self.prohibit(mu_l < 0, "bub_pp%mu_l (liquid viscosity) must be non-negative")
        if mu_g is not None:
            self.prohibit(mu_g < 0, "bub_pp%mu_g (gas viscosity) must be non-negative")
        if mu_v is not None:
            self.prohibit(mu_v < 0, "bub_pp%mu_v (vapor viscosity) must be non-negative")

        # Surface tension must be non-negative
        ss = self.get("bub_pp%ss")
        if ss is not None:
            self.prohibit(ss < 0, "bub_pp%ss (surface tension) must be non-negative")

    def check_qbmm_and_polydisperse(self):
        """Checks constraints on QBMM and polydisperse bubble parameters"""
        polydisperse = self.get("polydisperse", "F") == "T"
        bubbles_euler = self.get("bubbles_euler", "F") == "T"
        poly_sigma = self.get("poly_sigma")
        qbmm = self.get("qbmm", "F") == "T"
        nnode = self.get("nnode")

        self.prohibit(polydisperse and not bubbles_euler, "Polydisperse bubble modeling requires the bubbles_euler flag to be set")
        self.prohibit(polydisperse and poly_sigma is None, "Polydisperse bubble modeling requires poly_sigma to be set")
        self.prohibit(polydisperse and poly_sigma is not None and poly_sigma <= 0, "poly_sigma must be positive")
        self.prohibit(qbmm and not bubbles_euler, "QBMM requires the bubbles_euler flag to be set")
        self.prohibit(qbmm and nnode is not None and nnode != 4, "QBMM requires nnode = 4")

    def check_adv_n(self):
        """Checks constraints on adv_n flag"""
        adv_n = self.get("adv_n", "F") == "T"
        bubbles_euler = self.get("bubbles_euler", "F") == "T"
        num_fluids = self.get("num_fluids")
        qbmm = self.get("qbmm", "F") == "T"

        if not adv_n:
            return

        self.prohibit(not bubbles_euler, "adv_n requires bubbles_euler to be enabled")
        self.prohibit(num_fluids != 1, "adv_n requires num_fluids = 1")
        self.prohibit(qbmm, "adv_n is not compatible with qbmm")

    def check_hypoelasticity(self):
        """Checks constraints on hypoelasticity parameters"""
        hypoelasticity = self.get("hypoelasticity", "F") == "T"
        model_eqns = self.get("model_eqns")
        riemann_solver = self.get("riemann_solver")
        riemann_hypo_ADC = self.get("riemann_hypo_ADC", "F") == "T"
        hypo_hll_interface_rhs = self.get("hypo_hll_interface_rhs", "F") == "T"
        self.prohibit(riemann_hypo_ADC and not hypoelasticity, "riemann_hypo_ADC requires hypoelasticity to be enabled")
        self.prohibit(hypo_hll_interface_rhs and not hypoelasticity, "hypo_hll_interface_rhs requires hypoelasticity to be enabled")

        if not hypoelasticity:
            return

        self.prohibit(model_eqns is not None and model_eqns != 2, "hypoelasticity requires model_eqns = 2")
        self.prohibit(riemann_solver is not None and riemann_solver not in [1, 2, 4], "hypoelasticity requires HLL (1), HLLC (2), or HLLD (4) Riemann solver")
        self.prohibit(riemann_hypo_ADC and riemann_solver is not None and riemann_solver not in [2, 4], "riemann_hypo_ADC only applies to HLLC (2) or HLLD (4)")
        self.prohibit(hypo_hll_interface_rhs and riemann_solver is not None and riemann_solver != 1, "hypo_hll_interface_rhs requires HLL Riemann solver (riemann_solver = 1)")
        viscous = self.get("viscous", "F") == "T"
        surface_tension = self.get("surface_tension", "F") == "T"
        self.prohibit(riemann_solver == 4 and viscous, "HLLD hypoelasticity does not support viscous effects (the dual-pass omits the viscous source term)")
        self.prohibit(riemann_solver == 4 and surface_tension, "HLLD hypoelasticity does not support surface tension (the dual-pass omits the surface-tension source term)")
        cont_damage = self.get("cont_damage", "F") == "T"
        bubbles_euler = self.get("bubbles_euler", "F") == "T"
        chemistry = self.get("chemistry", "F") == "T"
        mhd = self.get("mhd", "F") == "T"
        n = self.get("n", 0)
        p = self.get("p", 0)
        cyl_coord = self.get("cyl_coord", "F") == "T"
        num_fluids = self.get("num_fluids")
        alt_soundspeed = self.get("alt_soundspeed", "F") == "T"
        self.prohibit(cyl_coord and p > 0, "3D cylindrical hypoelasticity is not supported")
        self.prohibit(riemann_solver == 4 and n == 0, "HLLD hypoelasticity requires at least 2D (n > 0)")
        self.prohibit(riemann_solver == 4 and num_fluids is not None and num_fluids != 2, "HLLD hypoelasticity requires exactly 2 fluid components")
        self.prohibit(alt_soundspeed and num_fluids is not None and num_fluids != 2, "hypoelastic alt_soundspeed requires exactly 2 fluid components")
        self.prohibit(mhd, "MHD and hypoelasticity cannot be enabled together")
        self.prohibit(bubbles_euler, "Hypoelasticity does not support Euler-Euler bubbles")
        self.prohibit(riemann_solver == 4 and cont_damage, "HLLD hypoelasticity does not support continuum damage (the dual-pass does not damage-scale the shear modulus)")
        self.prohibit(riemann_solver == 4 and chemistry, "HLLD hypoelasticity does not support chemistry")
        self.prohibit(
            riemann_hypo_ADC and (bubbles_euler or surface_tension or chemistry or cont_damage),
            "riemann_hypo_ADC does not support bubbles, surface tension, chemistry, or continuum damage (the ADC HLL blend omits their flux components)",
        )
        fd_order = self.get("fd_order")
        wave_speeds = self.get("wave_speeds")
        low_Mach = self.get("low_Mach", 0)
        ADC_kappa = self.get("ADC_kappa")
        cfl_const_dt = self.get("cfl_const_dt", "F") == "T"
        cfl_adap_dt = self.get("cfl_adap_dt", "F") == "T"
        self.prohibit(fd_order is None, "hypoelasticity requires fd_order to be set (1, 2, or 4); the finite-difference coefficients are initialized unconditionally")
        self.prohibit(wave_speeds == 2, "Pressure-based wave speeds (wave_speeds = 2) omit the elastic longitudinal speed and are not supported with hypoelasticity")
        self.prohibit(riemann_hypo_ADC and low_Mach > 0, "riemann_hypo_ADC does not support low_Mach (the ADC HLL reference flux uses pre-correction velocities)")
        self.prohibit(riemann_hypo_ADC and ADC_kappa is not None and ADC_kappa <= 0, "ADC_kappa must be positive")
        self.prohibit(
            cfl_const_dt or cfl_adap_dt, "Automatic CFL time stepping uses the acoustic sound speed only and does not bound the elastic characteristic speed; set dt explicitly for hypoelastic runs"
        )

    def check_phase_change(self):
        """Checks constraints on phase change parameters"""
        relax = self.get("relax", "F") == "T"
        relax_model = self.get("relax_model")
        model_eqns = self.get("model_eqns")
        num_fluids = self.get("num_fluids")
        palpha_eps = self.get("palpha_eps")
        ptgalpha_eps = self.get("ptgalpha_eps")

        if not relax:
            return

        self.prohibit(
            num_fluids is None or num_fluids < 2,
            "phase change requires num_fluids >= 2 (liquid = 1, vapor = 2)",
        )
        self.prohibit(
            (model_eqns not in (2, 3) or (model_eqns == 2 and relax_model not in (5, 6)) or (model_eqns == 3 and relax_model not in (1, 4, 5, 6))),
            "phase change requires model_eqns==2 with relax_model in [5,6] or model_eqns==3 with relax_model in [1,4,5,6]",
        )
        self.prohibit(palpha_eps is not None and palpha_eps <= 0, "palpha_eps must be positive")
        self.prohibit(palpha_eps is not None and palpha_eps >= 1, "palpha_eps must be less than 1")
        self.prohibit(ptgalpha_eps is not None and ptgalpha_eps <= 0, "ptgalpha_eps must be positive")
        self.prohibit(ptgalpha_eps is not None and ptgalpha_eps >= 1, "ptgalpha_eps must be less than 1")

    def check_inflow_ramp(self):
        """Checks constraints on the smooth start-up of a GRCBC inflow"""
        for d in ("x", "y", "z"):
            ramp = self.get(f"bc_{d}%vel_in_ramp", 0) or 0
            frac0 = self.get(f"bc_{d}%vel_in_frac0", 0) or 0
            self.prohibit(ramp < 0, f"bc_{d}%vel_in_ramp must be >= 0")
            # a ramp needs an inflow to act on: a GRCBC inflow, or a Dirichlet face or boundary patch
            grcbc = self.get(f"bc_{d}%grcbc_in", "F") == "T"
            dirichlet = any(self.get(f"bc_{d}%{e}", 0) == -17 for e in ("beg", "end")) or any(
                self.get(f"patch_bc({i})%type", 0) == -17 and self.get(f"patch_bc({i})%dir", 0) == "xyz".index(d) + 1 for i in range(1, (self.get("num_bc_patches", 0) or 0) + 1)
            )
            self.prohibit(
                ramp > 0 and not (grcbc or dirichlet),
                f"bc_{d}%vel_in_ramp requires bc_{d}%grcbc_in or a Dirichlet (-17) boundary or patch normal to {d}",
            )
            self.prohibit(not 0 <= frac0 <= 1, f"bc_{d}%vel_in_frac0 must lie in [0, 1]")

    def _check_cloud_sizes(self, i: int, packing_method, mass):
        """A particle cloud's size distribution: a lognormal (radius_sigma) or size classes (radius_ratio/radius_fraction), not both."""
        prefix = f"particle_cloud({i})%"
        radius_sigma = self.get(f"{prefix}radius_sigma", None)
        radius_min, radius_max = self.get(f"{prefix}radius_min", None), self.get(f"{prefix}radius_max", None)
        fractions = [self.get(f"{prefix}radius_fraction({k})", 0) or 0 for k in range(1, NRC + 1)]
        ratios = [self.get(f"{prefix}radius_ratio({k})", 1) for k in range(1, NRC + 1)]
        has_classes = any(fraction > 0 for fraction in fractions)
        sizes_vary = radius_sigma is not None or has_classes

        self.prohibit(radius_sigma is not None and has_classes, f"{prefix}radius_sigma and radius_fraction are two size distributions; pick one")
        self.prohibit(self._is_numeric(radius_sigma) and radius_sigma <= 0, f"{prefix}radius_sigma must be > 0 (leave it unset for one size)")
        self.prohibit((radius_min is not None or radius_max is not None) and radius_sigma is None, f"{prefix}radius_min and radius_max clip the lognormal and need radius_sigma")
        self.prohibit(self._is_numeric(radius_min) and radius_min <= 0, f"{prefix}radius_min must be > 0")
        self.prohibit(self._is_numeric(radius_min) and self._is_numeric(radius_max) and radius_min >= radius_max, f"{prefix}radius_min must be < radius_max")
        self.prohibit(any(fraction < 0 for fraction in fractions), f"{prefix}radius_fraction values must be >= 0")
        self.prohibit(any(fraction > 0 and ratio <= 0 for fraction, ratio in zip(fractions, ratios)), f"{prefix}radius_ratio must be > 0 for every class with a fraction")
        self.prohibit(sizes_vary and mass is not None, f"{prefix}mass is one value for every particle; with varying sizes give density")
        self.prohibit(sizes_vary and packing_method in [2, 3], f"particle_cloud({i}) size distributions need rejection packing (packing_method = 1)")

    def _check_cloud_shape(self, i: int, geometry: int):
        """A patch-shaped particle cloud needs the fields its shape reads, as the matching patch_ib would."""
        prefix = f"particle_cloud({i})%"

        def positive(attr):
            value = self.get(f"{prefix}{attr}", None)
            return self._is_numeric(value) and value > 0

        if geometry in [2, 8, 10]:
            self.prohibit(not positive("region_radius"), f"{prefix}region_radius must be > 0 for a circle, sphere, or cylinder cloud")
        if geometry in [3, 6]:
            self.prohibit(not (positive("length_x") and positive("length_y")), f"{prefix}length_x and length_y must be > 0 for a rectangle or ellipse cloud")
        if geometry == 9:
            self.prohibit(not all(positive(f"length_{axis}") for axis in "xyz"), f"{prefix}length_x, length_y, and length_z must be > 0 for a cuboid cloud")
        if geometry == 10:
            self.prohibit(not positive("length_x"), f"{prefix}length_x (the axis length) must be > 0 for a cylinder cloud")
        if geometry in [4, 11]:
            airfoil_id = self.get(f"{prefix}airfoil_id", None)
            self.prohibit(airfoil_id is None or not 1 <= airfoil_id <= NAF, f"{prefix}airfoil_id must be between 1 and {NAF} for an airfoil cloud")
            self.prohibit(geometry == 11 and not positive("length_z"), f"{prefix}length_z (the span) must be > 0 for a 3D airfoil cloud")
        if geometry in [5, 12]:
            model_id = self.get(f"{prefix}model_id", None)
            num_stl_models = self.get("num_stl_models", 0) or 0
            self.prohibit(model_id is None or not 1 <= model_id <= num_stl_models, f"{prefix}model_id must be between 1 and num_stl_models for an STL cloud")

    def check_ibm(self):
        """Checks constraints on Immersed Boundaries parameters"""
        ib = self.get("ib", "F") == "T"
        n = self.get("n", 0)
        num_ibs = self.get("num_ibs", 0)
        num_particle_clouds = self.get("num_particle_clouds", 0) or 0

        ib_state_wrt = self.get("ib_state_wrt", "F") == "T"
        many_ib_patch_parallelism = self.get("many_ib_patch_parallelism", "F") == "T"

        fd_order = self.get("fd_order")
        self.prohibit(ib and fd_order is None, "fd_order must be specified for ib")
        self.prohibit(ib and n <= 0, "Immersed Boundaries do not work in 1D (requires n > 0)")
        has_particle_clouds = any((self.get(f"particle_cloud({i})%num_particles", 0) or 0) > 0 for i in range(1, num_particle_clouds + 1) if self.get(f"particle_cloud({i})%particle_type", 1) == 1)
        self.prohibit(
            ib and num_ibs <= 0 and not has_particle_clouds,
            "num_ibs must be >= 1 when ib is enabled (or specify at least one IB particle_cloud with num_particles > 0)",
        )
        num_local_ibs_max = self.get("num_local_ibs_max")
        self.prohibit(num_local_ibs_max is not None and num_local_ibs_max < 1, "num_local_ibs_max must be >= 1")
        num_ib_patches_max = NIB
        self.prohibit(
            ib and num_ibs > num_ib_patches_max,
            f"num_ibs must be <= {num_ib_patches_max} (num_ib_patches_max_namelist in m_constants.fpp)",
        )
        self.prohibit(not ib and num_ibs > 0, "num_ibs is set, but ib is not enabled")
        self.prohibit(ib_state_wrt and not ib, "ib_state_wrt requires ib to be enabled")
        ib_force_wrt = self.get("ib_force_wrt", "F") == "T"
        self.prohibit(ib_force_wrt and not ib, "ib_force_wrt requires ib to be enabled")
        ib_surface_wrt = self.get("ib_surface_wrt", "F") == "T"
        self.prohibit(ib_surface_wrt and not (ib and self.get("chemistry", "F") == "T"), "ib_surface_wrt requires ib and chemistry")
        ib_heat_wrt = self.get("ib_heat_wrt", "F") == "T"
        self.prohibit(ib_heat_wrt and not (ib and self.get("chemistry", "F") == "T"), "ib_heat_wrt requires ib and chemistry")
        ib_force_stride = self.get("ib_force_stride", 1)
        self.prohibit(ib_force_stride < 1, "ib_force_stride must be >= 1")

        # IB forces and heat are the momentum and energy fluxes across the body's faces, taken from the Riemann and viscous flux arrays
        moving = any((self.get(f"patch_ib({i})%moving_ibm", 0) or 0) != 0 for i in range(1, (num_ibs or 0) + 1)) or any(
            (self.get(f"particle_cloud({i})%moving_ibm", 0) or 0) != 0 for i in range(1, num_particle_clouds + 1)
        )
        lumped = any((self.get(f"patch_ib({i})%thermal_bc", 0) or 0) == 3 for i in range(1, (num_ibs or 0) + 1))
        # The face sums are Cartesian; a moving body also books the cells it sweeps (s_add_swept_cells, no amr)
        self.prohibit(ib and (ib_heat_wrt or lumped) and self.get("cyl_coord", "F") == "T", "ib_heat_wrt and thermal_bc = 3 require Cartesian coordinates")
        self.prohibit(
            ib and (ib_heat_wrt or ib_surface_wrt) and moving and self.get("amr", "F") == "T",
            "ib_heat_wrt and ib_surface_wrt with a moving immersed boundary are not supported with amr",
        )

        # 3D cylindrical: bodies are placed, and image points found, in Cartesian space and the face sums rotated to it; bodies
        # of the analytic shapes, fixed or moving without collisions, with TSC image points (#2592). 2D axisymmetric: the force
        # and mass sums are r-weighted, and a body must stay a body of revolution, so it moves along the axis only and does not spin
        cyl_coord = self.get("cyl_coord", "F") == "T"
        cyl_3d = cyl_coord and (self.get("p", 0) or 0) > 0
        if ib and cyl_3d:
            for i in range(1, (num_ibs or 0) + 1):
                geometry = self.get(f"patch_ib({i})%geometry")
                self.prohibit(geometry not in (None, 8, 9, 10, 13), f"patch_ib({i})%geometry must be 8, 9, 10 or 13 (sphere, cuboid, cylinder, ellipsoid) in 3D cylindrical coordinates")
                self.prohibit((self.get(f"patch_ib({i})%kin_model", 0) or 0) != 0, f"patch_ib({i})%kin_model is not supported in 3D cylindrical coordinates")
            self.prohibit(num_particle_clouds > 0, "particle clouds are not supported in 3D cylindrical coordinates")
            self.prohibit((self.get("collision_model", 0) or 0) != 0, "IB collisions (collision_model) are not supported in 3D cylindrical coordinates: the domain walls are not planes")
            self.prohibit(
                self.get("ib_ip_interp") == 1 or self.get("ib_second_order_vel", "F") == "T", "3D cylindrical immersed boundaries require TSC image points (ib_ip_interp = 2, no ib_second_order_vel)"
            )
        if ib and cyl_coord and not cyl_3d:
            for i in range(1, (num_ibs or 0) + 1):
                if (self.get(f"patch_ib({i})%moving_ibm", 0) or 0) == 0:
                    continue
                self.prohibit((self.get(f"patch_ib({i})%vel(2)", 0) or 0) != 0, f"patch_ib({i})%vel(2) must be 0 in 2D axisymmetric coordinates: a body moves along the axis only")
                self.prohibit(
                    any((self.get(f"patch_ib({i})%angular_vel({j})", 0) or 0) != 0 for j in (1, 2, 3)),
                    f"patch_ib({i})%angular_vel must be 0 in 2D axisymmetric coordinates: a body does not rotate",
                )
            clouds = any((self.get(f"particle_cloud({i})%moving_ibm", 0) or 0) != 0 for i in range(1, num_particle_clouds + 1))
            self.prohibit(clouds, "moving particle clouds require Cartesian coordinates")

        p = self.get("p", 0)
        for i in range(1, (num_ibs or 0) + 1):
            kin_model = self.get(f"patch_ib({i})%kin_model", 0) or 0
            moving_ibm = self.get(f"patch_ib({i})%moving_ibm", 0) or 0
            mass = self.get(f"patch_ib({i})%mass")
            self.prohibit(kin_model not in (0, 1, 2), f"patch_ib({i})%kin_model must be 0, 1 or 2")
            self.prohibit(kin_model > 0 and moving_ibm != 1, f"patch_ib({i})%kin_model requires moving_ibm = 1")
            self.prohibit(kin_model > 0 and p <= 0, f"patch_ib({i})%kin_model requires a 3D case (p > 0)")
            self.prohibit(kin_model == 1 and (self.get(f"patch_ib({i})%kin_freq", 0) or 0) <= 0, f"patch_ib({i})%kin_freq must be > 0 when kin_model = 1")
            self.prohibit(kin_model == 2 and (self.get(f"patch_ib({i})%kin_pitch_rate", 0) or 0) <= 0, f"patch_ib({i})%kin_pitch_rate must be > 0 when kin_model = 2")
            self.prohibit(
                moving_ibm >= 2 and (mass is None or (self._is_numeric(mass) and mass <= 0)),
                f"patch_ib({i})%mass must be > 0 for a two-way body (moving_ibm = 2): its acceleration is force/mass",
            )

            # Surface injection, thermal condition and heterogeneous reaction. These are all
            # relations between case-file parameters, so they belong here rather than in
            # m_checker.fpp: the Fortran copy cannot be unit tested and drifts from this one.
            # The single constraint that does need the run -- inj_species <= num_species, where
            # num_species is populated by Cantera -- stays in s_check_inputs_ib_injection.
            chemistry = self.get("chemistry", "F") == "T"
            inj_species = self.get(f"patch_ib({i})%inj_species", 0) or 0
            thermal_bc = self.get(f"patch_ib({i})%thermal_bc", 0) or 0
            surface_reaction = self.get(f"patch_ib({i})%surface_reaction", 0) or 0

            self.prohibit(inj_species < 0, f"patch_ib({i})%inj_species must be >= 0")
            self.prohibit(thermal_bc not in (0, 1, 2, 3), f"patch_ib({i})%thermal_bc must be 0, 1, 2 or 3")
            self.prohibit(surface_reaction not in (0, 1), f"patch_ib({i})%surface_reaction must be 0 or 1")

            # Without chemistry only thermal_bc = 1 is implemented; its wall flux needs k_therm, and it handles one fluid.
            if thermal_bc != 0:
                self.prohibit(inj_species > 0, f"patch_ib({i})%thermal_bc /= 0 cannot be combined with inj_species > 0")
            self.prohibit(not chemistry and thermal_bc not in (0, 1), f"patch_ib({i})%thermal_bc = {thermal_bc} requires chemistry = T")
            if thermal_bc == 1 and not chemistry:
                conducts = any((self.get(f"fluid_pp({q})%k_therm") or 0) > 0 for q in range(1, (self.get("num_fluids") or 1) + 1))
                self.prohibit(not conducts, f"patch_ib({i})%thermal_bc = 1 requires chemistry = T or fluid_pp(1)%k_therm > 0")
                self.prohibit((self.get("num_fluids") or 1) != 1, f"patch_ib({i})%thermal_bc = 1 without chemistry requires num_fluids = 1")
                self.prohibit((self.get(f"patch_ib({i})%Twall", 0.0) or 0.0) <= 0, f"patch_ib({i})%Twall must be positive when thermal_bc = 1")

            # Bounded by the tabulated thermodynamic range, not merely positive: a wall
            # temperature outside it is a state the NASA polynomial fits do not cover, and the
            # ghost reconstruction can only hand such a value straight back.
            if thermal_bc in (1, 3) and chemistry:
                surface_window = get_fortran_real_constants()
                t_min = surface_window.get("T_surface_min", 200.0)
                t_max = surface_window.get("T_surface_max", 5000.0)
                twall = self.get(f"patch_ib({i})%Twall", 0.0) or 0.0
                self.prohibit(
                    twall < t_min or twall > t_max,
                    f"patch_ib({i})%Twall must be within [{t_min:g}, {t_max:g}] K when thermal_bc = 1 or 3",
                )

            # Injection of a chosen fluid without chemistry: the ghost cells of the port hold that fluid at inj_rho with the
            # image-point pressure (a subsonic inflow); the 5- and 6-equation ghost fills support it. A port profile or swirl needs
            # a port (inj_radius), and swirl a third dimension to turn in.
            v_blow = self.get(f"patch_ib({i})%v_blow", 0.0) or 0.0
            inj_fluid = self.get(f"patch_ib({i})%inj_fluid", 0) or 0
            inj_radius = self.get(f"patch_ib({i})%inj_radius", 0.0) or 0.0
            self.prohibit(inj_radius < 0, f"patch_ib({i})%inj_radius must be >= 0")
            self.prohibit(inj_radius > 0 and v_blow <= 0, f"patch_ib({i})%inj_radius > 0 requires v_blow > 0")
            inj_center = [self.get(f"patch_ib({i})%inj_center({k})", 0.0) or 0.0 for k in (1, 2, 3)]
            self.prohibit(
                inj_radius > 0 and not any(inj_center),
                f"patch_ib({i})%inj_radius > 0 requires a nonzero inj_center: the port axis runs from the centroid through it",
            )
            inj_profile = self.get(f"patch_ib({i})%inj_profile", 0) or 0
            inj_swirl = self.get(f"patch_ib({i})%inj_swirl", 0.0) or 0.0
            self.prohibit(inj_profile not in (0, 1, 2), f"patch_ib({i})%inj_profile must be 0, 1 or 2")
            self.prohibit(inj_profile != 0 and inj_radius <= 0, f"patch_ib({i})%inj_profile requires inj_radius > 0")
            self.prohibit(inj_swirl != 0 and inj_radius <= 0, f"patch_ib({i})%inj_swirl requires inj_radius > 0")
            self.prohibit(inj_swirl != 0 and (self.get("p") or 0) == 0, f"patch_ib({i})%inj_swirl requires a 3D case")
            if inj_fluid != 0:
                pre = f"patch_ib({i})%inj_fluid"
                self.prohibit(not 1 <= inj_fluid <= (self.get("num_fluids") or 1), f"{pre} must be in [1, num_fluids]")
                self.prohibit(chemistry, f"{pre} is not supported with chemistry; use inj_species")
                self.prohibit((self.get("model_eqns") or 2) not in (2, 3), f"{pre} requires model_eqns = 2 or 3")
                self.prohibit(v_blow <= 0, f"{pre} requires v_blow > 0")
                self.prohibit((self.get(f"patch_ib({i})%inj_rho", 0.0) or 0.0) <= 0, f"{pre} requires inj_rho > 0")
                self.prohibit(thermal_bc != 0, f"{pre} cannot be combined with thermal_bc /= 0")
                self.prohibit(
                    any(self.get(k, "F") == "T" for k in ("bubbles_euler", "surface_tension", "hypoelasticity", "mhd")),
                    f"{pre} is not supported with bubbles_euler, surface_tension, hypoelasticity or mhd",
                )

            self.prohibit(thermal_bc == 2 and surface_reaction != 1, f"patch_ib({i})%thermal_bc = 2 requires surface_reaction = 1")

            # thermal_bc = 3 evolves Twall as one lumped body, so it needs the body's heat capacity and volume. Moving bodies are
            # excluded: the evolved Twall is not carried with a body that changes rank.
            if thermal_bc == 3:
                for prop in ("rho_solid", "cp_solid"):
                    self.prohibit((self.get(f"patch_ib({i})%{prop}", 0.0) or 0.0) <= 0, f"patch_ib({i})%{prop} must be > 0 when thermal_bc = 3")
                self.prohibit(
                    self.get(f"patch_ib({i})%geometry", 0) not in (2, 8, 10),
                    f"patch_ib({i})%thermal_bc = 3 requires a circle (2), sphere (8) or cylinder (10)",
                )
                self.prohibit((self.get(f"patch_ib({i})%moving_ibm", 0) or 0) != 0, f"patch_ib({i})%thermal_bc = 3 requires moving_ibm = 0")
                # The lumped mass is rho_solid times the body's volume; a cylinder longer than the domain has less volume inside it
                for d in "xyz":
                    length = self.get(f"patch_ib({i})%length_{d}", 0.0) or 0.0
                    extent = (self.get(f"{d}_domain%end", 0.0) or 0.0) - (self.get(f"{d}_domain%beg", 0.0) or 0.0)
                    self.prohibit(
                        self.get(f"patch_ib({i})%geometry", 0) == 10 and extent > 0 and length > extent * (1 + 1e-9),
                        f"patch_ib({i})%length_{d} must not exceed the domain ({extent:g}) when thermal_bc = 3",
                    )
            if thermal_bc in (2, 3):
                emissivity = self.get(f"patch_ib({i})%emissivity", 0.0) or 0.0
                T_rad = self.get(f"patch_ib({i})%T_rad", 0.0) or 0.0
                self.prohibit(not 0 <= emissivity <= 1, f"patch_ib({i})%emissivity must be in [0, 1]")
                self.prohibit(
                    emissivity > 0 and (not math.isfinite(T_rad) or T_rad <= 0),
                    f"patch_ib({i})%T_rad must be > 0 when emissivity > 0 and must be finite",
                )
                self.prohibit(
                    emissivity > 0 and T_rad > math.sqrt(math.sqrt(3.4e38)),
                    f"patch_ib({i})%T_rad**4 must fit in single precision",
                )

            # The initial conductive layer uses Twall as the profile reference.
            thermal_layer = self.get(f"patch_ib({i})%thermal_layer", 0.0) or 0.0
            self.prohibit(thermal_layer < 0, f"patch_ib({i})%thermal_layer must be >= 0")
            if thermal_layer > 0:
                self.prohibit(thermal_bc not in (1, 2, 3), f"patch_ib({i})%thermal_layer > 0 requires thermal_bc = 1, 2 or 3")
                self.prohibit(not chemistry, f"patch_ib({i})%thermal_layer > 0 requires chemistry = T")
                self.prohibit(
                    self.get(f"patch_ib({i})%geometry", 0) not in (2, 8),
                    f"patch_ib({i})%thermal_layer > 0 requires a circle (geometry 2) or sphere (geometry 8)",
                )
                if thermal_bc == 2:
                    surface_window = get_fortran_real_constants()
                    t_min = surface_window.get("T_surface_min", 200.0)
                    t_max = surface_window.get("T_surface_max", 5000.0)
                    twall = self.get(f"patch_ib({i})%Twall")
                    self.prohibit(
                        not (self._is_numeric(twall) and t_min <= twall <= t_max),
                        f"patch_ib({i})%Twall must be finite and within [{t_min:g}, {t_max:g}] K when thermal_bc = 2 and thermal_layer > 0",
                    )

            # Sub-grid wall column: a radial conduction model on a fixed inert isothermal circle or sphere, whose flux reaches the gas
            # through the mixture-averaged conduction flux. A step start's column flux sets the time step (wall_column_dt_frac).
            self.prohibit((self.get(f"patch_ib({i})%wall_column_len", 0.0) or 0.0) < 0, f"patch_ib({i})%wall_column_len must be >= 0")
            if self.get(f"patch_ib({i})%wall_column", "F") == "T":
                pre = f"patch_ib({i})%wall_column"
                self.prohibit(thermal_bc != 1, f"{pre} requires thermal_bc = 1")
                self.prohibit(not chemistry or self.get("chem_params%diffusion", "F") != "T", f"{pre} requires chemistry = T and chem_params%diffusion = T")
                self.prohibit(self.get("chem_params%transport_model", 1) != 1, f"{pre} requires chem_params%transport_model = 1")
                self.prohibit(surface_reaction != 0, f"{pre} requires surface_reaction = 0")
                self.prohibit(self.get(f"patch_ib({i})%geometry", 0) not in (2, 8), f"{pre} requires a circle (geometry 2) or sphere (geometry 8)")
                self.prohibit(moving, f"{pre} requires every immersed boundary to be fixed (moving_ibm = 0)")
                # the columns live with the ghosts of a block set built once: no carry across a regrid yet
                self.prohibit(self.get("amr", "F") == "T" and (self.get("amr_regrid_int", 0) or 0) != 0, f"{pre} with amr requires static blocks (amr_regrid_int = 0)")
                self.prohibit(self.get("cfl_adap_dt", "F") != "T" and self.get("cfl_const_dt", "F") != "T", f"{pre} requires cfl_adap_dt or cfl_const_dt (the WCOL time-step limit)")
                self.prohibit(not 0 < self.get("wall_column_dt_frac", 0.1) <= 1, "wall_column_dt_frac must be in (0, 1]")

            if surface_reaction == 1:
                self.prohibit(not chemistry, f"patch_ib({i})%surface_reaction = 1 requires chemistry = T")
                self.prohibit(inj_species > 0, f"patch_ib({i})%surface_reaction = 1 cannot be combined with inj_species > 0")
                # Without a mechanism the generated surface module returns zero rates: an inert wall, silently.
                self.prohibit(
                    self.get("surface_cantera_file") is None or self.get("surface_phase") is None,
                    f"patch_ib({i})%surface_reaction = 1 requires surface_cantera_file and surface_phase",
                )
            self.prohibit(kin_model == 2 and (self.get(f"patch_ib({i})%kin_smooth", 0) or 0) <= 0, f"patch_ib({i})%kin_smooth must be > 0 when kin_model = 2")
            self.prohibit(kin_model == 2 and (self.get(f"patch_ib({i})%kin_theta0", 0) or 0) <= 0, f"patch_ib({i})%kin_theta0 must be > 0 when kin_model = 2")
        ib_flux_wall = self.get("ib_flux_wall", "F") == "T"
        chem = self.get("chemistry", "F") == "T"
        self.prohibit(ib_flux_wall and not ib, "ib_flux_wall requires ib")
        self.prohibit(ib_flux_wall and self.get("igr", "F") == "T", "ib_flux_wall is not supported with igr")
        self.prohibit(ib_flux_wall and self.get("model_eqns", 2) != 2, "ib_flux_wall requires model_eqns = 2")
        self.prohibit(ib_flux_wall and chem and self.get("num_fluids", 1) != 1, "ib_flux_wall with chemistry requires num_fluids = 1")
        self.prohibit(
            ib_flux_wall and any(self.get(k, "F") == "T" for k in ("bubbles_euler", "surface_tension", "mhd")),
            "ib_flux_wall is not supported with bubbles_euler, surface_tension or mhd",
        )
        self.prohibit(ib_flux_wall and self.get("riemann_solver", 2) != 2, "ib_flux_wall requires riemann_solver = 2 (HLLC)")
        self.prohibit(ib_flux_wall and self.get("cyl_coord", "F") == "T", "ib_flux_wall requires Cartesian coordinates")
        self.prohibit(ib_flux_wall and num_particle_clouds > 0, "ib_flux_wall is not supported with particle clouds")
        bodies = range(1, (num_ibs or 0) + 1)
        reacting = [i for i in bodies if (self.get(f"patch_ib({i})%surface_reaction", 0) or 0) == 1]
        blows = {i: (self.get(f"patch_ib({i})%v_blow", 0.0) or 0.0) > 0 or (self.get(f"patch_ib({i})%inj_species", 0) or 0) > 0 for i in bodies}
        # An inert body takes part where it is no-slip and not blowing (off a port), and, without chemistry, at an injected fluid's
        # port; the rest keeps the ghost-state wall
        ported = {i: (self.get(f"patch_ib({i})%inj_radius", 0.0) or 0.0) > 0 for i in bodies}
        injects = {i: not chem and (self.get(f"patch_ib({i})%inj_fluid", 0) or 0) > 0 for i in bodies}
        walls = [i for i in bodies if i in reacting or injects[i] or (self.get(f"patch_ib({i})%slip", "F") != "T" and (not blows[i] or ported[i]))]
        self.prohibit(
            ib_flux_wall and not walls,
            "ib_flux_wall requires a patch_ib with surface_reaction = 1, a no-slip one not blowing over its whole surface, or one with inj_fluid",
        )
        # The wall area per face is set once at setup, so a moving body of any kind would leave stale or missing wall faces
        moving_any = any((self.get(f"patch_ib({i})%moving_ibm", 0) or 0) != 0 for i in bodies)
        self.prohibit(ib_flux_wall and moving_any, "ib_flux_wall requires every immersed boundary to be fixed (moving_ibm = 0)")
        self.prohibit(ib_flux_wall and self.get("hypoelasticity", "F") == "T", "ib_flux_wall is not supported with hypoelasticity")
        # Under amr each fine block lays out its own wall fields, but the surface records weight its faces by the coarse positivity
        # factors and the port flow sums are not split by level
        amr_fw = ib_flux_wall and self.get("amr", "F") == "T"
        self.prohibit(
            amr_fw and any(self.get(k, "F") == "T" for k in ("ib_surface_wrt", "ib_heat_wrt")),
            "ib_flux_wall with amr does not support ib_surface_wrt or ib_heat_wrt",
        )
        self.prohibit(amr_fw and any((self.get(f"patch_ib({i})%thermal_bc", 0) or 0) == 3 for i in bodies), "ib_flux_wall with amr does not support thermal_bc = 3")
        # the wall rates live with the ghosts of a block set and a regrid clears them, so the next stage's fine faces would be inert
        self.prohibit(amr_fw and (self.get("amr_regrid_int", 0) or 0) != 0, "ib_flux_wall with amr requires static blocks (amr_regrid_int = 0)")
        for i in reacting:
            self.prohibit(ib_flux_wall and blows[i], f"ib_flux_wall: reacting patch_ib({i}) cannot also blow (v_blow, inj_species)")
        # The port's mass-flow control measures the flux-wall port faces and scales the injected fluid's blowing speed
        for i in bodies:
            inj_tau = self.get(f"patch_ib({i})%inj_tau", 0.0) or 0.0
            self.prohibit(inj_tau < 0, f"patch_ib({i})%inj_tau must be >= 0")
            self.prohibit(inj_tau > 0 and not ib_flux_wall, f"patch_ib({i})%inj_tau requires ib_flux_wall")
            self.prohibit(inj_tau > 0 and not injects[i], f"patch_ib({i})%inj_tau requires inj_fluid > 0 (without chemistry)")
            self.prohibit(inj_tau > 0 and amr_fw, f"patch_ib({i})%inj_tau is not supported with amr")
        self.prohibit(many_ib_patch_parallelism and not ib, "many_ib_patch_parallelism requires ib to be enabled")
        ib_second_order_vel = self.get("ib_second_order_vel", "F") == "T"
        friction_eps = self.get("ib_friction_slip_eps")
        self.prohibit(friction_eps is not None and friction_eps < 0, "ib_friction_slip_eps must be >= 0")
        self.prohibit(friction_eps is not None and friction_eps > 0 and not self.get("collision_model"), "ib_friction_slip_eps requires collision_model > 0")
        ib_ip_min_dist = self.get("ib_ip_min_dist")
        self.prohibit(ib_second_order_vel and not ib, "ib_second_order_vel requires ib to be enabled")
        self.prohibit(ib_ip_min_dist is not None and not ib_second_order_vel, "ib_ip_min_dist requires ib_second_order_vel to be enabled")
        self.prohibit(ib_ip_min_dist is not None and ib_ip_min_dist < 0, "ib_ip_min_dist must be >= 0")
        ib_ip_interp = self.get("ib_ip_interp")
        self.prohibit(ib_ip_interp is not None and ib_ip_interp != 1 and not ib, "ib_ip_interp requires ib to be enabled")
        self.prohibit(ib_ip_interp == 2 and ib_second_order_vel, "ib_ip_interp = 2 (TSC) does not combine with ib_second_order_vel, which has its own bilinear image-point weights")
        # -1 (auto, the default) is resolved at start-up and never refused; the checks below apply to an explicit N > 0
        ib_mass_relax = self.get("ib_mass_relax", 0)
        self.prohibit(ib_mass_relax > 0 and not ib, "ib_mass_relax requires ib to be enabled")
        self.prohibit(ib_mass_relax > 0 and self.get("igr", "F") == "T", "ib_mass_relax is not supported with igr")
        self.prohibit(ib_mass_relax > 0 and self.get("model_eqns", 2) != 2, "ib_mass_relax requires model_eqns = 2")
        self.prohibit(ib_mass_relax > 0 and self.get("bubbles_euler", "F") == "T", "ib_mass_relax is not supported with bubbles")
        self.prohibit(ib_mass_relax > 0 and self.get("amr", "F") == "T" and bool(reacting), "ib_mass_relax with amr does not support a reacting body (surface_reaction = 1)")
        self.prohibit(ib_mass_relax > 0 and self.get("cyl_coord", "F") == "T", "ib_mass_relax requires Cartesian coordinates")
        self.prohibit(ib_mass_relax > 0 and any(blows.values()), "ib_mass_relax is not supported with a blowing body (v_blow, inj_species): its account counts only gasification")
        if self.get("ib_uncover_fill", "F") == "T":
            self.prohibit(not ib, "ib_uncover_fill requires ib to be enabled")
            self.prohibit(self.get("model_eqns", 2) != 2, "ib_uncover_fill requires model_eqns = 2")
            self.prohibit(self.get("riemann_solver", 2) != 2, "ib_uncover_fill requires riemann_solver = 2 (HLLC)")
            # the fill averages intensive states, so it needs no r-weighting in 2D axisymmetric coordinates
            self.prohibit(self.get("cyl_coord", "F") == "T" and (self.get("p", 0) or 0) > 0, "ib_uncover_fill does not support 3D cylindrical coordinates")
            self.prohibit(
                any(self.get(k, "F") == "T" for k in ("igr", "bubbles_euler", "hypoelasticity", "mhd", "surface_tension")),
                "ib_uncover_fill is not supported with igr, bubbles, hypoelasticity, mhd or surface tension",
            )
        ib_wall_order = self.get("ib_wall_order")
        self.prohibit(ib_wall_order is not None and ib_wall_order != 1 and not ib, "ib_wall_order requires ib to be enabled")
        self.prohibit(ib_wall_order == 2 and ib_second_order_vel, "ib_wall_order = 2 replaces the ghost velocity mirror of ib_second_order_vel; use one")
        self.prohibit(self.get("ib_visc_compact", "F") == "T" and not (ib and self.get("viscous", "F") == "T"), "ib_visc_compact requires ib and viscous")
        self.prohibit(self.get("ib_visc_compact", "F") == "T" and self.get("weno_Re_flux", "F") != "T", "ib_visc_compact requires weno_Re_flux")
        self.prohibit(self.get("ib_visc_compact", "F") == "T" and self.get("cyl_coord", "F") == "T", "ib_visc_compact requires Cartesian coordinates")
        ib_slip_ccst = self.get("ib_slip_ccst", "F") == "T"
        self.prohibit(ib_slip_ccst and not ib, "ib_slip_ccst requires ib to be enabled")
        self.prohibit(ib_slip_ccst and self.get("model_eqns", 2) != 2, "ib_slip_ccst requires model_eqns = 2")
        self.prohibit(ib_slip_ccst and self.get("chemistry", "F") == "T", "ib_slip_ccst is not supported with chemistry")
        self.prohibit(ib_slip_ccst and self.get("bubbles_euler", "F") == "T", "ib_slip_ccst is not supported with bubbles_euler")
        self.prohibit(ib_slip_ccst and ib_second_order_vel, "ib_slip_ccst sets the slip ghost velocity itself; it does not combine with ib_second_order_vel")
        # A blowing ghost point keeps the plain slip state (m_ibm), so ib_slip_ccst applies to the rest of every slip wall

        bubbles_lagrange = self.get("bubbles_lagrange", "F") == "T"
        particles_lagrange = self.get("particles_lagrange", "F") == "T"
        num_el_particles = 0
        # cloud_geometry: 1 box, the patch_ib geometry numbers for patch shapes, 20 hemisphere shell
        box, shell = 1, 20
        patch_2d, patch_3d = [2, 3, 4, 5, 6], [8, 9, 10, 11, 12]
        for i in range(1, num_particle_clouds + 1):
            n = self.get("n", 0)
            p = self.get("p", 0)
            particle_type = self.get(f"particle_cloud({i})%particle_type", 1)
            geometry = self.get(f"particle_cloud({i})%cloud_geometry", 1)
            packing_method = self.get(f"particle_cloud({i})%packing_method", None)
            # file clouds read their particles rather than packing a region
            from_file = packing_method == 3
            is_el = particle_type in [2, 3]
            self.prohibit(
                particle_type not in [1, 2, 3],
                f"particle_cloud({i})%particle_type must be 1 ('IB'), 2 ('EL_BUBBLE') or 3 ('EL_PARTICLE')",
            )
            self.prohibit(
                particle_type == 1 and not ib,
                f"particle_cloud({i}) with particle_type = 'IB' requires ib to be enabled",
            )
            self.prohibit(
                particle_type == 2 and not bubbles_lagrange,
                f"particle_cloud({i}) with particle_type = 'EL_BUBBLE' requires bubbles_lagrange to be enabled",
            )
            self.prohibit(
                particle_type == 3 and not particles_lagrange,
                f"particle_cloud({i}) with particle_type = 'EL_PARTICLE' requires particles_lagrange to be enabled",
            )
            self.prohibit(
                is_el and (self.get(f"particle_cloud({i})%moving_ibm", 0) or 0) != 0,
                f"particle_cloud({i})%moving_ibm only applies to particle_type = 'IB'",
            )
            self.prohibit(
                geometry not in [box, shell] + patch_2d + patch_3d,
                f"particle_cloud({i})%cloud_geometry must be 1 (box), a patch_ib geometry (2-6 in 2D, 8-12 in 3D), or 20 (hemisphere shell)",
            )
            self.prohibit(
                geometry in patch_2d and p > 0 or geometry in patch_3d and p == 0,
                f"particle_cloud({i})%cloud_geometry {geometry} is a {'2D' if geometry in patch_2d else '3D'} patch shape and does not match this case",
            )
            self.prohibit(
                from_file and not self.get(f"particle_cloud({i})%filepath", None),
                f"particle_cloud({i}) file packing (packing_method = 3) requires filepath",
            )
            self._check_cloud_shape(i, geometry)
            # a pdf thins sampled candidates, which file clouds lack
            pdf = self.get(f"particle_cloud({i})%pdf", None)
            self.prohibit(
                pdf is not None and from_file,
                f"particle_cloud({i})%pdf requires a sampled cloud, not a file cloud",
            )
            self.prohibit(
                self._is_numeric(pdf) and pdf <= 0,
                f"particle_cloud({i})%pdf must be > 0 when given as a number",
            )
            self.prohibit(
                packing_method is None,
                f"particle_cloud({i})%packing_method must be specified (1 = rejection sampling, 2 = lattice, 3 = file)",
            )
            self.prohibit(
                packing_method is not None and packing_method not in [1, 2, 3],
                f"particle_cloud({i})%packing_method must be 1 (rejection sampling), 2 (lattice), or 3 (file)",
            )
            shell_outer_radius = self.get(f"particle_cloud({i})%shell_outer_radius", None)
            shell_inner_radius = self.get(f"particle_cloud({i})%shell_inner_radius", None)
            radius = self.get(f"particle_cloud({i})%radius", None)
            mass = self.get(f"particle_cloud({i})%mass", None)
            num_particles = self.get(f"particle_cloud({i})%num_particles", None)
            periodic = self.get(f"particle_cloud({i})%periodic", 0)
            length_x = self.get(f"particle_cloud({i})%length_x", None)
            length_y = self.get(f"particle_cloud({i})%length_y", None)
            length_z = self.get(f"particle_cloud({i})%length_z", None)

            self.prohibit(
                periodic not in [0, 1],
                f"particle_cloud({i})%periodic must be 0 (off) or 1 (on)",
            )
            self.prohibit(
                periodic == 1 and geometry != box,
                f"particle_cloud({i})%periodic is only supported for box particle clouds",
            )
            self.prohibit(
                periodic == 1 and packing_method != 1,
                f"particle_cloud({i})%periodic is only supported for rejection packing",
            )
            self.prohibit(
                periodic == 1
                and (
                    length_x is None
                    or not self._is_numeric(length_x)
                    or length_x <= 0
                    or length_y is None
                    or not self._is_numeric(length_y)
                    or length_y <= 0
                    or (p > 0 and (length_z is None or not self._is_numeric(length_z) or length_z <= 0))
                ),
                f"particle_cloud({i})%periodic requires positive box lengths in each active dimension",
            )

            self.prohibit(
                num_particles is None or (self._is_numeric(num_particles) and num_particles <= 0),
                f"particle_cloud({i})%num_particles must be specified and > 0",
            )
            # sampled clouds need a radius; file rows carry their own
            self.prohibit(
                (radius is None and not from_file) or (self._is_numeric(radius) and radius <= 0),
                f"particle_cloud({i})%radius must be specified and > 0",
            )
            density = self.get(f"particle_cloud({i})%density", None)
            self.prohibit(
                particle_type == 1 and mass is None and density is None,
                f"particle_cloud({i}) needs density (or mass, for one particle size)",
            )
            self.prohibit(mass is not None and density is not None, f"particle_cloud({i}) takes density or mass, not both")
            self.prohibit(self._is_numeric(mass) and mass <= 0, f"particle_cloud({i})%mass must be > 0")
            self.prohibit(self._is_numeric(density) and density <= 0, f"particle_cloud({i})%density must be > 0")
            self.prohibit(
                is_el and mass is not None,
                f"particle_cloud({i})%mass only applies to particle_type = 'IB'; EL clouds take density",
            )
            self.prohibit(
                particle_type == 2 and density is not None and self.get("bubble_model", None) != 0,
                f"particle_cloud({i})%density sets the mass of rigid EL bubbles only (bubble_model = 0)",
            )
            self._check_cloud_sizes(i, packing_method, mass)
            if is_el and self._is_numeric(num_particles):
                num_el_particles += num_particles
            # A hemisphere shell in 1D degenerates to a half-annulus the y-extent check below cannot see
            # (it is skipped when n == 0), so reject it explicitly here.
            self.prohibit(
                geometry == shell and n == 0,
                f"particle_cloud({i}) hemisphere shell requires a 2D or 3D domain (n > 0)",
            )
            self.prohibit(
                geometry == shell and (shell_inner_radius is None or (self._is_numeric(shell_inner_radius) and shell_inner_radius < 0)),
                f"particle_cloud({i}) hemisphere shell requires shell_inner_radius >= 0",
            )
            self.prohibit(
                geometry == shell
                and (
                    shell_outer_radius is None
                    or shell_inner_radius is None
                    or (all(self._is_numeric(v) for v in [shell_outer_radius, shell_inner_radius]) and shell_outer_radius <= shell_inner_radius)
                ),
                f"particle_cloud({i}) hemisphere shell requires shell_outer_radius > shell_inner_radius",
            )
            shell_axis = self.get(f"particle_cloud({i})%shell_axis", 3)
            self.prohibit(
                geometry == shell and shell_axis not in [1, 2, 3],
                f"particle_cloud({i})%shell_axis must be 1 (x), 2 (y), or 3 (z)",
            )
            if geometry == shell and self._is_numeric(shell_outer_radius):
                x_centroid = self.get(f"particle_cloud({i})%x_centroid", None)
                y_centroid = self.get(f"particle_cloud({i})%y_centroid", None)
                z_centroid = self.get(f"particle_cloud({i})%z_centroid", None)
                x_beg = self.get("x_domain%beg", None)
                x_end = self.get("x_domain%end", None)
                y_beg = self.get("y_domain%beg", None)
                y_end = self.get("y_domain%end", None)
                z_beg = self.get("z_domain%beg", None)
                z_end = self.get("z_domain%end", None)
                # in 2D, any shell_axis but 1 opens toward +y, as in s_set_cloud_region
                open_axis = shell_axis if (p > 0 or shell_axis == 1) else 2

                axes = [
                    (1, "x", x_centroid, x_beg, x_end),
                    (2, "y", y_centroid, y_beg, y_end),
                    (3, "z", z_centroid, z_beg, z_end),
                ]
                for axis_id, name, centroid, beg, end in axes:
                    if axis_id == 2 and n == 0:
                        continue
                    if axis_id == 3 and p == 0:
                        continue
                    if not all(self._is_numeric(v) for v in [centroid, beg, end]):
                        continue
                    # the flat face sits at the centroid and the shell opens toward +open_axis
                    lower = centroid if axis_id == open_axis else centroid - shell_outer_radius
                    self.prohibit(
                        lower < beg or centroid + shell_outer_radius > end,
                        f"particle_cloud({i}) hemisphere shell {name}-extent must lie within {name}_domain",
                    )

        if num_el_particles > 0:
            # EL clouds go to restart_data/el_<kind>_0.dat, read into the global-count buffers; input_path is not read
            params, count_name = ("lag_params", "nBubs_glb") if bubbles_lagrange else ("particle_params", "nparticles_glb")
            self.prohibit(
                self.get(f"{params}%input_path", None) is not None,
                f"{params}%input_path is not read when EL particle clouds are set; remove it or the EL clouds",
            )
            count_glb = self.get(f"{params}%{count_name}", None)
            self.prohibit(
                not self._is_numeric(count_glb) or count_glb < num_el_particles,
                f"{params}%{count_name} must be >= the {num_el_particles} particles in EL particle clouds",
            )

        # a hand-written bubble file still works, but particle clouds replace it
        self.warn(
            bubbles_lagrange and num_el_particles == 0,
            "Reading EL bubbles from lag_params%input_path without a particle cloud is deprecated and will be removed in a future release. "
            "File-based particle generation is available through particle clouds: set particle_cloud(j)%particle_type = 'EL_BUBBLE', "
            "particle_cloud(j)%packing_method = 'file', and particle_cloud(j)%filepath to your bubble file",
        )

        num_ib_airfoils_max = NAF
        num_stl_models_max = NSM
        num_stl_models = self.get("num_stl_models", 0)
        self.prohibit(
            num_stl_models < 0,
            "num_stl_models must be >= 0",
        )
        self.prohibit(
            num_stl_models > num_stl_models_max,
            f"num_stl_models must be <= {num_stl_models_max} (num_stl_models_max in m_constants.fpp)",
        )
        for i in range(1, num_ibs + 1):
            geometry = self.get(f"patch_ib({i})%geometry", None)
            airfoil_id = self.get(f"patch_ib({i})%airfoil_id", None)
            model_id = self.get(f"patch_ib({i})%model_id", None)
            if geometry in (4, 11):
                self.prohibit(
                    airfoil_id is None or airfoil_id <= 0,
                    f"patch_ib({i})%airfoil_id must be set to a positive integer for airfoil geometry ({geometry})",
                )
                if airfoil_id is not None:
                    self.prohibit(
                        airfoil_id > num_ib_airfoils_max,
                        f"patch_ib({i})%airfoil_id={airfoil_id} exceeds num_ib_airfoils_max={num_ib_airfoils_max}",
                    )
            elif airfoil_id is not None and airfoil_id > 0:
                self.prohibit(
                    True,
                    f"patch_ib({i})%airfoil_id is set but geometry ({geometry}) is not an airfoil (4 or 11)",
                )
            if geometry in (5, 12):
                self.prohibit(
                    model_id is None or model_id <= 0,
                    f"patch_ib({i})%model_id must be set to a positive integer for STL geometry ({geometry})",
                )
                if model_id is not None:
                    self.prohibit(
                        model_id > num_stl_models,
                        f"patch_ib({i})%model_id={model_id} exceeds num_stl_models={num_stl_models}",
                    )
            elif model_id is not None and model_id > 0:
                self.prohibit(
                    True,
                    f"patch_ib({i})%model_id is set but geometry ({geometry}) is not an STL model (5 or 12)",
                )
            if geometry == 10:
                length_x = self.get(f"patch_ib({i})%length_x", None)
                self.prohibit(
                    length_x is None or length_x <= 0,
                    f"patch_ib({i})%length_x must be > 0 for a cylinder (geometry 10): its axis is x; orient it with patch_ib({i})%angles",
                )
            # Vieille's-law burn-rate exponent must be non-negative: a negative exponent makes
            # v_blow ~ p^n diverge (Inf) as the surface pressure approaches zero.
            burn_rate_exp = self.get(f"patch_ib({i})%burn_rate_exp", None)
            self.prohibit(
                burn_rate_exp is not None and burn_rate_exp < 0,
                f"patch_ib({i})%burn_rate_exp must be >= 0 (Vieille's-law pressure exponent)",
            )
        num_patches = self.get("num_patches", 0) or 0
        for i in range(1, num_patches + 1):
            geometry = self.get(f"patch_icpp({i})%geometry", None)
            model_id = self.get(f"patch_icpp({i})%model_id", None)
            if geometry == 21:
                self.prohibit(
                    model_id is None or model_id <= 0,
                    f"patch_icpp({i})%model_id must be set to a positive integer for STL geometry (21)",
                )
                if model_id is not None:
                    self.prohibit(
                        model_id > num_stl_models,
                        f"patch_icpp({i})%model_id={model_id} exceeds num_stl_models={num_stl_models}",
                    )
            elif model_id is not None and model_id > 0:
                self.prohibit(True, f"patch_icpp({i})%model_id is set but geometry ({geometry}) is not an STL model (21)")
            airfoil_id = self.get(f"patch_icpp({i})%airfoil_id", None)
            if geometry == 22:
                self.prohibit(
                    airfoil_id is None or not 1 <= airfoil_id <= num_ib_airfoils_max,
                    f"patch_icpp({i})%airfoil_id must be in [1, {num_ib_airfoils_max}] for airfoil geometry (22)",
                )
                # The airfoil surface is built from the base grid once; an AMR level re-applying the patch would not have it
                self.prohibit(self.get("amr", "F") == "T", f"patch_icpp({i})%geometry = 22 (airfoil) is not supported with amr")
            elif airfoil_id is not None and airfoil_id > 0:
                self.prohibit(True, f"patch_icpp({i})%airfoil_id is set but geometry ({geometry}) is not an airfoil (22)")

    def _eos_coefficient_args(self, i, family):
        """Fluid i's arguments to family.coefficients_fn, after rho, in registry order. An optional
        parameter defaults to 0.0, matching the Fortran `case default`; a required one is passed
        as-is so a missing value raises TypeError and the parameter rules report it."""
        optional = {suffix for suffix, _math in family.optional}
        args = []
        for suffix in family.coefficients_args:
            value = self.get(f"fluid_pp({i})%{family.prefix}_{suffix}")
            args.append(0.0 if value is None and suffix in optional else value)
        return args

    def _check_initial_states_inside_eos(self, num_fluids):
        """Every patch must start each state-dependent fluid where rho e > 0 and c^2 > 0; the solver has no clamp."""
        num_patches = self.get("num_patches", 0) or 0
        families = {f.value: f for f in EOS_FAMILIES if f.state_dependent}
        for i in range(1, num_fluids + 1):
            family = families.get(self.get(f"fluid_pp({i})%eos"))
            if family is None:
                continue
            fn = getattr(eos, family.coefficients_fn)
            coefficients = lambda r, f=family, fn=fn: fn(r, *self._eos_coefficient_args(i, f))  # noqa: E731
            for j in range(1, num_patches + 1):
                ar, a, p = (self.get(f"patch_icpp({j})%alpha_rho({i})"), self.get(f"patch_icpp({j})%alpha({i})"), self.get(f"patch_icpp({j})%pres"))
                if not all(isinstance(x, (int, float)) for x in (ar, a, p)) or a <= 0:
                    continue
                try:
                    gamma, pi, dpi, dgamma = coefficients(ar / a)
                except TypeError:
                    continue  # incomplete parameters are reported by the rules above
                except (ValueError, OverflowError, ZeroDivisionError) as err:
                    self.prohibit(True, f"patch_icpp({j}) starts fluid {i} outside its equation of state: rho = {ar/a:.4g} ({err})")
                    continue
                rho_e = gamma * p + pi
                c2 = ((gamma + 1.0) * p + pi) / (ar / a) - dpi - p * dgamma
                self.prohibit(
                    rho_e <= 0 or c2 <= 0,
                    f"patch_icpp({j}) starts fluid {i} outside its equation of state: rho = {ar/a:.4g}, p = {p:.4g} gives " f"rho e = {rho_e:.3g} and Gamma c^2 = {c2:.3g}; both must be positive",
                )

    def check_eos_selector(self):
        """Restricts fluid_pp(i)%eos to implemented backends and enforces their parameter requirements"""
        num_fluids = self.get("num_fluids")
        if num_fluids is None:
            return
        eos_names = CONSTRAINTS["fluid_pp(1)%eos"]["names"]
        eos_ideal_gas = eos_names["ideal_gas"]
        # The state-dependent families: selector value -> (parameter prefix, its required parameters)
        families = {f.value: (f.prefix, tuple(n for n, _ in f.required)) for f in EOS_FAMILIES if f.state_dependent}
        optional = {f.prefix: tuple(n for n, _ in f.optional) for f in EOS_FAMILIES if f.state_dependent}
        state_dependent_names = ", ".join(f.suffix for f in EOS_FAMILIES if f.state_dependent)
        bub_fac = 1 if self.get("bubbles_euler", "F") == "T" else 0
        state_dependent = {}
        for i in range(1, num_fluids + 1 + bub_fac):
            eos = self.get(f"fluid_pp({i})%eos")
            effective = eos if eos is not None else eos_names["stiffened_gas"]
            for value, (prefix, keys) in families.items():
                self.prohibit(
                    effective != value and any(self.get(f"fluid_pp({i})%{prefix}_{k}") is not None for k in keys + optional.get(prefix, ())),
                    f"fluid_pp({i})%{prefix}_* are only read when fluid_pp({i})%eos = '{ {v: n for n, v in eos_names.items()}[value] }'",
                )
            if eos is None:
                continue
            self.prohibit(eos not in eos_names.values(), f"fluid_pp({i})%eos must be one of {', '.join(repr(n) for n in eos_names)}")
            self.prohibit(
                eos == eos_ideal_gas and self.get(f"fluid_pp({i})%pi_inf") is not None,
                f"fluid_pp({i})%eos = 'ideal_gas' has no stiffness; do not set fluid_pp({i})%pi_inf",
            )
            if eos not in families:
                continue
            prefix, keys = families[eos]
            state_dependent[i] = prefix
            name = {v: n for n, v in eos_names.items()}[eos]
            par = {k: self.get(f"fluid_pp({i})%{prefix}_{k}") for k in keys}
            self.prohibit(
                any(p is None for p in par.values()),
                f"fluid_pp({i})%eos = '{name}' requires fluid_pp({i})%{prefix}_{{{', '.join(keys)}}}",
            )
            for k in ("gamma", "pi_inf"):
                self.prohibit(
                    self.get(f"fluid_pp({i})%{k}") is not None,
                    f"fluid_pp({i})%{k} is not read with eos = '{name}'; the reference curve replaces it",
                )
            if any(p is None for p in par.values()):
                continue
            if prefix == "mg":
                self.prohibit(par["rho0"] <= 0 or par["c0"] <= 0 or par["gruneisen"] <= 0, f"fluid_pp({i})%mg_rho0, mg_c0 and mg_gruneisen must be positive")
                self.prohibit(par["s"] < 1, f"fluid_pp({i})%mg_s must be >= 1 (u_s = c0 + s u_p; s < 1 gives no shock)")
            elif prefix == "jwl":
                self.prohibit(par["a"] <= 0 or par["omega"] <= 0 or par["rho0"] <= 0, f"fluid_pp({i})%jwl_a, jwl_omega and jwl_rho0 must be positive")
                self.prohibit(not par["r1"] > par["r2"] > 0, f"fluid_pp({i})%jwl_r1 > jwl_r2 > 0 is required")
            else:
                self.prohibit(par["k0"] <= 0 or par["rho0"] <= 0 or par["gruneisen"] <= 0, f"fluid_pp({i})%vinet_k0, vinet_rho0 and vinet_gruneisen must be positive")
                self.prohibit(par["k0p"] <= 1, f"fluid_pp({i})%vinet_k0p must exceed 1")
        if self.get("T_wrt", "F") == "T":
            for i in range(1, (self.get("num_fluids") or 0) + 1):
                cv = self.get(f"fluid_pp({i})%cv")
                self.prohibit(cv is None or cv <= 0, f"T_wrt = T needs fluid_pp({i})%cv > 0")
        if not state_dependent:
            return
        # A temperature integrates from the reference state, so it needs T at rho0 as well as cv.
        rta = self.get("rburn%ta")
        for i, prefix in state_dependent.items():
            if self.get("T_wrt", "F") == "T" or (i == 1 and self._is_numeric(rta) and rta > 0):
                t0 = self.get(f"fluid_pp({i})%{prefix}_t0")
                self.prohibit(t0 is None or t0 <= 0, f"the temperature of fluid {i} needs fluid_pp({i})%{prefix}_t0 > 0")
        self._check_initial_states_inside_eos(num_fluids)
        # The per-phase evaluation is wired through the 5-equation paths only; every feature below still
        # reads the stiffened-gas coefficients directly.
        self.prohibit(self.get("model_eqns") not in (2, 3), f"a state-dependent eos ({state_dependent_names}) requires model_eqns = 2 or 3")
        self.prohibit(self.get("riemann_solver") not in (1, 2, 5), f"a state-dependent eos ({state_dependent_names}) requires riemann_solver = 1, 2 or 5")
        self.prohibit(self.get("wave_speeds") == 2, f"a state-dependent eos ({state_dependent_names}) requires wave_speeds = 1 (the PVRS estimate is stiffened-gas only)")
        for j in range(1, (self.get("num_patches") or 0) + 1):
            self.prohibit(self.get(f"patch_icpp({j})%hcid") in (202, 203), f"patch_icpp({j})%hcid = 202/203 read fluid_pp(1)%gamma, which a state-dependent eos does not set")
        for flag in ("bubbles_euler", "bubbles_lagrange", "particles_lagrange", "igr", "relativity", "mhd", "chemistry", "relax", "ib"):
            self.prohibit(self.get(flag, "F") == "T", f"a state-dependent eos ({state_dependent_names}) is not supported with {flag} = T")

    def check_stiffened_eos(self):
        """Checks constraints on stiffened equation of state fluids parameters"""
        num_fluids = self.get("num_fluids")
        model_eqns = self.get("model_eqns")
        bubbles_euler = self.get("bubbles_euler", "F") == "T"

        if num_fluids is None:
            return

        # Allow one extra fluid property slot when using bubbles_euler
        bub_fac = 1 if (bubbles_euler) else 0

        for i in range(1, num_fluids + 1 + bub_fac):
            gamma = self.get(f"fluid_pp({i})%gamma")
            pi_inf = self.get(f"fluid_pp({i})%pi_inf")
            cv = self.get(f"fluid_pp({i})%cv")

            # Positivity checks
            if gamma is not None:
                self.prohibit(gamma <= 0, f"fluid_pp({i})%gamma must be positive")
            if pi_inf is not None:
                self.prohibit(pi_inf < 0, f"fluid_pp({i})%pi_inf must be non-negative")
            if cv is not None:
                self.prohibit(cv < 0, f"fluid_pp({i})%cv must be positive")

            # Model-specific support
            if model_eqns == 1:
                self.prohibit(gamma is not None, f"model_eqns = 1 does not support fluid_pp({i})%gamma")
                self.prohibit(pi_inf is not None, f"model_eqns = 1 does not support fluid_pp({i})%pi_inf")

    def check_surface_tension(self):
        """Checks constraints on surface tension"""
        surface_tension = self.get("surface_tension", "F") == "T"
        sigma = self.get("sigma")
        model_eqns = self.get("model_eqns")
        num_fluids = self.get("num_fluids")

        if not surface_tension and sigma is None:
            return

        self.prohibit(surface_tension and sigma is None, "sigma must be set if surface_tension is enabled")
        self.prohibit(surface_tension and sigma is not None and sigma < 0, "sigma must be greater than or equal to zero")
        self.prohibit(sigma is not None and not surface_tension, "sigma is set but surface_tension is not enabled")
        self.prohibit(surface_tension and model_eqns not in [2, 3], "The surface tension model requires model_eqns = 2 or model_eqns = 3")
        self.prohibit(surface_tension and num_fluids != 2, "The surface tension model requires num_fluids = 2")
        proj = self.get("proj_method", "F") == "T"
        riemann_solver = self.get("riemann_solver")
        self.prohibit(
            # The projection ignores the Riemann solver
            surface_tension and not proj and riemann_solver is not None and riemann_solver != 2,
            "The surface tension model requires the HLLC Riemann solver (riemann_solver = 2): only it adds the capillary stress flux",
        )

        st_model = self.get("surface_tension_model")
        self.prohibit(st_model is not None and st_model not in [1, 2], "surface_tension_model must be 1 (capillary stress) or 2 (balanced-force CSF)")
        cap = self.get("curvature_cap")
        if cap is not None:
            self.prohibit(not surface_tension, "curvature_cap requires surface_tension = T")
            self.prohibit(cap <= 0, "curvature_cap must be positive")
            self.prohibit(self.get("amr", "F") == "T", "curvature_cap does not support AMR: its curvature reads the neighbouring cells")
            self.prohibit(self.get("cyl_coord", "F") == "T" and (self.get("p") or 0) > 0, "curvature_cap does not support 3D cylindrical coordinates")
        if st_model is None or st_model != 2:
            return
        bf = "surface_tension_model = 2 (balanced-force CSF)"
        self.prohibit(not surface_tension, f"{bf} requires surface_tension = T")
        if proj:
            # The projection applies the model on faces, with the unsmoothed curvature of the volume fraction; check_projection_simulation covers the rest
            self.prohibit(cap is not None, f"{bf} does not support curvature_cap with proj_method")
            # The curvature of the first ghost layer reads the volume fraction out to the third, which first-order reconstruction may not have
            first_order = (self._get_recon_type() == 1 and self.get("weno_order") == 1) or (self._get_recon_type() == 2 and self.get("muscl_order") == 1)
            self.prohibit(
                first_order,
                f"{bf} with proj_method needs three ghost layers for its curvature; first-order reconstruction (weno_order = 1 or muscl_order = 1) provides two",
            )
            return
        self.prohibit(model_eqns != 2, f"{bf} requires model_eqns = 2: the 6-equation HLLC flux does not take the capillary pressure")
        self.prohibit(self.get("wave_speeds") != 1, f"{bf} requires wave_speeds = 1: the pressure-based estimate reads the reconstructed pressure")
        self.prohibit(self.get("cyl_coord", "F") == "T" and (self.get("p") or 0) > 0, f"{bf} does not support 3D cylindrical coordinates yet")
        self.prohibit(self.get("amr", "F") == "T", f"{bf} does not support AMR yet")
        for feat in ["hypoelasticity", "bubbles_euler", "alt_soundspeed", "ib", "igr", "mhd", "chemistry"]:
            self.prohibit(self.get(feat, "F") == "T", f"{bf} does not support {feat}")
        for d in ["x", "y", "z"]:
            for e in ["beg", "end"]:
                bc = self.get(f"bc_{d}%{e}")
                self.prohibit(bc is not None and -12 <= bc <= -5, f"{bf} does not support characteristic boundary conditions (bc_{d}%{e} = {bc}): they take the physical pressure")

    def check_mhd(self):
        """Checks constraints on MHD parameters"""
        mhd = self.get("mhd", "F") == "T"
        num_fluids = self.get("num_fluids")
        model_eqns = self.get("model_eqns")
        relativity = self.get("relativity", "F") == "T"
        Bx0 = self.get("Bx0")
        n = self.get("n", 0)

        self.prohibit(mhd and num_fluids != 1, "MHD is only available for single-component flows (num_fluids = 1)")
        self.prohibit(mhd and model_eqns != 2, "MHD is only available for the 5-equation model (model_eqns = 2)")
        self.prohibit(mhd and self.get("bubbles_euler", "F") == "T", "MHD is not available with bubbles_euler (the HLLD mixture coefficients are single-fluid stiffened gas)")
        self.prohibit(relativity and not mhd, "relativity requires mhd to be enabled")
        pi_inf = self.get("fluid_pp(1)%pi_inf")
        self.prohibit(
            relativity and pi_inf is not None and pi_inf != 0,
            "relativity assumes an ideal gas; fluid_pp(1)%pi_inf must be 0",
        )
        self.prohibit(Bx0 is not None and not mhd, "Bx0 must not be set if MHD is not enabled")
        self.prohibit(mhd and self.get("cyl_coord", "F") == "T", "MHD does not support cylindrical coordinates: the B-field geometric terms and axis treatment are missing (#2590)")
        self.prohibit(mhd and n is not None and n == 0 and Bx0 is None, "Bx0 must be set in 1D MHD simulations")
        self.prohibit(mhd and n is not None and n > 0 and Bx0 is not None, "Bx0 must not be set in 2D/3D MHD simulations")

    # Simulation-Specific Checks

    def check_riemann_solver(self):
        """Checks constraints on Riemann solver (simulation only)"""
        riemann_solver = self.get("riemann_solver")
        model_eqns = self.get("model_eqns")
        wave_speeds = self.get("wave_speeds")
        avg_state = self.get("avg_state")
        low_Mach = self.get("low_Mach", 0)
        cyl_coord = self.get("cyl_coord", "F") == "T"
        viscous = self.get("viscous", "F") == "T"
        hll_u_interface = self.get("hll_u_interface", "F") == "T"

        # The projection's pressure solve replaces the Riemann solver, so its inputs are optional and ignored there
        if self.get("proj_method", "F") == "T":
            return

        self.prohibit(riemann_solver is None, "riemann_solver must be specified (1=HLL, 2=HLLC, 4=HLLD, 5=Lax-Friedrichs)")
        if riemann_solver is None:
            return

        self.prohibit(riemann_solver not in [1, 2, 4, 5], "riemann_solver must be 1 (HLL), 2 (HLLC), 4 (HLLD), or 5 (Lax-Friedrichs)")
        self.prohibit(hll_u_interface and riemann_solver != 1, "hll_u_interface requires HLL Riemann solver (riemann_solver = 1)")
        mhd = self.get("mhd", "F") == "T"
        surface_tension = self.get("surface_tension", "F") == "T"
        self.prohibit(hll_u_interface and mhd, "HLL Method 2 does not support MHD (the MHD path zeroes the shared interface-velocity trace)")
        self.prohibit(riemann_solver == 1 and hll_u_interface and cyl_coord and self.get("p", 0) > 0, "HLL Method 2 is not supported for 3D cylindrical geometry")
        self.prohibit(surface_tension and riemann_solver == 1 and not hll_u_interface, "surface_tension requires a shared interface-velocity representation (HLL Method 2 or HLLC)")
        self.prohibit(surface_tension and riemann_solver == 5, "surface_tension requires a shared interface-velocity representation (HLL Method 2 or HLLC)")
        self.prohibit(riemann_solver != 2 and model_eqns == 3, "6-equation model (model_eqns = 3) requires riemann_solver = 2 (HLLC)")
        self.prohibit(wave_speeds is not None and wave_speeds not in [1, 2], "wave_speeds must be 1 or 2")
        self.prohibit(avg_state is not None and avg_state not in [1, 2], "avg_state must be 1 or 2")
        self.prohibit(riemann_solver != 5 and wave_speeds is None, "wave_speeds must be set for riemann_solver 1, 2, or 4")
        self.prohibit(riemann_solver != 5 and avg_state is None, "avg_state must be set for riemann_solver 1, 2, or 4")
        self.prohibit(low_Mach not in [0, 1, 2], "low_Mach must be 0, 1, or 2")
        self.prohibit(riemann_solver != 2 and low_Mach == 2, "low_Mach = 2 requires riemann_solver = 2")
        self.prohibit(low_Mach != 0 and model_eqns not in [2, 3], "low_Mach = 1 or 2 requires model_eqns = 2 or 3")
        self.prohibit(riemann_solver == 4 and wave_speeds == 2, "HLLD uses its own direct wave-speed estimates; wave_speeds = 2 is not supported")
        self.prohibit(riemann_solver == 4 and low_Mach > 0, "low_Mach corrections are not implemented for HLLD")
        self.prohibit(riemann_solver == 5 and cyl_coord and viscous, "Lax Friedrichs with cylindrical viscous flux not supported")

    def check_time_stepping(self):
        """Checks time stepping parameters (simulation/post-process)"""
        # mirrors the Fortran derivation (m_start_up.fpp): cfl_adap_dt or cfl_const_dt sets cfl_dt
        cfl_dt = any(self.get(k, "F") == "T" for k in ("cfl_dt", "cfl_adap_dt", "cfl_const_dt"))
        cfl_adap_dt = self.get("cfl_adap_dt", "F") == "T"
        time_stepper = self.get("time_stepper")

        # Check time_stepper bounds
        self.prohibit(time_stepper is not None and (time_stepper < 1 or time_stepper > 3), "time_stepper must be 1, 2, or 3")

        # CFL-based variable dt modes (use t_stop/t_save for termination)
        # Note: adap_dt is NOT included here - it uses t_step_* for termination
        variable_dt = cfl_dt or cfl_adap_dt

        # dt validation (applies to all modes if dt is set)
        dt = self.get("dt")
        self.prohibit(dt is not None and dt <= 0, "dt must be positive")

        if variable_dt:
            cfl_target = self.get("cfl_target")
            t_stop = self.get("t_stop")
            t_save = self.get("t_save")
            n_start = self.get("n_start")

            self.prohibit(cfl_target is not None and (cfl_target <= 0 or cfl_target > 1), "cfl_target must be in (0, 1]")
            self.prohibit(t_stop is not None and t_stop <= 0, "t_stop must be positive")
            self.prohibit(t_save is not None and t_save <= 0, "t_save must be positive")
            self.prohibit(t_save is not None and t_stop is not None and t_save > t_stop, "t_save must be <= t_stop")
            self.prohibit(n_start is not None and n_start < 0, "n_start must be non-negative")
        # t_step_* validation (applies to fixed and adap_dt modes)
        t_step_start = self.get("t_step_start")
        t_step_stop = self.get("t_step_stop")
        t_step_save = self.get("t_step_save")

        self.prohibit(t_step_start is not None and t_step_start < 0, "t_step_start must be non-negative")
        self.prohibit(t_step_stop is not None and t_step_stop < 0, "t_step_stop must be non-negative")
        self.prohibit(t_step_stop is not None and t_step_start is not None and t_step_stop <= t_step_start, "t_step_stop must be > t_step_start")
        self.prohibit(t_step_save is not None and t_step_save <= 0, "t_step_save must be positive")
        self.prohibit(
            t_step_save is not None and t_step_stop is not None and t_step_start is not None and t_step_save > t_step_stop - t_step_start, "t_step_save must be <= (t_step_stop - t_step_start)"
        )

        if not variable_dt:
            # dt is required whenever stepping is not CFL-driven. adap_dt is not an
            # exemption: it uses dt as its initial value, and the Fortran checked
            # `if (.not. cfl_dt) dt <= 0`, which fired on the dflt_real sentinel when
            # dt was left unset. Cases that genuinely need no dt set cfl_adap_dt
            # instead, which lands in the variable_dt branch above.
            uses_fixed_stepping = self.is_set("t_step_start") or self.is_set("t_step_stop")
            self.prohibit(uses_fixed_stepping and not self.is_set("dt"), "dt must be set when using fixed time stepping (t_step_start/t_step_stop)")

    def check_finite_difference(self):
        """Checks constraints on finite difference parameters"""
        fd_order = self.get("fd_order")

        if fd_order is None:
            return

        self.prohibit(fd_order not in [1, 2, 4], "fd_order must be 1, 2, or 4")

    def check_weno_simulation(self):
        """Checks WENO-specific constraints for simulation"""
        if self._get_recon_type() != 1:
            return

        weno_order = self.get("weno_order")
        weno_eps = self.get("weno_eps")
        wenoz = self.get("wenoz", "F") == "T"
        wenoz_q = self.get("wenoz_q")
        teno = self.get("teno", "F") == "T"
        teno_CT = self.get("teno_CT")
        mapped_weno = self.get("mapped_weno", "F") == "T"
        mp_weno = self.get("mp_weno", "F") == "T"
        weno_avg = self.get("weno_avg", "F") == "T"
        model_eqns = self.get("model_eqns")

        # Check for multiple WENO schemes (regardless of weno_order being set)
        num_schemes = sum([mapped_weno, wenoz, teno])
        self.prohibit(num_schemes >= 2, "Only one of mapped_weno, wenoz, or teno can be set to true")

        # Early return if weno_order not set (other checks need it)
        if weno_order is None:
            return

        self.prohibit(weno_order != 1 and weno_eps is None, "weno_order != 1 requires weno_eps to be set. A typical value is 1e-6")
        self.prohibit(weno_eps is not None and weno_eps <= 0, "weno_eps must be positive. A typical value is 1e-6")
        self.prohibit(wenoz and weno_order == 7 and wenoz_q is None, "wenoz at 7th order requires wenoz_q to be set (should be 2, 3, or 4)")
        self.prohibit(wenoz and weno_order == 7 and wenoz_q is not None and wenoz_q not in [2, 3, 4], "wenoz_q must be either 2, 3, or 4)")
        self.prohibit(teno and teno_CT is None, "teno requires teno_CT to be set. A typical value is 1e-6")
        self.prohibit(teno and teno_CT is not None and teno_CT <= 0, "teno_CT must be positive. A typical value is 1e-6")

        self.prohibit(weno_order == 1 and mapped_weno, "mapped_weno is not compatible with weno_order = 1")
        # null_weights sets the ideal weights to 0 and 1 beside a bc = -4 face, where the mapping is 0/0
        bc_m4 = any(self.get(f"bc_{d}%{s}") == -4 for d in "xyz" for s in ("beg", "end"))
        self.prohibit(
            mapped_weno and self.get("null_weights", "F") == "T" and bc_m4,
            "mapped_weno is not compatible with null_weights at a bc = -4 face (the mapping is 0/0 where null_weights sets an ideal weight to 0 or 1)",
        )
        self.prohibit(weno_order == 1 and wenoz, "wenoz is not compatible with weno_order = 1")
        self.prohibit(weno_order in [1, 3] and teno, "teno requires weno_order = 5 or 7")
        self.prohibit(weno_order != 5 and mp_weno, "mp_weno requires weno_order = 5")
        self.prohibit(model_eqns == 1 and weno_avg, "weno_avg is not compatible with model_eqns = 1")

    def check_muscl_simulation(self):
        """Checks MUSCL-specific constraints for simulation"""
        if self.get("muscl_char", "F") == "T":
            self.prohibit(self._get_recon_type() != 2 or self.get("muscl_order") != 2, "muscl_char requires recon_type = 2 and muscl_order = 2")
            self.prohibit(self.get("model_eqns", 2) != 2, "muscl_char requires model_eqns = 2")
            # the azimuthal sweep reconstructs a Cartesian remainder of (u_r, u_theta), so no slot holds the normal velocity
            self.prohibit(self.get("cyl_coord", "F") == "T" and (self.get("p", 0) or 0) > 0, "muscl_char does not support 3D cylindrical coordinates")
            for flag in ["chemistry", "bubbles_euler", "mhd", "hypoelasticity", "hyperelasticity", "relativity", "cont_damage", "surface_tension"]:
                self.prohibit(self.get(flag, "F") == "T", f"muscl_char does not support {flag}")
            state_dependent = {f.value for f in EOS_FAMILIES if f.state_dependent}
            for i in range(1, (self.get("num_fluids", 1) or 1) + 1):
                self.prohibit(self.get(f"fluid_pp({i})%eos") in state_dependent, "muscl_char requires stiffened-gas fluids")
        if self._get_recon_type() != 2:
            return

        muscl_order = self.get("muscl_order")
        muscl_lim = self.get("muscl_lim")

        # MUSCL slopes ignore the grid spacing, so the half-width axis cell of the 2D axisymmetric grid gets a wrong slope
        # (axis-cell rates off by 12.5% on a linear u_r, at any resolution)
        self.prohibit(
            self.get("cyl_coord", "F") == "T" and (self.get("p", 0) or 0) == 0,
            "recon_type = 2 (MUSCL) does not support 2D axisymmetric coordinates (cyl_coord = T, p = 0): its slopes ignore the non-uniform axis cell; use WENO",
        )

        if muscl_order is None:
            return

        self.prohibit(muscl_order == 2 and muscl_lim is None, "muscl_lim must be defined if using muscl_order = 2")
        self.prohibit(muscl_lim is not None and (muscl_lim < 0 or muscl_lim > 5), "muscl_lim must be 0 (unlimited), 1, 2, 3, 4, or 5")

    def check_mpp_lim(self):
        """Advisory (#2476): mpp_lim breaks interface pressure equilibrium. AMR requires it, and with Euler-Euler
        bubbles it selects the multi-fluid closure, so neither warns."""
        if self.get("mpp_lim", "F") != "T":
            return
        self.warn(
            self.get("amr", "F") != "T" and self.get("bubbles_euler", "F") != "T",
            "mpp_lim clips volume fractions to [0, 1] where the mixture equation of state is formed, which breaks pressure "
            "equilibrium at material interfaces; use it only if the case fails without it (see mpp_lim in docs/documentation/case.md)",
        )

    def check_model_eqns_simulation(self):
        """Checks model equation constraints specific to simulation"""
        model_eqns = self.get("model_eqns")
        avg_state = self.get("avg_state")
        wave_speeds = self.get("wave_speeds")

        if model_eqns != 3 or self.get("proj_method", "F") == "T":
            return

        self.prohibit(avg_state is not None and avg_state != 2, "6-equation model (model_eqns = 3) requires avg_state = 2")
        self.prohibit(wave_speeds is not None and wave_speeds != 1, "6-equation model (model_eqns = 3) requires wave_speeds = 1")

    def check_bubbles_euler_simulation(self):
        """Checks bubble constraints specific to simulation"""
        bubbles_euler = self.get("bubbles_euler", "F") == "T"
        bubbles_lagrange = self.get("bubbles_lagrange", "F") == "T"
        riemann_solver = self.get("riemann_solver")
        avg_state = self.get("avg_state")
        model_eqns = self.get("model_eqns")
        bubble_model = self.get("bubble_model")

        self.prohibit(bubbles_euler and bubbles_lagrange, "Activate only one of the bubble subgrid models (bubbles_euler or bubbles_lagrange)")

        if not bubbles_euler:
            return

        self.prohibit(riemann_solver is not None and riemann_solver != 2, "Bubble modeling requires HLLC Riemann solver (riemann_solver = 2)")
        self.prohibit(avg_state is not None and avg_state != 2, "Bubble modeling requires arithmetic average (avg_state = 2)")
        self.prohibit(model_eqns == 2 and bubble_model == 1, "The 5-equation bubbly flow model does not support bubble_model = 1 (Gilmore)")

    def check_synthetic_turbulence(self):
        """Checks constraints on synthetic-turbulence forcing zones (simulation)"""
        if self.get("synthetic_turbulence", "F") != "T":
            return

        self.prohibit(self.get("cyl_coord", "F") == "T", "synthetic_turbulence requires Cartesian coordinates (#2600)")
        num_turbulent_sources = self.get("num_turbulent_sources", 0) or 0
        self.prohibit(num_turbulent_sources <= 0, "num_turbulent_sources must be > 0 when synthetic_turbulence is enabled")

        num_turb_sources_max = NTS
        self.prohibit(
            num_turbulent_sources > num_turb_sources_max,
            f"num_turbulent_sources must be <= {num_turb_sources_max} (num_turb_sources_max in m_constants.fpp)",
        )

        # Each active zone needs a position and a positive extent in every active
        # dimension; the Fortran loops d = 1, num_dims, so trailing components of a
        # lower-dimensional case are not required.
        num_dims = 3 if (self.get("p", 0) or 0) > 0 else (2 if (self.get("n", 0) or 0) > 0 else 1)
        for i in range(1, min(num_turbulent_sources, num_turb_sources_max) + 1):
            for d in range(1, num_dims + 1):
                self.prohibit(
                    not self.is_set(f"turb_pos({i},{d})"),
                    f"turb_pos({i},{d}) must be specified for all num_dims when synthetic_turbulence is enabled",
                )
                synth_l = self.get(f"synth_L({i},{d})")
                self.prohibit(
                    synth_l is None or (self._is_numeric(synth_l) and synth_l <= 0),
                    f"synth_L({i},{d}) must be positive for all num_dims when synthetic_turbulence is enabled",
                )

    def check_body_forces(self):
        """Checks constraints on body forces parameters"""
        # Spatially supported forcing writes mom%beg and mom%beg+1 directly, so it is
        # only defined for a 2D domain (n > 0 with p == 0).
        bf_spatial_support = self.get("bf_spatial_support", "F") == "T"
        n = self.get("n", 0) or 0
        p = self.get("p", 0) or 0
        self.prohibit(bf_spatial_support and (n == 0 or p != 0), "bf_spatial_support is implemented for 2D only (it forces mom%beg and mom%beg+1)")

        cyl_coord = self.get("cyl_coord", "F") == "T"
        for dir in ["x", "y", "z"]:
            bf = self.get(f"bf_{dir}", "F") == "T"

            if not bf:
                continue

            # In cylindrical coordinates y is r and z is theta: bf_y/bf_z would be a uniform radial/azimuthal acceleration,
            # singular at the axis, not a Cartesian gravity. bf_x is along the axis and stays valid.
            self.prohibit(cyl_coord and dir != "x", f"bf_{dir} requires Cartesian coordinates (with cyl_coord it is a radial/azimuthal force); only bf_x (axial) is allowed")

            self.prohibit(self.get(f"k_{dir}") is None, f"k_{dir} must be specified if bf_{dir} is true")
            self.prohibit(self.get(f"w_{dir}") is None, f"w_{dir} must be specified if bf_{dir} is true")
            self.prohibit(self.get(f"p_{dir}") is None, f"p_{dir} must be specified if bf_{dir} is true")
            self.prohibit(self.get(f"g_{dir}") is None, f"g_{dir} must be specified if bf_{dir} is true")

    def check_mean_pressure_gradient(self):
        """Checks mean pressure gradient forcing (mean_dpdx, mean_mflux, mean_dpdx_gain)"""
        n = self.get("n", 0) or 0
        p = self.get("p", 0) or 0
        any_ctrl = False
        for i, d in enumerate(["x", "y", "z"], start=1):
            dpdx = self.get(f"mean_dpdx({i})", 0) or 0
            ctrl = self.is_set(f"mean_mflux({i})")
            if not (dpdx != 0 or ctrl):
                continue
            any_ctrl = any_ctrl or ctrl
            self.prohibit((i == 2 and n == 0) or (i == 3 and p == 0), f"mean_dpdx({i})/mean_mflux({i}) set for an inactive direction")
            self.prohibit(
                self.get(f"bc_{d}%beg") != -1 or self.get(f"bc_{d}%end") != -1,
                f"mean_dpdx({i})/mean_mflux({i}) require periodic bc_{d} (-1) on both ends",
            )
            self.prohibit(self.get("cyl_coord", "F") == "T", "mean_dpdx/mean_mflux require Cartesian coordinates")
            # proj_method applies body forces in its own pressure solve, which does not include the mean sources
            self.prohibit(self.get("proj_method", "F") == "T", "mean_dpdx/mean_mflux are not supported with proj_method")
        self._check_mean_controller_gain(any_ctrl, "mean_dpdx_gain", "mean_mflux")

    def _check_mean_controller_gain(self, ctrl: bool, gain_key: str, target: str):
        """A mean-source controller target needs a gain in (0, 4/3), the controller's stable range, which assumes a constant dt (no cfl_adap_dt); no gain without a target"""
        gain = self.get(gain_key)
        self.prohibit(ctrl and self.get("cfl_adap_dt", "F") == "T", f"{target} requires a constant time step: cfl_adap_dt must be off")
        self.prohibit(ctrl and gain is None, f"{gain_key} must be set when {target} is set")
        self.prohibit(not ctrl and gain is not None, f"{gain_key} is set but no {target} target is")
        if ctrl and self._is_numeric(gain):
            self.prohibit(not 0 < gain < 4.0 / 3.0, f"{gain_key} must be in (0, 4/3) for a stable controller")

    def check_mean_temperature_source(self):
        """Checks the mean gas temperature source (mean_qdot, mean_temp, mean_temp_gain, mean_temp_wall)"""
        ctrl = self.is_set("mean_temp")
        wall = self.get("mean_temp_wall")
        self.prohibit(wall is not None and not ctrl, "mean_temp_wall requires a mean_temp target")
        if self._is_numeric(wall):
            self.prohibit(wall <= 0, "mean_temp_wall must be positive")
        if not (ctrl or (self.get("mean_qdot", 0) or 0) != 0):
            self._check_mean_controller_gain(False, "mean_temp_gain", "mean_temp")
            return
        self.prohibit(self.get("chemistry", "F") != "T", "mean_qdot/mean_temp require chemistry")
        self.prohibit(self.get("cyl_coord", "F") == "T", "mean_qdot/mean_temp require Cartesian coordinates")
        self.prohibit(self.get("proj_method", "F") == "T", "mean_qdot/mean_temp are not supported with proj_method")
        dims = [("x", True), ("y", (self.get("n", 0) or 0) > 0), ("z", (self.get("p", 0) or 0) > 0)]
        for d, active in dims:
            # x is the streamwise (mixing-cup) direction; walls may bound the others
            ok, kinds = ([-1], "periodic (-1)") if d == "x" else ([-1, -15, -16], "periodic (-1) or wall (-15, -16)")
            self.prohibit(
                active and (self.get(f"bc_{d}%beg") not in ok or self.get(f"bc_{d}%end") not in ok),
                f"mean_qdot/mean_temp require {kinds} bc_{d} on both ends",
            )
        temp = self.get("mean_temp")
        if ctrl and self._is_numeric(temp):
            self.prohibit(temp <= 0, "mean_temp must be positive")
        self._check_mean_controller_gain(ctrl, "mean_temp_gain", "mean_temp")
        if self._is_numeric(wall) and ctrl:
            # The developed-state decomposition needs psi = T - mean_temp_wall = 0 on every wall, and a held flow for the mixing cup
            t_wall = wall
            self.prohibit(self.get("chem_params%diffusion", "F") != "T", "mean_temp_wall requires chem_params%diffusion = T (the only conduction path)")
            flux = self.get("mean_mflux(1)")
            self.prohibit(not (self._is_numeric(flux) and flux > 0), "mean_temp_wall requires mean_mflux(1) > 0: the mixing-cup temperature needs a held streamwise flow")
            # The removed viscous dissipation uses the Newtonian stress (s_remove_mts_dissipation)
            self.prohibit(
                any(self.get(f"fluid_pp({i})%non_newtonian", "F") == "T" for i in range(1, (self.get("num_fluids", 1) or 1) + 1)),
                "mean_temp_wall does not support non_newtonian fluids",
            )
            self.prohibit(self.get("igr", "F") == "T", "mean_temp_wall does not support igr (the viscous dissipation is not removed there)")
            for d, active in (("y", (self.get("n", 0) or 0) > 0), ("z", (self.get("p", 0) or 0) > 0)):
                for side, tag in (("beg", "in"), ("end", "out")):
                    if not active or self.get(f"bc_{d}%{side}") not in (-15, -16):
                        continue
                    twall = self.get(f"bc_{d}%Twall_{tag}")
                    self.prohibit(
                        self.get(f"bc_{d}%isothermal_{tag}", "F") != "T" or not self._is_numeric(twall) or abs(twall - t_wall) > 1e-9 * t_wall,
                        f"mean_temp_wall requires bc_{d}%{side} to be isothermal at mean_temp_wall ({t_wall:g} K): set bc_{d}%isothermal_{tag} and bc_{d}%Twall_{tag}",
                    )
            for i in range(1, (self.get("num_ibs", 0) or 0) + 1):
                twall = self.get(f"patch_ib({i})%Twall")
                self.prohibit(
                    (self.get(f"patch_ib({i})%thermal_bc", 0) or 0) != 1 or not self._is_numeric(twall) or abs(twall - t_wall) > 1e-9 * t_wall,
                    f"mean_temp_wall requires patch_ib({i}) to be isothermal at mean_temp_wall ({t_wall:g} K): thermal_bc = 1 and Twall",
                )

    def check_viscosity(self):
        """Checks constraints on viscosity parameters"""
        viscous = self.get("viscous", "F") == "T"
        num_fluids = self.get("num_fluids")
        model_eqns = self.get("model_eqns")
        weno_order = self.get("weno_order")
        weno_avg = self.get("weno_avg", "F") == "T"
        igr = self.get("igr", "F") == "T"

        # If num_fluids is not set, check at least fluid 1 (for model_eqns=1)
        if num_fluids is None:
            num_fluids = 1

        for i in range(1, num_fluids + 1):
            Re1 = self.get(f"fluid_pp({i})%Re(1)")
            Re2 = self.get(f"fluid_pp({i})%Re(2)")

            for j, Re_val in [(1, Re1), (2, Re2)]:
                if Re_val is not None:
                    self.prohibit(Re_val <= 0, f"fluid_pp({i})%Re({j}) must be positive")
                    self.prohibit(model_eqns == 1, f"model_eqns = 1 does not support fluid_pp({i})%Re({j})")
                    if not igr:
                        self.prohibit(weno_order == 1 and not weno_avg, f"weno_order = 1 without weno_avg does not support fluid_pp({i})%Re({j})")
                    self.prohibit(not viscous, f"Re({j}) is specified, but viscous is not set to true")

            # Check Re(1) requirement
            self.prohibit(Re1 is None and viscous, f"viscous is set to true, but fluid_pp({i})%Re(1) is not specified")

        # weno_Re_flux requires viscous
        weno_Re_flux = self.get("weno_Re_flux", "F") == "T"
        self.prohibit(weno_Re_flux and not viscous, "weno_Re_flux requires viscous to be enabled")
        # The own-face gradient grows grid-scale noise with nonlinear WENO weights (#2435) and misses jumps between cells (#2391)
        self.prohibit(
            weno_Re_flux and not weno_avg,
            "weno_Re_flux requires weno_avg = T: the gradient from a cell's own two face values grows grid-scale noise at any time step and misses a jump between neighbouring cells",
        )
        self.prohibit(self.get("weno_Re_flux_compact", "F") == "T" and not weno_Re_flux, "weno_Re_flux_compact requires weno_Re_flux")
        self.prohibit(self.get("weno_Re_flux_compact", "F") == "T" and self.get("cyl_coord", "F") == "T", "weno_Re_flux_compact requires Cartesian coordinates")

    def check_heat_conduction(self):
        """Checks constraints on Fourier heat conduction parameters (fluid_pp(i)%k_therm)"""
        num_fluids = self.get("num_fluids")
        # If num_fluids is not set, check at least fluid 1 (for model_eqns=1)
        if num_fluids is None:
            num_fluids = 1
        model_eqns = self.get("model_eqns")
        eos_names = CONSTRAINTS["fluid_pp(1)%eos"]["names"]
        supported_eos = {eos_names["stiffened_gas"], eos_names["ideal_gas"]}

        # heat_conduction is derived (any fluid_pp(i)%k_therm > 0), not a case-file parameter --
        # mirrors m_global_parameters_common.fpp: heat_conduction = any(fluid_pp(:)%k_therm > 0._wp).
        heat_conduction = False
        for i in range(1, num_fluids + 1):
            k_therm = self.get(f"fluid_pp({i})%k_therm")
            if k_therm is None:
                continue
            self.prohibit(k_therm < 0, f"fluid_pp({i})%k_therm must be non-negative")
            if k_therm > 0:
                heat_conduction = True
                cv = self.get(f"fluid_pp({i})%cv")
                self.prohibit(
                    cv is None or cv <= 0,
                    f"fluid_pp({i})%cv must be positive when fluid_pp({i})%k_therm is set: the mixture temperature is undefined without it",
                )
                eos = self.get(f"fluid_pp({i})%eos")
                effective_eos = eos if eos is not None else eos_names["stiffened_gas"]
                self.prohibit(effective_eos not in supported_eos, "heat conduction supports only the stiffened-gas and ideal-gas equations of state")
                # model_eqns = 1 (gamma law) stores gamma/pi_inf, not a volume fraction, in the slots
                # that m_conduction.fpp reads as alpha_i; only model_eqns = 2 (5-eq) and 3 (6-eq) carry one.
                self.prohibit(
                    model_eqns not in (2, 3),
                    f"heat conduction requires model_eqns = 2 (5-equation) or model_eqns = 3 (6-equation): fluid_pp({i})%k_therm is weighted by a volume fraction that model_eqns = 1 does not carry",
                )

        igr = self.get("igr", "F") == "T"
        chemistry = self.get("chemistry", "F") == "T"
        # Load-bearing, not cosmetic: q_T_sf%sf is allocated only inside "if (.not. igr)" in
        # m_time_steppers.fpp but deallocated unconditionally, so heat_conduction + igr would
        # deallocate an unallocated field.
        self.prohibit(heat_conduction and igr, "heat conduction is not supported with igr")
        # Chemistry carries its own mixture-averaged conduction (chem_params%diffusion), so adding
        # Fourier conduction would double-count the heat flux.
        self.prohibit(
            heat_conduction and chemistry,
            "heat conduction is not supported with chemistry: the reacting path already carries mixture-averaged conduction through chem_params%diffusion",
        )

    def check_non_newtonian(self):
        """Checks constraints on non-Newtonian (Herschel-Bulkley) parameters (simulation)"""
        num_fluids = self.get("num_fluids")
        # If num_fluids is not set, check at least fluid 1 (for model_eqns=1)
        if num_fluids is None:
            num_fluids = 1

        viscous = self.get("viscous", "F") == "T"
        igr = self.get("igr", "F") == "T"
        model_eqns = self.get("model_eqns")
        riemann_solver = self.get("riemann_solver")

        for i in range(1, num_fluids + 1):
            if self.get(f"fluid_pp({i})%non_newtonian", "F") != "T":
                for hb_param in ["K", "nn", "tau0", "hb_m", "mu_min", "mu_max", "mu_bulk"]:
                    self.prohibit(
                        self.get(f"fluid_pp({i})%{hb_param}") is not None,
                        f"fluid_pp({i})%{hb_param} is set, but fluid_pp({i})%non_newtonian is not enabled",
                    )
                continue

            self.prohibit(not viscous, f"fluid_pp({i})%non_newtonian requires viscous = T")
            self.prohibit(self.get(f"fluid_pp({i})%K") is None, f"fluid_pp({i})%non_newtonian requires fluid_pp({i})%K to be set")
            self.prohibit(self.get(f"fluid_pp({i})%nn") is None, f"fluid_pp({i})%non_newtonian requires fluid_pp({i})%nn to be set")
            self.prohibit(self.get(f"fluid_pp({i})%mu_max") is None, f"fluid_pp({i})%non_newtonian requires fluid_pp({i})%mu_max to be set")

            K = self.get(f"fluid_pp({i})%K")
            nn = self.get(f"fluid_pp({i})%nn")
            mu_min = self.get(f"fluid_pp({i})%mu_min")
            mu_max = self.get(f"fluid_pp({i})%mu_max")
            hb_m = self.get(f"fluid_pp({i})%hb_m")
            tau0 = self.get(f"fluid_pp({i})%tau0", 0.0)

            self.prohibit(K is not None and K <= 0, f"fluid_pp({i})%K must be positive")
            self.prohibit(nn is not None and nn <= 0, f"fluid_pp({i})%nn must be positive")
            self.prohibit(mu_max is not None and mu_max <= 0, f"fluid_pp({i})%mu_max must be positive")
            self.prohibit(mu_min is not None and mu_min <= 0, f"fluid_pp({i})%mu_min must be positive")
            self.prohibit(hb_m is not None and hb_m <= 0, f"fluid_pp({i})%hb_m must be positive")
            self.prohibit(tau0 is not None and tau0 < 0, f"fluid_pp({i})%tau0 must be non-negative")

            if tau0 is not None and tau0 > 0:
                self.prohibit(hb_m is None, f"fluid_pp({i})%non_newtonian: tau0 > 0 requires fluid_pp({i})%hb_m to be set")

            if mu_min is not None and mu_max is not None:
                self.prohibit(mu_max <= mu_min, f"fluid_pp({i})%non_newtonian: mu_max must exceed mu_min")

            self.prohibit(igr, f"fluid_pp({i})%non_newtonian is incompatible with igr")
            self.prohibit(model_eqns is not None and model_eqns not in (2, 3), f"fluid_pp({i})%non_newtonian requires model_eqns 2 or 3")
            self.prohibit(
                riemann_solver is not None and riemann_solver not in (1, 2),
                f"fluid_pp({i})%non_newtonian requires riemann_solver 1 (HLL) or 2 (HLLC)",
            )
            self.prohibit(
                self.get(f"fluid_pp({i})%mu_bulk") is not None,
                f"fluid_pp({i})%mu_bulk (non-Newtonian bulk viscosity) is not yet supported",
            )
            self.prohibit(
                self.get(f"fluid_pp({i})%Re(2)") is not None,
                f"fluid_pp({i})%Re(2) (bulk viscosity) is not supported for non-Newtonian fluids",
            )

    def check_mhd_simulation(self):
        """Checks MHD constraints specific to simulation"""
        mhd = self.get("mhd", "F") == "T"
        riemann_solver = self.get("riemann_solver")
        relativity = self.get("relativity", "F") == "T"
        hyper_cleaning = self.get("hyper_cleaning", "F") == "T"
        wave_speeds = self.get("wave_speeds")
        n = self.get("n", 0)

        self.prohibit(mhd and riemann_solver is not None and riemann_solver not in [1, 4], "MHD simulations require riemann_solver = 1 (HLL) or riemann_solver = 4 (HLLD)")
        self.prohibit(mhd and wave_speeds is not None and wave_speeds == 2, "MHD requires wave_speeds = 1")
        hypoelasticity = self.get("hypoelasticity", "F") == "T"
        self.prohibit(riemann_solver == 4 and not mhd and not hypoelasticity, "HLLD (riemann_solver = 4) requires MHD or hypoelasticity")
        self.prohibit(riemann_solver == 4 and relativity, "HLLD is not available for RMHD (relativity)")
        self.prohibit(hyper_cleaning and not mhd, "Hyperbolic cleaning requires mhd to be enabled")
        self.prohibit(hyper_cleaning and n is not None and n == 0, "Hyperbolic cleaning is not supported for 1D simulations")

    def check_projection_simulation(self):
        """Checks all-Mach pressure projection constraints"""
        if self.get("proj_method", "F") != "T":
            self.prohibit(self.get("proj_woods_modulus", "F") == "T", "proj_woods_modulus requires proj_method")
            return

        omega = self.get("proj_mg_omega")
        self.prohibit(omega is not None and not 0 < omega < 2, "proj_mg_omega must be in (0, 2) for the preconditioner to stay SPD")
        tol = self.get("proj_tol")
        self.prohibit(tol is not None and tol <= 0, "proj_tol must be positive")
        model_eqns = self.get("model_eqns")
        self.prohibit(model_eqns not in (2, 3), "proj_method requires model_eqns = 2 or 3")
        self.prohibit(self.get("proj_woods_modulus", "F") == "T" and model_eqns != 3, "proj_woods_modulus requires model_eqns = 3")
        max_acfl = self.get("proj_max_acfl") or 0
        cfl_dt = self.get("cfl_adap_dt", "F") == "T" or self.get("cfl_const_dt", "F") == "T"
        forced = any(self.get(f"bf_{d}", "F") == "T" for d in "xyz")
        self.prohibit(
            cfl_dt and max_acfl == 0 and not forced,
            "proj_method with cfl_adap_dt/cfl_const_dt needs proj_max_acfl > 0 or a body force to bound dt for fluid at rest",
        )
        self.prohibit(self.get("cyl_coord", "F") == "T", "proj_method does not support cylindrical coordinates")
        self.prohibit((self.get("low_Mach") or 0) != 0, "low_Mach corrects the HLLC Riemann solver, which proj_method does not use")
        for flag in [
            "igr",
            "chemistry",
            "weno_Re_flux",
            "bubbles_euler",
            "bubbles_lagrange",
            "hypoelasticity",
            "hyperelasticity",
            "mhd",
            "relax",
            "alt_soundspeed",
            "acoustic_source",
            "reactive_burn",
            "cont_damage",
            "bf_spatial_support",
            "synthetic_turbulence",
        ]:
            self.prohibit(self.get(flag, "F") == "T", f"proj_method does not support {flag} = T")
        for i in range(1, (self.get("num_fluids") or 1) + 1):
            eos = self.get(f"fluid_pp({i})%eos")
            self.prohibit(eos not in (None, 1, 2, "stiffened_gas", "ideal_gas"), f"proj_method supports only stiffened- and ideal-gas fluids (fluid_pp({i})%eos)")
        for d in ["x", "y", "z"]:
            for e in ["beg", "end"]:
                bc = self.get(f"bc_{d}%{e}")
                self.prohibit(bc is not None and bc not in [-1, -2, -3, -15, -16, -17], f"proj_method does not support bc_{d}%{e} = {bc}")
        # The solve reads every face's code from bc_type, which boundary patches overwrite
        for i in range(1, (self.get("num_bc_patches", 0) or 0) + 1):
            bc = self.get(f"patch_bc({i})%type")
            self.prohibit(bc is not None and bc not in [-2, -3, -15, -16, -17], f"proj_method does not support patch_bc({i})%type = {bc}")
        if self.get("ib", "F") != "T":
            return
        # The solve closes the faces of the body cells once, and carries no wall mass, heat or species flux
        self.prohibit(self.get("amr", "F") == "T", "proj_method does not support ib with amr")
        self.prohibit(self.get("ib_flux_wall", "F") == "T", "proj_method does not support ib_flux_wall")
        self.prohibit((self.get("ib_mass_relax") or 0) > 0, "proj_method does not support ib_mass_relax")
        self.prohibit(self.get("ib_heat_wrt", "F") == "T", "proj_method does not support ib_heat_wrt")
        # Closed staircase faces stall slip flow along a wall that does not lie on cell faces
        self.prohibit(self.get("ib_slip_ccst", "F") == "T", "proj_method does not support ib_slip_ccst")
        for i in range(1, (self.get("num_ibs") or 0) + 1):
            for key in ["moving_ibm", "thermal_bc", "surface_reaction", "inj_species", "inj_fluid"]:
                self.prohibit((self.get(f"patch_ib({i})%{key}") or 0) != 0, f"proj_method does not support patch_ib({i})%{key}")
            for key in ["v_blow", "inj_tau"]:
                self.prohibit((self.get(f"patch_ib({i})%{key}") or 0) > 0, f"proj_method does not support patch_ib({i})%{key}")
            for key in ["wall_column", "slip"]:
                self.prohibit(self.get(f"patch_ib({i})%{key}", "F") == "T", f"proj_method does not support patch_ib({i})%{key}")
        self.prohibit((self.get("num_particle_clouds") or 0) > 0, "proj_method does not support particle clouds")

    def check_igr_simulation(self):
        """Checks IGR constraints specific to simulation"""
        igr = self.get("igr", "F") == "T"

        if not igr:
            return

        num_igr_iters = self.get("num_igr_iters")
        num_igr_warm_start_iters = self.get("num_igr_warm_start_iters")
        igr_iter_solver = self.get("igr_iter_solver")
        alf_factor = self.get("alf_factor")
        model_eqns = self.get("model_eqns")
        ib = self.get("ib", "F") == "T"
        bubbles_euler = self.get("bubbles_euler", "F") == "T"
        bubbles_lagrange = self.get("bubbles_lagrange", "F") == "T"
        alt_soundspeed = self.get("alt_soundspeed", "F") == "T"
        surface_tension = self.get("surface_tension", "F") == "T"
        hypoelasticity = self.get("hypoelasticity", "F") == "T"
        acoustic_source = self.get("acoustic_source", "F") == "T"
        relax = self.get("relax", "F") == "T"
        mhd = self.get("mhd", "F") == "T"
        cyl_coord = self.get("cyl_coord", "F") == "T"
        probe_wrt = self.get("probe_wrt", "F") == "T"
        int_comp = self.get("int_comp", 0)

        self.prohibit(num_igr_iters is not None and num_igr_iters < 0, "num_igr_iters must be greater than or equal to 0")
        self.prohibit(num_igr_warm_start_iters is not None and num_igr_warm_start_iters < 0, "num_igr_warm_start_iters must be greater than or equal to 0")
        self.prohibit(igr_iter_solver is not None and igr_iter_solver not in [1, 2], "igr_iter_solver must be 1 or 2")
        self.prohibit(alf_factor is not None and alf_factor < 0, "alf_factor must be non-negative")
        self.prohibit(model_eqns is not None and model_eqns != 2, "IGR only supports model_eqns = 2")
        self.prohibit(ib, "IGR does not support the immersed boundary method")
        self.prohibit(bubbles_euler, "IGR does not support Euler-Euler bubble models")
        self.prohibit(bubbles_lagrange, "IGR does not support Euler-Lagrange bubble models")
        self.prohibit(alt_soundspeed, "IGR does not support alt_soundspeed = T")
        self.prohibit(surface_tension, "IGR does not support surface tension")
        self.prohibit(hypoelasticity, "IGR does not support hypoelasticity")
        self.prohibit(acoustic_source, "IGR does not support acoustic sources")
        self.prohibit(relax, "IGR does not support phase change")
        self.prohibit(mhd, "IGR does not support magnetohydrodynamics")
        self.prohibit(cyl_coord, "IGR does not support cylindrical or axisymmetric coordinates")
        self.prohibit(probe_wrt, "IGR does not support probe writes")
        self.prohibit(int_comp > 0, "IGR does not support int_comp > 0")

        for name in self._characteristic_bcs():
            self.prohibit(True, f"Characteristic boundary condition {name} is not compatible with IGR")

    def check_acoustic_source(self):
        """Checks acoustic source parameters (simulation)"""
        acoustic_source = self.get("acoustic_source", "F") == "T"

        if not acoustic_source:
            return

        num_source = self.get("num_source")
        n = self.get("n", 0)
        p = self.get("p", 0)
        cyl_coord = self.get("cyl_coord", "F") == "T"

        # Determine dimensionality
        if n is not None and n == 0:
            dim = 1
        elif p is not None and p == 0:
            dim = 2
        else:
            dim = 3

        self.prohibit(num_source is None, "num_source must be specified for acoustic_source")
        self.prohibit(num_source is not None and num_source < 0, "num_source must be non-negative")

        if num_source is None or num_source <= 0:
            return

        # Check each acoustic source
        for j in range(1, num_source + 1):
            jstr = str(j)

            support = self.get(f"acoustic({j})%support")
            loc = [self.get(f"acoustic({j})%loc({i})") for i in range(1, 4)]
            mag = self.get(f"acoustic({j})%mag")
            pulse = self.get(f"acoustic({j})%pulse")
            frequency = self.get(f"acoustic({j})%frequency")
            wavelength = self.get(f"acoustic({j})%wavelength")
            gauss_sigma_time = self.get(f"acoustic({j})%gauss_sigma_time")
            gauss_sigma_dist = self.get(f"acoustic({j})%gauss_sigma_dist")
            bb_num_freq = self.get(f"acoustic({j})%bb_num_freq")
            bb_bandwidth = self.get(f"acoustic({j})%bb_bandwidth")
            bb_lowest_freq = self.get(f"acoustic({j})%bb_lowest_freq")
            support_width = self.get(f"acoustic({j})%support_width")
            self.prohibit(support_width is not None and support_width <= 0, f"acoustic({j})%support_width must be positive")
            npulse = self.get(f"acoustic({j})%npulse")
            dipole = self.get(f"acoustic({j})%dipole", "F") == "T"
            dir_val = self.get(f"acoustic({j})%dir")
            delay = self.get(f"acoustic({j})%delay")
            length = self.get(f"acoustic({j})%length")
            height = self.get(f"acoustic({j})%height")
            foc_length = self.get(f"acoustic({j})%foc_length")
            aperture = self.get(f"acoustic({j})%aperture")
            num_elements = self.get(f"acoustic({j})%num_elements")
            element_on = self.get(f"acoustic({j})%element_on")
            element_spacing_angle = self.get(f"acoustic({j})%element_spacing_angle")
            element_polygon_ratio = self.get(f"acoustic({j})%element_polygon_ratio")

            self.prohibit(support is None, f"acoustic({jstr})%support must be specified for acoustic_source")

            # Dimension-specific support checks (only if support was specified)
            if support is not None:
                if dim == 1:
                    self.prohibit(support != 1, f"Only acoustic({jstr})%support = 1 is allowed for 1D simulations")
                    self.prohibit(support == 1 and loc[0] is None, f"acoustic({jstr})%loc(1) must be specified for support = 1")

                elif dim == 2:
                    if cyl_coord:
                        self.prohibit(support not in [2, 6, 10], f"Only acoustic({jstr})%support = 2, 6, or 10 is allowed for 2D axisymmetric")
                    else:
                        self.prohibit(support not in [2, 5, 6, 9, 10], f"Only acoustic({jstr})%support = 2, 5, 6, 9, or 10 is allowed for 2D")

                    if support in [2, 5, 6, 9, 10]:
                        self.prohibit(loc[0] is None or loc[1] is None, f"acoustic({jstr})%loc(1:2) must be specified for support = {support}")

                elif dim == 3:
                    self.prohibit(support not in [3, 7, 11], f"Only acoustic({jstr})%support = 3, 7, or 11 is allowed for 3D")
                    self.prohibit(cyl_coord, "Acoustic source is not supported in 3D cylindrical simulations")

                    if support == 3:
                        self.prohibit(loc[0] is None or loc[1] is None, f"acoustic({jstr})%loc(1:2) must be specified for support = 3")
                    elif support in [7, 11]:
                        self.prohibit(loc[0] is None or loc[1] is None or loc[2] is None, f"acoustic({jstr})%loc(1:3) must be specified for support = {support}")

            # Pulse parameters
            self.prohibit(mag is None, f"acoustic({jstr})%mag must be specified")
            self.prohibit(pulse is None, f"acoustic({jstr})%pulse must be specified")
            self.prohibit(pulse is not None and pulse not in [1, 2, 3, 4], f"Only acoustic({jstr})%pulse = 1, 2, 3, or 4 is allowed")

            # Pulse-specific requirements
            if pulse in [1, 3]:
                freq_set = frequency is not None
                wave_set = wavelength is not None
                self.prohibit(freq_set == wave_set, f"One and only one of acoustic({jstr})%frequency or wavelength must be specified for pulse = {pulse}")
                # Physics: frequency and wavelength must be positive
                self.prohibit(frequency is not None and frequency <= 0, f"acoustic({jstr})%frequency must be positive")
                self.prohibit(wavelength is not None and wavelength <= 0, f"acoustic({jstr})%wavelength must be positive")

            if pulse == 2:
                time_set = gauss_sigma_time is not None
                dist_set = gauss_sigma_dist is not None
                self.prohibit(time_set == dist_set, f"One and only one of acoustic({jstr})%gauss_sigma_time or gauss_sigma_dist must be specified for pulse = 2")
                self.prohibit(delay is None, f"acoustic({jstr})%delay must be specified for pulse = 2 (Gaussian)")
                # Physics: gaussian parameters must be positive
                self.prohibit(gauss_sigma_time is not None and gauss_sigma_time <= 0, f"acoustic({jstr})%gauss_sigma_time must be positive")
                self.prohibit(gauss_sigma_dist is not None and gauss_sigma_dist <= 0, f"acoustic({jstr})%gauss_sigma_dist must be positive")

            if pulse == 4:
                self.prohibit(bb_num_freq is None, f"acoustic({jstr})%bb_num_freq must be specified for pulse = 4")
                self.prohibit(bb_bandwidth is None, f"acoustic({jstr})%bb_bandwidth must be specified for pulse = 4")
                self.prohibit(bb_lowest_freq is None, f"acoustic({jstr})%bb_lowest_freq must be specified for pulse = 4")

            # npulse checks
            self.prohibit(npulse is None, f"acoustic({jstr})%npulse must be specified")
            self.prohibit(support is not None and support >= 5 and npulse is not None and not isinstance(npulse, int), f"acoustic({jstr})%npulse must be an integer for support >= 5 (non-planar)")
            self.prohibit(npulse is not None and npulse >= 5 and dipole, f"acoustic({jstr})%dipole is not supported for npulse >= 5")
            self.prohibit(support is not None and support < 5 and dir_val is None, f"acoustic({jstr})%dir must be specified for support < 5 (planar)")
            self.prohibit(support == 1 and dir_val is not None and dir_val == 0, f"acoustic({jstr})%dir must be non-zero for support = 1")
            self.prohibit(pulse == 3 and support is not None and support >= 5, f"acoustic({jstr})%support >= 5 is not allowed for pulse = 3 (square wave)")

            # Geometry checks
            if support in [2, 3]:
                self.prohibit(length is None, f"acoustic({jstr})%length must be specified for support = {support}")
                self.prohibit(length is not None and length <= 0, f"acoustic({jstr})%length must be positive for support = {support}")

            if support == 3:
                self.prohibit(height is None, f"acoustic({jstr})%height must be specified for support = 3")
                self.prohibit(height is not None and height <= 0, f"acoustic({jstr})%height must be positive for support = 3")

            if support is not None and support >= 5:
                self.prohibit(foc_length is None, f"acoustic({jstr})%foc_length must be specified for support >= 5 (non-planar)")
                self.prohibit(foc_length is not None and foc_length <= 0, f"acoustic({jstr})%foc_length must be positive for support >= 5")
                self.prohibit(aperture is None, f"acoustic({jstr})%aperture must be specified for support >= 5 (non-planar)")
                self.prohibit(aperture is not None and aperture <= 0, f"acoustic({jstr})%aperture must be positive for support >= 5")

            # Transducer array checks
            if support in [9, 10, 11]:
                self.prohibit(num_elements is None, f"acoustic({jstr})%num_elements must be specified for support = {support} (transducer array)")
                self.prohibit(num_elements is not None and num_elements <= 0, f"acoustic({jstr})%num_elements must be positive for support = {support}")
                self.prohibit(element_on is not None and element_on < 0, f"acoustic({jstr})%element_on must be non-negative for support = {support}")
                self.prohibit(element_on is not None and num_elements is not None and element_on > num_elements, f"acoustic({jstr})%element_on must be <= num_elements for support = {support}")

            if support in [9, 10]:
                self.prohibit(element_spacing_angle is None, f"acoustic({jstr})%element_spacing_angle must be specified for support = {support} (2D transducer)")
                self.prohibit(element_spacing_angle is not None and element_spacing_angle < 0, f"acoustic({jstr})%element_spacing_angle must be non-negative for support = {support}")

            if support == 11:
                self.prohibit(element_polygon_ratio is None, f"acoustic({jstr})%element_polygon_ratio must be specified for support = 11 (3D transducer)")
                self.prohibit(element_polygon_ratio is not None and element_polygon_ratio <= 0, f"acoustic({jstr})%element_polygon_ratio must be positive for support = 11")

    def check_amr_axisymmetric(self):
        """AMR in cylindrical coordinates: 2D axisymmetric only, on the verified subset (docs/documentation/amr.md)"""
        if self.get("cyl_coord", "F") != "T":
            return
        self.prohibit(self.get("model_eqns") != 2, "amr with cyl_coord requires model_eqns = 2")
        for flag in ("alt_soundspeed", "chemistry", "ib", "bubbles_lagrange", "hypoelasticity", "acoustic_source"):
            self.prohibit(self.get(flag, "F") == "T", f"amr with cyl_coord does not support {flag} (not verified)")
        # a fine frame recomputes its radial WENO weights, which would reapply the null_weights edit at a bc = -4 y face
        bc_m4 = any(self.get(f"bc_{d}%{e}") == -4 for d in "xyz" for e in ("beg", "end"))
        self.prohibit(self.get("null_weights", "F") == "T" and bc_m4, "amr with cyl_coord does not support null_weights with bc = -4 (not verified)")
        p = self.get("p", 0) or 0
        if p == 0:
            return
        # 3D cylindrical: every block spans the whole periodic azimuth, so the theta seam and the theta+pi axis partner lie
        # inside it; one refined level, inviscid, verified so far
        self.prohibit(self.get("amr_max_level", 1) != 1, "amr with 3D cylindrical coordinates requires amr_max_level = 1")
        self.prohibit(
            self.get("bc_z%beg") != -1 or self.get("bc_z%end") != -1,
            "amr with 3D cylindrical coordinates requires a periodic azimuth (bc_z%beg = bc_z%end = -1)",
        )
        self.prohibit(
            self.get("amr_block_beg(3)") != 0 or self.get("amr_block_end(3)") != p,
            "amr with 3D cylindrical coordinates: the block spans the whole azimuth (amr_block_beg(3) = 0, amr_block_end(3) = p)",
        )
        for flag in ("surface_tension", "viscous"):
            self.prohibit(self.get(flag, "F") == "T", f"amr with 3D cylindrical coordinates does not support {flag} (not verified)")
        # heat conduction is derived (any fluid_pp(i)%k_therm > 0), not a case-file parameter
        k_therm = [self.get(f"fluid_pp({i})%k_therm") for i in range(1, (self.get("num_fluids") or 1) + 1)]
        self.prohibit(any(k is not None and k > 0 for k in k_therm), "amr with 3D cylindrical coordinates does not support heat conduction (not verified)")

    def check_amr(self):
        """Checks AMR parameter constraints (simulation)"""
        amr = self.get("amr", "F") == "T"
        amr_regrid_int = self.get("amr_regrid_int")

        # Standalone checks that apply regardless of amr=T
        # PHYSICS_DOCS: amr_device_pack requires amr = T.
        amr_device_pack = self.get("amr_device_pack", "F") == "T"
        self.prohibit(amr_device_pack and not amr, "amr_device_pack requires amr = T")
        self.prohibit(not amr and amr_regrid_int is not None and amr_regrid_int > 0, "amr_regrid_int requires amr = T")

        if not amr:
            return

        # PHYSICS_DOCS: the fine advance is batched (one solver call over a stacked slab of equal-shape blocks), which needs
        # a Cartesian uniform grid and excludes every per-block hook a single call cannot dispatch per member:
        # force-driven particle clouds under amr_subcycle. MHD, relativity, hypoelasticity, continuum damage, Lagrangian and
        # single-fluid Euler bubbles (QBMM included; non-polytropic QBMM's pb/mv ride in the block store), chemistry, IGR, the
        # 6-equation model, surface tension and prescribed-motion immersed bodies are supported.
        self.check_amr_axisymmetric()
        self.prohibit(
            any(self.get(k, "F") == "T" for k in ("stretch_x", "stretch_y", "stretch_z")),
            "amr requires a uniform grid (no stretching)",
        )
        # adap_dt integrates the bubble ODE on level 0 only; the other combinations are not checked on blocks
        if self.get("bubbles_euler", "F") == "T":
            self.prohibit(self.get("adap_dt", "F") == "T", "amr with bubbles_euler does not support adap_dt (it advances the bubbles on level 0 only)")
            self.prohibit((self.get("num_fluids") or 1) > 1, "amr with bubbles_euler requires num_fluids = 1 (not yet validated)")
            self.prohibit(self.get("amr_prolong", 1) == 2, "amr with bubbles_euler requires amr_prolong = 1 (not yet validated)")
            self.prohibit(self.get("ib", "F") == "T", "amr with bubbles_euler does not support ib (not yet validated)")

        unvetted = amr_unvetted_flags(self.params, _logical_switch_names())
        self.prohibit(bool(unvetted), f"amr has not been validated with {', '.join(unvetted)} = T (see the grid-swap contract in amr_implementation.md)")

        recon_type = self.get("recon_type")
        time_stepper = self.get("time_stepper")
        model_eqns = self.get("model_eqns")
        num_fluids = self.get("num_fluids")
        bubbles_lagrange = self.get("bubbles_lagrange", "F") == "T"
        mhd = self.get("mhd", "F") == "T"
        ib = self.get("ib", "F") == "T"
        igr = self.get("igr", "F") == "T"
        amr_tag_eps = self.get("amr_tag_eps")
        amr_buf = self.get("amr_buf")
        amr_max_blocks = self.get("amr_max_blocks")
        amr_max_grid_size = self.get("amr_max_grid_size")
        amr_cluster_eff = self.get("amr_cluster_eff")
        amr_max_level = self.get("amr_max_level")
        amr_ref_ratio = self.get("amr_ref_ratio")

        self.prohibit(amr_max_blocks is not None and amr_max_blocks < 1, "amr_max_blocks must be >= 1")
        self.prohibit(
            amr_max_grid_size is not None and amr_max_grid_size < 0,
            "amr_max_grid_size must be >= 0 (0 derives the block size cap from the decomposition)",
        )
        self.prohibit(
            amr_max_grid_size is not None and 0 < amr_max_grid_size < 2,
            "amr_max_grid_size must be >= 2 coarse cells when set (a block must admit a refinement stencil)",
        )
        self.prohibit(amr_max_level is not None and amr_max_level < 1, "amr_max_level must be >= 1")
        self.prohibit(
            amr_max_level is not None and amr_max_level > 1 and amr_max_blocks is not None and amr_max_blocks < amr_max_level,
            "multi-level AMR (amr_max_level > 1) needs amr_max_blocks >= amr_max_level (the run aborts unless amr_max_blocks >= "
            "the level-1 block count + amr_max_level - 1: one nested block per deeper level)",
        )
        self.prohibit(amr_ref_ratio is not None and amr_ref_ratio not in (2, 4), "amr_ref_ratio must be 2 or 4")
        self.prohibit(self.get("amr_prolong", 1) not in (1, 2), "amr_prolong must be 1 (minmod-limited linear) or 2 (quartic)")
        if self.get("amr_subcycle", "F") == "T":
            self.prohibit(time_stepper == 1, "amr_subcycle requires time_stepper = 2 or 3 (RK1 keeps no step-start state)")
            clouds = [v for k, v in self.params.items() if re.fullmatch(r"particle_cloud\(\d+\)%moving_ibm", k)]
            self.prohibit(any(m not in (0, 1, None) for m in clouds), "amr_subcycle does not support force-driven particle clouds (moving_ibm >= 2): their collisions run on the coarse stages only")
        self.prohibit(
            amr_cluster_eff is not None and (amr_cluster_eff <= 0 or amr_cluster_eff > 1),
            "amr_cluster_eff must satisfy 0 < amr_cluster_eff <= 1",
        )
        amr_blocking_factor = self.get("amr_blocking_factor")
        self.prohibit(
            amr_blocking_factor is not None and amr_blocking_factor < 1,
            "amr_blocking_factor must be >= 1 (1 = no minimum box size; the default is 4)",
        )
        self.prohibit(recon_type is not None and recon_type not in (1, 2) and not igr, "amr requires WENO or MUSCL reconstruction (recon_type = 1 or 2) or the IGR solver")
        # unset is a failure too: the Fortran default is the dflt_int sentinel
        self.prohibit(time_stepper not in (1, 2, 3), "amr requires time_stepper = 1, 2 or 3 (SSP-RK)")
        self.prohibit(model_eqns not in (2, 3), "amr requires model_eqns = 2 (5-equation) or 3 (6-equation)")
        mpp_lim = self.get("mpp_lim", "F") == "T"
        self.prohibit(
            num_fluids is not None and num_fluids > 1 and not mpp_lim and not bubbles_lagrange,
            "amr with num_fluids > 1 requires mpp_lim "
            "(its volume-fraction clamp+renormalize maintains coarse/fine alpha consistency); "
            "Lagrangian bubbles are exempt (their alphas sum to the local liquid fraction)",
        )
        self.prohibit(
            mhd and (self.get("n", 0) or 0) > 0,
            "amr with mhd is 1D-only " "(the coarse/fine seam is not divergence-preserving for B; in 1D div(B) = 0 by construction)",
        )
        num_dims = 1 + ((self.get("n", 0) or 0) > 0) + ((self.get("p", 0) or 0) > 0)
        # Block-geometry bounds (mirrors the Fortran checker; global cell maxima are m/n/p in the case dict)
        glb = {1: self.get("m"), 2: self.get("n"), 3: self.get("p")}
        rr = amr_ref_ratio if amr_ref_ratio is not None else 2
        for d in range(1, num_dims + 1):
            beg = self.get(f"amr_block_beg({d})")
            end = self.get(f"amr_block_end({d})")
            self.prohibit(beg is not None and beg < 0, "amr_block_beg must be >= 0")
            self.prohibit(
                end is not None and glb[d] is not None and end > glb[d],
                "amr_block_end must be <= global cell max per axis",
            )
            self.prohibit(
                (end or 0) <= (beg or 0),
                "amr_block_end must exceed amr_block_beg on each active axis (both default to 0, so an amr run must set " "the initial block)",
            )
            # 3D cylindrical: the block spans the whole azimuth, and the scratch is sized for it (m_global_parameters)
            cyl3_theta = d == 3 and self.get("cyl_coord", "F") == "T"
            self.prohibit(
                not cyl3_theta and beg is not None and end is not None and glb[d] is not None and rr * (end - beg + 1) - 1 > glb[d],
                "amr fine extent exceeds the base grid (module scratch is sized to the base)",
            )
        if ib:
            # static/prescribed-motion IB AMR: bodies resolved on a static fine block.
            num_ibs = self.get("num_ibs") or 0
            moving = any((self.get(f"patch_ib({i})%moving_ibm") or 0) != 0 for i in range(1, num_ibs + 1))
            # Moving bodies and regrid size blocks from s_amr_body_bbox, which bounds every geometry (STL 5, 12 by the model's box)
            bbox_geoms = (2, 3, 4, 5, 6, 8, 9, 10, 11, 12, 13)
            self.prohibit(
                any(((self.get(f"patch_ib({i})%moving_ibm") or 0) != 0 or (amr_regrid_int or 0) > 0) and self.get(f"patch_ib({i})%geometry") not in bbox_geoms for i in range(1, num_ibs + 1)),
                "amr with a moving immersed body or dynamic regrid needs a geometry with a block containment bounding box",
            )
            # the static level-2 block is a fixed inset of block 1, blind to the body; dynamic regrid nests every level over it
            self.prohibit(
                amr_max_level is not None and amr_max_level > 1 and moving and (amr_regrid_int or 0) == 0,
                "multi-level AMR (amr_max_level > 1) with a moving immersed body requires amr_regrid_int > 0",
            )
            # each static level is a fixed inset of its parent; past level 2 a body could straddle a level boundary unchecked
            self.prohibit(
                amr_max_level is not None and amr_max_level > 2 and (amr_regrid_int or 0) == 0,
                "static multi-level AMR (amr_regrid_int = 0) with ib supports up to amr_max_level = 2 (deeper blocks are fixed insets that do not track the bodies); use amr_regrid_int > 0",
            )
        self.prohibit(amr_regrid_int is not None and amr_regrid_int < 0, "amr_regrid_int must be >= 0")
        self.prohibit(
            (amr_regrid_int or 0) > 0 and amr_tag_eps is not None and amr_tag_eps <= 0,
            "amr_tag_eps must be > 0 when amr_regrid_int > 0",
        )
        amr_tag_var = self.get("amr_tag_var", 1)
        self.prohibit(
            amr_tag_var not in range(1, 8),
            "amr_tag_var must be 1 (density), 2 (volume fraction of fluid 1), 3 (velocity magnitude), 4 (pressure), 5 (vorticity), 6 (temperature) or 7 (species mass fraction)",
        )
        self.prohibit(amr_tag_var == 5 and (self.get("n") or 0) == 0, "amr_tag_var = 5 (vorticity) vanishes in 1D: it requires n > 0")
        self.prohibit(amr_tag_var in (6, 7) and self.get("chemistry", "F") != "T", "amr_tag_var = 6 (temperature) and 7 (species mass fraction) require chemistry = T")
        self.prohibit(amr_tag_var == 7 and self.get("amr_tag_species", 1) < 1, "amr_tag_species must be >= 1 (and <= the mechanism's species count, checked at run time)")
        self.prohibit(amr_tag_var == 4 and self.get("relativity", "F") == "T", "amr_tag_var = 4 (pressure) is not available with relativity")
        self.prohibit(
            amr_tag_var in (3, 7) and self.get("amr_tag_abs", "F") != "T",
            f"amr_tag_var = {amr_tag_var} (velocity magnitude, species mass fraction) requires amr_tag_abs = T: a relative jump is undefined where the variable vanishes",
        )
        self.prohibit(
            (amr_regrid_int or 0) > 0 and amr_buf is not None and amr_buf < 1,
            "amr_buf must be >= 1 when amr_regrid_int > 0",
        )
        amr_snap = self.get("amr_snap")
        self.prohibit(amr_snap is not None and amr_snap < 0, "amr_snap must be >= 0")
        self.prohibit(
            (amr_snap or 0) > 0 and amr_buf is not None and amr_snap > amr_buf - 2,
            "amr_snap must leave two cells of amr_buf (amr_snap <= amr_buf - 2): with one refined level a snapped box keeps at " "least that much tag padding on every face",
        )
        # a level >= 2 child is clamped into its parent's inset (amr_cpat_mar), so a snapped child can lag a front out of its block
        # (2-level Sod: a 1 % shock-speed error that does not converge; validation_amr.md)
        self.prohibit(
            (amr_regrid_int or 0) > 0 and (amr_snap or 0) > 0 and (amr_max_level or 1) > 1,
            "amr_snap > 0 needs amr_max_level = 1 under dynamic regrid: a snapped level-2 box can lag a front out of its block",
        )
        # advisory, not a prohibit: low-CFL cases are legitimately below this worst-case bound
        self.warn(
            amr_regrid_int is not None and amr_regrid_int > 0 and amr_buf is not None and amr_buf < amr_regrid_int,
            "amr_buf < amr_regrid_int: at CFL near 1 a feature can outrun the tag buffer between regrids",
        )

    def check_adaptive_time_stepping(self):
        """Checks adaptive time stepping parameters (simulation)"""
        adap_dt = self.get("adap_dt", "F") == "T"

        if not adap_dt:
            return

        time_stepper = self.get("time_stepper")
        model_eqns = self.get("model_eqns")
        polytropic = self.get("polytropic", "F") == "T"
        bubbles_lagrange = self.get("bubbles_lagrange", "F") == "T"
        qbmm = self.get("qbmm", "F") == "T"
        adv_n = self.get("adv_n", "F") == "T"

        self.prohibit(time_stepper is not None and time_stepper != 3, "adap_dt requires Runge-Kutta 3 (time_stepper = 3)")
        self.prohibit(model_eqns == 1, "adap_dt is not supported for model_eqns = 1")
        self.prohibit(qbmm, "adap_dt is not compatible with qbmm")
        self.prohibit(not polytropic and not bubbles_lagrange, "adap_dt requires polytropic = T or bubbles_lagrange = T")
        self.prohibit(not adv_n and not bubbles_lagrange, "adap_dt requires adv_n = T or bubbles_lagrange = T")

    def check_alt_soundspeed(self):
        """Checks alternative sound speed parameters (simulation)"""
        alt_soundspeed = self.get("alt_soundspeed", "F") == "T"

        if not alt_soundspeed:
            return

        model_eqns = self.get("model_eqns")
        bubbles_euler = self.get("bubbles_euler", "F") == "T"
        avg_state = self.get("avg_state")
        riemann_solver = self.get("riemann_solver")
        num_fluids = self.get("num_fluids")
        hll_u_interface = self.get("hll_u_interface", "F") == "T"
        hypoelasticity = self.get("hypoelasticity", "F") == "T"
        cyl_coord = self.get("cyl_coord", "F") == "T"
        p = self.get("p", 0)

        self.prohibit(model_eqns is not None and model_eqns != 2, "5-equation model (model_eqns = 2) is required for alt_soundspeed")
        self.prohibit(bubbles_euler, "alt_soundspeed is not compatible with bubbles_euler")
        self.prohibit(avg_state is not None and avg_state != 2, "alt_soundspeed requires avg_state = 2")
        self.prohibit(riemann_solver is not None and riemann_solver not in [1, 2, 4], "alt_soundspeed requires HLL (1), HLLC (2), or HLLD (4) Riemann solver")
        self.prohibit(num_fluids is not None and num_fluids != 2, "alt_soundspeed requires exactly 2 fluid components (the Kapila K coefficient is a two-fluid closure)")
        self.prohibit(riemann_solver == 1 and not hll_u_interface and cyl_coord and p == 0, "alt_soundspeed with HLL Method 1 is not supported for 2D axisymmetric geometry")
        self.prohibit(riemann_solver == 1 and cyl_coord and p > 0, "alt_soundspeed with HLL is not currently supported for 3D cylindrical geometry")
        self.prohibit(riemann_solver == 4 and not hypoelasticity, "alt_soundspeed with HLLD requires hypoelasticity = T")

    def check_bubbles_lagrange(self):
        """Checks Lagrangian bubble parameters (simulation)"""
        bubbles_lagrange = self.get("bubbles_lagrange", "F") == "T"

        if not bubbles_lagrange:
            return

        n = self.get("n", 0)
        p = self.get("p", 0)
        # Smearing, cell volumes and bubble motion treat (x, r, theta) as Cartesian (#2598)
        self.prohibit(self.get("cyl_coord", "F") == "T" and (p or 0) > 0, "bubbles_lagrange does not support 3D cylindrical coordinates")
        file_per_process = self.get("file_per_process", "F") == "T"
        model_eqns = self.get("model_eqns")
        cluster_type = self.get("lag_params%cluster_type")
        smooth_type = self.get("lag_params%smooth_type")
        polytropic = self.get("polytropic", "F") == "T"
        thermal = self.get("thermal")
        vel_model = self.get("lag_params%vel_model", 0)
        drag_model = self.get("lag_params%drag_model", 0)
        charNz = self.get("lag_params%charNz", 0)
        charWidth = self.get("lag_params%charwidth", 0)
        fd_order = self.get("fd_order", 0)
        kahan_summation = self.get("lag_params%kahan_summation", "T") == "T"

        self.prohibit(n is not None and n == 0, "bubbles_lagrange accepts 2D and 3D simulations only")
        self.prohibit(file_per_process, "file_per_process must be false for bubbles_lagrange")
        self.prohibit(model_eqns == 3, "The 6-equation flow model does not support bubbles_lagrange")
        self.prohibit(polytropic, "bubbles_lagrange requires polytropic = F")
        self.prohibit(thermal is not None and thermal != 3, "bubbles_lagrange requires thermal = 3")
        self.prohibit(cluster_type is not None and cluster_type >= 2 and smooth_type != 1, "cluster_type >= 2 requires smooth_type = 1")
        self.prohibit(cluster_type == 1 and fd_order not in (2, 4), "lag_params%cluster_type = 1 requires fd_order = 2 or 4 (the cell-pressure interpolation)")
        self.prohibit(
            self.get("lag_params%coupling") not in (CONSTRAINTS["lag_params%coupling"]["names"][k] for k in ("one_way", "two_way")),
            "lag_params%coupling must be one_way or two_way (bubbles have no collisions)",
        )
        self.prohibit(vel_model < 0 or vel_model > 2, "lag_params%vel_model must be 0, 1, or 2")
        self.prohibit(drag_model < 0 or drag_model > 3, "lag_params%drag_model must be 0, 1, 2, or 3")
        self.prohibit(charNz <= 0 and p == 0, "lag_params%charNz must be positive for 2D bubbles_lagrange")
        self.prohibit(charWidth <= 0 and p == 0, "lag_params%charwidth must be positive for 2D bubbles_lagrange")
        self.prohibit(fd_order == 0 and vel_model > 0, "Non-zero lag_params%vel_model requires fd_order to be set")
        self.prohibit(kahan_summation and CFG().mixed, "lag_params%kahan_summation = T is not compatible with --mixed precision")
        # The bubble restart file is only written with parallel I/O
        restarting = (self.get("t_step_start") or 0) > 0 or (self.get("n_start") or 0) > 0
        self.prohibit(restarting and self.get("parallel_io", "F") != "T", "bubbles_lagrange restarts require parallel_io = T")

    def check_particle_temperature_output(self):
        """Checks particle temperature output requirements"""
        self.prohibit(
            self.get("lag_temp_wrt", "F") == "T" and (self.get("particles_lagrange", "F") != "T" or self.get("particle_params%heat_transfer") not in range(1, 6)),
            "lag_temp_wrt requires particles_lagrange and particle heat transfer",
        )

    def check_particles_lagrange(self):
        """Checks Lagrangian particle parameters (simulation)"""
        # Checked before the early return: on a bubble run this column holds the bubble radial velocity
        self.prohibit(
            self.get("lag_voidfrac_wrt", "F") == "T" and self.get("particles_lagrange", "F") != "T",
            "lag_voidfrac_wrt requires particles_lagrange (it writes the particle volume fraction)",
        )
        self.check_particle_temperature_output()
        four_way_particles = self.get("particles_lagrange", "F") == "T" and self.get("particle_params%coupling") == CONSTRAINTS["particle_params%coupling"]["names"]["four_way"]
        self.prohibit(
            (self.get("collision_model") or 0) > 0 and self.get("ib", "F") != "T" and not four_way_particles,
            "collision_model requires ib = T or particle_params%coupling = four_way",
        )
        load_balance = self.get("particle_params%load_balance", "F") == "T"
        self.prohibit(load_balance and self.get("particles_lagrange", "F") != "T", "particle_params%load_balance requires particles_lagrange = T")
        if load_balance:
            self.prohibit(self.get("parallel_io", "F") != "T", "particle_params%load_balance requires parallel_io = T")
            for flag in ("amr", "proj_method", "file_per_process"):
                self.prohibit(self.get(flag, "F") == "T", f"particle_params%load_balance is not supported with {flag} = T")
            self.prohibit(
                (self.get("num_bc_patches", 0) or 0) > 0 or any(self.get(f"bc_{d}%{e}", 0) == -17 for d in "xyz" for e in ("beg", "end")),
                "particle_params%load_balance is not supported with boundary patches or Dirichlet (-17) boundaries: their boundary files assume the equal split",
            )
        if self.get("particles_lagrange", "F") != "T":
            return

        pp = "particle_params%"
        p = self.get("p", 0)
        n = self.get("n", 0)
        qs_force = self.get(f"{pp}qs_force", 0)
        added_mass = self.get(f"{pp}added_mass_force", 0)
        interp_order = self.get(f"{pp}interpolation_order")
        fd_order = self.get("fd_order")
        coupling = self.get(f"{pp}coupling")
        one_way, two_way, four_way = (CONSTRAINTS[f"{pp}coupling"]["names"][k] for k in ("one_way", "two_way", "four_way"))

        self.prohibit(self.get("bubbles_lagrange", "F") == "T", "particles_lagrange and bubbles_lagrange cannot both be enabled")
        self.prohibit(n is None or n == 0, "particles_lagrange requires at least 2D (n > 0)")
        self.prohibit(self.get("igr", "F") == "T", "particles_lagrange is not compatible with igr")
        self.prohibit(
            self.get("cyl_coord", "F") == "T",
            "particles_lagrange does not support cyl_coord yet: the axisymmetric projection and source terms are not implemented",
        )
        self.prohibit(
            coupling == one_way and added_mass > 0,
            f"{pp}added_mass_force requires coupling = two_way: the fluid acceleration it uses is only computed with two-way coupling",
        )
        self.prohibit(
            self.get(f"{pp}qs_fluct_force", "F") == "T" and qs_force == 0,
            f"{pp}qs_fluct_force requires qs_force > 0: the fluctuations are built on the quasi-steady drag",
        )
        self.prohibit(
            coupling != one_way and self.get(f"{pp}pressure_gradient_force", "F") != "T",
            f"{pp}coupling = two_way or four_way requires {pp}pressure_gradient_force = T: the gas momentum source carries the full -grad p, "
            "so without the force on the particles the gas also takes the particles' share",
        )
        for flag in ("bubbles_euler", "ib"):
            self.prohibit(self.get(flag, "F") == "T", f"particles_lagrange is not supported with {flag} = T")
        self.prohibit(
            any(self.get(f"bf_{d}", "F") == "T" for d in "xyz"),
            "particles_lagrange does not support body forces (bf_x/y/z): the particles get no gravity, and the added-mass force would read g as a fluid acceleration",
        )
        for flag in ("rvel", "r0", "rmax", "rmin", "dphidt", "pres", "mv", "mg", "betaT", "betaC"):
            self.prohibit(self.get(f"lag_{flag}_wrt", "F") == "T", f"lag_{flag}_wrt is a bubble output and is not supported with particles_lagrange")
        rho0ref = self.get("particle_pp%rho0ref_particle")
        self.prohibit(rho0ref is None or rho0ref <= 0, "particle_pp%rho0ref_particle must be positive")
        self.prohibit(self.get("model_eqns") != 2, "particles_lagrange requires model_eqns = 2 (5-equation model)")
        self.prohibit(self.get("parallel_io", "F") != "T" and self.get("lag_db_wrt", "F") == "T", "particles_lagrange with lag_db_wrt requires parallel_io = T")
        self.prohibit(coupling not in (one_way, two_way, four_way), f"{pp}coupling must be one_way ({one_way}), two_way ({two_way}), or four_way ({four_way})")
        self.prohibit(qs_force not in (0, 1, 2, 3), f"{pp}qs_force must be 0 (off), 1 (Gidaspow), 2 (Parmar), or 3 (Osnes)")
        vel_model = self.get(f"{pp}vel_model", 0)
        self.prohibit(vel_model not in (0, 1, 2), f"{pp}vel_model must be 0 (fixed), 1 (tracer), or 2 (Newton's second law)")
        self.prohibit(
            vel_model == 1 and (coupling != one_way or qs_force > 0 or added_mass > 0 or self.get(f"{pp}pressure_gradient_force", "F") == "T"),
            f"{pp}vel_model = 1 (tracer) follows the fluid velocity: it requires coupling = one_way and no particle forces",
        )
        self.prohibit(
            coupling == four_way and (vel_model != 2 or (self.get("collision_model") or 0) == 0),
            f"{pp}coupling = four_way adds particle collisions: it requires {pp}vel_model = 2 and collision_model > 0",
        )
        self.prohibit(added_mass not in (0, 1), f"{pp}added_mass_force must be 0 (off) or 1")
        self.prohibit((self.get(f"{pp}nparticles_glb") or 0) <= 0, f"{pp}nparticles_glb must be positive")
        self.prohibit(interp_order is None or interp_order <= 0 or interp_order % 2 != 0, f"{pp}interpolation_order must be a positive even integer")
        self.prohibit(
            fd_order not in (2, 4),
            "particles_lagrange requires fd_order = 2 or 4: the particle gradients use a centered stencil of fd_order + 1 points, and fd_order sets the particle halo width",
        )
        # The interpolation stencil must stay in ghost layers holding valid data: the projected particle fields reach
        # mapCells + 1 = 4 layers past a rank edge, and the reconstruction-based pressure/velocity gradients (used by the
        # pressure-gradient and added-mass forces) reach 2 + fd_order/2
        if interp_order and interp_order > 0 and fd_order in (2, 4):
            gradient_forces = self.get(f"{pp}pressure_gradient_force", "F") == "T" or added_mass > 0
            max_half = min(4, 2 + fd_order // 2) if gradient_forces else 4
            reason = "4 for the projected particle fields" + (f", {2 + fd_order // 2} for the pressure/velocity gradients with fd_order = {fd_order}" if gradient_forces else "")
            self.prohibit(
                interp_order // 2 > max_half,
                f"{pp}interpolation_order = {interp_order} reaches {interp_order // 2} cells past a rank edge, but only {max_half} ghost layers "
                f"hold valid data ({reason}); use interpolation_order <= {2 * max_half}",
            )
        self.prohibit(p == 0 and (self.get(f"{pp}charwidth") or 0) <= 0, f"{pp}charwidth must be positive for 2D particles_lagrange")
        valmaxvoid = self.get(f"{pp}valmaxvoid")
        self.prohibit(valmaxvoid is None or not 0 < valmaxvoid < 1, f"{pp}valmaxvoid must be in (0, 1)")

        heat = self.get(f"{pp}heat_transfer", 0)
        self.prohibit(heat not in range(6), f"{pp}heat_transfer must be in 0..5")
        if heat:
            ideal = CONSTRAINTS["fluid_pp(1)%eos"]["names"]["ideal_gas"]
            self.prohibit(
                self.get("num_fluids") != 1 or self.get("fluid_pp(1)%eos") != ideal or self.get("chemistry", "F") == "T",
                "Particle heat transfer requires one nonreacting ideal gas",
            )
            for key in ("particle_pp%cp_particle", "particle_pp%T0_particle", "fluid_pp(1)%cv", "fluid_pp(1)%gamma", "particle_params%Pr"):
                value = self.get(key, 0.7 if key == "particle_params%Pr" else None)
                self.prohibit(value is None or not math.isfinite(value) or value <= 0, f"{key} must be positive for particle heat transfer")

        # Heat transfer also uses the drag viscosity when the drag force is disabled.
        if (qs_force > 0 or heat) and self.get("viscous", "F") != "T" and self.get("chemistry", "F") != "T":
            for fluid in range(1, self.get("num_fluids", 1) + 1):
                mu_ref = self.get(f"{pp}mu_ref({fluid})")
                suth = self.get(f"{pp}suth({fluid})")
                self.prohibit(mu_ref is None or mu_ref <= 0, f"{pp}mu_ref({fluid}) must be positive for QS drag in an inviscid case or for particle heat transfer")
                self.prohibit(suth is not None and suth <= 0, f"{pp}suth({fluid}) must be positive if given")
                cv = self.get(f"fluid_pp({fluid})%cv")
                self.prohibit(
                    suth is not None and suth > 0 and (cv is None or cv <= 0),
                    f"{pp}suth({fluid}) needs fluid_pp({fluid})%cv > 0: Sutherland's law uses the temperature p/(rho cv (gamma - 1)) in K",
                )

    def check_continuum_damage(self):
        """Checks continuum damage model parameters (simulation)"""
        cont_damage = self.get("cont_damage", "F") == "T"

        if not cont_damage:
            return

        tau_star = self.get("tau_star")
        cont_damage_s = self.get("cont_damage_s")
        alpha_bar = self.get("alpha_bar")
        model_eqns = self.get("model_eqns")
        alt_soundspeed = self.get("alt_soundspeed", "F") == "T"
        hypoelasticity = self.get("hypoelasticity", "F") == "T"

        self.prohibit(not hypoelasticity, "cont_damage requires hypoelasticity = T")
        self.prohibit(tau_star is None, "tau_star must be specified for cont_damage")
        self.prohibit(cont_damage_s is None, "cont_damage_s must be specified for cont_damage")
        self.prohibit(alpha_bar is None, "alpha_bar must be specified for cont_damage")
        self.prohibit(tau_star is not None and tau_star < 0, "tau_star must be nonnegative (tensile damage threshold)")
        self.prohibit(cont_damage_s is not None and cont_damage_s <= 0, "cont_damage_s must be positive")
        self.prohibit(alpha_bar is not None and alpha_bar < 0, "alpha_bar must be nonnegative")
        self.prohibit(model_eqns is not None and model_eqns != 2, "cont_damage requires model_eqns = 2")
        self.prohibit(alt_soundspeed, "Continuum damage does not support alt_soundspeed")

    def check_grcbc(self):
        """Checks Generalized Relaxation Characteristics BC (simulation)"""
        for dir in ["x", "y", "z"]:
            grcbc_in = self.get(f"bc_{dir}%grcbc_in", "F") == "T"
            grcbc_out = self.get(f"bc_{dir}%grcbc_out", "F") == "T"
            grcbc_vel_out = self.get(f"bc_{dir}%grcbc_vel_out", "F") == "T"
            bc_beg = self.get(f"bc_{dir}%beg")
            bc_end = self.get(f"bc_{dir}%end")

            if grcbc_in:
                # Check if EITHER beg OR end is set to -7
                self.prohibit(bc_beg != -7 and bc_end != -7, f"Subsonic Inflow (grcbc_in) requires bc_{dir}%beg = -7 or bc_{dir}%end = -7")
                # The relaxation drives the boundary towards a prescribed state, so that state has to be given in
                # full. An unset component keeps its default sentinel and the boundary diverges over a few hundred
                # steps rather than failing outright, which is a hard failure to read backwards from an ICFL abort.
                num_fluids = self.get("num_fluids", 1)
                # s_initialize_cbc_module copies vel_in(1..num_dims) and the kernel reads them through
                # dir_idx, which is (2,1,3) for a y inflow and (3,1,2) for z -- so requiring only
                # component 1 would leave the normal velocity of a y or z inflow unchecked.
                num_dims = 3 if (self.get("p", 0) or 0) > 0 else (2 if (self.get("n", 0) or 0) > 0 else 1)
                required = [f"bc_{dir}%pres_in"]
                required += [f"bc_{dir}%vel_in({d})" for d in range(1, num_dims + 1)]
                required += [f"bc_{dir}%{name}({i})" for name in ("alpha_rho_in", "alpha_in") for i in range(1, num_fluids + 1)]
                missing = [name for name in required if self.get(name) is None]
                self.prohibit(len(missing) > 0, f"Subsonic Inflow (grcbc_in) needs the full inflow state; missing {', '.join(missing)}")
            if grcbc_out:
                # Check if EITHER beg OR end is set to -8
                self.prohibit(bc_beg != -8 and bc_end != -8, f"Subsonic Outflow (grcbc_out) requires bc_{dir}%beg = -8 or bc_{dir}%end = -8")
                # m_cbc.fpp relaxes the outflow toward this pressure. One branch serves the beg and end
                # sides alike -- both write L(adv%end), and sign(1, cbc_loc) picks the side -- so this is
                # required whichever side carries the -8:
                #   L(adv%end) = c*(1 - Ma)*(pres - pres_out(dir))/Del_out(dir)
                # Left unset it relaxes toward an undefined target, which is silent: the boundary cell simply
                # walks away, and the run aborts on ICFL tens of steps later with nothing pointing at the BC.
                self.prohibit(
                    not self.is_set(f"bc_{dir}%pres_out"),
                    f"bc_{dir}%pres_out must be specified when bc_{dir}%grcbc_out is enabled",
                )
            if grcbc_vel_out:
                self.prohibit(bc_beg != -8 and bc_end != -8, f"Subsonic Outflow Velocity (grcbc_vel_out) requires bc_{dir}%beg = -8 or bc_{dir}%end = -8")
                # Only the NORMAL component is read here:
                #   L(adv%end) += rho*c^2*(1 - Ma)*(vel(dir_idx(1)) + vel_out(dir, dir_idx(1))*sign(1, cbc_loc))/Del_out(dir)
                # and dir_idx(1) is 1 for x, 2 for y, 3 for z (m_cbc.fpp:942-948). The transverse components
                # are read by grcbc_in's inflow branch, not by this one, so requiring them here would reject
                # configurations that run correctly.
                normal = {"x": 1, "y": 2, "z": 3}[dir]
                self.prohibit(
                    not self.is_set(f"bc_{dir}%vel_out({normal})"),
                    f"bc_{dir}%vel_out({normal}) must be specified when bc_{dir}%grcbc_vel_out is enabled",
                )

    def check_probe_output(self):
        """Checks probe output requirements (simulation)"""
        probe_wrt = self.get("probe_wrt", "F") == "T"
        fd_order = self.get("fd_order")

        self.prohibit(probe_wrt and fd_order is None, "fd_order must be specified for probe_wrt")

    # Pre-Process Specific Checks

    def check_restart(self):
        """Checks constraints on restart parameters (pre-process)"""
        old_grid = self.get("old_grid", "F") == "T"
        old_ic = self.get("old_ic", "F") == "T"
        t_step_old = self.get("t_step_old")
        num_patches = self.get("num_patches", 0)

        self.prohibit(not old_grid and old_ic, "old_ic can only be enabled with old_grid enabled")
        self.prohibit(old_grid and t_step_old is None, "old_grid requires t_step_old to be set")
        self.prohibit(num_patches < 0, "num_patches must be non-negative")
        self.prohibit(num_patches == 0 and t_step_old is None, "num_patches must be positive for the non-restart case")
        num_patches_max = NUM_PATCHES_MAX
        self.prohibit(
            num_patches > num_patches_max,
            f"num_patches must be <= {num_patches_max} (num_patches_max in m_constants.fpp)",
        )

    def check_domain_extents(self):
        """Checks that the physical extents of every active dimension are set (pre-process)

        The grid generator needs (xyz)_domain%beg and (xyz)_domain%end for each
        dimension that has cells. On a restart (old_grid = T) the mesh is read
        from the existing grid files, so the extents are neither needed nor read.
        """
        if self.get("old_grid", "F") == "T":
            return

        m = self.get("m", 0)
        if self._is_numeric(m) and m > 0:
            self.prohibit(not self.is_set("x_domain%beg"), "x_domain%beg must be set when m > 0")
            self.prohibit(not self.is_set("x_domain%end"), "x_domain%end must be set when m > 0")

        n = self.get("n", 0)
        if self._is_numeric(n) and n > 0:
            self.prohibit(not self.is_set("y_domain%beg"), "y_domain%beg must be set when n > 0")
            self.prohibit(not self.is_set("y_domain%end"), "y_domain%end must be set when n > 0")

        p = self.get("p", 0)
        if self._is_numeric(p) and p > 0:
            self.prohibit(not self.is_set("z_domain%beg"), "z_domain%beg must be set when p > 0")
            self.prohibit(not self.is_set("z_domain%end"), "z_domain%end must be set when p > 0")

    def check_qbmm_pre_process(self):
        """Checks QBMM constraints for pre-process"""
        qbmm = self.get("qbmm", "F") == "T"
        dist_type = self.get("dist_type")
        rhoRV = self.get("rhoRV")

        if not qbmm:
            return

        self.prohibit(dist_type is None, "dist_type must be set if using QBMM")
        self.prohibit(dist_type is not None and dist_type != 1 and rhoRV is not None and rhoRV > 0, "rhoRV cannot be used with dist_type != 1")

    def check_parallel_io_pre_process(self):
        """Checks parallel I/O constraints (pre-process)"""
        parallel_io = self.get("parallel_io", "F") == "T"
        down_sample = self.get("down_sample", "F") == "T"
        igr = self.get("igr", "F") == "T"
        bubbles_euler = self.get("bubbles_euler", "F") == "T"
        p = self.get("p", 0)
        file_per_process = self.get("file_per_process", "F") == "T"
        m = self.get("m", 0)
        n = self.get("n", 0)

        self.prohibit(file_per_process and not parallel_io, "file_per_process requires parallel_io = T")

        if down_sample:
            self.prohibit(not parallel_io, "down sample requires parallel_io = T")
            self.prohibit(not igr, "down sample requires igr = T")
            # The bubbles_euler (and qbmm) output branch writes the full-resolution fields (#1680)
            self.prohibit(bubbles_euler, "down sample is not supported with bubbles_euler (or qbmm)")
            self.prohibit(p == 0, "down sample requires 3D (p > 0)")
            self.prohibit(not file_per_process, "down sample requires file_per_process = T")
            if m is not None and m >= 0:
                self.prohibit((m + 1) % 3 != 0, "down sample requires m divisible by 3")
            if n is not None and n >= 0:
                self.prohibit((n + 1) % 3 != 0, "down sample requires n divisible by 3")
            if p is not None and p >= 0:
                self.prohibit((p + 1) % 3 != 0, "down sample requires p divisible by 3")

    def check_grid_stretching(self):
        """Checks grid stretching constraints (pre-process)"""
        loops_x = self.get("loops_x", 1)
        loops_y = self.get("loops_y", 1)
        stretch_y = self.get("stretch_y", "F") == "T"
        stretch_z = self.get("stretch_z", "F") == "T"
        old_grid = self.get("old_grid", "F") == "T"
        n = self.get("n", 0)
        p = self.get("p", 0)
        cyl_coord = self.get("cyl_coord", "F") == "T"

        self.prohibit(loops_x < 1, "loops_x must be at least 1")
        self.prohibit(loops_y < 1, "loops_y must be at least 1")
        self.prohibit(stretch_y and n == 0, "stretch_y requires n > 0")
        self.prohibit(stretch_z and p == 0, "stretch_z requires p > 0")
        self.prohibit(stretch_z and cyl_coord, "stretch_z is not compatible with cylindrical coordinates")

        for direction in ["x", "y", "z"]:
            stretch = self.get(f"stretch_{direction}", "F") == "T"
            if not stretch:
                continue

            a = self.get(f"a_{direction}")
            coord_a = self.get(f"{direction}_a")
            coord_b = self.get(f"{direction}_b")

            self.prohibit(old_grid, f"old_grid and stretch_{direction} are incompatible")
            self.prohibit(a is None, f"a_{direction} must be set with stretch_{direction} enabled")
            self.prohibit(coord_a is None, f"{direction}_a must be set with stretch_{direction} enabled")
            self.prohibit(coord_b is None, f"{direction}_b must be set with stretch_{direction} enabled")
            if coord_a is not None and coord_b is not None:
                self.prohibit(coord_a >= coord_b, f"{direction}_a must be less than {direction}_b with stretch_{direction} enabled")

    def check_perturb_density(self):
        """Checks initial partial density perturbation constraints (pre-process)"""
        perturb_flow = self.get("perturb_flow", "F") == "T"
        perturb_flow_fluid = self.get("perturb_flow_fluid")
        perturb_flow_mag = self.get("perturb_flow_mag")
        perturb_sph = self.get("perturb_sph", "F") == "T"
        perturb_sph_fluid = self.get("perturb_sph_fluid")
        num_fluids = self.get("num_fluids")

        if perturb_flow:
            self.prohibit(perturb_flow_fluid is None or perturb_flow_mag is None, "perturb_flow_fluid and perturb_flow_mag must be set with perturb_flow = T")
        else:
            self.prohibit(perturb_flow_fluid is not None or perturb_flow_mag is not None, "perturb_flow_fluid and perturb_flow_mag must not be set with perturb_flow = F")

        if num_fluids is not None and perturb_flow_fluid is not None:
            self.prohibit(perturb_flow_fluid > num_fluids or perturb_flow_fluid < 0, "perturb_flow_fluid must be between 0 and num_fluids")

        if perturb_sph:
            self.prohibit(perturb_sph_fluid is None, "perturb_sph_fluid must be set with perturb_sph = T")
        else:
            self.prohibit(perturb_sph_fluid is not None, "perturb_sph_fluid must not be set with perturb_sph = F")

        if num_fluids is not None and perturb_sph_fluid is not None:
            self.prohibit(perturb_sph_fluid > num_fluids or perturb_sph_fluid < 0, "perturb_sph_fluid must be between 0 and num_fluids")

    def check_chemistry(self):
        """Checks chemistry constraints (pre-process)

        Note: num_species is set automatically by Cantera at runtime when cantera_file
        is provided. No static validation is performed here - chemistry will fail at
        runtime if misconfigured.
        """
        # Fetch global chemistry and diffusion flags
        chemistry = self.get("chemistry", "F") == "T"
        diffusion = self.get("chem_params%diffusion", "F") == "T"
        num_fluids = self.get("num_fluids")

        # Chemistry assumes a single reacting gas phase: the temperature/pressure
        # inversion recovers T from the total internal energy via Cantera's ideal-gas
        # EOS (ignoring pi_inf), and the cons->prim conversion collapses all partial
        # densities onto the species-summed total density. Both are only correct for
        # num_fluids = 1; with a second (e.g. stiffened-gas) fluid the state is
        # inconsistent and the simulation NaNs. See MFlowCode/MFC#1470.
        self.prohibit(chemistry and num_fluids is not None and num_fluids != 1, "chemistry is only supported for single-component flows (num_fluids = 1)")

        # The source-flux buffer is sized from component 1 only when chemistry and diffusion are both on, but consumers key on diffusion alone.
        self.prohibit(diffusion and not chemistry, "chem_params%diffusion requires chemistry = T")

        # Chemistry with Euler bubbles is not currently supported: the IBM image-point
        # interpolation branch selects the bubbles/QBMM path before the chemistry path, so
        # the species state is not carried when both are enabled. Disallow the combination
        # until it is implemented.
        bubbles_euler = self.get("bubbles_euler", "F") == "T"
        qbmm = self.get("qbmm", "F") == "T"
        self.prohibit(chemistry and (bubbles_euler or qbmm), "chemistry is not currently supported with Euler bubbles (bubbles_euler / qbmm)")

        # Operator-split reaction sub-stepping. The Fortran defaults are
        # reaction_substeps = reaction_substeps_max = 0 and adap_substeps = F, so an
        # unset value is treated as 0 here to match.
        igr = self.get("igr", "F") == "T"
        adap_substeps = self.get("chem_params%adap_substeps", "F") == "T"
        reaction_substeps = self.get("chem_params%reaction_substeps", 0) or 0
        reaction_substeps_max = self.get("chem_params%reaction_substeps_max", 0) or 0

        self.prohibit(
            chemistry and reaction_substeps < 0,
            "chem_params%reaction_substeps must be >= 0 (0 = reaction source in the flow RHS; > 0 = operator-split sub-stepping)",
        )
        self.prohibit(
            chemistry and igr and reaction_substeps > 0,
            "operator-split reaction sub-stepping (reaction_substeps > 0) is not supported with igr: the reactor reads the post-flow (rho, e, T) state, which the IGR update path does not guarantee",
        )
        self.prohibit(
            chemistry and adap_substeps and reaction_substeps < 1,
            "chem_params%adap_substeps requires reaction_substeps >= 1 (the operator-split floor)",
        )
        self.prohibit(
            chemistry and adap_substeps and reaction_substeps_max < reaction_substeps,
            "chem_params%reaction_substeps_max must be >= reaction_substeps when adap_substeps = T",
        )

        # transport_dt replaces the viscous dt limit, so it needs a CFL-driven dt and some transport to limit by.
        transport_dt = self.get("chem_params%transport_dt", "F") == "T"
        if transport_dt:
            self.prohibit(not chemistry, "chem_params%transport_dt requires chemistry = T")
            self.prohibit(
                not (self.get("cfl_adap_dt", "F") == "T" or self.get("cfl_const_dt", "F") == "T"),
                "chem_params%transport_dt requires cfl_adap_dt or cfl_const_dt",
            )
            self.prohibit(
                not (self.get("viscous", "F") == "T" or self.get("chem_params%diffusion", "F") == "T"),
                "chem_params%transport_dt requires viscous = T or chem_params%diffusion = T",
            )
            # IGR does not allocate the primitive species or temperature the limit reads
            self.prohibit(igr, "chem_params%transport_dt is not supported with igr")

        # Isothermal walls need a heat-conduction path to evaluate the wall flux: either the reacting
        # mixture-averaged one, or Fourier conduction via fluid_pp(i)%k_therm.
        num_fluids_iso = self.get("num_fluids") or 1
        conducts = any((self.get(f"fluid_pp({i})%k_therm") or 0) > 0 for i in range(1, num_fluids_iso + 1))
        has_heat_path = (chemistry and diffusion) or conducts

        # Define what constitutes a wall (-15 for slip, -16 for no-slip)
        wall_bcs = [-15, -16]

        for dir in ["x", "y", "z"]:
            isothermal_in = self.get(f"bc_{dir}%isothermal_in", "F") == "T"
            isothermal_out = self.get(f"bc_{dir}%isothermal_out", "F") == "T"
            bc_beg = self.get(f"bc_{dir}%beg")
            bc_end = self.get(f"bc_{dir}%end")

            if isothermal_in:
                # Prohibit isothermal boundaries without a heat-conduction path to evaluate the wall flux
                self.prohibit(
                    not has_heat_path,
                    f"Isothermal In (bc_{dir}%isothermal_in) requires a heat-conduction path: either chemistry='T' with "
                    "chem_params%diffusion='T', or Fourier conduction via fluid_pp(i)%k_therm > 0.",
                )

                # Prohibit if neither beg nor end is set to a valid wall condition
                self.prohibit(bc_beg not in wall_bcs, f"Isothermal In (bc_{dir}%isothermal_in) requires a wall. Set bc_{dir}%beg to -15 (slip) or -16 (no-slip).")

                # Check that the wall temperature is defined and physically valid (> 0 K)
                tw_in = self.get(f"bc_{dir}%Twall_in")
                self.prohibit(tw_in is None, f"Isothermal In (bc_{dir}%isothermal_in) requires a wall temperature to be set (e.g., bc_{dir}%Twall_in).")
                if tw_in is not None and self._is_numeric(tw_in):
                    self.prohibit(tw_in <= 0.0, f"Wall temperature bc_{dir}%Twall_in must be strictly positive for thermodynamics (got {tw_in}).")

            if isothermal_out:
                # Prohibit isothermal boundaries without a heat-conduction path to evaluate the wall flux
                self.prohibit(
                    not has_heat_path,
                    f"Isothermal Out (bc_{dir}%isothermal_out) requires a heat-conduction path: either chemistry='T' with "
                    "chem_params%diffusion='T', or Fourier conduction via fluid_pp(i)%k_therm > 0.",
                )

                # Prohibit if neither beg nor end is set to a valid wall condition
                self.prohibit(bc_end not in wall_bcs, f"Isothermal Out (bc_{dir}%isothermal_out) requires a wall. Set bc_{dir}%end to -15 (slip) or -16 (no-slip).")

                # Check that the wall temperature is defined and physically valid (> 0 K)
                tw_out = self.get(f"bc_{dir}%Twall_out")
                self.prohibit(tw_out is None, f"Isothermal Out (bc_{dir}%isothermal_out) requires a wall temperature to be set (e.g., bc_{dir}%Twall_out).")
                if tw_out is not None and self._is_numeric(tw_out):
                    self.prohibit(tw_out <= 0.0, f"Wall temperature bc_{dir}%Twall_out must be strictly positive for thermodynamics (got {tw_out}).")

    def check_reactive_burn(self):
        """Checks condensed-phase reactive-burn constraints"""
        reactive_burn = self.get("reactive_burn", "F") == "T"
        if not reactive_burn:
            return
        # These mirror Fortran checks that compared against the dflt_real / dflt_int
        # sentinels, so an unset parameter was a violation there. A bare
        # "is not None" guard would silently pass the unset case instead.
        model_eqns = self.get("model_eqns")
        # Supported on the 5-equation (pressure-equilibrium) and 6-equation multi-fluid models.
        self.prohibit(model_eqns not in (2, 3), "reactive_burn requires model_eqns = 2 or 3 (5- or 6-equation multi-fluid model) to be set")

        # Exactly two fluids (reactant = 1, product = 2) sharing the stiffened-gas EOS and
        # differing only in qv; violating these silently corrupts the mass/energy balance.
        self.prohibit(self.get("num_fluids") != 2, "reactive_burn requires num_fluids = 2 (reactant then product) to be set")
        # A state-dependent family carries its own curve; the shared-EOS check is a stiffened-gas one.
        state_dependent_values = {f.value for f in EOS_FAMILIES if f.state_dependent}
        state_dependent = any(self.get(f"fluid_pp({k})%eos") in state_dependent_values for k in (1, 2))
        for prop in () if state_dependent else ("gamma", "pi_inf"):
            v1 = self.get(f"fluid_pp(1)%{prop}")
            v2 = self.get(f"fluid_pp(2)%{prop}")
            if not self._is_numeric(v1) or not self._is_numeric(v2):
                # Unset defaults to dflt_real in the solver, so a missing value is
                # either a negative EOS or a mismatch against the fluid that is set.
                self.prohibit(True, f"reactive_burn requires both fluid_pp(1)%{prop} and fluid_pp(2)%{prop} to be set (reactant and product share the EOS)")
                continue
            self.prohibit(
                not math.isclose(v1, v2, rel_tol=1e-10),
                f"reactive_burn requires fluid_pp(1)%{prop} == fluid_pp(2)%{prop} (reactant and product share the EOS)",
            )
        # qv defaults to 0 in the Fortran, so an unset value is treated as 0 here to match.
        qv1 = self.get("fluid_pp(1)%qv", 0.0)
        qv2 = self.get("fluid_pp(2)%qv", 0.0)
        self.prohibit(
            self._is_numeric(qv1) and self._is_numeric(qv2) and qv1 <= qv2,
            "reactive_burn requires fluid_pp(1)%qv > fluid_pp(2)%qv (reactant releases energy on conversion to product)",
        )
        # The rate uses rburn%k, %pign, %pref, %n directly; an unset value defaults to a negative
        # sentinel in the solver and silently corrupts the burn, so require each to be set.
        rk = self.get("rburn%k")
        self.prohibit(not self._is_numeric(rk) or rk <= 0, "reactive_burn requires rburn%k > 0 (rate coefficient [1/s])")
        rpign = self.get("rburn%pign")
        self.prohibit(
            not self._is_numeric(rpign) or rpign <= 0,
            "reactive_burn requires rburn%pign > 0 (ignition pressure threshold [Pa]); unset, or any " "non-positive value, ignites the reactant everywhere from t = 0",
        )
        rpref = self.get("rburn%pref")
        self.prohibit(not self._is_numeric(rpref) or rpref <= 0, "reactive_burn requires rburn%pref > 0 (it normalizes the pressure drive and is used as a divisor)")
        rn = self.get("rburn%n")
        self.prohibit(not self._is_numeric(rn) or rn < 0, "reactive_burn requires rburn%n >= 0 (pressure-drive exponent)")
        rta = self.get("rburn%ta")
        self.prohibit(self._is_numeric(rta) and rta < 0, "reactive_burn requires rburn%ta >= 0 (activation temperature [K]; 0 disables the Arrhenius factor)")
        rsub = self.get("rburn%substeps")
        self.prohibit(
            self._is_numeric(rsub) and rsub < 0,
            "reactive_burn requires rburn%substeps >= 0 (operator-split sub-steps per time step; 0 adds the source to the flow RHS)",
        )
        cv1 = self.get("fluid_pp(1)%cv")
        self.prohibit(
            self._is_numeric(rta) and rta > 0 and (not self._is_numeric(cv1) or cv1 <= 0),
            "reactive_burn with rburn%ta > 0 requires fluid_pp(1)%cv > 0 (the reactant temperature needs a physical heat capacity; cv = 0 silently disables the Arrhenius factor)",
        )

    def check_misc_pre_process(self):
        """Checks miscellaneous pre-process constraints"""
        mixlayer_vel_profile = self.get("mixlayer_vel_profile", "F") == "T"
        mixlayer_perturb = self.get("mixlayer_perturb", "F") == "T"
        elliptic_smoothing = self.get("elliptic_smoothing", "F") == "T"
        elliptic_smoothing_iters = self.get("elliptic_smoothing_iters")
        n = self.get("n", 0)
        p = self.get("p", 0)

        cyl_coord = self.get("cyl_coord", "F") == "T"

        self.prohibit(mixlayer_vel_profile and n == 0, "mixlayer_vel_profile requires n > 0")
        self.prohibit(mixlayer_perturb and p == 0, "mixlayer_perturb requires p > 0")
        # The temporal mixing layer is planar about y = 0: in (x, r) the tanh profile has a kink on the axis and the
        # perturbation's Cartesian wave vectors and velocity components are applied to (r, theta)
        for flag, on in (("mixlayer_vel_profile", mixlayer_vel_profile), ("mixlayer_perturb", mixlayer_perturb)):
            self.prohibit(on and cyl_coord, f"{flag} requires Cartesian coordinates (the mixing layer is planar about y = 0)")
        # Simplex noise is evaluated at (x, r, theta) and its velocity added to (u_x, u_r, u_theta): multivalued at the 3D axis
        self.prohibit(
            self.get("simplex_perturb", "F") == "T" and cyl_coord and (p or 0) > 0,
            "simplex_perturb does not support 3D cylindrical coordinates: the noise is evaluated in (x, r, theta), so it is multivalued at the axis",
        )
        if elliptic_smoothing and elliptic_smoothing_iters is not None:
            self.prohibit(elliptic_smoothing_iters < 1, "elliptic_smoothing_iters must be positive")

    def _is_numeric(self, value) -> bool:
        """Check if value is numeric (not a string expression)."""
        return isinstance(value, (int, float)) and not isinstance(value, bool)

    def check_patch_physics(self):
        """Checks physics constraints on patch initial conditions (pre-process).

        Validates that initial conditions are physically meaningful:
        - Pressure must be positive (thermodynamic requirement)
        - Density (alpha_rho) must be positive
        - Volume fractions must sum appropriately and be in [0, 1]
        - Geometric dimensions must be positive

        Note: String values (analytical expressions like "0.5*sin(x)") are
        evaluated at runtime by Fortran and cannot be validated here.
        """
        num_patches = self.get("num_patches", 0)
        num_fluids = self.get("num_fluids", 1)
        bubbles_euler = self.get("bubbles_euler", "F") == "T"
        num_ibs = self.get("num_ibs", 0) or 0  # IBM (Immersed Boundary Method)

        if not self._is_numeric(num_patches) or num_patches <= 0:
            return

        for i in range(1, num_patches + 1):
            istr = str(i)
            geometry = self.get(f"patch_icpp({i})%geometry")

            # Skip if patch not defined
            if geometry is None:
                continue

            # Skip thermodynamic validation for special patches:
            # - alter_patch patches (modifications to other patches)
            # - hcid patches (hard-coded initial conditions computed at runtime)
            hcid = self.get(f"patch_icpp({i})%hcid")
            alter_patches = [self.get(f"patch_icpp({i})%alter_patch({j})") == "T" for j in range(1, num_patches + 1)]
            is_special = hcid is not None or any(alter_patches)

            # THERMODYNAMICS
            # Pressure must be positive for physical stability
            # (skip for special patches where values are computed differently)
            if not is_special:
                pres = self.get(f"patch_icpp({i})%pres")
                if pres is not None and self._is_numeric(pres):
                    self.prohibit(pres <= 0, f"patch_icpp({istr})%pres must be positive (got {pres})")

            # FLUID PROPERTIES
            # (skip for special patches where values are computed differently)
            if not is_special:
                for j in range(1, num_fluids + 1):
                    jstr = str(j)

                    # Volume fraction must be in [0, 1] (or non-negative for IBM cases)
                    alpha = self.get(f"patch_icpp({i})%alpha({j})")
                    if alpha is not None and self._is_numeric(alpha):
                        self.prohibit(alpha < 0, f"patch_icpp({istr})%alpha({jstr}) must be non-negative (got {alpha})")
                        # For non-IBM cases, alpha should be in [0, 1]
                        if num_ibs == 0:
                            self.prohibit(alpha > 1, f"patch_icpp({istr})%alpha({jstr}) must be <= 1 (got {alpha})")

                    # Density (alpha_rho) must be non-negative
                    # Note: alpha_rho = 0 is allowed for vacuum regions and numerical convenience
                    alpha_rho = self.get(f"patch_icpp({i})%alpha_rho({j})")
                    if alpha_rho is not None and self._is_numeric(alpha_rho):
                        self.prohibit(alpha_rho < 0, f"patch_icpp({istr})%alpha_rho({jstr}) must be non-negative (got {alpha_rho})")

            # GEOMETRY
            # Patch dimensions must be positive (except in cylindrical coords where
            # length_y/length_z can be sentinel values like -1000000.0)
            length_x = self.get(f"patch_icpp({i})%length_x")
            length_y = self.get(f"patch_icpp({i})%length_y")
            length_z = self.get(f"patch_icpp({i})%length_z")
            radius = self.get(f"patch_icpp({i})%radius")
            cyl_coord = self.get("cyl_coord", "F") == "T"

            if length_x is not None and self._is_numeric(length_x):
                self.prohibit(length_x <= 0, f"patch_icpp({istr})%length_x must be positive (got {length_x})")
            # In cylindrical coordinates, length_y and length_z can be negative sentinel values
            if length_y is not None and self._is_numeric(length_y) and not cyl_coord:
                self.prohibit(length_y <= 0, f"patch_icpp({istr})%length_y must be positive (got {length_y})")
            if length_z is not None and self._is_numeric(length_z) and not cyl_coord:
                self.prohibit(length_z <= 0, f"patch_icpp({istr})%length_z must be positive (got {length_z})")
            if radius is not None and self._is_numeric(radius):
                self.prohibit(radius <= 0, f"patch_icpp({istr})%radius must be positive (got {radius})")

            # BUBBLES
            # Bubble radius must be positive
            if bubbles_euler:
                r0 = self.get(f"patch_icpp({i})%r0")
                if r0 is not None and self._is_numeric(r0):
                    self.prohibit(r0 <= 0, f"patch_icpp({istr})%r0 must be positive (got {r0})")

    def check_bc_patches(self):
        """Checks boundary condition patch geometry (pre-process)"""
        num_bc_patches = self.get("num_bc_patches", 0)
        num_bc_patches_max = NB

        if num_bc_patches <= 0:
            return

        self.prohibit(num_bc_patches > num_bc_patches_max, f"num_bc_patches must be <= {num_bc_patches_max}")

        for i in range(1, num_bc_patches + 1):
            geometry = self.get(f"patch_bc({i})%geometry")
            bc_type = self.get(f"patch_bc({i})%type")
            direction = self.get(f"patch_bc({i})%dir")
            radius = self.get(f"patch_bc({i})%radius")
            centroid = [self.get(f"patch_bc({i})%centroid({j})") for j in range(1, 4)]
            length = [self.get(f"patch_bc({i})%length({j})") for j in range(1, 4)]

            if geometry is None:
                continue

            # s_apply_boundary_patches dispatches by dimensionality: geometry 1 in 2D, 2 or 3 in 3D. A
            # geometry that belongs to the other case falls through the dispatch, the patch is never applied,
            # and the face silently keeps whatever bc_[xyz] gave it -- a nozzle cut into a wall simply stays a
            # wall, with no warning and a jet that never starts.
            p = self.get("p", 0) or 0
            n = self.get("n", 0) or 0
            if p > 0:
                self.prohibit(geometry not in (2, 3), f"patch_bc({i})%geometry must be 2 (circle) or 3 (rectangle) in 3D; " f"geometry {geometry} is never applied")
            elif n > 0:
                self.prohibit(geometry != 1, f"patch_bc({i})%geometry must be 1 (line segment) in 2D; " f"geometry {geometry} is never applied")
            else:
                # 1D enters neither branch of the dispatch, so every geometry is ignored, not just a mismatched one.
                self.prohibit(True, f"patch_bc({i})%geometry cannot be used in 1D; boundary-condition patches are only applied in 2D and 3D")

            # Line Segment BC (geometry = 1)
            if geometry == 1:
                self.prohibit(radius is not None, f"Line Segment Patch {i} can't have radius defined")
                if direction in [1, 2]:
                    self.prohibit(centroid[direction - 1] is not None or centroid[2] is not None, f"Line Segment Patch {i} of Dir {direction} can't have centroid in Dir {direction} or 3")
                    self.prohibit(length[direction - 1] is not None or length[2] is not None, f"Line Segment Patch {i} of Dir {direction} can't have length in Dir {direction} or 3")

            # Circle BC (geometry = 2)
            elif geometry == 2:
                self.prohibit(radius is None, f"Circle Patch {i} must have radius defined")
                self.prohibit(any(length_val is not None for length_val in length), f"Circle Patch {i} can't have lengths defined")
                if direction in [1, 2, 3]:
                    self.prohibit(centroid[direction - 1] is not None, f"Circle Patch {i} of Dir {direction} can't have centroid in Dir {direction}")

            # Rectangle BC (geometry = 3)
            elif geometry == 3:
                self.prohibit(radius is not None, f"Rectangle Patch {i} can't have radius defined")
                if direction in [1, 2, 3]:
                    self.prohibit(centroid[direction - 1] is not None, f"Rectangle Patch {i} of Dir {direction} can't have centroid in Dir {direction}")
                    self.prohibit(length[direction - 1] is not None, f"Rectangle Patch {i} of Dir {direction} can't have length in Dir {direction}")

            # The r = 0 face of a cylindrical grid is the axis, not a boundary: a patch there would replace its axis treatment
            cyl = self.get("cyl_coord", "F") == "T" and (self.get("y_domain%beg") or 0.0) == 0.0
            self.prohibit(cyl and direction == 2 and self.get(f"patch_bc({i})%loc") == -1, f"patch_bc({i}) cannot be on the axis (dir = 2, loc = -1) with cyl_coord")

            # Check for incompatible BC types
            if bc_type is not None:
                # BC types -14 to -4, -1 (periodic), or < -17 (dirichlet) are incompatible with patches
                self.prohibit((-14 <= bc_type <= -4) or bc_type == -1 or bc_type < -17, f"Incompatible BC type for boundary condition patch {i}")

    # Post-Process Specific Checks

    def check_output_format(self):
        """Checks output format parameters (post-process)"""
        format = self.get("format")
        precision = self.get("precision")

        if format is not None:
            self.prohibit(format not in [1, 2], "format must be 1 or 2")

        if precision is not None:
            self.prohibit(precision not in [1, 2], "precision must be 1 or 2")
            self.prohibit(precision == 2 and CFG().single, "precision = 2 (double output) requires MFC built without --single")

    def check_vorticity(self):
        """Checks vorticity parameters (post-process)"""
        omega_wrt = [self.get(f"omega_wrt({i})", "F") == "T" for i in range(1, 4)]
        n = self.get("n", 0)
        p = self.get("p", 0)
        fd_order = self.get("fd_order")

        self.prohibit(n is not None and n == 0 and any(omega_wrt), "omega_wrt requires n > 0 (at least 2D)")
        self.prohibit(p is not None and p == 0 and (omega_wrt[0] or omega_wrt[1]), "omega_wrt(1) and omega_wrt(2) require p > 0 (3D)")
        self.prohibit(any(omega_wrt) and fd_order is None, "fd_order must be set for omega_wrt")

    def check_schlieren(self):
        """Checks schlieren parameters (post-process)"""
        schlieren_wrt = self.get("schlieren_wrt", "F") == "T"
        n = self.get("n", 0)
        fd_order = self.get("fd_order")
        num_fluids = self.get("num_fluids")
        model_eqns = self.get("model_eqns")

        self.prohibit(n is not None and n == 0 and schlieren_wrt, "schlieren_wrt requires n > 0 (at least 2D)")
        self.prohibit(schlieren_wrt and fd_order is None, "fd_order must be set for schlieren_wrt")

        # The volume-fraction model (model_eqns /= 1) weights the Schlieren field by schlieren_alpha(i) for every fluid; an unset
        # value stays at the -1e6 sentinel and produces nonsensical output. Under IGR the last fluid's volume fraction is
        # reconstructed (not stored), so schlieren_alpha must still be set for all num_fluids components, including the single
        # fluid of a single-fluid IGR case. The gamma/pi_inf model (model_eqns == 1) does not use schlieren_alpha.
        if num_fluids is not None:
            for i in range(1, num_fluids + 1):
                schlieren_alpha = self.get(f"schlieren_alpha({i})")
                if schlieren_alpha is None:
                    self.prohibit(
                        schlieren_wrt and model_eqns is not None and model_eqns != 1,
                        f"schlieren_alpha({i}) must be set for every fluid when schlieren_wrt is enabled (unless model_eqns == 1)",
                    )
                else:
                    self.prohibit(schlieren_alpha <= 0, f"schlieren_alpha({i}) must be greater than zero")
                    self.prohibit(not schlieren_wrt, f"schlieren_alpha({i}) should be set only with schlieren_wrt enabled")

    def check_partial_domain(self):
        """Checks partial domain output constraints (post-process)"""
        output_partial_domain = self.get("output_partial_domain", "F") == "T"

        if not output_partial_domain:
            return

        format_val = self.get("format")
        precision = self.get("precision")
        flux_wrt = self.get("flux_wrt", "F") == "T"
        heat_ratio_wrt = self.get("heat_ratio_wrt", "F") == "T"
        pres_inf_wrt = self.get("pres_inf_wrt", "F") == "T"
        c_wrt = self.get("c_wrt", "F") == "T"
        schlieren_wrt = self.get("schlieren_wrt", "F") == "T"
        qm_wrt = self.get("qm_wrt", "F") == "T"
        liutex_wrt = self.get("liutex_wrt", "F") == "T"
        ib = self.get("ib", "F") == "T"
        omega_wrt = [self.get(f"omega_wrt({i})", "F") == "T" for i in range(1, 4)]
        n = self.get("n", 0)
        p = self.get("p", 0)

        self.prohibit(format_val == 1, "output_partial_domain requires format = 2")
        self.prohibit(precision == 1, "output_partial_domain requires precision = 2")
        self.prohibit(
            flux_wrt or heat_ratio_wrt or pres_inf_wrt or c_wrt or schlieren_wrt or qm_wrt or liutex_wrt or ib or any(omega_wrt), "output_partial_domain is incompatible with certain output flags"
        )

        x_output_beg = self.get("x_output%beg")
        x_output_end = self.get("x_output%end")
        self.prohibit(x_output_beg is None or x_output_end is None, "x_output%beg and x_output%end must be set for output_partial_domain")

        if n is not None and n != 0:
            y_output_beg = self.get("y_output%beg")
            y_output_end = self.get("y_output%end")
            self.prohibit(y_output_beg is None or y_output_end is None, "y_output%beg and y_output%end must be set for output_partial_domain with n > 0")

        if p is not None and p != 0:
            z_output_beg = self.get("z_output%beg")
            z_output_end = self.get("z_output%end")
            self.prohibit(z_output_beg is None or z_output_end is None, "z_output%beg and z_output%end must be set for output_partial_domain with p > 0")

        for direction in ["x", "y", "z"]:
            beg = self.get(f"{direction}_output%beg")
            end = self.get(f"{direction}_output%end")
            if beg is not None and end is not None:
                self.prohibit(beg > end, f"{direction}_output%beg must be <= {direction}_output%end")

    def check_partial_density(self):
        """Checks partial density output constraints (post-process)"""
        num_fluids = self.get("num_fluids")
        model_eqns = self.get("model_eqns")

        if num_fluids is None:
            return

        for i in range(1, num_fluids + 1):
            alpha_rho_wrt = self.get(f"alpha_rho_wrt({i})", "F") == "T"
            if alpha_rho_wrt:
                self.prohibit(model_eqns == 1, f"alpha_rho_wrt({i}) is not supported for model_eqns = 1")

    def check_momentum_post(self):
        """Checks momentum output constraints (post-process)"""
        mom_wrt = [self.get(f"mom_wrt({i})", "F") == "T" for i in range(1, 4)]
        n = self.get("n", 0)
        p = self.get("p", 0)

        self.prohibit(n == 0 and mom_wrt[1], "mom_wrt(2) requires n > 0")
        self.prohibit(p == 0 and mom_wrt[2], "mom_wrt(3) requires p > 0")

    def check_velocity_post(self):
        """Checks velocity output constraints (post-process)"""
        vel_wrt = [self.get(f"vel_wrt({i})", "F") == "T" for i in range(1, 4)]
        n = self.get("n", 0)
        p = self.get("p", 0)

        self.prohibit(n == 0 and vel_wrt[1], "vel_wrt(2) requires n > 0")
        self.prohibit(p == 0 and vel_wrt[2], "vel_wrt(3) requires p > 0")

    def check_flux_limiter(self):
        """Checks flux limiter constraints (post-process)"""
        flux_wrt = [self.get(f"flux_wrt({i})", "F") == "T" for i in range(1, 4)]
        flux_lim = self.get("flux_lim")
        n = self.get("n", 0)
        p = self.get("p", 0)

        self.prohibit(n == 0 and flux_wrt[1], "flux_wrt(2) requires n > 0")
        self.prohibit(p == 0 and flux_wrt[2], "flux_wrt(3) requires p > 0")

        if flux_lim is not None:
            self.prohibit(flux_lim not in [1, 2, 3, 4, 5, 6, 7], "flux_lim must be between 1 and 7")

    def check_volume_fraction(self):
        """Checks volume fraction output constraints (post-process)"""
        num_fluids = self.get("num_fluids")
        model_eqns = self.get("model_eqns")

        if num_fluids is None:
            return

        for i in range(1, num_fluids + 1):
            alpha_wrt = self.get(f"alpha_wrt({i})", "F") == "T"
            if alpha_wrt:
                self.prohibit(model_eqns == 1, f"alpha_wrt({i}) is not supported for model_eqns = 1")

    def check_fft(self):
        """Checks FFT output constraints (post-process)"""
        fft_wrt = self.get("fft_wrt", "F") == "T"

        if not fft_wrt:
            return

        n = self.get("n", 0)
        p = self.get("p", 0)
        cyl_coord = self.get("cyl_coord", "F") == "T"
        m_glb = self.get("m_glb")
        n_glb = self.get("n_glb")
        p_glb = self.get("p_glb")

        self.prohibit(n == 0 or p == 0, "FFT WRT only supported in 3D")
        self.prohibit(cyl_coord, "FFT WRT incompatible with cylindrical coordinates")

        if m_glb is not None and n_glb is not None and p_glb is not None:
            self.prohibit((m_glb + 1) % 2 != 0 or (n_glb + 1) % 2 != 0 or (p_glb + 1) % 2 != 0, "FFT WRT requires global dimensions divisible by 2")

        # BC checks: all boundaries must be periodic (-1)
        for direction in ["x", "y", "z"]:
            for end in ["beg", "end"]:
                bc_val = self.get(f"bc_{direction}%{end}")
                if bc_val is not None:
                    self.prohibit(bc_val != -1, "FFT WRT requires periodic BCs (all BCs should be -1)")

    def check_qm(self):
        """Checks Q-criterion output constraints (post-process)"""
        qm_wrt = self.get("qm_wrt", "F") == "T"
        p = self.get("p", 0)
        cyl_coord = self.get("cyl_coord", "F") == "T"

        # The velocity-gradient tensor is 3D Cartesian: it reads mom%beg+2 and the z stencil (#2594, #2595)
        self.prohibit(qm_wrt and p == 0, "qm_wrt requires p > 0 (3D)")
        self.prohibit(qm_wrt and cyl_coord, "qm_wrt requires Cartesian coordinates")

    def check_liutex_post(self):
        """Checks liutex output constraints (post-process)"""
        liutex_wrt = self.get("liutex_wrt", "F") == "T"
        p = self.get("p", 0)
        cyl_coord = self.get("cyl_coord", "F") == "T"

        self.prohibit(liutex_wrt and p == 0, "liutex_wrt requires p > 0 (3D)")
        self.prohibit(liutex_wrt and cyl_coord, "liutex_wrt requires Cartesian coordinates")

    def check_surface_tension_post(self):
        """Checks surface tension output constraints (post-process)"""
        cf_wrt = self.get("cf_wrt", "F") == "T"
        surface_tension = self.get("surface_tension", "F") == "T"

        self.prohibit(cf_wrt and not surface_tension, "cf_wrt can only be enabled if surface_tension is enabled")

    def check_sim_data(self):
        """Checks interface/energy data output constraints (post-process)"""
        if self.get("sim_data", "F") != "T":
            return

        # s_write_energy_data_file uses dz and s_write_intf_data_file reads alpha_2 at eqn_idx%E + 2
        self.prohibit(self.get("p", 0) == 0, "sim_data requires p > 0 (3D)")
        self.prohibit(self.get("num_fluids") != 2, "sim_data requires num_fluids = 2")
        self.prohibit(self.get("model_eqns") not in [2, 3], "sim_data requires model_eqns = 2 or 3")
        self.prohibit(self.get("cyl_coord", "F") == "T", "sim_data requires Cartesian coordinates: its volume integrals use dx*dy*dz (#2594)")

    def check_no_flow_variables(self):
        """Checks that at least one flow variable is selected (post-process)"""
        rho_wrt = self.get("rho_wrt", "F") == "T"
        E_wrt = self.get("E_wrt", "F") == "T"
        pres_wrt = self.get("pres_wrt", "F") == "T"
        gamma_wrt = self.get("gamma_wrt", "F") == "T"
        heat_ratio_wrt = self.get("heat_ratio_wrt", "F") == "T"
        pi_inf_wrt = self.get("pi_inf_wrt", "F") == "T"
        pres_inf_wrt = self.get("pres_inf_wrt", "F") == "T"
        cons_vars_wrt = self.get("cons_vars_wrt", "F") == "T"
        prim_vars_wrt = self.get("prim_vars_wrt", "F") == "T"
        c_wrt = self.get("c_wrt", "F") == "T"
        schlieren_wrt = self.get("schlieren_wrt", "F") == "T"

        # Check array variables
        num_fluids = self.get("num_fluids")
        if num_fluids is None:
            num_fluids = 1
        alpha_rho_wrt_any = any(self.get(f"alpha_rho_wrt({i})", "F") == "T" for i in range(1, num_fluids + 1))
        mom_wrt_any = any(self.get(f"mom_wrt({i})", "F") == "T" for i in range(1, 4))
        vel_wrt_any = any(self.get(f"vel_wrt({i})", "F") == "T" for i in range(1, 4))
        flux_wrt_any = any(self.get(f"flux_wrt({i})", "F") == "T" for i in range(1, 4))
        alpha_wrt_any = any(self.get(f"alpha_wrt({i})", "F") == "T" for i in range(1, num_fluids + 1))
        omega_wrt_any = any(self.get(f"omega_wrt({i})", "F") == "T" for i in range(1, 4))

        has_output = (
            rho_wrt
            or E_wrt
            or pres_wrt
            or gamma_wrt
            or heat_ratio_wrt
            or pi_inf_wrt
            or pres_inf_wrt
            or cons_vars_wrt
            or prim_vars_wrt
            or c_wrt
            or schlieren_wrt
            or alpha_rho_wrt_any
            or mom_wrt_any
            or vel_wrt_any
            or flux_wrt_any
            or alpha_wrt_any
            or omega_wrt_any
        )

        self.prohibit(not has_output, "None of the flow variables have been selected for post-process")

    # Cross-Cutting Physics Checks

    def check_domain_bounds(self):
        """Checks that domain end > domain begin for each active dimension"""
        x_beg = self.get("x_domain%beg")
        x_end = self.get("x_domain%end")
        if self._is_numeric(x_beg) and self._is_numeric(x_end):
            self.prohibit(x_end <= x_beg, f"x_domain%end ({x_end}) must be greater than x_domain%beg ({x_beg})")

        n = self.get("n", 0)
        if self._is_numeric(n) and n > 0:
            y_beg = self.get("y_domain%beg")
            y_end = self.get("y_domain%end")
            if self._is_numeric(y_beg) and self._is_numeric(y_end):
                self.prohibit(y_end <= y_beg, f"y_domain%end ({y_end}) must be greater than y_domain%beg ({y_beg})")

        p = self.get("p", 0)
        if self._is_numeric(p) and p > 0:
            z_beg = self.get("z_domain%beg")
            z_end = self.get("z_domain%end")
            if self._is_numeric(z_beg) and self._is_numeric(z_end):
                self.prohibit(z_end <= z_beg, f"z_domain%end ({z_end}) must be greater than z_domain%beg ({z_beg})")

    def check_volume_fraction_sum(self):
        """Warns if volume fractions do not sum to 1 for multi-component models.

        For model_eqns in [2, 3], the mixture constraint sum(alpha_j) = 1
        must hold. Skips patches with analytical expressions, alter_patch,
        hcid, bubbles_euler single-fluid cases (where alpha represents
        the void fraction, not a partition of unity), and bubbles_lagrange
        cases (where the Lagrangian phase is not tracked on the Euler grid).
        """
        model_eqns = self.get("model_eqns")
        if model_eqns not in [2, 3]:
            return

        num_patches = self.get("num_patches", 0)
        num_fluids = self.get("num_fluids", 1)
        bubbles_euler = self.get("bubbles_euler", "F") == "T"
        bubbles_lagrange = self.get("bubbles_lagrange", "F") == "T"

        # For bubbles_euler with single fluid, alpha is the void fraction
        # and does not need to sum to 1
        if bubbles_euler and num_fluids == 1:
            return

        # For bubbles_lagrange, the Lagrangian phase volume is not
        # represented in the Eulerian volume fractions
        if bubbles_lagrange:
            return

        # IBM cases use alpha as a level-set indicator, not a physical
        # volume fraction, so the sum-to-1 constraint does not apply
        num_ibs = self.get("num_ibs", 0) or 0
        if num_ibs > 0:
            return

        if not self._is_numeric(num_patches) or num_patches <= 0 or not self._is_numeric(num_fluids):
            return

        for i in range(1, num_patches + 1):
            geometry = self.get(f"patch_icpp({i})%geometry")
            if geometry is None:
                continue

            # Skip special patches
            hcid = self.get(f"patch_icpp({i})%hcid")
            if hcid is not None:
                continue
            alter_patches = [self.get(f"patch_icpp({i})%alter_patch({j})") == "T" for j in range(1, num_patches + 1)]
            if any(alter_patches):
                continue

            # Collect alpha values, skip if any are analytical expressions
            alphas = []
            has_expression = False
            for j in range(1, num_fluids + 1):
                alpha = self.get(f"patch_icpp({i})%alpha({j})")
                if alpha is None:
                    has_expression = True
                    break
                if not self._is_numeric(alpha):
                    has_expression = True
                    break
                alphas.append(alpha)

            if has_expression or len(alphas) != num_fluids:
                continue

            alpha_sum = sum(alphas)
            self.warn(abs(alpha_sum - 1.0) > 1e-6, f"patch_icpp({i}): volume fractions sum to {alpha_sum:.8g}, expected 1.0")

    def check_alpha_rho_consistency(self):
        """Warns about inconsistent alpha/alpha_rho pairs.

        Catches common mistakes:
        - alpha(j) = 0 but alpha_rho(j) != 0 (density in absent phase)
        - alpha(j) > 0 but alpha_rho(j) = 0 (present phase has zero density)
        """
        num_patches = self.get("num_patches", 0)
        num_fluids = self.get("num_fluids", 1)

        if not self._is_numeric(num_patches) or num_patches <= 0 or not self._is_numeric(num_fluids):
            return

        for i in range(1, num_patches + 1):
            geometry = self.get(f"patch_icpp({i})%geometry")
            if geometry is None:
                continue

            # Skip special patches
            hcid = self.get(f"patch_icpp({i})%hcid")
            if hcid is not None:
                continue
            alter_patches = [self.get(f"patch_icpp({i})%alter_patch({j})") == "T" for j in range(1, num_patches + 1)]
            if any(alter_patches):
                continue

            for j in range(1, num_fluids + 1):
                alpha = self.get(f"patch_icpp({i})%alpha({j})")
                alpha_rho = self.get(f"patch_icpp({i})%alpha_rho({j})")

                if alpha is None or alpha_rho is None:
                    continue
                if not self._is_numeric(alpha) or not self._is_numeric(alpha_rho):
                    continue

                self.warn(alpha == 0 and alpha_rho != 0, f"patch_icpp({i}): alpha({j}) = 0 but alpha_rho({j}) = {alpha_rho} (density in absent phase)")
                self.warn(alpha > 1e-10 and alpha_rho == 0, f"patch_icpp({i}): alpha({j}) = {alpha} but alpha_rho({j}) = 0 (present phase has zero density)")

    def check_patch_within_domain(self):
        """Checks that centroid+length patches are not entirely outside the domain.

        Only applies to geometry types whose bounding box is fully determined
        by centroid and length (line segments=1, rectangles=3, cuboids=9).
        Skipped when grid stretching is active because the physical domain
        extents are transformed and the domain bounds are not directly comparable.
        """
        num_patches = self.get("num_patches", 0)
        if not self._is_numeric(num_patches) or num_patches <= 0:
            return

        # Skip when any grid stretching is active - domain bounds don't map
        # directly to physical coordinates in stretched grids
        if self.get("stretch_x", "F") == "T" or self.get("stretch_y", "F") == "T" or self.get("stretch_z", "F") == "T":
            return

        x_beg = self.get("x_domain%beg")
        x_end = self.get("x_domain%end")
        n = self.get("n", 0)
        p = self.get("p", 0)
        y_beg = self.get("y_domain%beg") if self._is_numeric(n) and n > 0 else None
        y_end = self.get("y_domain%end") if self._is_numeric(n) and n > 0 else None
        z_beg = self.get("z_domain%beg") if self._is_numeric(p) and p > 0 else None
        z_end = self.get("z_domain%end") if self._is_numeric(p) and p > 0 else None

        # Pre-check domain bounds are numeric (could be analytical expressions)
        x_bounds_ok = x_beg is not None and x_end is not None and self._is_numeric(x_beg) and self._is_numeric(x_end)
        y_bounds_ok = y_beg is not None and y_end is not None and self._is_numeric(y_beg) and self._is_numeric(y_end)
        z_bounds_ok = z_beg is not None and z_end is not None and self._is_numeric(z_beg) and self._is_numeric(z_end)

        for i in range(1, num_patches + 1):
            geometry = self.get(f"patch_icpp({i})%geometry")
            if geometry is None:
                continue

            # Only check patches whose bounding box is fully determined
            # by centroid + length (line segments=1, rectangles=3, cuboids=9)
            if geometry not in [1, 3, 9]:
                continue

            xc = self.get(f"patch_icpp({i})%x_centroid")
            lx = self.get(f"patch_icpp({i})%length_x")

            has_x = xc is not None and lx is not None
            if has_x and x_bounds_ok and self._is_numeric(xc) and self._is_numeric(lx):
                patch_x_lo = xc - lx / 2.0
                patch_x_hi = xc + lx / 2.0
                self.prohibit(patch_x_hi < x_beg or patch_x_lo > x_end, f"patch_icpp({i}): x-extent [{patch_x_lo}, {patch_x_hi}] is entirely outside domain [{x_beg}, {x_end}]")

            if geometry in [3, 9] and y_bounds_ok:
                yc = self.get(f"patch_icpp({i})%y_centroid")
                ly = self.get(f"patch_icpp({i})%length_y")
                if yc is not None and ly is not None and self._is_numeric(yc) and self._is_numeric(ly):
                    patch_y_lo = yc - ly / 2.0
                    patch_y_hi = yc + ly / 2.0
                    self.prohibit(patch_y_hi < y_beg or patch_y_lo > y_end, f"patch_icpp({i}): y-extent [{patch_y_lo}, {patch_y_hi}] is entirely outside domain [{y_beg}, {y_end}]")

            if geometry == 9 and z_bounds_ok:
                zc = self.get(f"patch_icpp({i})%z_centroid")
                lz = self.get(f"patch_icpp({i})%length_z")
                if zc is not None and lz is not None and self._is_numeric(zc) and self._is_numeric(lz):
                    patch_z_lo = zc - lz / 2.0
                    patch_z_hi = zc + lz / 2.0
                    self.prohibit(patch_z_hi < z_beg or patch_z_lo > z_end, f"patch_icpp({i}): z-extent [{patch_z_lo}, {patch_z_hi}] is entirely outside domain [{z_beg}, {z_end}]")

    def check_eos_parameter_sanity(self):
        """Warns if EOS gamma parameter looks like raw physical gamma.

        MFC uses the transformed parameter Gamma = 1/(gamma-1), not the
        physical specific heat ratio gamma directly. Common mistake:
        entering gamma=1.4 (physical) instead of gamma=1/(1.4-1)=2.5.

        - gamma < 0.1 implies physical gamma > 11 (unusual)
        - gamma > 1000 implies physical gamma ~1.001 (unusual)
        """
        num_fluids = self.get("num_fluids")
        model_eqns = self.get("model_eqns")

        if not self._is_numeric(num_fluids) or model_eqns == 1:
            return

        for i in range(1, int(num_fluids) + 1):
            gamma = self.get(f"fluid_pp({i})%gamma")
            if gamma is None or not self._is_numeric(gamma) or gamma <= 0:
                continue

            # gamma = 1/(physical_gamma - 1), so physical_gamma = 1/gamma + 1
            physical_gamma = 1.0 / gamma + 1.0

            self.warn(gamma < 0.1, f"fluid_pp({i})%gamma = {gamma} implies physical gamma = {physical_gamma:.2f} (unusually high). MFC uses the transformed parameter Gamma = 1/(gamma-1)")
            self.warn(gamma > 1000, f"fluid_pp({i})%gamma = {gamma} implies physical gamma = {physical_gamma:.6f} (very close to 1). Did you enter the physical gamma instead of 1/(gamma-1)?")

    def check_velocity_components(self):
        """Checks that velocity components are not set in inactive dimensions.

        vel(2) must be zero in 1D (n=0), vel(3) must be zero in 1D/2D (p=0).
        Exempts MHD simulations where transverse velocity components are
        physically meaningful even in 1D (they carry transverse momentum
        coupled to the magnetic field).
        """
        n = self.get("n", 0)
        p = self.get("p", 0)
        num_patches = self.get("num_patches", 0)
        mhd = self.get("mhd", "F") == "T"

        if not self._is_numeric(num_patches) or num_patches <= 0:
            return

        # MHD simulations legitimately use transverse velocities in 1D
        if mhd:
            return

        n_is_1d = self._is_numeric(n) and n == 0
        p_is_2d = self._is_numeric(p) and p == 0

        for i in range(1, num_patches + 1):
            geometry = self.get(f"patch_icpp({i})%geometry")
            if geometry is None:
                continue

            if n_is_1d:
                vel2 = self.get(f"patch_icpp({i})%vel(2)")
                if vel2 is not None and self._is_numeric(vel2):
                    self.prohibit(vel2 != 0, f"patch_icpp({i})%vel(2) = {vel2} but n = 0 (1D simulation)")

            if p_is_2d:
                vel3 = self.get(f"patch_icpp({i})%vel(3)")
                if vel3 is not None and self._is_numeric(vel3):
                    self.prohibit(vel3 != 0, f"patch_icpp({i})%vel(3) = {vel3} but p = 0 (1D/2D simulation)")

    # Build-Flag Compatibility Checks

    def check_build_flags(self):
        """Checks case parameters against the active build configuration.

        These catch incompatibilities between case settings and how the
        MFC binaries were compiled (--mpi/--no-mpi, --single, etc.)
        before any binary is invoked.
        """
        parallel_io = self.get("parallel_io", "F") == "T"
        self.prohibit(parallel_io and not CFG().mpi, "parallel_io = T requires MFC built with --mpi")

    def check_geometry_precision_simulation(self):
        """Checks that 3D cylindrical geometry is not used with --single builds."""
        cyl_coord = self.get("cyl_coord", "F") == "T"
        p = self.get("p", 0)
        self.prohibit(CFG().single and cyl_coord and p > 0, "Fully 3D cylindrical geometry (cyl_coord = T, p > 0) is not supported in single precision (--single)")

    # Main Validation Entry Points

    def check_ic_extrusion(self):
        """Checks that files_dir and file_extension are set for extrusion hcids."""
        extrusion_hcids = {170, 270, 271, 272, 370, 371}
        num_patches = self.get("num_patches", 0)
        if not self._is_numeric(num_patches) or num_patches <= 0:
            return

        for i in range(1, num_patches + 1):
            hcid = self.get(f"patch_icpp({i})%hcid")
            if hcid not in extrusion_hcids:
                continue
            self.prohibit(
                not self.is_set("files_dir"),
                f"patch_icpp({i})%hcid={hcid} requires files_dir to be set",
            )
            self.prohibit(
                not self.is_set("file_extension"),
                f"patch_icpp({i})%hcid={hcid} requires file_extension to be set",
            )

    def validate_common(self):
        """Validate parameters common to all stages"""
        self.check_parameter_types()  # Type validation first
        self.check_build_flags()
        self.check_simulation_domain()
        self.check_domain_bounds()
        self.check_model_eqns_and_num_fluids()
        self.check_igr()
        self.check_weno()
        self.check_muscl()
        self.check_boundary_conditions()
        self.check_bubbles_euler()
        self.check_qbmm_and_polydisperse()
        self.check_adv_n()
        self.check_hypoelasticity()
        self.check_phase_change()
        self.check_ibm()
        self.check_inflow_ramp()
        self.check_eos_selector()
        self.check_stiffened_eos()
        self.check_eos_parameter_sanity()
        self.check_surface_tension()
        self.check_mhd()
        self.check_chemistry()
        self.check_reactive_burn()

    def validate_simulation(self):
        """Validate simulation-specific parameters"""
        self.validate_common()
        self.check_geometry_precision_simulation()
        self.check_finite_difference()
        self.check_time_stepping()
        self.check_riemann_solver()
        self.check_weno_simulation()
        self.check_muscl_simulation()
        self.check_interface_compression()
        self.check_model_eqns_simulation()
        self.check_mpp_lim()
        self.check_bubbles_euler_simulation()
        self.check_body_forces()
        self.check_mean_pressure_gradient()
        self.check_mean_temperature_source()
        self.check_synthetic_turbulence()
        self.check_viscosity()
        self.check_heat_conduction()
        self.check_non_newtonian()
        self.check_mhd_simulation()
        self.check_igr_simulation()
        self.check_projection_simulation()
        self.check_acoustic_source()
        self.check_amr()
        self.check_adaptive_time_stepping()
        self.check_alt_soundspeed()
        self.check_bubbles_lagrange()
        self.check_particles_lagrange()
        self.check_continuum_damage()
        self.check_grcbc()
        self.check_probe_output()

    def validate_pre_process(self):
        """Validate pre-process-specific parameters"""
        self.validate_common()
        self.check_restart()
        self.check_domain_extents()
        self.check_qbmm_pre_process()
        self.check_parallel_io_pre_process()
        self.check_grid_stretching()
        self.check_perturb_density()
        self.check_misc_pre_process()
        self.check_patch_physics()
        self.check_volume_fraction_sum()
        self.check_alpha_rho_consistency()
        self.check_patch_within_domain()
        self.check_velocity_components()
        self.check_bc_patches()
        self.check_ic_extrusion()

    def validate_post_process(self):
        """Validate post-process-specific parameters"""
        self.validate_common()
        self.check_finite_difference()
        self.check_time_stepping()
        self.check_output_format()
        self.check_particle_temperature_output()
        self.check_partial_domain()
        self.check_partial_density()
        self.check_momentum_post()
        self.check_velocity_post()
        self.check_flux_limiter()
        self.check_volume_fraction()
        self.check_vorticity()
        self.check_fft()
        self.check_qm()
        self.check_liutex_post()
        self.check_schlieren()
        self.check_surface_tension_post()
        self.check_sim_data()
        self.check_no_flow_variables()

    def validate(self, stage: str = "simulation"):
        """Main validation method

        Args:
            stage: One of 'simulation', 'pre_process', or 'post_process'
                   Other stages (like 'syscheck') have no case constraints and are skipped

        Raises:
            CaseConstraintError: If any constraint violations are found
        """
        self.errors = []
        self.warnings = []

        if stage == "simulation":
            self.validate_simulation()
        elif stage == "pre_process":
            self.validate_pre_process()
        elif stage == "post_process":
            self.validate_post_process()
        else:
            # No stage-specific constraints for auxiliary targets like 'syscheck'.
            # Silently skip validation rather than treating this as an error.
            return []

        if self.errors:
            error_msg = self._format_errors()
            raise CaseConstraintError(error_msg)

        return self.warnings

    def _format_errors(self) -> str:
        """Format errors with enhanced context and suggestions."""
        lines = ["[bold red]Case parameter constraint violations:[/bold red]\n"]

        for i, err in enumerate(self.errors, 1):
            lines.append(f"  [bold]{i}.[/bold] {err}")

            # Add helpful hints for common errors
            err_lower = err.lower()
            if "must be positive" in err_lower or "must be set" in err_lower:
                lines.append("     [dim]Check that this required parameter is defined in your case file[/dim]")
                continue
            if "boundary" in err_lower or "bc_" in err_lower:
                lines.append("     [dim]Common BC values: -1 (periodic), -2 (reflective), -3 (extrapolation)[/dim]")
                continue

            # Auto-generate hints from CONSTRAINTS with value_labels
            for param_name, constraint in CONSTRAINTS.items():
                if not re.search(r"\b" + re.escape(param_name.lower()) + r"\b", err_lower):
                    continue
                choices = constraint.get("choices")
                if not choices:
                    continue
                labels = constraint.get("value_labels", {})
                if labels:
                    items = [f"{v} ({labels[v]})" if v in labels else str(v) for v in choices]
                    hint = f"Valid values: {', '.join(items)}"
                else:
                    hint = f"Valid values: {choices}"
                lines.append(f"     [dim]{hint}[/dim]")
                break

        lines.append("")
        lines.append("[dim]Tip: Run './mfc.sh validate case.py' for detailed validation[/dim]")

        return "\n".join(lines)


# AMR defaults the toolchain derives for a case that leaves them unset. The Fortran defaults stay off on purpose: a
# default set there bypasses every rule above, so the decision lives here, under the same prohibitions.
# Regrid hysteresis under dynamic regrid with one refined level when the tag buffer leaves room (amr_snap <= amr_buf - 2).
SNAP_DEFAULT = 2


def apply_amr_defaults(params: Dict[str, Any]) -> bool:
    """Set the derived AMR defaults (amr_device_pack, amr_snap) in place when the case is an AMR case and passes
    simulation validation with them on. Returns True when they were applied."""
    if params.get("amr", "F") != "T":
        return False
    # fused exchange kernels: faster at every block size measured (Frontier MI250X, 8-512 GPUs)
    defaults: Dict[str, Any] = {"amr_device_pack": "T"}
    # one level only: a level >= 2 child's padding is clipped by the parent's inset, so a snapped child can lag a moving
    # front out of its block (2-level Sod: a 1% shock-speed error that did not converge; examples/1D_amr_sod)
    if int(params.get("amr_regrid_int", 0)) > 0 and int(params.get("amr_buf", 3)) - 2 >= 1 and int(params.get("amr_max_level", 1)) == 1:
        defaults["amr_snap"] = min(SNAP_DEFAULT, int(params.get("amr_buf", 3)) - 2)
    trial = dict(params)
    trial.update({k: params.get(k, v) for k, v in defaults.items()})
    try:
        validate_case_constraints(trial, "simulation")
    except CaseConstraintError:
        return False
    params.update({k: params.get(k, v) for k, v in defaults.items()})
    return True


def validate_case_constraints(params: Dict[str, Any], stage: str = "simulation") -> List[str]:
    """Convenience function to validate case parameters

    Args:
        params: Dictionary of case parameters
        stage: One of 'simulation', 'pre_process', or 'post_process'

    Returns:
        List of warning messages (non-fatal issues)

    Raises:
        CaseConstraintError: If any constraint violations are found
    """
    validator = CaseValidator(params)
    return validator.validate(stage) or []
