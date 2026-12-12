@page ibm Immersed Boundaries

This page is a map of the immersed-boundary (IB) options.
The parameters and their constraints are in [Immersed Boundary Patches](@ref sec-immersed-boundary-patches) of the case-file documentation. This page only says which option does what and where it is checked.
Enable the model with `ib = T` and `num_ibs`. Each body is a `patch_ib(i)` entry whose geometry is listed in [Immersed Boundary Patch Types](@ref immersed-boundary-patch-types).

## Motion

| Option | Effect |
| :--- | :--- |
| `moving_ibm = 0` | fixed body |
| `moving_ibm = 1` | one-way coupling: the body moves at its prescribed rate and acts on the fluid, which does not act back |
| `moving_ibm = 2` | two-way coupling: the body moves under pressure, viscous and body forces (`bf_x`, `bf_y`, `bf_z`) |
| `collision_model = 1` | soft-sphere collisions between circles or spheres and with walls (slip, no-slip, and reflective faces, which are frictionless mirror planes); `coefficient_of_restitution`, `collision_time`, `collision_temporal_resolution`, `coefficient_of_friction` |
| `ib_friction_slip_eps` | regularises the friction direction at small slip speed, so contacts split across MPI ranks agree with a single rank |

Moving-body kinematics and the restitution of a wall collision are checked in @ref validation_moving_kinematics.

## Wall treatment

| Option | Effect |
| :--- | :--- |
| `ib_second_order_vel`, `ib_ip_min_dist` | linear ghost-velocity extrapolation; minimum image-point distance |
| `ib_ip_interp` | 2 (default): triangular-shaped-cloud image-point weights; 1: inverse-distance weights |
| `ib_wall_order` | 2 (default): two-probe quadratic wall-normal ghost velocity at no-slip walls; 1: the wall value |
| `ib_slip_ccst`, `ib_uncover_fill` | slip-wall ghost state, fill of cells a moving body uncovers |
| `weno_Re_flux`, `weno_Re_flux_compact`, `ib_visc_compact` | the face-normal viscous gradient as a face difference and the compact velocity gradient on the viscous faces within two cells of a body (both on by default) |
| `ib_mass_relax` | returns the spurious gas mass of a body over about N steps; the default resolves at start-up (see the parameter entry) |

`ib_ip_interp = 2` and `ib_wall_order = 2` are the defaults (both resolve to 1 with `ib_second_order_vel`). Set them to 1 for the earlier behaviour. `weno_Re_flux_compact` is on by default, as is `ib_visc_compact` with `weno_Re_flux` (set it to F for the earlier gradient). `ib_mass_relax` resolves at start-up from whether a body moves. The other options default to off.
Drag and Nusselt number of a cylinder: @ref validation_cyl_drag_nu. Interpolation compared with an exact conduction solution: @ref validation_tsc_annulus. Slip walls (mass budget, exact vortex, known failures): @ref validation_slip_walls. Lumped cooling and the wall conduction column: @ref validation_wall_thermal.

## Surface injection

| Option | Effect |
| :--- | :--- |
| `v_blow` | wall-normal blowing speed out of a slip or no-slip body; `burn_rate_exp`, `burn_rate_pref` couple it to the pressure |
| `inj_fluid`, `inj_rho` | without chemistry, the fluid (gas or liquid) injected and its density (5- and 6-equation models) |
| `inj_species` | with chemistry, the species injected |
| `inj_radius`, `inj_center` | restricts blowing and injection to a port: the surface within `inj_radius` of the axis from the centroid through `inj_center` |
| `inj_profile`, `inj_swirl` | the port's speed profile (uniform, parabolic, power law) and swirl (3D) |
| `inj_tau` | with `ib_flux_wall`, the relaxation time of the control that holds a port's mass flow at \f$\rho_{inj} v_{blow} A\f$ |

Examples: `examples/2D_ibm_burning_grain`, `examples/2D_ibm_flameholder`, `examples/2D_ibm_liquid_injector`, `examples/2D_ibm_cavity_flameholder` (two H2 ports in a cavity under a hot O2/Ar crossflow, with chemistry), `examples/2D_ibm_cavity_sidewall_ports` (the same, with the ports in the cavity side walls facing each other), `examples/2D_ibm_cavity_injectors` (the same cavity without chemistry, three fluids, and a water jet on the upstream wall; every port held at its mass flow by `inj_tau`).

## Heat transfer and chemistry

`thermal_bc` selects the wall condition: zero-gradient (0), prescribed `Twall` (1), reacting-surface energy balance with optional radiation (2), lumped solid with an evolving temperature (3). With chemistry, `thermal_layer` initializes the gas around a circle or sphere for modes 1–3. In mode 2, `Twall` sets the initial gas profile when `thermal_layer > 0`, and the surface energy balance determines the surface temperature during integration.
`wall_column` adds a sub-grid conduction column to a fixed isothermal circle or sphere, and `ib_flux_wall` sets the face fluxes of a reacting wall from its surface solve.
Examples: `examples/2D_ibm_lumped_wall`, `examples/2D_ibm_wall_mass_budget`, `examples/2D_ibm_conduction_annulus`.

## Output and restart

- `ib_force_wrt` writes `ib_forces.dat` ([force history](@ref sec-ib-force-history)), `ib_heat_wrt` writes `ib_heat.dat` ([heat history](@ref sec-ib-heat-history)) and `ib_surface_wrt` writes surface-point records for a chemistry run.
- `ib_state_wrt` writes the IB state as a point mesh in post-processing.
- The IB state is saved under `restart_data/` (`ib_state_*.dat`; the conduction temperature of ghost points in `ib_tcond_<step>.dat`).
