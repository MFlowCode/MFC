@page amr Adaptive Mesh Refinement

> AMR is off by default (`amr = F`). The case validator rejects unsupported combinations by name.

## Overview

AMR adds refined rectangular blocks on top of the base grid (level 0) where the flow needs resolution, such as at
shocks, interfaces, wakes and bodies. The ordinary solver advances the base grid. Refined blocks run the same solver on
their own grids, nested up to `amr_max_level` levels at `amr_ref_ratio`:1 per level.

For `amr_regrid_int > 0`, the blocks are rebuilt around the cells where the density gradient exceeds `amr_tag_eps`. A
fresh run rebuilds them once per level before the first step such that they start on the initial features. The blocks
are then rebuilt every `amr_regrid_int` steps. For `amr_regrid_int = 0`, a single block stays at
`amr_block_beg`..`amr_block_end`. When `amr_max_level > 1` in this case, each deeper level adds one block that is inset
on each side by a quarter of its parent's extent (at least the stencil margin). Since the insets ignore immersed bodies,
static nesting with `ib` stops at `amr_max_level = 2`.

On a fresh run, the blocks start from `patch_icpp` evaluated at their own cell centers, as on a uniform grid at that
resolution; a smoothed patch (`smoothen`) keeps its level-0 interface width on every
level, so the levels agree at a block face. If the patches alone do not reproduce the level-0 data, the simulation prints a note and the blocks start
from data interpolated from level 0. Hard-coded or STL patches, a perturbed or smoothed initial condition and old data
are examples of such cases. Under a block, the run starts from the average of the fine data instead of the level-0 data
that pre_process wrote to the step-0 files. The two differ where a patch varies within a coarse cell. For a smooth
analytic profile sampled at cell centers, the difference is second order in the cell width. An expression that is the
exact cell average (it may use `dx`) agrees on every level.

AMR is implemented in `simulation` (`src/simulation/m_amr*.fpp`). post_process can overlay the blocks. Internals:
@subpage amr_implementation.

## Algorithm {#amr-algorithm}

- **Tagging and clustering.** A coarse cell is tagged when its normalized density jump exceeds `amr_tag_eps`
  (`amr_tag_abs = T` uses the absolute jump instead). `amr_tag_var` tags on the volume fraction of fluid 1, the velocity
  magnitude, the pressure, the temperature or a species mass fraction (`amr_tag_species`) instead of the density. These
  variables serve interfaces, shear layers, pressure waves and flames with no density jump. For the vorticity
  (`amr_tag_var = 5`), which is not a jump, a cell is tagged regardless of `amr_tag_abs` when its vorticity magnitude
  times its cell size `dx` exceeds `amr_tag_eps`. This product, which uses central velocity differences, is a velocity
  that halves per level for a resolved vortex. Berger-Rigoutsos bisection clusters the tags into boxes that have a tag
  efficiency of at least `amr_cluster_eff` and are at least `amr_blocking_factor` cells wide. Each box is padded by
  `amr_buf` cells and capped at `amr_max_grid_size` cells per dimension. Levels nest properly (a level-2 box lies inside
  one level-1 box). Clusters span parent seams and are cut at them (see @ref amr-limitations).
- **Prolongation.** New blocks and fine ghost cells are filled from the parent level by conservative minmod-limited
  linear interpolation (`amr_prolong = 1`) or conservative quartic interpolation (`amr_prolong = 2`). The quartic fill
  falls back to limited linear wherever it would give non-positive density or internal energy and in a cell whose
  children would leave the range of the neighbouring coarse averages. The range is widened only where the second
  differences share a sign, namely at a smooth local extremum and next to one. As a result, a smooth extremum keeps
  the quartic, a steep monotone front stays monotone and an overshoot next to a front is not amplified. In a new
  block, a parent cell whose linear children still include a non-positive density or internal energy gives all of them
  its own state, which keeps the fill conservative. Volume fractions are clamped to [0, 1] with the clamped amount moved
  into the last fluid, so new cells and ghosts keep the parent's sum, and species mass fractions are renormalized to
  `sum(Y) = 1, Y >= 0`. Renormalizing the volume fractions to one in the ghosts hid a coarse sum off one from the fine
  side, and the reflux then grew it where flow entered a block. A block that survives a regrid keeps its own fine solution.
- **Advance.** Lock-step (default): every level takes each step at `dt`. Thus, `dt` must satisfy the finest level's CFL
  limit. For a CFL-based time step (`cfl_adap_dt`, `cfl_const_dt`), each coarse cell takes the limit of the finest cell
  covering it, which makes `dt` decrease where blocks appear. The reported ICFL is also that of the finest level. For a
  fixed `dt`, the run aborts at start-up or after a regrid if `dt` exceeds the finest cells' inviscid limit (ICFL = 1)
  and prints the largest stable `dt`. With regrid on, start-up also aborts if `dt` would exceed that limit were the
  fastest cells refined to `amr_max_level`, such that a run cannot fail on it later. Subcycled (`amr_subcycle = T`):
  each refined level takes `amr_ref_ratio` steps per parent step with ghost cells interpolated in time. In this mode,
  `dt` is the level-0 step and `time_stepper = 2` or `3` is required.
- **Refluxing and restriction.** Flux registers accumulate the fine face fluxes (advective, viscous, capillary,
  diffusive), which replace the coarse fluxes at coarse/fine faces such that mass, momentum and energy are conserved
  across the interface. Since a volume fraction's flux pairs with an \f$\alpha\,\nabla\cdot u\f$ source on the same
  faces, the registers also hold the face velocity and the reflux of the volume fractions corrects both. Uniform
  \f$\alpha\f$ stays uniform and a material interface on a block face keeps pressure and velocity equilibrium (HLLC, HLL
  with `hll_u_interface` and LF, with two or more fluids). The same correction covers the `alt_soundspeed`
  \f$K\,\nabla\cdot u\f$ term, the 6-equation internal energies' \f$\alpha_k p\,\nabla\cdot u\f$, the surface-tension
  colour function's \f$c\,\nabla\cdot u\f$, and HLL Method 1, whose per-fluid interface volume fractions the registers
  also hold. The capillary momentum correction is spread over each block face (see the surface-tension row
  below). Each covered coarse cell is then set to the average of its fine children.

## Conservation and accuracy {#amr-conservation}

Conservation across coarse/fine faces holds to round-off for single- and multi-fluid, viscous and chemistry cases. A
uniform state also stays uniform with regrid on. Interiors keep the WENO order. The coarse/fine ghost fill is second
order (linear) or fifth order (quartic). For a smooth wave crossing a static block, the measured global L2 rate is 2.5
with the linear fill and 5 with the quartic fill (as for WENO5 on a uniform grid). In the linear case, the second-order
ghost values leave a second-order error in the few cells at each interface. The `Convergence -> 1D -> AMR` tests track
these rates. With the blocks following the wave (regrid every 10 steps), the rate is about 2 (linear) and 4
(quartic) at both ratios. The quartic fill at ratio 4 reproduces the parent average over its four children exactly, and
its error at 128 cells is 1/35 of the linear fill's. Where a composition jump (two gases of different molar mass at one pressure) crosses a block edge, the
ghost fill of the coarse jump gives the edge cells over the jump a velocity across the edge. The uniform grid does not
have this velocity. In the H2/air diffusion check of
`Convergence -> amr_check -> 2D -> immersed body -> chemistry diffusion`, with or without the body and wherever the jump
sits along the edge, these cells have 8e-5 kg/(m^2 s) of y-momentum after one step. That check reports it as 1.3 only
because the body's flow sets the y-momentum scale (3e-4). Without the body, the scale is 1. The cells a few cells in
match the uniform grid to round-off. Results do not depend on message timing and, when `amr_max_grid_size` is set, agree
across rank counts to round-off. For `amr_max_grid_size = 0`, the block size cap and therefore the box set depend on the
decomposition.

## Parallelism {#amr-parallel}

One rank owns each block whole. The owners come from a cost-weighted space-filling-curve cut over the blocks that is
recomputed at every regrid, where the cost is one per coarse cell plus `K_ib` per immersed-boundary cell. The setting
`amr_place_owner = T` instead places each block on the rank that owns most of the coarse cells under it up to a load of
5% above the mean, which cuts communication. Either way, a block under an immersed body goes to the rank whose coarse
cells hold the body's center, since a rank keeps only the bodies within `ib_neighborhood_radius` rank hops. A block may
straddle rank boundaries, in which case its coarse-side coupling moves point-to-point between the owner and the ranks it
overlaps. Because all exchanges are posted in a fixed
order, runs are deterministic.

On GPUs, every block array is device-resident. A rank advances its blocks of equal level in batches stacked along the
last dimension with one solver call per batch, which is why AMR needs a uniform grid (2D axisymmetric runs, whose axis cell is half-width, do not batch). Unless they are set
explicitly, the toolchain enables `amr_device_pack` (fused exchange kernels) and, under dynamic regrid with one refined
level, sets `amr_snap = min(2, amr_buf - 2)` (regrid hysteresis).

`rank_time_wrt = T` prints a per-phase time budget of the AMR step and the block-balance report. At the end of the run,
it also prints the memory that each group of AMR arrays holds per rank (`[amr-mem]`: block store, advance scratch,
coarse patches, flux registers, the fine IB ghost-point park, and the per-slot IB marker park). Since every
block's store column is sized to the block size cap (`amr_max_grid_size`, or the rank-derived cap) plus ghost layers,
the report also gives that column's size. For each level, the report gives the most blocks any rank held over the run,
their store and how much of its column a block's interior fills (min, mean, max). This fraction is below 1 even at the
cap because the column includes the ghost layers. Each level's row also splits its store into the ghost-layer part and
gives its flux registers (one register slot per block). GPU builds add one line with the device and host totals, where
every group is device-resident and keeps a host mirror.

## Supported physics {#amr-physics}

Required: `model_eqns = 2` or `3`, `time_stepper = 1`, `2` or `3`, WENO or MUSCL (`recon_type = 1` or `2`) or IGR, a uniform Cartesian, 2D axisymmetric or 3D cylindrical grid, and
`mpp_lim = T` when `num_fluids > 1`.

| Feature | Status |
| :--- | :--- |
| Single- and multi-fluid Euler, 6-equation model | Supported |
| Viscous (`weno_Re_flux` with or without `weno_Re_flux_compact`), Fourier heat conduction (`k_therm`), hypoelastic (with continuum damage), body forces | Supported |
| Chemistry (reactions, diffusion) | Supported; with `chem_params%%reaction_substeps > 0` each block takes the split reaction at the end of the step, before the fold |
| Immersed boundaries (fixed, prescribed or force-driven motion, STL included; adiabatic, isothermal, energy-balance (`thermal_bc = 2`) or lumped (`thermal_bc = 3`) walls (`thermal_layer` optional only for `thermal_bc` of 1, 2 or 3), reacting (`surface_reaction`) or not; `ib_flux_wall` on static blocks (`amr_regrid_int = 0`) without `inj_tau`, `ib_surface_wrt`, `ib_heat_wrt` or `thermal_bc = 3`; `ib_surface_wrt` and `ib_heat_wrt` with fixed bodies; `wall_column` on static blocks (`amr_regrid_int = 0`); not `ib_mass_relax` with a reacting body) | Supported; each block evaluates `thermal_layer` on its own cells and lays out its own `ib_flux_wall` wall fields; each block's ghosts carry their own wall columns, advanced per fine (sub)step and saved per level for restart, with the `WCOL` limit taken over every level; blocks always contain each body; moving bodies run lock-step or subcycled (each fine stage sets the pose at its own time; a particle cloud subcycles with `moving_ibm = 1`, lock-step only when force-driven; a force-driven body's step impulse then takes the fine faces in place of the covered coarse ones, as the reflux does for the fluid); with `amr_max_level > 1` moving bodies need `amr_regrid_int > 0`; forces and torques are summed on the finest level covering each face (the written forces: the coarse grid only with `amr_subcycle`); `ib_mass_relax` and `ib_uncover_fill` act on the composite grid (each face, swept cell and shell cell on the finest level covering it, so the gas mass less the bank stays constant to round-off), the default `ib_mass_relax = -1` resolves as on a uniform grid, and with `amr_subcycle` the relaxation counts coarse steps; the lumped wall and `ib_heat_wrt` take each face's heat and mass, and their surface area and gasification rate, on the finest level covering it, and `ib_surface_wrt` writes each block's ghost points after the coarse ones not under a block |
| Lagrangian bubbles | Supported. Lock-step with `amr_max_level = 1`, fixed `dt` (not `adap_dt`) and Cartesian coordinates: each bubble is advanced and smeared by the block whose interior holds its position at the step start (the base grid outside the blocks), with that level's kernel width; a kernel cut by a block face folds its part outside the block onto the base grid, and base-grid kernels reach the block cells by injection, both keeping the integral of beta dV; a kernel reaching a neighbour block reaches it through the base grid the same way. A kernel may not leave its block's ghost shell within a step. Otherwise (subcycled, deeper levels, `adap_dt`) the cloud stays on the base grid and blocks are kept clear of it |
| Lagrangian particles (`particles_lagrange`) | Supported. As the bubbles, also without `added_mass_force` and four-way coupling: each particle's force is projected on its own level and the part outside its block is folded onto the base grid, so the momentum and energy exchange stays conservative to round-off. Otherwise the particles stay on the base grid (blocks are kept clear of their kernel and stencils) |
| Acoustic sources | Supported on every level, with supports anywhere relative to the blocks: the kernel's width is set by the base-grid cell on all levels and each level deposits the kernel's cell average, so the forcing is continuous across block faces and a coarse cell's weight is the mean of its children's; the source is a volume term (no reflux). A uniform run reproduces it with `acoustic(i)%%support_width` set to the base-grid width in its own cells (`amr_check` does this) |
| Body forces (`bf_x/y/z`, `bf_spatial_support`) | Supported; the source is evaluated on each block's own grid |
| Mean pressure gradient and bulk-flux / bulk-temperature controllers (`mean_dpdx`, `mean_mflux`, `mean_qdot`, `mean_temp`, `mean_temp_wall`) | Supported, `mean_temp_wall` included (each block's source reads its own temperatures); each block zeroes the sources in its own solid cells; the controllers measure level 0 after the fold (exact for the mass flux, second order for the temperature) and apply one uniform source on every level |
| MHD / RMHD | 1D only |
| IGR | Single-rank, lock-step or subcycled (the fine sigma seed blends the coarse sigma of stage times 0 and 1); coarse/fine conservation is truncation-order |
| Synthetic turbulence forcing | Supported; evaluated on each block's own grid |
| Phase change (`relax`) | Supported; each block is relaxed at the end of the step, then restricted |
| Condensed-phase burn (`reactive_burn`) | Supported; with `rburn%%substeps > 0` each block takes the split burn at the end of the step, before the fold |
| Surface tension | Any number of levels; the capillary flux is refluxed, so mass, momentum and energy are conserved across block faces also without `viscous`, and tiles share their seam corners, which the capillary gradient reads. Where a block face cuts the interface, the fine and coarse capillary stresses differ cell by cell along the face by more than the net capillary force, while their sums over the face nearly agree; the reflux therefore hands the outside cells the face's summed capillary momentum correction (over each rank's part of the face) in proportion to their own capillary flux, which keeps the coarse stress profile (and so the coarse cells' balance with the pressure) and conserves momentum to round-off. Spurious currents in the three coarse cells beside the block (max\f$\vert u\vert\f$, time-averaged): Laplace-jump drop (`examples/2D_laplace_pressure_jump`, `smooth_coeff = 0.3`, interface three cells wide, \f$t \le 0.1\f$) 0.0025 on a 50^2 base and 0.0028 on 100^2, against 0.0043 and 0.0051 on the uniform base grid (cell-by-cell reflux: 0.015 and 0.032); static droplet with a block face through its center (\f$\sigma = 0.05\f$, radius 0.2, \f$t \le 1\f$) 0.15 on 48^2 and 0.059 on 96^2, against 0.072 and 0.048 (cell-by-cell: 0.33 and 0.55); over \f$t \le 0.25\f$, 0.092, 0.067 and 0.077 on 48^2, 96^2 and 192^2, against 0.088, 0.066 and 0.067. The remaining excess comes from block faces in the interface's diffuse tail, where the two sums differ (over \f$t \le 1\f$: 2.1 times the uniform grid's on 48^2, 1.2 times on 96^2) |
| Euler-Euler bubbles (`bubbles_euler`) | Single fluid, polytropic or not, with `adv_n`, `polydisperse` or `qbmm`; not with `adap_dt`, immersed bodies or `amr_prolong = 2`; the bubble variables (the QBMM moments included) are prolonged, restricted and refluxed like the others |
| QBMM | Supported (see Euler-Euler bubbles); with `polytropic = F` each block carries the node values `pb`/`mv` after its conserved variables: prolonged limited-linear, restricted as the mean of the children, never refluxed; fine blocks fill them from their own moments at the start, as pre_process does |
| Riemann-extrapolation boundaries (`bc = -4`) | Supported, `null_weights` included (a fine frame on such a face applies the same edit to its own edge weights) except with `cyl_coord` |
| Characteristic boundaries (`bc = -5` to `-12`, GRCBC included) | Supported; a block resting on such a face applies them there at its own resolution (its characteristic coefficients and GRCBC relaxation lengths are taken from its own spacing) |
| Blocks on domain faces (`bc = -2` to `-12`, `-15`, `-16`, `-17`) | A block may rest on a reflective, extrapolation, Riemann-extrapolation, characteristic, slip-wall, no-slip-wall (moving or isothermal included) or Dirichlet face (`amr_block_beg(d) = 0` or `amr_block_end(d) = m`, `n`, `p`; a regridded box within `buff_size` cells of the face is extended to it, on every level), so a symmetry plane can cut through the refined region and a quarter or half domain replaces the full one. The face is not a coarse-fine interface: the fine advance fills the block's ghosts there from its own cells with the solver's boundary routine, as on a uniform grid at the block's resolution, and the coarse conserved ghost layers past the face are filled to match (mirror with the normal momentum negated; a wall's velocity reflected about the wall velocity, the energy carrying the new kinetic energy; Dirichlet's boundary data, its velocity ramped; otherwise the boundary row repeated) so the ghost fill of the block's other faces prolongs from them. There is no reflux on such a face. Cartesian grids, and the axial faces (`x`) of cylindrical ones; not with IGR, surface tension, hypoelasticity, QBMM, Lagrangian bubbles, immersed bodies, chemistry, MHD or relativity, whose ghost fill carries more than the conserved state, nor with `amr_prolong = 2` and `weno_order = 3`, whose coarse patch reaches past the face further than the `buff_size` ghost layers (blocks then stay `buff_size` cells off the faces). A Dirichlet face's boundary data is gathered over the whole face at startup, and a fine block reads the level-0 value under each of its boundary cells; not with per-cell boundary patches (`num_bc_patches > 0`). A block on such a face advances alone, not in a batch. Periodic dimensions keep blocks `buff_size` cells inside (across the wrap, the coarse-fine faces of the tiles a long block is cut into would pair through it, which the seams and the reflux do not). `amr_check` measures its core from the coarse-fine edges only, so it covers the cells next to such a face |
| 2D axisymmetric (`cyl_coord = T`, `p = 0`) | Supported on any number of levels, `amr_prolong = 1` or `2`, `model_eqns = 2`, inviscid or viscous, lock-step or subcycled, static or regridded blocks; not with `alt_soundspeed`, chemistry, immersed boundaries, Lagrangian bubbles, hypoelasticity or acoustic sources. Blocks may rest on the axis (a regridded block within `buff_size` cells of it is extended to it, on every level). Each fine cell bisects its parent, so the axis cell's children span \f$[0, h/2]\f$ and \f$[h/2, h]\f$, and its level-\f$L\f$ descendants are the half-width axis cell of a grid \f$2^L\f$ times finer. Restriction, prolongation and the ghost fill are weighted by the cell volume \f$r\,\Delta r\f$. The quartic fill (`amr_prolong = 2`) interpolates \f$r\,q\f$ radially and divides by the child's centroid radius where its five rows have equal widths, and is limited linear about the volume centroid nearer the axis. The reflux uses the face radii for the continuity, axial-momentum, energy and species fluxes, so their \f$r\,\Delta r\f$-weighted totals are conserved to round-off. With surface tension, a block's axis rows run the axis-row capillary terms on their own radii, and the capillary flux is refluxed area-weighted; those axis-row terms are not conservative on a uniform grid either. The radial-momentum reflux leaves out the pressure part of its \f$p/r\f$ source, and that momentum is not conserved anyway. `amr_check`, single-level in every geometry, needs an annulus, because the half-width axis cell keeps a uniform fine grid from nesting the base grid |
| 3D cylindrical (`cyl_coord = T`, `p > 0`) | Supported on one refined level (`amr_max_level = 1`), `amr_prolong = 1` or `2`, `model_eqns = 2`, inviscid, lock-step or subcycled, static or regridded blocks, with a periodic azimuth (`bc_z%%beg = bc_z%%end = -1`) and the axis condition `bc_y%%beg = -14`; not with surface tension, viscosity or heat conduction, nor the features 2D axisymmetric AMR rejects. Every block spans the whole azimuth (`amr_block_beg(3) = 0`, `amr_block_end(3) = p`; regridding tags a column at any \f$\theta\f$ and widens its boxes to the azimuth), so the periodic \f$\theta\f$ seam and the \f$\theta+\pi\f$ partner of the axis ghosts lie inside the block, a block's \f$\theta\f$ ghosts are its own periodic images, and blocks have no \f$\theta\f$ faces to reflux. A rank holds the whole azimuth already (`num_procs_z = 1`), and the solver scratch is sized for a block's `amr_ref_ratio`\f$(p+1)\f$ fine azimuthal cells. The coarse ghost layers a block's patch reads are filled as the periodic images in \f$\theta\f$ and, below the axis, as the rows above at \f$\theta+\pi\f$ with the radial and azimuthal momentum negated. Restriction, prolongation and the reflux are weighted by \f$r\,\Delta r\,\Delta\theta\f$, so the weighted mass, axial momentum and energy are conserved to round-off. A fine block filters its rings azimuthally as level 0 does, by global fine ring index: rings \f$j\f$ below `amr_ref_ratio`\f$\,\f$(`fourier_rings`\f$+1)\f$ (the radius level 0 filters) keep \f$\min(\lfloor 2\pi j\rfloor, P/2+1)\f$ modes of the block's \f$P\f$ azimuthal cells (3 on ring 0), by a direct real-space convolution. The time-step limit over a refined cell takes each fine ring's own (filtered) azimuthal width, not the coarse width over `amr_ref_ratio` |
| Stretched grids | Not supported |

## Parameters {#amr-parameters}

Full descriptions: @ref case.

| Parameter | Default | Description |
| :--- | :---: | :--- |
| `amr` | F | Enable AMR |
| `amr_block_beg(i)`, `amr_block_end(i)` | 0 | Initial block, level-0 cell indices (inclusive) |
| `amr_regrid_int` | 0 | Steps between regrids; 0 keeps the initial block |
| `amr_tag_eps` | 0.1 | Tagging threshold on the normalized density jump (> 0 with regrid) |
| `amr_tag_abs` | F | Tag on the absolute jump; `amr_tag_eps` then has the units of the tagged variable |
| `amr_tag_var` | 1 | Tagged variable: 1 total density, 2 volume fraction of fluid 1, 3 velocity magnitude (needs `amr_tag_abs`), 4 pressure (not with relativity), 5 vorticity (magnitude times the cell size against `amr_tag_eps`; 2D/3D), 6 temperature (chemistry), 7 mass fraction of species `amr_tag_species` (chemistry, needs `amr_tag_abs`) |
| `amr_tag_species` | 1 | Species index tagged by `amr_tag_var = 7` |
| `amr_buf` | 3 | Padding around tagged cells, coarse cells (>= 1 with regrid) |
| `amr_cluster_eff` | 0.7 | Minimum tag efficiency of a clustered box |
| `amr_blocking_factor` | 4 | Minimum box width, coarse cells |
| `amr_max_grid_size` | 0 | Maximum box width, coarse cells; 0 derives it from the decomposition (and, on several ranks, tiles regrid boxes smaller, not below 16, until there is one per rank) |
| `amr_max_blocks` | 1024 | Maximum number of blocks |
| `amr_max_level` | 1 | Number of refined levels |
| `amr_ref_ratio` | 2 | Refinement ratio, 2 or 4 |
| `amr_subcycle` | F | Subcycle refined levels in time (`amr_ref_ratio` substeps per parent step, any depth) |
| `amr_prolong` | 1 | 1: limited linear, 2: quartic |
| `amr_place_owner` | F | Owner-aware block placement |
| `amr_snap` | 0 | Regrid hysteresis, coarse cells (<= `amr_buf - 2`; one refined level only under regrid) |
| `amr_device_pack` | F | Fused device pack/unpack of the coarse-patch exchange |

## Example {#amr-example}

```python
# 2D shock tracking: one refined level, regrid every 5 steps
"amr": "T",
"amr_block_beg(1)": 48, "amr_block_end(1)": 79,
"amr_block_beg(2)": 48, "amr_block_end(2)": 79,
"amr_regrid_int": 5,
"amr_tag_eps": 0.05,
"amr_buf": 3,
"amr_max_grid_size": 32,
```

Complete cases: `examples/2D_amr_droplet` (a tracked interface), `examples/2D_amr_blast_multilevel` (two refined
levels), `examples/2D_amr_ibm_cylinder` (an immersed body), `examples/2D_amr_cylinder_wake` (a viscous wake, drag and St), `examples/3D_amr_blast` (3D, subcycled) and
`examples/1D_amr_reactive_shocktube` (chemistry: the blocks follow a reacting front tagged on temperature).

## When AMR pays {#amr-payoff}

AMR costs more per cell than a uniform grid. It runs extra kernels for ghost fills, flux registers and restriction, plus
the regrids. On a GPU, it pays only when the grid it replaces is large enough that the cell count, and not that fixed
cost, sets the time per step.

The table below compares `examples/2D_amr_droplet` with one refined level to the same case on a uniform grid at the fine
resolution. The runs use one MI250X GCD (amdflang, OpenMP offload). Time is the wall time of the step loop to the same
physical time. For ratios below 1, the AMR run is faster.

| Base grid | Uniform fine grid | Fine cells held by AMR | Lock-step / uniform fine | Subcycled / uniform fine |
| :--- | :--- | ---: | ---: | ---: |
| 128^2 | 256^2 (0.07 M cells) | 11% | 2.49 | 1.77 |
| 512^2 | 1024^2 (1.0 M cells) | 7% | 1.49 | 1.04 |
| 2048^2 | 4096^2 (16.8 M cells) | 6% | 0.51 | 0.32 |

The last row runs 400 fine steps. A 3D spherical blast (`examples/3D_amr_blast`) was run to t = 0.1875 from a 64^3 base
and compared to a uniform 128^3 grid. The blocks held 54% of the fine cells. The lock-step and subcycled runs took 1.17
and 0.87 times the time of the uniform run, respectively.

On CPUs, the cost per cell is higher and the fixed cost matters less. Thus, AMR pays at every size measured. The table
below gives the same droplet cases on 8 MPI ranks of one Frontier node (amdflang, CPU), relative to the uniform fine
grid.

| Base grid | Uniform fine grid | Lock-step / uniform fine | Subcycled / uniform fine |
| :--- | :--- | ---: | ---: |
| 128^2 | 256^2 | 0.54 | 0.37 |
| 512^2 | 1024^2 | 0.41 | 0.27 |
| 2048^2 | 4096^2 | 0.36 | 0.22 |

The table below gives a 2D viscous cylinder wake (`examples/2D_amr_cylinder_wake`) at Re 100 and Mach 0.2 with 16 cells
per diameter and a static block over the body and near wake. The variants, which are edits at the top of `case.py`, were
run to 130 D/U on one MI250X GCD. The times are whole-run wall times.

| Domain | Uniform fine grid | Fine cells held by AMR | Lock-step / uniform fine | Subcycled / uniform fine | Uniform coarse / uniform fine |
| :--- | :--- | ---: | ---: | ---: | ---: |
| 24 D x 16 D | 768 x 512 (0.39 M cells) | 9.8% | 1.94 | 1.37 | 0.38 |
| 36 D x 32 D | 1152 x 1024 (1.18 M cells) | 3.3% | 1.40 | 0.98 | 0.29 |

On the larger domain, the lock-step run matches the uniform fine grid's mean drag coefficient and Strouhal number to
0.03%. The uniform coarse grid is off by -0.1% and -1.6%. The subcycled run's St matches as well. Its drag is not
comparable (forces on coarse faces only).

The 3D Sedov blast of `examples/3D_amr_sedov_cost` measures accuracy against cost. It deposits a Gaussian of energy at
the center of a periodic unit box and runs to t = 0.08 at CFL 0.3 with WENO5, HLL and SSP-RK3. Its `analyze.py` gives
the L1 error of the density, averaged onto 64^3 cells, relative to the exact solution's L1 deviation from the ambient.
The runs use 8 MI250X GCDs (one node), and cost is the step loop's time in GPU-seconds. An AMR run on N^3 compares with
the uniform run on (2N)^3. HLLC carbuncles on this grid-aligned shock at 256^3 + 1 level and at 512^3, so the runs use
HLL.

The same problem was also run in AMReX CNS, PeleC and AthenaK, with the versions and builds of
[the scaling comparison](#amr-scaling-codes), each with its own CFL 0.3 time step and the closest settings each code
offers: tag 0.05, buffer 2, blocking factor 8, max grid 64, regrid every 4 steps. These details differ:
- **PeleC** ran 256^3 + 1 with GPU-aware MPI off, since with it on, a regrid faulted.
- **AthenaK** runs lock-step on 16^3 meshblocks with a 1-cell buffer.
- **Cost** is each code's own time-step timer.

| Code (scheme) | AMR 128^3 + 1 | Uniform 256^3 | AMR 256^3 + 1 | Uniform 512^3 |
| :--- | ---: | ---: | ---: | ---: |
| MFC subcycled (WENO5, HLL, RK3) | 0.098, 323 | 0.105, 370 | 0.059, 2193 | 0.060, 4419 |
| MFC lock-step | 0.098, 470 | | 0.059, 2852 | |
| AMReX CNS subcycled (PLM, RK2) | 0.109, 125 | 0.108, 120 | 0.061, 852 | 0.060, 1846 |
| PeleC subcycled (PLM, Godunov) | 0.149, 223 | 0.150, 397 | 0.081, 2492 | 0.081, 5332 |
| AthenaK lock-step (PLM, HLLC, RK2) | 0.118, 318 | 0.117, 286 | 0.069, 1300 | 0.069, 4216 |

Each cell gives the error, then the GPU-seconds. At the finer pair, every code's AMR run matches the uniform run's
error at a third to a half of its cost: 2.0 times cheaper in MFC, 2.2 in CNS, 2.1 in PeleC and 3.2 in AthenaK. At the
coarser pair, AMR is 1.1 times cheaper in MFC and 1.8 times cheaper in PeleC, about even in CNS, and 1.1 times more
expensive in AthenaK. MFC and CNS have nearly the same error on each grid, but MFC's WENO5 and RK3 cost more per cell
than CNS's PLM and RK2. At an error near 0.06, CNS is 2.6 times cheaper than MFC.

A second level (`--levels 2`) on 128^3 reaches the same 512^3 finest resolution. Subcycled, it gives an error of 0.053
in 2426 GPU-seconds, lower than the uniform 512^3 run's 0.060 at 1.8 times less cost, and close to the cost of
256^3 + 1 level (2218 GPU-seconds in the same job). Lock-step takes 3050 GPU-seconds for the same error.

- **Size.** On a GPU, AMR breaks even near a million cells on the grid it replaces (the subcycled droplet at 1.0 M
  cells, 1.04) and pays well above that size (0.32 at 16.8 M). Below that size, run the uniform grid. A GPU advances
  those cells at little extra cost. On CPUs, AMR paid off from the smallest case above.
- **Coverage.** The smaller the part of the fine grid the blocks hold, the sooner AMR pays. The subcycled run of the
  wake, whose blocks hold 3.3% of a 1.2 M-cell grid, breaks even (0.98). For the blast, whose blocks hold 54% of a
  2.1 M-cell grid, only the subcycled run is faster than the uniform one.
- **Subcycling.** `amr_subcycle = T` took 23% to 39% less time than lock-step in every case above.
- **Accuracy.** In the droplet runs, the AMR solution reproduces the uniform fine one, from which its L1 density
  difference at the 512^2 base is 6.1e-8, compared to 5.0e-4 for the uniform 512^2 grid. The blocks cover the interface
  from the first step and start from the patches evaluated at the fine resolution. For an integral quantity, check the
  coarse grid first. In the wake, the coarse grid already has the drag to 0.1%. Refinement buys the 1.6% in St.

## Scaling to many GPUs {#amr-scaling}

`examples/3D_amr_blast_lattice` is a weak-scaling benchmark. The domain is a periodic box of unit cubes, one per rank,
each with 200^3 coarse cells and a pressure pulse at its center. One refined level follows the spherical shocks with a
regrid every 20 steps, so each rank holds the same work at every rank count. `--gpus` sets the box and `--mode` picks
subcycled, lock-step or uniform (no AMR):

```shell
./mfc.sh run examples/3D_amr_blast_lattice/case.py -t pre_process simulation -N 64 -n 8 --case-optimization -- --gpus 512 --mode sub
```

The table gives the step-loop time of 240 coarse steps on Frontier (MI250X GCDs, one rank each; AMD flang 24.0.0 from
AFAR 24.4.0, OpenMP offload, `--case-optimization`; Cray MPICH 9.1.0, GPU-aware), and the time of the restart save
after it. Each entry is one run. The level-1 block count is that of the subcycled run. Lock-step runs take the fine
`dt` (2e-4 against 4e-4), so their 240 steps reach t = 0.048, half the simulated time of the other columns (t = 0.096):
compare lock-step times with each other, not across columns.

| GCDs | Level-1 blocks | Subcycled | Lock-step | Uniform (no AMR) | Subcycled save |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 512 | 13,824 | 119 s | 42 s | 23 s | 24 s |
| 2048 | 55,296 | 124 s | 44 s | 23 s | 27 s |
| 4096 | 110,592 | 129 s | 47 s | 23 s | 35 s |
| 8192 | 221,184 | 138 s | 49 s | 23 s | 51 s |
| 16384 | 442,368 | 153 s | 54 s | 23 s | 90 s |

The uniform grid scales flat. From 512 to 8192 GCDs, the subcycled and lock-step step loops grow 1.16 and 1.17 times,
and to 16,384 GCDs 1.28 and 1.29 times. The fine-level right-hand side stays flat (subcycled: 80 s to 81 s at both),
and most of the growth is regrid, from 4.4 s to 19 s at 8192 GCDs and 32 s at 16,384, with the coarse step from 26 s to
30 s. Within regrid, the clusterer's bisection and merge grow most (8.0 s and 4.2 s at 8192 GCDs, 12 s and 8.8 s at
16,384): each rank runs them over the whole level's tags. Regrid metadata (the global box list, owners and migration
plan) is replicated on every rank, and each regrid step costs O(blocks) per rank. With `parallel_io`, the solver asks
MPI-IO for `striping_factor = -1`, which Cray MPICH reads as striping each new file over all Lustre OSTs (other MPI
libraries ignore it). Without this hint, a site's default layout may put a whole restart file on one OST.

A sweep over the AMR settings on 64 GCDs (subcycled, one setting changed at a time) found the benchmark's settings close to the best
on this case. Relative to the 117 s step loop of the benchmark's settings:
- **Blocking factor** (8 or 32) and **clustering efficiency** (0.7 or 0.95) left the 1,728 blocks and the time unchanged.
- **`amr_max_grid_size` 32** gave 4.6 times the blocks and 31% more time. At 128, the run ran out of device memory,
  since every block's store column is sized to the cap.
- **Regridding** every 10 or 40 steps took 120 s or 107 s.
- **`amr_buf`** 2 or 8 took 107 s or 131 s, with 46% or 57% coverage. These two settings also change the accuracy,
  which this case does not measure.

For strong scaling, the 512-GCD problem (`--gpus 512`) was run on more GCDs. The lattice keeps 512 unit cubes, and
`amr_max_blocks` still grows with `--gpus`:

| GCDs | Subcycled | Lock-step | Uniform (no AMR) |
| ---: | ---: | ---: | ---: |
| 512 | 119 s | 41.9 s | 23.0 s |
| 1024 | 71.7 s | 26.6 s | 14.8 s |
| 2048 | 42.0 s | 19.1 s | 7.86 s |
| 4096 | 33.7 s | 11.5 s | 4.66 s |
| 8192 | 32.4 s | 10.7 s | 3.32 s |

To 2048 GCDs (2 M coarse cells per GCD), the subcycled run's efficiency is 0.71. Beyond that it levels off: at 8192
GCDs the 13,824 level-1 blocks give 1.7 per GCD (the busiest GCD holds 2.4 times the mean), and the seam and halo
exchanges (15 s and 4 s) take as long as the fine right-hand side (18 s). With `amr_max_grid_size = 32` (64,000
blocks), the subcycled run takes 30.0 s at 8192 GCDs and 39.4 s at 4096: smaller blocks balance the right-hand side
but add seam work.

### Comparison with other AMR codes {#amr-scaling-codes}

The same lattice was run in three GPU AMR codes, in the same jobs and on the same nodes as MFC, one rank per GCD.

- **AMReX CNS**: amrex 26.12-8-g169c84666, `Tests/GPU/CNS`. MOL RK2, characteristic PLM, a two-shock approximate Riemann solver.
- **PeleC**: v1.0.0-28-gab9b567 with its bundled amrex 26.11-124. Defaults: unsplit Godunov (`do_mol = 0`), PLM
  (`ppm_type = 0`), gamma-law EOS, no reactions or transport.
- **AthenaK**: v1.0-630-gc5a0d7f9 with Kokkos 4.7.02 (HIP). RK2, PLM, HLLC, a blast-lattice problem generator added
  for this test.

All three build against ROCm 7.0.2 (the AMReX codes with hipcc, AthenaK with the Cray `CC` wrapper) and use Cray
MPICH 9.1.0 with GPU-aware MPI. Each entry is one run. They share MFC's mesh and settings:
- the same domain and 200^3 coarse cells per GCD
- the same fixed `dt`
- the same tag rule: an absolute density jump of 0.008 to a neighbor
- a 4-cell buffer, blocking factor 16, max grid 64, ratio 2
- a regrid every 20 steps

A small patch adds a fixed `dt` to CNS (used here; PeleC has its own), and one to each AMReX code adds a regrid freeze,
which is off here. AthenaK has no subcycling and refines whole 16^3 meshblocks, so it runs lock-step only.

Each time is the code's own timer for 240 coarse steps:
- **AMReX CNS**: TinyProfiler total, max over ranks.
- **PeleC**: `Run time`.
- **AthenaK**: `cpu time used`.
- **MFC**: the step loop.

The three codes' timers include initialization, which is negligible: their uniform 40- and 240-step times extrapolate
to under 0.2 s at zero steps. After the step-220 regrid, the refined level covers 41% of the domain in the subcycled runs
of CNS, PeleC and MFC. In the lock-step runs, at half the simulated time, it covers 22% in CNS and PeleC, 20% in MFC and 15% in AthenaK.

The schemes differ in cost per cell. On the uniform grid, MFC (WENO5, HLLC, SSP-RK3) takes 23 s against 10 s for CNS
(RK2), so the table also gives each AMR time as a multiple of the same code's uniform time for the same simulated time:
the full uniform time for subcycled runs, and half of it for lock-step runs, which reach t = 0.048.

| Run | GCDs | MFC | AMReX CNS | PeleC | AthenaK |
| :--- | ---: | ---: | ---: | ---: | ---: |
| Uniform | 512 | 23.0 s | 10.3 s | 33.0 s | 22.8 s |
| Uniform | 8192 | 23.2 s | 11.8 s | 33.5 s | 22.6 s |
| Subcycled | 512 | 119 s (5.2x) | 62.0 s (6.0x) | 158 s (4.8x) | - |
| Subcycled | 2048 | 124 s (5.4x) | 67.0 s (6.4x) | 168 s (4.4x) | - |
| Subcycled | 4096 | 129 s (5.6x) | 73.6 s (7.1x) | 180 s (5.4x) | - |
| Subcycled | 8192 | 138 s (6.0x) | 89.1 s (7.6x) | 211 s (6.3x) | - |
| Lock-step | 512 | 41.9 s (3.6x) | 24.2 s (4.7x) | 62.7 s (3.8x) | 51.8 s (4.6x) |
| Lock-step | 2048 | 43.7 s (3.8x) | 26.1 s (5.0x) | 66.8 s (3.5x) | failed |
| Lock-step | 4096 | 46.6 s (4.0x) | 28.5 s (5.5x) | 76.1 s (4.6x) | failed |
| Lock-step | 8192 | 48.9 s (4.2x) | 34.1 s (5.8x) | 84.9 s (5.1x) | failed |

At 512 GCDs, MFC's AMR overhead over its uniform grid is in line with the other codes. From 512 to 8192 GCDs, the
subcycled time grows 1.16 times in MFC, 1.4 times in CNS and 1.3 times in PeleC. The lock-step time grows 1.17, 1.4 and
1.4 times. The AMReX profiles show the same source of growth as in MFC: from 512 to 8192 GCDs, the right-hand side
stays flat (CNS 27 s), and grid generation grows from 1.0 s to 17 s in CNS and from 1.3 s to about 40 s in PeleC
(`AmrMesh::MakeNewGrids` and `Amr::regrid`). AMReX clusters the tags on one rank (15 s in `ClusterList::chop` at 8192
GCDs) while the others wait, and rebuilding its communication metadata (`FabArrayBase::CPC::define`, `FPinfo`,
`knapsack`) adds about 5 s. At 2048 GCDs and above, AthenaK's lock-step run aborts partway through on one rank, with a core dump, in each attempt. Its
uniform run completes.

## Limitations {#amr-limitations}

- **Block size.** A block spans at most about half a rank's subdomain per dimension unless `amr_max_grid_size` is set.
  Several blocks cover larger features. On several ranks, regrid tiles the level-1 boxes smaller (not below 16 coarse
  cells) until there is at least one per rank (or per block-pool slot, if `amr_max_blocks` is smaller). A small refined
  region thus still spreads over the ranks. Regrid skips a size that would overflow the block pool or leave a tile
  narrower than the ghost layer. A static (`amr_regrid_int = 0`) immersed-body block is never tiled: it may be wider
  than `amr_max_grid_size`, but must fit in half a rank's subdomain.
- **Restart.** When `amr_max_grid_size` is set, `parallel_io` restarts work on any rank count. Otherwise, restart on no
  more ranks than wrote the checkpoint. The serial format needs the rank count that wrote it. The file header records
  `amr_ref_ratio`, `amr_max_level` and the storage precision, which must match (the level count may only grow). A
  missing fine-level file aborts the restart.
- **Nesting.** A level-2 or deeper block lies inside one block of the level above, and its extent grown by the coarse
  stencil reach lies inside that level's union. Regrid gathers each level's tags over all ranks, clusters them, fits
  each cluster into the union of the level above and cuts it at that level's block faces. The pieces meet on exact
  seams, so a feature crossing a parent seam is refined on both sides. When the block pool (`amr_max_blocks`) is full,
  regrid drops a whole cluster and warns.
- **Positivity.** A strong shock approaching a coarse/fine face, most often of a static (`amr_regrid_int = 0`) block,
  meets coarse ghost data whose smeared precursor WENO can overshoot into a negative face pressure. Set `face_bound`
  (1 or 2) for such runs; uniform grids of either resolution pass without it.
- **Regrid.** When no cell is tagged, regrid replaces the hierarchy with one small dormant level-1 block (one coarse
  cell at the domain center, padded by `amr_buf`), since the solver needs at least one block. At every level, the part
  of a new block that an old block of the same level covered keeps the old data. The rest is prolonged from the parent.
- **Output.** Field output is at level-0 resolution with the fine solution restricted into it. post_process with
  `amr = T` overlays the blocks as separate SILO domains. Each save also writes `D/amr_levels.<step>.dat`, which has one
  line per refined level with its fine cell count and the mean of `|q|` over its cells for each conserved variable. Step
  0 is pre_process's output, which holds level 0 only and has no blocks and no `amr_levels` file, since simulation
  regrids at step 0 but first saves at step `t_step_save`. A run started at step 0 is therefore always a fresh start,
  which redoes the initial regrid and fills the blocks from the patches. The overlay carries density, pressure, velocity
  and volume fractions only. Probes and derived post_process fields read level 0. `run_time_info` reads the level-0
  state but scales its CFL numbers to the finest level covering each cell. Its Mie-Gruneisen compression check also
  reads the fine blocks. Its `N Cells` column is the number of cells advanced that step over all levels, and
  the `Cells L<l>` columns give each level's share (`L00` is the base grid). In `sim_data`, which reads level 0,
  the volume and total energy sums equal the composite ones since the restriction conserves them. The kinetic and
  internal energies are level-0 approximations.
