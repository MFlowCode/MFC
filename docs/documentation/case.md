@page case Case Files

Example Python case files, also referred to as *input files*, can be found in the [examples/](https://github.com/MFlowCode/MFC/tree/master/examples) directory. They print a Python dictionary containing input parameters for MFC. Their contents, and a guide to filling them out, are documented in the user manual. A commented, tutorial script
can also be found in [examples/3D_sphbubcollapse/](https://github.com/MFlowCode/MFC/blob/master/examples/3D_sphbubcollapse/case.py).

## Basic Skeleton

The skeleton for an input file may look like the following:

```python
#!/usr/bin/env python3

import json

# Configuring case dictionary
print(json.dumps({
  # Insert case parameters here
  ...
}))
```

Thus, you can view the computed case dictionary that MFC will process by running your case file with Python:

```shell
python3 my_case_file.py
```

This is particularly useful when computations in Python generate the case.

## (Optional) Accepting command line arguments

Input files can accept command line arguments, forwarded by `mfc.sh run`,
as in this example from the `scaling` case:

```python
import json, argparse

parser = argparse.ArgumentParser(
    prog="scaling",
    description="Weak- and strong-scaling benchmark case.",
    formatter_class=argparse.ArgumentDefaultsHelpFormatter)

parser.add_argument("--mfc", type=json.loads, default='{}', metavar="DICT",
                    help="MFC's toolchain's internal state.")
parser.add_argument("-s", "--scaling", type=str, metavar="SCALING", choices=["weak", "strong"],
                    help="Whether weak- or strong-scaling is being exercised.")

# Your parsed arguments are here
args = parser.parse_args()
```

The `--mfc` argument is a JSON string representing `mfc.sh run`'s internal
state, which MFC passes to your input file when it runs the file.
It contains all the runtime information you might want from the build/run system.
You can add as many additional arguments and options as you may need.

To run such a case, use the following format:

```shell
./mfc.sh run <path/to/case.py> <mfc.sh run arguments> -- <case arguments>
```

For example, to run the `scaling` case in "weak-scaling" mode:

```shell
./mfc.sh run examples/scaling/benchmark.py -t pre_process -j 8 -- --scaling weak
```

## Parameters

### Feature Compatibility

Before reading the parameter details, check the **@ref case_constraints "Feature Compatibility Guide"** to understand:
- Which features work together (MHD, bubbles, phase change, etc.)
- Common configuration patterns with copy-paste examples
- Requirements for each model equation and Riemann solver

**Parameter Lookup:**
- CLI search: `./mfc.sh params <query>` searches parameters from the command line.
- Full reference: **@ref parameters "Case Parameters"** gives the complete parameter documentation.

The python input file must specify multiple sets of parameters:
1. [Runtime Parameters](#sec-runtime)
2. [Computational Domain Parameters](#sec-computational-domain)
3. [Patch Parameters](#sec-patches)
4. [Immersed Boundary Patches](#sec-immersed-boundary-patches)
5. [Fluid Material Parameters](#sec-fluid-materials)
6. [Simulation Algorithm Parameters](#sec-simulation-algorithm)
7. [Formatted Database and Structure Parameters](#sec-formatted-output)
8. [(Optional) Acoustic Source Parameters](#sec-acoustic-source)
9. [(Optional) Ensemble-Averaged Bubble Model Parameters](#sec-bubble-models)
10. [(Optional) Velocity Field Setup Parameters](#sec-velocity-field-setup)
11. [(Optional) Phase Change Parameters](#sec-phase-change)
12. [(Optional) Artificial Mach Number Parameters](#sec-artificial-mach-number)

Items 8, 9, 10, 11 and 12 are optional parameter sets that activate the acoustic source model, ensemble-averaged bubble model, initial velocity field setup, phase change and artificial Mach number, respectively.
The following subsections define the parameters.

Enumerated parameters accept named values as well as integer codes (for example, `"riemann_solver": "hllc"`
is equivalent to `"riemann_solver": 2`). Defined names appear in each parameter's table entry
(e.g. `1` (`hll`), `2` (`hllc`)). Existing case files can be rewritten to named syntax with
`./mfc.sh validate case.py --migrate`.

### 1. Runtime {#sec-runtime}

| Parameter        | Type           | Description                               |
| ---:             |    :----:      |          :---                             |
| `run_time_info`  | Logical        | Output run-time information               |
| `rdma_mpi`       | Logical        | (GPUs) Enable RDMA for MPI communication. |
| `case_dir`       | String         | Case directory path                       |
| `old_grid`       | Logical        | Use grid from previous simulation         |
| `old_ic`         | Logical        | Use initial conditions from previous simulation |
| `t_step_old`     | Integer        | Time step to restart from                 |
| `n_start_old`    | Integer        | Starting index from previous simulation   |

- `run_time_info` generates a text file that includes run-time information including the CFL number(s) at each time-step.
- `rdma_mpi` optimizes data transfers between GPUs using Remote Direct Memory Access (RDMA).
The underlying MPI implementation and communication infrastructure must support this feature, detecting GPU pointers and performing RDMA accordingly.
It defaults to `F`, except for GPU runs with the Frontier templates (`./mfc.sh run -c frontier` or `-c frontier_cce`), which default to `T`; setting `rdma_mpi` in the case overrides either (see @ref running).

### 2. Computational Domain {#sec-computational-domain}

| Parameter                | Type    | Description                      |
| ---:                     | :----:  |          :---                    |
| `x[y,z]_domain%%beg[end]`| Real    | Beginning [ending] of the $x$[y,z]-direction domain    |
| `stretch_x[y,z]`         | Logical | Stretching of the mesh in the $x$[y,z]-direction |
| `a_x[y,z]`               | Real    | Rate at which the grid is stretched in the $x$[y,z]-direction |
| `x_a`, `y_a`, `z_a`      | Real    | Beginning of the stretching in the negative $x$[y,z]-direction |
| `x_b`, `y_b`, `z_b`      | Real    | Beginning of the stretching in the positive $x$[y,z]-direction |
| `loops_x[y,z]`           | Integer | Number of times to recursively apply grid stretching |
| `cyl_coord`              | Logical | Cylindrical coordinates (2D: Axisymmetric, 3D: Cylindrical) |
| `m`                      | Integer | Number of grid cells in the $x$-coordinate direction |
| `n`                      | Integer | Number of grid cells in the $y$-coordinate direction |
| `p`                      | Integer | Number of grid cells in the $z$-coordinate direction |

These parameters define the boundaries of the spatial and temporal domains and their discretization in the simulation.

- `[x,y,z]_domain%[beg,end]` define the spatial domain in $x$, $y$, and $z$ Cartesian coordinates:

\f[ x \in \left[ x\_domain\%beg, \; x\_domain\%end \right], \quad y \in \left[ y\_domain\%beg, \; y\_domain\%end \right], \quad z \in \left[ z\_domain\%beg, \; z\_domain\%end \right] \f]

- $m$, $n$, and $p$ define the number of finite volume cells that uniformly discretize the domain along the $x$, $y$, and $z$ axes, respectively.
Note that the actual number of cells in each coordinate axis is given as $[m,n,p]+1$.
For example, $m=n=p=499$ discretizes the domain into $500^3$ cells.
The 2D/axi-symmetric and 1D simulations require that $p=0$ and $p=n=0$, respectively.

- `stretch_[x,y,z]` activates grid stretching in the $[x,y,z]$ directions,
which gradually pushes the domain boundaries away from the origin along a specified axis.

- `a_[x,y,z]`, `[x,y,z]_a`, and `[x,y,z]_b` are parameters that define the grid stretching function. For grid stretching along the $x$ axis, the stretching function is

\f[ x_{cb,stretch} = x_{cb} + \frac{x_{cb}}{a_x} \Bigg[ \mathrm{log}\left[\mathrm{cosh} \left( \frac{a_x(x_{cb}-x_a)}{L} \right) \right] + \mathrm{log}\left[\mathrm{cosh} \left( \frac{a_x(x_{cb}-x_b)}{L} \right) \right] -2 \mathrm{log}\left[\mathrm{cosh} \left( \frac{a_x(x_b-x_a)}{2L} \right) \right]  \Bigg] \f]

where `x_cb` and `x_[cb,stretch]` are the coordinates of a cell boundary at the original and stretched domains, respectively.
`L` is the domain length along the `x` axis: `L`=`x_domain%%end`-`x_domain%%beg`.
Roughly, `x_a` and `x_b` define the coordinates at which the grid begins to get stretched in the negative and positive directions along the $x$ axis, respectively.
$a_x$ defines the smoothness of the stretching.
Stretching along the $y$ and $z$ axes follows the same logic.
The optimal choice of grid stretching parameters depends on the case and is left to the user.
`loops_x[y,z]` defines the number of times the grid stretching function is applied and has a default value of one.

- `cyl_coord` activates cylindrical coordinates.
The domain, which is defined in $x$-$y$-$z$ cylindrical coordinates instead of Cartesian coordinates,
is accordingly discretized along the axes of the cylindrical coordinates.
When $p=0$, the domain is defined on $x$-$y$ axi-symmetric coordinates.
In both coordinate systems, mesh stretching can be defined along the $x$- and $y$-axes.
The MPI topology is automatically optimized to maximize the parallel efficiency for the chosen coordinate system.

### 3. Patches {#sec-patches}

| Parameter            | Type    | Analytical Definition | Description                                                  |
| ---:                 | :----:  | :----:                | :---                                                         |
| `num_patches`        | Integer | Not Supported         | Number of initial condition geometric patches.               |
| `num_fluids`	       | Integer | Not Supported         | Number of fluids/components present in the flow.             |
| `geometry` *         | Integer | Not Supported         | Geometry configuration of the patch.                         |
| `alter_patch(i)` *   | Logical | Not Supported         | Alter the $i$-th patch.                                      |
| `x[y,z]_centroid` *  | Real    | Not Supported         | Centroid of the applied geometry in the $[x,y,z]$-direction. |
| `length_x[y,z]` *    | Real    | Not Supported         | Length, if applicable, in the $[x,y,z]$-direction.           |
| `radius` *           | Real    | Not Supported         | Radius, if applicable, of the applied geometry.              |
| `smoothen` *         | Logical | Not Supported         | Smoothen the applied patch.                                  |
| `smooth_patch_id` *  | Integer | Not Supported         | A patch with which the applied patch is smoothened.          |
| `smooth_coeff` *     | Real    | Not Supported         | Smoothen coefficient.                                        |
| `alpha(i)` *         | Real    | Supported             | Volume fraction of fluid $i$.                                |
| `alpha_rho(i)` *     | Real    | Supported             | Partial density of fluid $i$.                                |
| `pres` *             | Real    | Supported             | Pressure.                                                    |
| `vel(i)` *           | Real    | Supported             | Velocity in direction $i$.                                   |
| `tau_e(i)` *         | Real    | Supported             | Elastic stresses.                                            |
| `hcid` *             | Integer | N/A                   | Hard coded patch id                                          |
| `cf_val` *           | Real    | Supported             | Surface tension color function value                         |
| `model_id`           | Integer | Not Supported         | Index into the `stl_models` array (geometry 21)              |
| `airfoil_id`         | Integer | Not Supported         | Index into the `ib_airfoil` array (geometry 22)              |
| `sph_har_coeff(l,m)` | Real    | Not Supported         | Spherical-harmonic surface coefficient (geometry 14)         |
| `r0` *               | Real    | Not Supported         | Euler-Euler bubbles: initial radius, as a multiple `r0/bub_pp%%R0ref` of each bin's equilibrium radius |
| `v0` *               | Real    | Not Supported         | Euler-Euler bubbles: initial bubble-wall velocity (the mean, with QBMM) |
| `p0` *               | Real    | Not Supported         | Euler-Euler bubbles, `polytropic = F`, no QBMM: initial bubble gas pressure |
| `m0` *               | Real    | Not Supported         | Euler-Euler bubbles, `polytropic = F`, no QBMM: initial vapor mass in a bubble |

*: These parameters should be prepended with `patch_icpp(j)%` where $j$ is the patch index.

The table lists the patch parameters, which define the geometries and physical parameters of the fluid components (patches) in the initial condition.
Note that the patches must fill the domain completely.
The code outputs an error message when a region of the domain is left empty.

- `tau_e(i)` is the `i`-th component of the elastic stress tensor, ordered as `tau_xx`, `tau_xy`, `tau_yy`, `tau_xz`, `tau_yz`, and `tau_zz`. A 1D simulation requires `tau(1)`, a 2D simulation `tau(1:3)`, and a 3D simulation `tau(1:6)`.

#### Analytical Definition of Primitive Variables

Some parameters, as described above, can be defined by analytical functions in the input file. For example, one can define the following patch:

```shell
'patch_icpp(2)%geometry'    : 1,
'patch_icpp(2)%x_centroid'  : 0.25,
'patch_icpp(2)%length_x'    : 9.5,
'patch_icpp(2)%vel(1)'      : 0.,
'patch_icpp(2)%pres'        : 1.,
'patch_icpp(2)%alpha_rho(1)': '1 + 0.1*sin(20*x*pi)',
'patch_icpp(2)%alpha(1)'    : 1.,
```

where `alpha_rho` is defined with the `1 + 0.1*sin(20*x*pi)` function.

Expressions use **Python syntax** and are parsed at case load time.
Syntax errors and unknown variable or function names are immediate, named errors that are reported before any Fortran is compiled. The message identifies the offending expression and lists the available names.

The following variables are available in IC patch expressions:

| Shorthand | Expands To               | Shorthand | Expands To                | Shorthand | Expands To               |
| --------- | ------------------------ | --------- | ------------------------- | --------- | ------------------------ |
| `x`       | `x_cc(i)`                | `lx`      | The patch's `length_x`    | `xc`      | The patch's `x_centroid` |
| `y`       | `y_cc(j)`                | `ly`      | The patch's `length_y`    | `yc`      | The patch's `y_centroid` |
| `z`       | `z_cc(k)`                | `lz`      | The patch's `length_z`    | `zc`      | The patch's `z_centroid` |
| `eps`     | The patch's `epsilon`    | `beta`    | The patch's `beta`        | `radii`   | The patch's `radii`      |
| `tau_e`   | The patch's `tau_e`      | `r`       | The patch's `radius`      | `pi`      | \f$\pi\f$ (Fortran constant from `m_constants`) |
| `dx`      | Smallest cell width in x | `dy`      | Smallest cell width in y  | `dz`      | Smallest cell width in z |

where $(i,j,k)$ are the grid-indices of the current cell in each coordinate direction.
`dx`, `dy` and `dz` are the widths of the grid being filled, which for an AMR fine block are thus the block's widths.

The allowed functions are the standard Fortran intrinsics:
`sin`, `cos`, `tan`, `asin`, `acos`, `atan`, `atan2`,
`sinh`, `cosh`, `tanh`, `exp`, `log`, `log10`, `sqrt`,
`abs`, `min`, `max`, `mod`, `sign`.

**Euler's number:** bare `e` is **not** a variable.
Write `exp(1.0)` or a numeric literal instead (e.g. `2.718281828`).

In the example above, the following code is generated:

```f90
if (patch_id == 2) then
    q_prim_vf(eqn_idx%cont%beg)%sf(i, 0, 0) = 1._wp + 0.1_wp * sin(20._wp * x_cc(i) * pi)
end if
```

#### Hard Coded Patches

A hard coded patch can be used for patch configurations that the analytic variable definitions above cannot adequately handle.
Add hard coded patches by adding new hard coded patch identifiers to `src/common/include/1[2,3]dHardcodedIC.fpp`.
When using a hard coded patch, the `patch_icpp(patch_id)%%hcid` must be set to the hard-coded patch id.
For example, to add a 2D Hardcoded patch with an id of 200, one would add the following to `src/common/include/2dHardcodedIC.fpp`

```f90
    case(200)
        ! Primitive variables assignment
```

and use `patch_icpp(i)%%hcid = 200` in the input file.
Additional variables can be declared in `Hardcoded1[2,3]DVariables` and used in `hardcoded1[2,3]D`.
As a convention, any hard coded patches that are part of the MFC master branch should be identified as 1[2,3]xx where the first digit indicates the number of dimensions.

The code provides three pre-built patches for dimensional extrusion of initial conditions:

- `case(170)`: Load 1D profile from data files
- `case(270)`: Extrude 1D data to 2D domain
- `case(370)`: Extrude 2D data to 3D domain
- `case(273)`: Extrude 1D data to 2D domain, where the mom%%beg data column carries the
  extruded-axis (mom%%end) velocity profile instead of its own component, which is zeroed.
  `examples/2D_reacting_mixing_layer` uses this patch to give a temporally-evolving mixing
  layer a nonzero streamwise velocity profile along the extruded axis, which `case(270)`
  cannot represent since it always zeros that component.
- `case(274)`: Load a full 2D `(x, y)` field with no extrusion from one data file per
  variable, with `(m_glb+1)*(n_glb+1)` lines each in x-major order. The files cover all primitive variables directly. Unlike `case(270)`/`case(273)`, no component is zeroed
  or repurposed. `examples/2D_spatial_reacting_mixing_layer` uses this patch for a
  spatially-evolving mixing layer, in which the cross-stream profile must also vary with the
  streamwise coordinate (via the `bf_spatial_support` body force), so no single extrusion
  axis applies. The file's line count, origin, and (uniform) cell spacing must match the run
  grid. Because a mismatched file is rejected with a fatal error, regenerate the IC whenever
  the grid changes.
- `case(371)`: `case(370)` plus a closed-form spanwise (z) modulation, which gives the IC
  genuine 3D content from step 0. The cross-stream (mom%%beg+1) velocity read from the
  file is scaled by `1 + 0.5*cos(k_z z)`, and the spanwise (mom%%end) component is set
  from that result. The streamwise component is left as read. Because the
  wavenumber `k_z = 2*pi/L_z` uses the global z extent, the IC does not depend on the MPI
  decomposition and is continuous across a periodic `bc_z`. The patch, which
  `examples/3D_reacting_mixing_layer` uses, assumes uniform z spacing.

Setup: Only requires specifying `files_dir` and filename pattern via `file_extension`. The files are located, for example, at `examples/1D_flamelet/IC`, and their format is `prim.XX.YY.file_extension.dat`.
Implementation: The `case.py` file of the simulation manages all variables and file handling.
Usage: Ideal for initializing simulations from lower-dimensional solutions. Users can add perturbations or modifications to the base extruded fields for flow instability studies.

The following parameters support hardcoded initial conditions that read interface data from files:

| Parameter        | Type    | Description                                               |
| ---:             | :---:   | :---                                                      |
| `interface_file` | String  | Path to interface geometry data file                      |
| `normFac`        | Real    | Interface normalization factor                            |
| `normMag`        | Real    | Interface normal magnitude                                |
| `g0_ic`          | Real    | Gravitational acceleration for the interfacial IC pressure field |
| `p0_ic`          | Real    | Reference pressure at the interface                       |

These parameters are read only by the file-based hardcoded-IC patches (`hcid = 304` and `305` in `src/common/include/3dHardcodedIC.fpp`) and are ignored otherwise.

- `interface_file` gives the path to a text file that supplies the interface-position field \f$h(i,j)\f$ used to place the material interface. The run aborts if the file is not found.
- `normMag` and `normFac`, each of which is applied only when set (defaults leave the data unchanged), rescale and offset the raw interface data, \f$h \leftarrow \texttt{normMag}\,h + \texttt{normFac}\f$.
- `p0_ic` and `g0_ic` set the initial (hydrostatic) pressure field about the interface, \f$p = p_{0} + \rho\, g_{0}\,\big(h - x\big)\f$, where \f$x\f$ is the coordinate normal to the interface.

#### Parameter Descriptions

- `num_patches` defines the total number of patches in the domain,
which has to be a positive integer.

- `num_fluids` defines the total number of fluids defined in each of the patches,
which has to be a positive integer.

- `patch_icpp(j)%%geometry` defines the geometry type of the $j$-th patch by using an integer from 1 to 21,
for each of which Table [Patch Types](#patch-types) lists the patch type.

- `[x,y,z]_centroid`, `length_[x,y,z]`, and/or `radius` are used to uniquely define the geometry of a patch of a given type.
Table [Patch types](#patch-types) lists the required combinations of the parameters for each type.

- `patch_icpp(j)%%alter_patch(i)` activates alternation of `patch(i)` with `patch(j)`.
For instance, in a 2D simulation, when a cylindrical `patch(2)` is immersed in a rectangular `patch(1)`:
  - `patch_icpp(1)%%geometry = 3`
  - `patch_icpp(2)%%geometry = 2`
  - ``patch_icpp(2)%%alter_patch(1) = 'T'``

- `smoothen` activates smoothening of the boundary of the patch that alters the existing patch.
Smoothening mixes the fluids of the two patches in the region of the boundary.
For the cylindrical patch immersed in the rectangular patch above, smoothening occurs when ``patch_icpp(2)%%smoothen = 'T'``.
`smooth_coeff` controls the thickness of the region of smoothening (sharpness of the mixture region).
The default value of `smooth_coeff` is unity. The region of smoothening is thickened with decreasing the value.
The optimal value of `smooth_coeff` depends on the case and is left to the user.

- `patch_icpp(j)%%alpha(i)`, `patch_icpp(j)%%alpha_rho(i)`, `patch_icpp(j)%%pres`, and `patch_icpp(j)%%vel(i)` define the void fraction of `fluid(i)`, partial density of `fluid(i)`, the pressure, and the velocity in the $i$-th coordinate direction for the $j$-th patch.
These physical parameters must be consistent with the fluid material parameters defined in the next subsection.

- `sph_har_coeff(l,m)` (geometry 14, 3D, pre-process) shapes the patch surface as \f$r(\theta,\phi) = R + \sum_{l,m} c_{lm} Y_{lm}(\theta,\phi)\f$. Here, \f$R\f$ is the patch `radius`, \f$\theta\f$ and \f$\phi\f$ are the polar and azimuthal angles about the centroid (polar axis along \f$z\f$), and \f$Y_{lm}\f$ are the orthonormal real spherical harmonics (\f$\cos(m\phi)\f$ for \f$m > 0\f$, \f$\sin(|m|\phi)\f$ for \f$m < 0\f$). Degrees run `l = 0..5` and orders `m = -l..l`; unset coefficients are 0, giving a sphere. A cell is inside when its distance from the centroid is at most \f$r(\theta,\phi)\f$.

- `model_id` selects the STL/OBJ model for a geometry-21 patch by indexing into the `stl_models` array. That `stl_models` entry configures the model file, scaling, translation, and inside/outside threshold (see the `stl_models` section below). A cell is marked inside the model using a winding-number test.

- `airfoil_id` selects the NACA airfoil for a geometry-22 patch by indexing into the `ib_airfoil` array, whose parameters an airfoil immersed boundary (geometry 4 or 11) also reads. The patch is unrotated, with the leading edge at `[x,y]_centroid` and the chord running along +x, and in 3D the span `length_z` is centred on `z_centroid`. The patch is not supported with `amr`.

#### Elliptic Smoothing

Initial conditions in which not all patches support the `patch_icpp(j)%%smoothen` parameter can still be smoothed by applying iterations of the heat equation to the initial condition.
To enable this smoothing, add ``'elliptic_smoothing': "T",`` and ``'elliptic_smoothing_iters': N,`` to the case dictionary, where `N` is the number of smoothing iterations to apply.
For `igr`, an initial condition with a sharp jump (a shock tube) needs this smoothing, without which a Sod tube gives NaN within 10 steps.

### 4. Immersed Boundary Patches {#sec-immersed-boundary-patches}

The measured accuracy of the wall value and wall-normal gradient, and which options help, are on @ref ib_accuracy_limits.

| Parameter            | Type    | Description |
| ---:                 | :----:  | :---                |
| `num_ibs`            | Integer | Number of immersed boundary patches |
| `num_stl_models`     | Integer | Number of STL/OBJ model entries in the `stl_models` array |
| `num_particle_clouds` | Integer | Number of particle cloud specifications to generate immersed boundaries or Euler-Lagrange bubbles from |
| `ib_neighborhood_radius`    | Integer | Parameter that controls the neighborhood size for IB detection. |
| `num_local_ibs_max`  | Integer | Capacity of the per-rank immersed-boundary arrays: the most bodies (owned plus neighboring) one rank may hold. Default 30000. |
| `many_ib_patch_parallelism` | Logical | Parallelize over IB patches instead of grid cells (better for many small patches). |
| `ib_second_order_vel` | Logical | Extrapolate the ghost-point velocity linearly through the boundary intercept. |
| `ib_ip_min_dist`      | Real    | Minimum boundary-to-image-point distance, in local cell widths, for `ib_second_order_vel`. |
| `ib_flux_wall`        | Logical | Fixed bodies: the mass, species and energy fluxes through the faces between fluid and body cells are the wall's own (the surface solve's rates for a reacting body, the injected fluid at an `inj_fluid` port, none for a no-slip, non-blowing surface), so the gas budget closes to within the time and surface-solve error (examples/2D_ibm_wall_mass_budget). |
| `ib_ip_interp`        | Integer | Image-point interpolation: 1 inverse-distance weights over 2x2(x2) cells, 2 triangular-shaped-cloud (TSC) weights over 3x3(x3) cells (default; 1 with `ib_second_order_vel`). |
| `ib_slip_ccst`        | Logical | Slip walls: isentropic ghost density and a ghost tangential speed from conserved total enthalpy (curvature-corrected symmetry technique). |
| `ib_wall_order`       | Integer | Ghost velocity at no-slip walls: 1 wall value (with the `ib_second_order_vel` mirror if set), 2 two-probe quadratic wall-normal fill (default; 1 with `ib_second_order_vel`). |
| `ib_mass_relax`       | Integer | Immersed-boundary mass conservation: N > 0 returns each body's spurious gas mass over about N steps; 0 off; -1 (default) auto, see below. |
| `ib_uncover_fill`     | Logical | A cell a moving body uncovers takes the mean density, species and pressure of its fluid neighbours instead of its stale ghost state (`model_eqns = 2`, HLLC, Cartesian or 2D axisymmetric). |
| `wall_column_dt_frac` | Real    | Wall columns: largest fraction of a near-wall cell's heat span a step's column drain may take, a time-step limit (`WCOL`; default 0.1). |
| `ib_visc_compact`     | Logical | With `weno_Re_flux`, compact velocity gradients on the viscous faces within two cells of a body (default T where it applies). |
| `geometry`           | Integer | Geometry configuration of the patch.|
| `x[y,z]_centroid`    | Real    | Centroid of the applied geometry in the [x,y,z]-direction. |
| `length_x[y,z]`      | Real    | Length, if applicable, in the [x,y,z]-direction. |
| `radius`             | Real    | Radius, if applicable, of the applied geometry. |
| `airfoil_id`         | Integer | Index into `ib_airfoil` array for NACA airfoil geometry patches. |
| `model_id`           | Integer | Index into `stl_models` array for STL/OBJ geometry patches. |
| `slip`               | Logical | Apply a slip boundary |
| `thermal_bc`         | Integer | Thermal boundary-condition selector: 0 = zero-normal-gradient temperature, 1 = prescribed wall temperature, 2 = reacting surface energy balance, 3 = lumped solid whose temperature evolves. |
| `Twall`              | Real    | Temperature [K] for a prescribed wall (1), the initial gas-layer profile (2, only if `thermal_layer > 0`), or the initial lumped solid (3). For mode 2 with a positive layer, the reference must be finite and within the thermodynamic range [200, 5000] K. |
| `thermal_layer`      | Real    | Thickness of the initial conductive layer around a circle or sphere with chemistry and `thermal_bc` of 1, 2 or 3 [m]. Set to 0 to omit the layer. |
| `rho_solid`, `cp_solid` | Real | Solid density [kg/m^3] and heat capacity [J/kg/K] (`thermal_bc = 3`). |
| `emissivity`, `T_rad` | Real   | Surface emissivity and radiative surroundings temperature [K] (`thermal_bc = 2` or `3`; default 0, no radiation). |
| `heat_power`         | Real    | Heat supplied to the body [W; W/m per unit depth in 2D], e.g. Joule heating (`thermal_bc = 3`). |
| `wall_column`        | Logical | Sub-grid wall conduction column per first-layer ghost of a fixed, inert `thermal_bc = 1` circle or sphere (default F). |
| `wall_column_len`    | Real    | Column length L [m]; the column spans max(3h, L) (default 0: 0.15 `radius`). |
| `surface_reaction`   | Integer | Heterogeneous surface-reaction flag: 0 = disabled, 1 = enabled. |
| `v_blow`             | Real    | Wall-normal blowing speed out of the surface (burning or transpiring body); 0 (default) = impermeable. |
| `inj_species`        | Integer | With `chemistry`, index of the species whose pure state fills the body's ghost points (an injecting surface, with `v_blow`); 0 (default) = the mirrored ambient composition. |
| `burn_rate_exp`, `burn_rate_pref` | Real | Pressure-coupled blowing \f$v_{blow} (p/p_{ref})^n\f$ (Vieille's law): exponent \f$n \ge 0\f$ and reference pressure \f$p_{ref}\f$; `burn_rate_pref = 0` (default) keeps `v_blow` constant. |
| `inj_fluid`, `inj_rho` | Integer, Real | Without `chemistry`, the fluid (gas or liquid) that fills the ghost points of a blowing surface and its density; `inj_fluid = 0` (default) = the mirrored ambient state. |
| `inj_radius`, `inj_center(i)` | Real | Injection port: only the surface within `inj_radius` of the port axis, the line from the centroid through `inj_center` (body frame, relative to the centroid), blows and injects; `inj_radius = 0` (default) = the whole surface. |
| `inj_profile`        | Integer | Blowing speed across the port: 0 (default) uniform, 1 parabolic, 2 one-seventh power law; `v_blow` is the centre speed. |
| `inj_swirl`          | Real    | Swirl of the port flow (3D): solid-body rotation about the outward normal, `inj_swirl` at the port edge; 0 (default) = none. |
| `inj_tau`            | Real    | With `ib_flux_wall` and `inj_fluid`: relaxation time of the control that scales the port's blowing speed until the port delivers \f$\rho_{inj} v_{blow}\f$ times its wall area; 0 (default) = off. |
| `moving_ibm`         | Integer | Sets the method used for IB movement. |
| `mass`               | Real    | Body mass; must be > 0 for `moving_ibm = 2`, whose acceleration is force/mass. |
| `vel(i)`             | Real    | Initial velocity of the moving IB in the i-th direction. |
| `angular_vel(i)`     | Real    | Initial angular velocity of the moving IB in the i-th direction. |
| `kin_model`          | Integer | Prescribed kinematics (requires `moving_ibm = 1`, 3D): [0] off; [1] hinged flapping (roll + pitch); [2] smoothed pitch ramp and hold. |
| `kin_hinge(i)`       | Real    | Hinge point, i-th component. |
| `kin_offset(i)`      | Real    | Body-frame vector from the hinge to the patch centroid, i-th component. |
| `kin_phi0`, `kin_theta0` | Real | Roll and pitch amplitudes (rad). |
| `kin_theta_mean`     | Real    | Mean pitch angle (rad), held before onset and superposed after. |
| `kin_freq`           | Real    | Flapping frequency (cycles per unit time). |
| `kin_phase`          | Real    | Pitch phase lead relative to roll (rad); `pi/2` makes pitch lead by a quarter cycle. |
| `kin_t0`             | Real    | Onset time of flapping. |
| `kin_ramp`           | Real    | Duration of the raised-cosine amplitude ramp after onset (0 = instantaneous). |
| `kin_pitch_rate`     | Real    | `kin_model = 2`: nominal pitch rate \f$\Omega\f$ (rad per unit time); the pitch time is `kin_theta0`/\f$\Omega\f$. |
| `kin_smooth`         | Real    | `kin_model = 2`: smoothing parameter \f$a\f$ of the Eldredge log-cosh ramp (11 in the AIAA canonical cases). |
| `coefficient_of_restitution`     | Real    | A number 0 to 1 describing how elastic IB collisions are |
| `collision_model`     | Integer    | Integer to select the collision model being used for IB collisions. |
| `collision_time`     | Real    | Amount of simulation time used to resolve collisions |
| `collision_temporal_resolution`     | Integer    | Minimum number of adaptive time steps used to resolve each collision |
| `coefficient_of_friction`        | Real    | Coefficient of friction used in collisions |
| `ib_friction_slip_eps`     | Real    | Slip speed below which collision friction ramps to zero (0 = off) |

These parameters should be prepended with `patch_ib(j)%` where $j$ is the patch index.

STL/OBJ model geometry parameters are set on the `stl_models` array (indexed by `model_id`):

| Parameter            | Type    | Description |
|:---------------------|:--------|:------------|
| `model_filepath`     | String  | Path to an STL or OBJ file (not all OBJs are supported). |
| `model_scale(i)`     | Real    | Model's scaling factor for component $i$. |
| `model_translate(i)` | Real    | Model's $i$-th component of translation. |
| `model_threshold`    | Real    | Winding number threshold above which a cell is marked as inside the model. |

These parameters should be prepended with `stl_models(k)%` where $k$ is the model index.

#### Parameter Descriptions

- `geometry` defines the type of geometry of an immersed boundary patch with an integer number.
Table [Immersed Boundary Patch Type](#immersed-boundary-patch-types) lists the definitions of the currently implemented immersed boundary patch types.

- `x[y,z]_centroid` is the centroid location of the patch in the x[y,z]-direction.

- `length_x[y,z]` is the length of the patch in the x[y,z]-direction.

- `radius` is the radius to be used for circular patches.

- `c`, `t`, `p`, and `m` specify the parameters for a NACA airfoil (set on the referenced `ib_airfoil` entry).
`m` is the maximum camber, `p` is the location of maximum camber, `c` is the chord length, and `t` is the thickness.
Additional details on this specification can be found in [NACA airfoil](https://en.wikipedia.org/wiki/NACA_airfoil).

- `slip` applies a slip boundary to the surface of the patch if true and a no-slip boundary condition to the surface if false. At a slip wall, the ghost pressure follows the wall-normal momentum balance, \f$\partial p/\partial n = \rho\,\kappa u_t^2\f$, for fluid of tangential speed \f$u_t\f$ (relative to the wall) sliding round a wall of curvature \f$\kappa\f$. Thus, the pressure increases away from a convex body. \f$\kappa\f$ is known for circles, spheres and the curved side of cylinders (geometry 2, 8 and 10); other shapes keep the zero-gradient condition. For a moving body, the same balance adds the acceleration of the wall point (the body's translation, \f$\alpha\times r\f$ and \f$\omega\times(\omega\times r)\f$; for `moving_ibm = 1` the translation and angular acceleration are the change of the body velocity over the first Runge-Kutta stage divided by the step).

- `thermal_bc` selects the thermal immersed-boundary condition. A value of 0 applies a zero-normal-gradient temperature condition, and 1 prescribes the wall temperature using `Twall`. A value of 2 solves the reacting-surface energy balance for the surface temperature, and 3 treats the body as one lumped solid whose temperature, starting at `Twall`, evolves as described below. The `thermal_bc = 2` option requires `surface_reaction = 1`. The local balance is gas-side conduction minus the heat of surface reactions plus the net radiative loss \f$\varepsilon\sigma(T_s^4-T_\mathrm{rad}^4)\f$. The emission term is positive when the surface is hotter than the surroundings. `emissivity` is in [0, 1] and defaults to zero. Active radiation requires a finite positive `T_rad` in K whose fourth power fits in single precision. The balance has no solid heat storage or solid-side conduction. Its surface temperature is the first root of the balance met walking from the image-point gas temperature, the steady state of a wall with no heat capacity that starts at the gas temperature. That is the kinetic root (near the gas temperature) while one exists, and the diffusion-limited root once the surface has ignited. The species balance is solved at each trial temperature. A ghost point whose balance has no root in [200, 5000] K (`T_surface_min`, `T_surface_max`) is counted as not converged and gets an inert wall. A non-zero `thermal_bc` cannot be combined with `inj_species > 0`, since an injecting surface bypasses the ghost-state reconstruction. Without chemistry, `thermal_bc = 1` needs `fluid_pp(1)%%k_therm > 0` and `num_fluids = 1`; `thermal_bc = 2` and `3` require `chemistry = T`.

- In a chemistry run, the temperature of a ghost point is the linear mirror \f$T_g = T_s + \theta (T_s - T_{IP})\f$ of the image-point temperature about the surface value. The factor \f$\theta \le 1\f$ is cut so that the two-point conduction across each face to a fluid neighbour cannot take that neighbour past \f$T_s\f$. The ghost mass fractions are mirrored the same way, where each species has its own \f$\theta \le 1\f$ that keeps it positive and the species most abundant at the surface takes up the difference so that they sum to 1. If that species would go negative, one shared \f$\theta\f$ is used. The conduction gradient (`chem_params%%diffusion`) reads \f$T_g\f$, which has no temperature window: the diffusion properties are evaluated at the ghost's own state temperature. For a fixed body, the advected ghost state is wall gas at \f$T_s\f$. For a moving body, whose lab-frame faces advect the ghost into the fluid, it carries \f$T_g\f$ limited to `T_surface_min`..`T_surface_max`. The conduction temperature of a ghost is saved with the IB state in `restart_data/ib_tcond_<step>.dat` (one record of the global cell index and \f$T_g\f$ per ghost), which lets a restart continue bit-identically. This temperature cannot be rebuilt from the saved state, because it is formed from the primitive state at the start of the last stage. A restart from before the file existed conducts the first stage through the ghost's own temperature and prints a warning.

- A `thermal_bc = 3` body is one lumped solid at temperature \f$T\f$ (`Twall`) that exchanges heat with the gas through its surface according to

  \f[m c_s \frac{dT}{dt} = \dot Q_\mathrm{in} + c_s (T - T_\mathrm{ref}) \dot M_\mathrm{out} + P - \varepsilon \sigma A (T^4 - T_\mathrm{rad}^4),\f]

  where \f$m\f$ = `rho_solid`\f$\cdot V\f$ (\f$V\f$ from the geometry: circle per unit depth, sphere, or cylinder), \f$c_s\f$ = `cp_solid`, \f$P\f$ = `heat_power`, \f$\varepsilon\f$ = `emissivity` and \f$T_\mathrm{rad}\f$ = `T_rad`. The solid energy is \f$m c_s (T - T_\mathrm{ref})\f$ with \f$T_\mathrm{ref}\f$ = 298.15 K, the reference of the formation enthalpies, which makes the energy carried by the solid's lost mass consistent with the gas energy. \f$\dot Q_\mathrm{in}\f$ is the total energy flux into the body summed over every face between its cells and fluid cells. This flux is taken from the same Riemann, viscous, conductive and diffusive fluxes that the flow update applies and is weighted by the Runge-Kutta stages. Thus, over a step, the body gains exactly the energy that those fluxes remove from the fluid. \f$\dot M_\mathrm{out}\f$ is the body's gasification rate from the surface solve (\f$\sum\f$ `area`\f$\cdot\f$`mdot` over the `ib_surface_wrt` surface points; 0 for an inert surface). It is not the face mass flux, which also carries the mass that the ghost-cell reconstruction does not conserve. \f$A\f$ is the surface area from the same surface points. \f$T\f$ is advanced explicitly once per time step, which is stable while the body's thermal time \f$m c_s/(hA)\f$ greatly exceeds the flow time step. The temperature is clamped to \f$[200, 5000]\f$ K (`T_surface_min`, `T_surface_max`) and is carried across restarts in `restart_data/ib_state`.

  Limitations. One temperature per body is valid only while the Biot number \f$hR/k_s\f$ is small (graphite particles, millimetre rods). The geometry and \f$m\f$ are fixed: mass lost enters the energy balance but the body does not recede. The balance is exact in the fluxes that the right-hand side applies but not in the total energy of the discretised system, because the ghost-cell reconstruction is not itself conservative. The resulting energy error has not been quantified. The balance has been checked against a first-order estimate, not an analytic solution. It needs `chemistry = T` and a circle (2), sphere (8) or cylinder (10) that is not moving (`moving_ibm = 0`). `emissivity` \f$> 0\f$ needs `T_rad` \f$> 0\f$.

- `Twall` specifies the prescribed surface temperature when `thermal_bc = 1` (the initial temperature when `thermal_bc = 3`) and must be positive in that case. In a chemistry run, it must also lie within the range of the NASA polynomial fits, between `T_surface_min` = 200 K and `T_surface_max` = 5000 K (`m_constants.fpp`).

- `thermal_layer` = \f$\delta\f$ > 0 starts the gas around a circle (geometry 2) or sphere (geometry 8) with chemistry and `thermal_bc` of 1, 2 or 3 in the conduction solution for a wall brought to the case-file `Twall` a time \f$t_0 = \delta^2/(4\alpha)\f$ earlier. This solution is \f$T = T_\infty + (T_\mathrm{wall} - T_\infty)(R/r)^{(d-1)/2}\,\mathrm{erfc}((r - R)/\delta)\f$, with pressure and composition unchanged. For mode 2, the surface energy balance determines the surface temperature during integration. The solution is exact for a sphere and is the leading-order term for a cylinder. Without this layer, a hot wall meets ambient gas as a temperature step at t = 0. The near-wall cells then heat faster than they can expand, and on coarse grids that transient can drive the state non-physical. Resolve \f$\delta\f$ with a few cells. Because the profile is evaluated at the cell centres and is not cell-averaged, the cell-mean density differs from it by O((h/\f$\delta\f$)^2), about 1 % at \f$\delta\f$ = 2 cells. Where layers overlap, the IB with the largest temperature change sets the cell, and periodic directions use the nearest image.

- `wall_column` = T gives each first-layer ghost of the wall a one-dimensional low-Mach conduction column along the wall normal. The column, which extends from the wall at `Twall` to a distance max(3h, `wall_column_len`), uses the body's curvature, a frozen composition, and the gas temperature and pressure at its top (a Lagrange probe). The ghost's conduction temperature (see `thermal_bc = 1` above) mirrors the first gas cell's temperature, which carries at most about \f$2\lambda\Delta T/h\f$ through the face, far below the flux of a wall layer thinner than a cell. The column advances once per step from the state of the step's first stage. A save writes the columns to `restart_data/ib_wcol_<step>.dat` (`_L<level>` for each AMR level) and a restart resumes them; a column the save lacks starts from the gas. Its step-mean wall flux enters the gas as one equivalent conduction temperature per ghost, which is formed with the diffusion flux's own face conductivity and the steady radial weight of each gas face. A one-sided guard cuts the drain of a gas cell colder than the column averaged over its own area (zero in steady state). When `ib_heat_wrt` is set, the body books the column's flux, which is the gas faces' flux plus the guard's cut. `wall_column_dt_frac` adds a time-step limit (`WCOL`) that keeps a step's column drain within that fraction of a near-wall cell's heat span. The option requires `chemistry`, `chem_params%%diffusion`, `chem_params%%transport_model = 1`, `surface_reaction = 0`, fixed bodies, static AMR blocks if any (`amr_regrid_int = 0`), and `cfl_adap_dt` or `cfl_const_dt`. For `cfl_const_dt`, the limit is evaluated once, at the first step, from the column's initial (semi-infinite-wall) flux estimate. This limit stays in the constant dt, which is conservative and possibly much smaller than needed. The default F leaves every result unchanged.

- `v_blow` (simulation) adds an outward wall-normal velocity `v_blow` to the ghost-point velocity of the body, so that the surface injects gas. When `chemistry` is on and `inj_species > 0`, the ghost composition is that species alone, at the image-point pressure and temperature (independent of `v_blow`). For `burn_rate_pref > 0`, the speed follows Vieille's law, \f$v = v_{blow}\,(\max(p, 0)/p_{ref})^{n}\f$. Here, \f$p\f$ is the image-point pressure of each ghost point, \f$p_{ref}\f$ = `burn_rate_pref` and \f$n\f$ = `burn_rate_exp`, where all pressures are in the case's pressure units (`examples/2D_ibm_burning_grain`). The validator rejects `burn_rate_exp < 0`.

- `inj_fluid` (simulation) injects a chosen fluid, a gas or a liquid, without `chemistry`: the ghost points of a blowing surface hold fluid `inj_fluid` at density `inj_rho` and every other fluid at a volume fraction of \f$10^{-8}\f$, with the image-point pressure. This is a subsonic inflow: the velocity (`v_blow` along the normal, plus the wall's tangential condition) and the density are imposed and the pressure comes from the flow. A no-slip surface (the default) injects with zero tangential velocity relative to the wall; a slip surface (`slip = T`) keeps the image point's tangential velocity, so the injected fluid enters with the flow's tangential speed (a porous slip wall). The temperature of the injectant follows from `inj_rho`, the image-point pressure and its equation of state. The image points of such a body sample fluid cells only, as for `inj_species`. It requires `v_blow > 0`, `inj_rho > 0`, `model_eqns = 2` or `3` and `thermal_bc = 0`, and is not supported with `chemistry` (use `inj_species`), `bubbles_euler`, `surface_tension`, `hypoelasticity` or `mhd`. With one fluid, `inj_fluid = 1` sets the density of the injected gas. With `model_eqns = 3`, each phase's internal energy in the ghost cells is set from the one image-point pressure.

- `inj_radius` > 0 restricts blowing (`v_blow`) and injection (`inj_fluid`, `inj_species`) to a port: the ghost points on the port's side of the centroid that lie within `inj_radius` of the port axis, the line from the centroid through `inj_center` (body frame, relative to the centroid, so the port turns with the body; `inj_center` must be nonzero). For a circle or sphere the axis is the outward normal at the port centre and the port is the arc or cap of half-angle \f$\arcsin(a/R)\f$. The test uses the ghost point's own position rather than its wall point, so all ghost layers along the axis agree: a port edge that fell between layers would put the ambient fluid under the injected one in the reconstruction stencil of a near-wall cell and drive its volume fraction past 1. The rest of the surface is an ordinary slip or no-slip wall. The port edge is resolved by the ghost points, so its injected mass flow converges at first order: with HLLC and WENO5, a port 6, 13 and 26 cells across delivered 0.83, 0.93 and 0.99 of \f$\rho_{inj} v_{blow} A\f$. Without `ib_flux_wall`, the delivered flow is set by the Riemann fluxes between the ghost and fluid states, not prescribed: use a contact-resolving solver (HLLC) for a large density ratio, since Lax-Friedrichs diffuses a liquid injectant into the gas at many times the intended rate. With `ib_flux_wall` (no chemistry, `model_eqns = 2`, HLLC), each wet face of a port ghost point carries the injected fluid at the face's own HLLC velocity when that points into the fluid (and nothing otherwise): mass \f$\rho_{inj} u_f\f$, its volume fractions, the ghost state's total enthalpy plus the kinetic energy of the blowing velocity, and the momentum of the blowing velocity added to the pressure terms. The same \f$u_f\f$ is the face velocity of the \f$\alpha\nabla\cdot\mathbf{u}\f$ source. The rest of a no-slip injecting body is impermeable, so a closed domain's gas mass gains exactly what the port faces carry (to round-off). An earlier form prescribed \f$a\,\rho_{inj} v_n\f$ at those faces regardless of the solver: for a stiff liquid that flux disagrees with the pressure next to the port and drew the gas there into tension (the 2D water jet from a cylinder in a 20 m/s air crossflow of `examples/2D_ibm_liquid_injector`: minimum pressure 32 kPa with MUSCL-THINC and negative within 0.2 ms with WENO5). The face velocity follows the ghost state, so the delivered flow is not prescribed; `inj_tau` > 0 holds it at the target: after each step, the port's blowing-speed scale \f$s\f$ (1 at the start) changes by \f$\Delta t\,(\dot m_t - \dot m)/(\tau\,\dot m_t)\f$, with \f$\dot m\f$ the mass flow its faces carried in the step and \f$\dot m_t\f$ the target, \f$\rho_{inj}\f$ times the unscaled normal blowing speed (profile included) times the wall area of those faces, both summed over all ranks and weighted over the Runge-Kutta stages. \f$s\f$ multiplies the normal blowing speed of the ghost fill and of the face momentum, is kept within [0.05, 20] and is saved in `restart_data/inj_scale_<step>.dat`, so a restart continues the control (a restart without that file starts at 1). Choose \f$\tau\f$ of a few tens of steps or more, longer than the port's acoustic adjustment. For that water jet (200 by 200 cells, a port 24 cells across, MUSCL-THINC with `alt_soundspeed`), the faces' target is 12.31 kg/(m s), 1.0098 of \f$\rho_{inj} v_{blow}\f$ times the arc: the faces' wall area samples the sharp port edge, so the target converges with the grid as the port does (0.87, 0.93 and 0.99 of \f$\rho_{inj} v_{blow} A\f$ for ports 6, 13 and 26 cells across under WENO5). Over 2 ms, the water in the domain grew at 1.007 of that target without `inj_tau` and 1.003 with \f$\tau = 2\,\mu s\f$ (110 steps; \f$s\f$ settled at 0.996 within 0.3 ms), both with \f$\alpha\f$ within \f$[10^{-8}, 1 - 10^{-8}]\f$ and a minimum pressure of 73 kPa. For a liquid injected into a gas, use MUSCL with THINC (`recon_type = 2`, `muscl_order = 2`, `int_comp = 1`) and `alt_soundspeed`: with WENO5 the liquid volume fraction undershoots below 0 at the jet's interface (with or without a port, a flat wall included) and the pressure there turns negative within about 1 ms. `face_bound = 2` does not prevent this: it bounds the total density, not each fluid's, and on that jet (400 by 400 cells) the water's partial density fell to \f$-1.2\f$ in up to 260 cells while the run continued. WENO5 with THINC (`int_comp = 1`) and `alt_soundspeed` stopped at 0.11 ms: the water at the interface went into tension, the air volume fraction fell below 0 and Wood's sound speed diverged.

- `inj_profile` shapes the blowing speed across a port (`inj_radius` > 0): with \f$s = r_\perp/a\f$, the ghost point's distance from the port axis over the port radius, the speed is \f$v_{blow}\f$ (0), \f$v_{blow}(1 - s^2)\f$ (1, laminar) or \f$v_{blow}(1 - s)^{1/7}\f$ (2, turbulent). `v_blow` is the centre speed, after the Vieille's-law factor; the mean speed is 2/3, 1/2 (parabolic) or 7/8, 49/60 (power law) of it for a 2D slit and a round 3D port. `inj_swirl` adds a solid-body rotation about the outward normal, \f$(w/a)\,\hat{\mathbf{n}} \times \mathbf{r}_\perp\f$ with \f$w\f$ = `inj_swirl` and \f$\mathbf{r}_\perp\f$ the ghost point's offset from the axis, which is \f$w\f$ at the port edge, counterclockwise looking into the outflow for \f$w > 0\f$. Swirl needs a 3D case and a port. Both add to the ghost velocity's wall value, so a no-slip wall's quadratic fill and a slip wall's tangential velocity include them.

- `surface_reaction` enables heterogeneous surface chemistry when set to 1. Surface reactions require `chemistry = T` and cannot be combined with `inj_species > 0`.

- For STL/OBJ geometry (geometry 5 or 12), set `model_id` to index into the `stl_models` array and specify `model_filepath`, `model_scale`, `model_translate`, and `model_threshold` on that entry.

- `moving_ibm` sets the method by which movement will be applied to the immersed boundary. Using 0 will result in no movement. Using 1 will result in 1-way coupling, where the boundary moves at a constant rate and applies forces to the fluid based upon its own motion. In 1-way coupling, the fluid does not apply forces back onto the IB. Using 2 will result in 2-way coupling, where the boundary pushes on the fluid and the fluid pushes back on the boundary via pressure and viscous forces. The boundary will also experience any applied external forces. Because body forces (`bf_x`, `bf_y`, `bf_z`) act only on a `moving_ibm = 2` boundary, a fixed or prescribed boundary needs no `mass` and its recorded force is the fluid and collision force alone.

- `vel(i)` is the initial linear velocity of the IB in the x, y, z direction for i=1, 2, 3. When `moving_ibm` equals 2, this velocity is only the starting speed of the object, which will then accelerate due to external forces. If `moving_ibm` equals 1, then this velocity is constant if it is a number, or can be described analytically with an expression.

- `angular_vel(i)` is the initial angular velocity of the IB about the x, y, z axes for i=1, 2, 3 in radians per second. When `moving_ibm` equals 2, this rotation rate is only the starting rate of the object, which will then change due to external torques. If `moving_ibm` equals 1, then this rate is constant if it is a number, or can be described analytically with an expression.

  Moving-IB analytic expressions use the same Python syntax and error-reporting as IC patch expressions (see the "Analytical Definition of Primitive Variables" section above).

- `kin_model = 1` prescribes hinged flapping kinematics at run time without analytic expressions, so the binary is shared across parameter values. The motion is composed as \f$R = R_x(\phi) R_y(\theta)\f$, with roll \f$\phi\f$ about the lab \f$x\f$ axis through `kin_hinge` and pitch \f$\theta\f$ about the body spanwise (\f$y\f$) axis through the hinge. For \f$\tau = t - t_0\f$ and amplitude envelope \f$A(\tau)\f$ (0 before onset, raised cosine over `kin_ramp`, then 1), the angles are \f$\phi = A \phi_0 \sin(2\pi f \tau)\f$ and \f$\theta = \theta_m + A \theta_0 \sin(2\pi f \tau + \psi)\f$. The centroid follows \f$x_c = x_h + R\,\mathbf{r}_\mathrm{off}\f$, and the ghost-cell velocities use the lab-frame angular velocity \f$\dot\phi \mathbf{e}_x + \dot\theta R_x(\phi)\mathbf{e}_y\f$. Set the initial `x[y,z]_centroid` and `angles` consistently with \f$t = 0\f$ so that pre-process marks the body in the right place.

- `kin_model = 2` is the smoothed linear pitch-ramp-and-hold of the AIAA low-Reynolds-number canonical cases (Eldredge et al. 2009, Ol et al. 2010) about the hinge, in which there is no roll. The pitch angle is \f$\theta(t) = \theta_m + \frac{\theta_0}{2}\left[1 + \frac{1}{a t_p}\log\frac{\cosh(a\tau)}{\cosh(a(\tau - t_p))}\right]\f$, where \f$\tau = t - t_0\f$ and \f$t_p = \theta_0/\Omega\f$. Thus, the angle increases from `kin_theta_mean` by `kin_theta0` at nominal rate `kin_pitch_rate` starting at `kin_t0`, smoothed by `kin_smooth`. The same hinge, offset and centroid conventions as `kin_model = 1` apply.

- Airfoils and STL models (`geometry` 4, 5, 11, 12) can be driven by `kin_model` too. For these geometries, the solver moves the working centroid to the centre of mass of the marked cells and keeps the difference as an internal offset \f$\mathbf{d}\f$. `kin_offset` still refers to the centroid that the case file names, and the kinematics rotate `kin_offset` \f$- \mathbf{d}\f$ about the hinge. Name a centroid that lies inside the body. Because the rank that owns a patch is chosen by its centroid, an STL placed with `model_translate` while its centroid stays at the origin is handed to ranks that do not hold it.
  Available variables: `x` (`x_cc(i)`), `y` (`y_cc(j)`), `z` (`z_cc(k)`), `t` (current simulation time), and `r` (the IB patch radius).
  The same intrinsic functions and `pi` constant apply. Bare `e` is not available.

- `coefficient_of_restitution` is a number from 0 (exclusive) to 1 (inclusive) describing how elastic IB collisions are. A value of 0 is for perfectly inelastic collisions, while 1 is for perfectly elastic collisions.

- `collision_model` is an integer to select the collision model being used for IB collisions. Using 0 disables collisions and collision checking. Using 1 enables the soft-sphere collision model, where all IBs must be circles or sphere and those IBs can collide with each other as well as walls. Walls are the slip and no-slip domain faces (`-15`, `-16`) and the reflective faces (`-2`). A reflective face is a symmetry plane, where the body meets its mirror image. The linear spring-dashpot contact of this image gives the same normal force as the wall contact (half the effective mass, twice the overlap and twice the closing speed) and no tangential slip, which makes that face frictionless (`coefficient_of_friction` and torque do not apply there). When `cyl_coord` is on, the reflective `bc_y%%beg` is the axis and is not a wall. Four-way Euler-Lagrange particles get mirror-image halo particles at reflective faces instead.

- `collision_time` is approximately the amount of simulation time used to resolve collisions, which is handled by modifying the spring constant used to apply collision forces.

- `collision_temporal_resolution` restricts the adaptive time step (`cfl_adap_dt`) to at most `collision_time / collision_temporal_resolution` while any collision is occurring, so that each collision is resolved with at least that many time steps. Pairing it with `ramp_ratio` limits how quickly the time step grows back once the collision ends.

- `coefficient_of_friction` is the coefficient of friction used in collisions, which defaults to 0 (frictionless).

- `ib_friction_slip_eps` regularises the collision friction direction. In the Coulomb force \f$-\mu |F_n|\, v_t/|v_t|\f$, where \f$v_t\f$ is the tangential slip velocity of the contact, a roundoff-sized \f$v_t\f$ produces a full-magnitude force in an arbitrary direction. As a result, contacts split across MPI ranks (where the body order and summation order differ) disagree with the single-rank result. For `ib_friction_slip_eps` \f$= \epsilon > 0\f$, the force becomes \f$-\mu |F_n|\, v_t/\max(|v_t|, \epsilon_{\rm eff})\f$, which is the Coulomb force for \f$|v_t| \ge \epsilon_{\rm eff}\f$ and a linear ramp to zero below it. The width is floored at the stick limit, \f$\epsilon_{\rm eff} = \max(\epsilon, \mu |F_n|\,\Delta t/m_t)\f$, where \f$m_t\f$ is the effective tangential mass of the contact (translation plus rotation of the bodies involved). Below the floor, the ramp is the stick force \f$m_t v_t/\Delta t\f$, which cannot overshoot. A value that is too small is therefore raised to the floor instead of making the contact chatter. The value of \f$\epsilon\f$ mainly sets the smoothing width at larger \f$|v_t|\f$. A good value is about \f$10^{-3}\f$ to \f$10^{-2}\f$ of the impact speed. In single precision, it must stay well above the roundoff of the body velocities. The default 0 keeps the previous behaviour exactly (the floor is not applied). The parameter, which requires `collision_model > 0`, also applies to four-way Euler-Lagrange particle contacts (`particle_params%%coupling = four_way`), where \f$m_t\f$ is the particle mass.

- `ib_second_order_vel` replaces the default ghost-point velocity, which imposes the wall velocity at the ghost point, with the linear extrapolation of Mittal et al. (2008) through the boundary intercept. It also replaces the interpolation scheme with a bilinear weight interpolation.

- `ib_ip_min_dist` sets \f$d_{IP} = \max(d_{GP}, \mathtt{ib\_ip\_min\_dist}\,\Delta)\f$, where \f$\Delta\f$ is the smallest local cell width, so that image points of near-wall ghost points interpolate from fluid cells. The default 0 is the pure mirror (\f$d_{IP} = d_{GP}\f$). A value of about \f$\sqrt{2}\f$ in 2D (\f$\sqrt{3}\f$ in 3D) keeps the stencil off a locally planar wall.

- `ib_flux_wall = T` sets the face fluxes of a reacting wall (`surface_reaction = 1`) from its surface solve instead of from the Riemann and diffusion stencils acting on the ghost state. The ghost fill does not tie the ghost state to the surface balance (an inert species leaks through the wall and the gas gains more mass than the surface gasifies). At each face between a fluid cell and a cell of a reacting body, the species fluxes into the gas are \f$a\,\theta\,\dot m_k''\f$. Here, \f$\dot m_k'' = W_k \omega_k\f$ comes from the solve of that body cell (a ghost point with a fluid face neighbor), and \f$a = 1/(|n_x| + |n_y| + |n_z|)\f$ is its share of the wall area (a planar wall of area \f$A\f$ has \f$(|n_x| + |n_y| + |n_z|)A\f$ of staircase faces). The factor \f$\theta \le 1\f$ is a positivity factor of the fluid cell. This factor is set so that the wall faces of that cell take at most 0.9 of any species in one forward-Euler step. A species carrying less than \f$10^{-6}\f$ of the cell's wall consumption does not set this factor (such a species, a radical that the cell holds almost none of, would starve the whole wall). The mass flux is the sum of the species fluxes, and the energy flux is \f$a\,\theta \sum_k \dot m_k'' (h_k(T_s) + v_n^2/2)\f$. Conduction, pressure and viscous stresses are kept. The momentum flux is the pressure terms plus that of the blowing gas, \f$\dot m'' v_n \mathbf{n}\f$ (the momentum carried by the ghost-state mass flux is dropped). Diffusion keeps only conduction at those faces. A face whose solve failed is impermeable and inert. When `ib_surface_wrt` is on, the records of a reacting body then come only from the ghost points that set the face fluxes. Each point is weighted by \f$a\,\theta\f$ times the area of its fluid faces, such that summing `area`*`mdot` gives the mass that the gas receives. The total wall area carried by the faces is printed at start-up. Without `chemistry`, the option sets the faces of an `inj_fluid` port (see `inj_fluid`) and makes every other no-slip, non-blowing wall face impermeable, for any number of fluids. The option requires `model_eqns = 2`, HLLC, Cartesian coordinates, and no `igr`, hypoelasticity, particle clouds, `bubbles_euler`, `surface_tension` or `mhd`; with `chemistry`, also one fluid. Every body must be fixed (`moving_ibm = 0`) with none of the reacting bodies blowing (`v_blow`, `inj_species`). An inert body (`surface_reaction = 0`) that is no-slip and not blowing has a zero source. Its faces carry no mass or species, and only conduction, pressure and viscous stresses; so does the no-slip surface of a blowing body off its port (`inj_radius`). An inert body that slips, and a port that blows without `inj_fluid` (or with `inj_species`), keep the ghost-state wall. Without this option, the ghost cells of a fixed isothermal wall exchange gas with the fluid across the staircase faces. This exchange does not conserve the gas mass of a closed box (wall gas at `Twall` is denser than gas heated by the flow, and the no-slip mirror does not conserve volume). Because the wall rates are formed at the end of each Runge-Kutta stage and are not saved in restart files, the first stage after a start or restart sees an impermeable, inert wall. Under `amr` the option requires static blocks (`amr_regrid_int = 0`), since a regrid would clear the blocks' wall rates the same way. `examples/2D_ibm_wall_mass_budget` closes the gas budget of a reacting cylinder in a periodic box with and without the option.
- `ib_ip_interp` selects how the state at a ghost point's image point is interpolated from the grid. `1` is the inverse-distance weighting over the 2x2(x2) cells around the point, which drops solid cells from the stencil. `2` uses triangular-shaped-cloud (quadratic B-spline) weights over the 3x3(x3) cells around the nearest cell (Ezra, Peles & Kozak 2025, Int. J. Heat Mass Transf. 252:127314). Because the kernel is a partition of unity and smooth across cell boundaries, a wall quantity interpolated from it converges one order faster than from inverse-distance weights, which are only continuous. The TSC stencil reads solid cells, which carry the ghost values of the last correction. A point buried in a body gets no fluid weight and takes the neighbor average. The exception is a body with `inj_species`, whose image points sample fluid cells only because its ghost cells hold the injected state. The TSC option does not combine with `ib_second_order_vel`. `2` is the default (it resolves to `1` when `ib_second_order_vel = T`). Set `ib_ip_interp = 1` for the earlier inverse-distance behaviour.
- `ib_slip_ccst = T` completes the curvature-corrected symmetry technique (Dadone & Grossman) at slip walls, in addition to the curvature term of the ghost pressure. The ghost density follows the isentrope through the image point, \f$\rho_g = \rho_{IP}\,((p_g + B)/(p_{IP} + B))^{1/n}\f$ with \f$n\f$ and \f$B\f$ the stiffened-gas constants, instead of the temperature of the image point. The ghost tangential speed (relative to the wall) follows from conserved total enthalpy between the image point and the ghost, \f$|u_{t,g}|^2 = |u_{t,IP}|^2 + u_{n,IP}^2 + 2(h_{IP} - h_g)\f$, instead of copying the image point's. The scaling of the tangential speed is bounded to [0.5, 2] so that a nearly stagnant image point is not given a large velocity, and the copy is kept where no real solution exists. A ghost whose image point has a non-positive \f$p + B\f$ (a gap closing towards vacuum) keeps the pressure-scaled density and the copied tangential speed. Because conserved total enthalpy holds only for steady flow, the option is for steady or slowly varying slip flow. The option is also much more accurate with `ib_ip_interp = 2` than with inverse-distance weights and requires `model_eqns = 2`, no `chemistry` or `bubbles_euler`, and no `ib_second_order_vel`. A blowing ghost point (`v_blow`, inside a port if one is set) keeps the plain slip state, since fluid crosses the wall there; the rest of a slip wall uses the option. The default `F` leaves every result unchanged.
- `ib_wall_order = 2` fills the ghost velocity of each no-slip wall point from a quadratic wall-normal profile that passes through the wall value and two probes at one and two cell widths from the wall along the surface normal. The probes are interpolated with the same TSC weights as `ib_ip_interp = 2` (the option works with either `ib_ip_interp` setting and does not require 2). The ghost value is what enforces no-slip in the solve. Where the outer probe has too little fluid around it (a narrow gap, a rim, a neighbouring body), a ghost point uses the linear mirror, or the wall value when the first probe also lacks fluid. For a ghost point several cells deep, a probe that would lie beyond the halo also drops the point a tier. Because this is decided from the point's own geometry, the result does not depend on the domain decomposition. The share of each tier is printed at the end of the run (`[WALLFILL]`, for every case with `ib_wall_order = 2`). Ghost cells keep the values of the last correction while the option is on, which is also what `ib_ip_interp = 2` does. Slip walls, the pressure and the energy (temperature) of the ghost are unchanged by this option, which does not combine with `ib_second_order_vel`. `2` is the default (it resolves to `1` when `ib_second_order_vel = T`). `ib_wall_order = 1` gives the earlier ghost fill (the wall value).
  Measured gain (non-reacting ideal gas, tip or peak Mach 0.05, 4 to 80 cells across the gap, NVHPC on an A100): between flat walls (plane Poiseuille), the velocity and flow-rate errors are 10 to 20 times smaller than with order 1. They converge at about order 1.5 to 1.9 until they reach the level of a domain no-slip boundary, whatever the wall position inside a cell. Order 1 converges at order 1, with the no-slip acting about 0.75 cell outside the wall. In a Taylor-Couette annulus (curved walls, one rotating), the gain is 25 to 40 % of the velocity error and a factor 2 or more in the torque. Neither option converges monotonically. An error of about 0.5 % of the torque and 0.3 % of the wall speed remains at 80 cells per inner radius. The rotating wall keeps a velocity deficit that this option halves but does not remove. For 4 to 6 cells across the gap, 15 to 32 % of the ghost points use the linear mirror and the quadratic fill is not accurate (26 % velocity error at 4 cells across a flat channel). For either option, the wall shear read back from a fit to the near-wall cells does not converge. Use the flow rate or an integrated force instead.
- `ib_mass_relax = N` (N > 0) makes the gas gain exactly the mass each body gasifies (none for an inert body). The ghost-cell treatment does not conserve mass at a moving or slip wall. Because gas flows through the body's faces into ghost cells whose values are then overwritten, and cells change side as a body moves, the gas total drifts with the distance travelled and converges slowly with the grid. Each step, the gas mass that a body exchanged (the face fluxes, as `ib_heat_wrt` reports them, and the cells it covered or uncovered) minus its gasification rate is added to that body's account. Then 1/N of the account is taken out of (or put into) the fluid cells within two cells of the body. Their partial densities, momentum, energy and species are scaled by one factor, which leaves velocity, temperature and composition unchanged. `N = 1` returns the mass in the step it occurs (the choice for a fixed slip wall). A larger N smooths the correction over N steps. Only mass, not energy, is booked for the swept cells. Because the account is saved in the IB state record (`restart_data/ib_state`), a restart continues the relaxation exactly. The option requires `model_eqns = 2`, Cartesian coordinates, and no `igr` or bubbles; with `amr`, no reacting body. The default `-1` resolves at start-up to `N = 30` when any body moves, else to 0. A fixed slip wall keeps the leak unless `ib_mass_relax = 1` is set (this setting returns the mass in the step it occurs, at a cost of a few percent of a step on an A100 and more on an MI300A). The default is also 0 whenever an explicit value would be refused (cylindrical coordinates, `igr`, bubbles, `model_eqns /= 2`, a blowing body). The same holds when a body has a surface reaction (`ib_flux_wall` conserves the gas there) and with `hypoelasticity` or `mhd` (their extra variables are not scaled). Setting `0` turns the option off. Measured (inviscid ideal gas, A100 and MI300A agree to the printed digits): a circle translating at Mach 0.3 through gas at rest in a periodic box 8 diameters long changes the gas mass by +1.6e-3, +9e-4 and +6e-4 per passage through the box at 16, 24 and 32 cells per diameter. For `N = 5` or `30`, the change is under 3e-5. A fixed slip circle at Mach 0.5 gains 0.27 to 0.36 % per flow-through at 16 to 32 cells per diameter and 2e-13 with `N = 1`. This correction takes under 1e-4 of the shell's gas per step and changes the drag by 0.2 % (`N = 30`) to 1 % (`N = 1`). It hardly moves a body's Galilean twin (a translating body and the same body held in moving gas): at 40 cells per diameter, the twin mismatch of the force changes by under 0.01. The moving-to-held ratio of the conducted heat of a cold cylinder increases from 0.755 to 0.788 at 16 cells per diameter and from 0.879 to 0.915 at 32. For fixed no-slip bodies with chemistry, `ib_flux_wall` already conserves the gas to round-off, and `N = 1` gives the same total with or without it.
- `ib_uncover_fill = T` gives a cell that a moving body uncovers (solid at the last Runge-Kutta placement, fluid now) the mean density, species and pressure of the neighbours in its 3x3(x3) that were fluid at both placements. This mean replaces the cold ghost state that the cell last held (its velocity is kept: averaging it too made the drag of a moving body agree worse with its Galilean twin). By default, a cold moving wall leaves a trail of such cells, which creates gas mass and drains energy at a rate first order in the cell size. Because `ib_heat_wrt` and `ib_mass_relax` also book the filled state for the uncovered cell, their accounts stay closed. The option is off by default.
- `ib_visc_compact = T` (requires `weno_Re_flux`) replaces the WENO velocity gradient on the viscous faces within two cells of a body cell by the compact one of `weno_Re_flux = F`. The compact gradient is the normal difference across the face and the mean of the two cells' central tangential differences. The gradient of `weno_Re_flux` is built from reconstructed face values, a divergence-theorem cell gradient and a second reconstruction. Its stencil is about five cells wide, while the ghost values extend the flow only a layer or two into the body. The mirror leaves a kink at the wall, so the wide stencil carries the kink into the fluid faces next to the wall. Faces farther than two cells from a body are unchanged. The option is on by default wherever it applies (a body, `viscous`, `weno_Re_flux` and Cartesian coordinates). Without it, the WENO gradient reads solid cells past the filled ghost layers, which hold the frozen wall velocity instead of the ghost fill. Thus, with the quadratic wall (`ib_wall_order = 2`) or `ib_second_order_vel`, the fluid depended on how many layers were filled (#2041). `ib_visc_compact = F` gives the earlier gradient. Where neither it nor `weno_Re_flux_compact` is on (in cylindrical coordinates, or with both set to F), the WENO-chain face-normal gradient reads `2*weno_polyn + 2` cells into the body, so the immersed boundary fills that many solid layers instead of 3 and widens the halo to hold their image points (#2041). When this option is on and `weno_Re_flux_compact = F`, the viscous time-step cap is 0.67/0.72 (2D/3D) instead of 1.

- `ib_neighborhood_radius` controls the size of the neighborhood, where a value of $r$ indicates that any given rank is aware of IBs up to $r$ ranks away. This value defaults to 0, which leaves the radius unset so that it is selected automatically from the largest IB on any rank, each particle-cloud IB at its own radius. A value set in the case file must cover the largest body. A radius smaller than the number of rank hops that the largest body spans in a decomposed direction aborts at start-up. This parameter is required to strong-scale a case when IBs eventually grow to be larger than one full processor domain wide.
- `num_local_ibs_max` (default 30000) sizes the per-rank immersed-boundary arrays. These are the body boxes, face-flux tallies, local id list, hand-off buffers and, with `collision_model`, the collision lookup (`num_local_ibs_max*27*8` rows, about 100 MB per rank at the default). A rank that holds more owned plus neighboring bodies stops with an error. Lowering it toward the largest per-rank body count saves device memory when several ranks share a GPU; results do not depend on it.

#### Particle Clouds

A particle cloud is a compact specification of a bed of circular (2D) or spherical (3D) particles. Pre-process places the particle centres from the cloud geometry, then `particle_type` decides what they become: immersed boundaries written to `restart_data/ib_state_0.dat`, or Euler-Lagrange bubbles or particles written to `restart_data/el_bubbles_0.dat` or `restart_data/el_particles_0.dat`. Set `num_particle_clouds` to the number of beds and prepend the parameters below with `particle_cloud(j)%` where $j$ is the cloud index.

| Parameter         | Type    | Description |
| ---:              | :----:  | :---        |
| `x[y,z]_centroid` | Real    | Centre of the cloud region in the [x,y,z]-direction. |
| `length_x[y,z]`   | Real    | Extent of the cloud region in the [x,y,z]-direction for a box or a patch shape that uses lengths. |
| `particle_type`   | Integer or String | What the particles become: `1` or `"IB"` (default), `2` or `"EL_BUBBLE"`, `3` or `"EL_PARTICLE"`. |
| `num_particles`   | Integer | Number of particles to place in the region. |
| `radius`          | Real    | Radius of every particle, or the reference radius of a size distribution; unused by file packing. |
| `density`         | Real    | Particle density; each particle's mass follows from its own radius. |
| `mass`            | Real    | Mass of every particle, for IB clouds of one size (use `density` when sizes vary). |
| `radius_sigma`    | Real    | Lognormal size spread: standard deviation of ln(r / `radius`). Unset is one size. |
| `radius_min`, `radius_max` | Real | Clip of the lognormal sizes (default `radius*exp(-/+3*radius_sigma)`). |
| `radius_ratio(k)`, `radius_fraction(k)` | Real | Size classes: class k has r = `radius*radius_ratio(k)` and number fraction `radius_fraction(k)`. |
| `min_spacing`     | Real    | Minimum surface-to-surface gap between particles (centres are `2*radius + min_spacing` apart). |
| `cloud_geometry`  | Integer or String | Shape of the cloud region. |
| `region_radius`   | Real    | Radius of a circle, sphere, or cylinder region (`radius` is the particles'). |
| `angles(i)`       | Real    | Rotation of a patch-shaped region, as `patch_ib(j)%%angles(i)`. |
| `airfoil_id`      | Integer | `ib_airfoil` entry of an airfoil region. |
| `model_id`        | Integer | `stl_models` entry of an STL region. |
| `shell_inner_radius` | Real | Inner radius for hemisphere-shell clouds (`cloud_geometry = 20`). |
| `shell_outer_radius` | Real | Outer radius for hemisphere-shell clouds (`cloud_geometry = 20`). |
| `shell_axis`      | Integer | Axis the hemisphere-shell cloud opens toward (`cloud_geometry = 20`). |
| `filepath`        | String  | Particle file (`x y z u v w radius [rdot]` rows) for `packing_method = 3`. |
| `moving_ibm`      | Integer | Motion flag applied to every particle (see `patch_ib(j)%%moving_ibm`; IB clouds only). |
| `seed`            | Integer | Random seed for reproducible placement (used by `packing_method = 1`). |
| `packing_method`  | Integer or String | Algorithm used to place the particles, or `"file"` to read them. |
| `pdf`             | Real or String | Placement probability density, an analytic expression of position (default `1`, uniform). |

- `particle_type` selects what each placed particle becomes:
  - `1` / `"IB"` makes each particle a circular (2D) or spherical (3D) immersed boundary. Requires ``ib = 'T'`` and `density` (or `mass`).
  - `2` / `"EL_BUBBLE"` makes each particle an Euler-Lagrange bubble at rest whose equilibrium and initial radius is `radius`. Requires ``bubbles_lagrange = 'T'`` and `lag_params%%nBubs_glb` at least the total EL bubble count. Pre-process writes every EL bubble cloud to `restart_data/el_bubbles_0.dat`, which simulation reads on a fresh start in place of `lag_params%%input_path`, so `input_path` must not be set.
  - `3` / `"EL_PARTICLE"` makes each particle an Euler-Lagrange solid particle with radius `radius`. Requires ``particles_lagrange = 'T'`` and `particle_params%%nparticles_glb` at least the total EL particle count. Pre-process writes every EL particle cloud to `restart_data/el_particles_0.dat`, which simulation reads on a fresh start in place of `particle_params%%input_path`, so `input_path` must not be set.
- Particle size and mass:
  - By default every particle has radius `radius`.
  - `radius_sigma` draws a lognormal size distribution: ln(r / `radius`) is normal with standard deviation `radius_sigma`, redrawn outside [`radius_min`, `radius_max`]. `radius` is the median.
  - `radius_ratio(k)` and `radius_fraction(k)`, for up to 5 classes, give discrete sizes, e.g. a bidisperse bed: `radius_ratio(1) = 1`, `radius_fraction(1) = 0.7`, `radius_ratio(2) = 2`, `radius_fraction(2) = 0.3`. Fractions are by number and are normalized; counts are rounded to sum to `num_particles` exactly.
  - Radii are drawn from `seed` and placed largest first. Two particles keep at least the sum of their radii plus `min_spacing` apart. Size distributions need rejection packing.
  - `density` gives each particle the mass of its own size: density times its area (2D, per unit depth, as 2D IB forces are) or volume (3D) for IB particles. For `EL_BUBBLE` clouds it sets the mass of rigid bubbles (`bubble_model = 0`) to density times sphere volume (in 2D as well, since EL entities are spheres) instead of their gas mass. For `EL_PARTICLE` clouds it replaces `particle_pp%%rho0ref_particle` as the particle density; without it the particles take `rho0ref_particle`. IB and EL clouds of one material thus share one `density`. `mass` sets one mass for every particle and is only allowed for IB clouds of one size.
- `cloud_geometry` selects the cloud region:
  - `1` (`"box"`) uses `x[y,z]_centroid` and `length_x[y,z]` to define the region.
  - A `patch_ib` geometry number fills that patch shape, using the same is-inside test an immersed-boundary patch of that shape uses:
    - `2` circle, `3` rectangle, `4` airfoil, `5` STL model, `6` ellipse in 2D; `8` sphere, `9` cuboid, `10` cylinder (axis along x), `11` airfoil, `12` STL model in 3D. Names such as `"circle"`, `"cuboid"`, `"airfoil_2d"` and `"stl_3d"` also work.
    - The shape is centred on `x[y,z]_centroid`, sized by `region_radius` and `length_x[y,z]` as the matching `patch_ib` is by `radius` and `length_x[y,z]`, and rotated by `angles(i)`.
    - An airfoil or STL region takes its shape from `airfoil_id` (an `ib_airfoil` entry) or `model_id` (an `stl_models` entry), with the airfoil leading edge or model origin at the centroid.
    - Particle centres lie inside the shape and inside the domain; any part of the shape outside the domain is dropped. Both packing methods work for every patch shape.
  - `20` (`"hemisphere_shell"`) uses `x[y,z]_centroid`, `shell_inner_radius`, `shell_outer_radius`, and `shell_axis` to define a half-annulus in 2D and a hemisphere shell in 3D. Particle centres lie between `shell_inner_radius` and `shell_outer_radius`, on the open side of the flat face. `shell_axis` (`1`=x, `2`=y, `3`=z; default `3`) selects which axis the shell opens toward from its flat face at that axis's centroid; in 2D there is no z-axis, so any value other than `1` opens toward `+y`. The open axis needs the flat face and the full `shell_outer_radius` on its open side inside the domain; the other axis (2D) or two axes (3D) need the full shell extent (`centroid +/- shell_outer_radius`) inside the domain. A hemisphere shell also requires at least two dimensions (`n > 0`).
- `packing_method` selects how the `num_particles` are positioned within the cloud region, or read from a file:
  - `1` (rejection sampling) draws random positions and rejects any that violate `min_spacing`, producing a disordered bed. `seed` makes the placement reproducible.
  - `2` (lattice) places the particles on the optimally dense lattice (a triangular lattice in 2D and a face-centered cubic lattice in 3D) laid over the region's bounding box and clipped to the region, at a spacing, found by bisection, that leaves at least `num_particles` sites inside; the first `num_particles` of those sites are kept. If that spacing would fall below `2*radius + min_spacing`, the run aborts.
  - `3` (`"file"`) reads the particles from `filepath`, one whitespace-separated row per particle in the EL input-file layout: `x y z u v w radius` (position, initial velocity, radius), plus an optional trailing interface velocity for `EL_BUBBLE` clouds only (`x y z u v w radius rdot`); without it the bubble wall starts at rest. Blank and `#` lines are skipped. In 2D `z` is still given: IBs ignore it and sit at `z_centroid`, while EL bubbles and particles keep it, as axisymmetric runs (`cyl_coord`) place each bubble at radial position `sqrt(y**2 + z**2)`. Give `density` rather than `mass` when the radii differ. The row count must equal `num_particles`. `cloud_geometry`, `seed`, `min_spacing` and `pdf` do not apply.
- Every sampled geometry (box, patch shape, hemisphere shell) is placed the same way: candidates are drawn uniformly (rejection) or on the lattice in the region's bounding box, and kept only when the centre lies inside the region and the domain, so particles may extend past the region by up to one radius.
- `pdf` sets the relative probability density of particle centres for every sampled cloud; under lattice packing it thins the lattice sites.
  - The default, `1`, is uniform placement: uniform in area or volume, including over a hemisphere shell.
  - A string is an analytic expression that pre-process compiles in, like an analytic initial condition, so the case gets its own pre-process build. It may use `x`, `y`, `z` (the candidate centre), `xc`, `yc`, `zc` (the cloud centroid), `lx`, `ly`, `lz` (the box lengths), `ri`, `ro` (the shell radii), `r` (the particle radius), `pi` and Fortran intrinsics such as `exp` and `sqrt`.
  - Only its shape matters, so it need not be normalized, but it must be non-negative and nonzero somewhere in the region.
  - Each uniform candidate is kept with probability proportional to `pdf`, scaled by its largest value over the region as estimated from 10<sup>5</sup> samples.
  - `min_spacing` still applies, so a sharply peaked density can run out of room. The placed density follows `pdf` only while the bed is dilute: near the random-packing limit dense regions fill up and the density flattens.
  - Examples, each given to `pdf` as a string:
    - Gaussian about the centroid: `exp(-((x - xc)**2 + (y - yc)**2) / (2*(0.15*lx)**2))`
    - Linear ramp along a box: `(x - xc)/lx + 0.5`
    - Inverse-square over a hemisphere shell: `1/((x - xc)**2 + (y - yc)**2 + (z - zc)**2)`

### 5. Fluid Materials {#sec-fluid-materials}

| Parameter | Type   | Description                                    |
| ---:      | :----: |          :---                                  |
| `gamma`   | Real   | Stiffened-gas parameter \f$\Gamma\f$ of fluid.     |
| `pi_inf`  | Real   | Stiffened-gas parameter \f$\Pi_\infty\f$ of fluid. |
| `Re(1)` * | Real   | Shear viscosity of fluid.                      |
| `Re(2)` * | Real   | Volume viscosity of fluid.                     |
| `k_therm` | Real   | Thermal conductivity of fluid (Fourier heat conduction). |
| `cv`   ** | Real   | Stiffened-gas parameter $c_v$ of fluid.          |
| `qv`   ** | Real   | Stiffened-gas parameter $q$ of fluid.          |
| `qvp`  ** | Real   | Stiffened-gas parameter $q'$ of fluid.         |
| `sigma`   | Real   | Surface tension coefficient                    |
| `G`       | Real   | Shear modulus of solid.                        |
| `eos`     | Integer | Equation of state, by number or name: 1 `stiffened_gas` (default), 2 `ideal_gas`, 3 `mie_gruneisen`, 4 `jwl`, 5 `vinet`. |
| `mg_rho0`, `mg_c0`, `mg_s`, `mg_gruneisen` | Real | Mie-Gruneisen (``eos = 'mie_gruneisen'``): reference density, bulk sound speed, Hugoniot slope, Gruneisen coefficient (required). |
| `mg_s2`, `mg_s3`, `mg_gruneisen_a`, `mg_t0` | Real | Mie-Gruneisen: quadratic and cubic Hugoniot terms, density slope of the Gruneisen coefficient, reference temperature (optional, default 0). |
| `jwl_a`, `jwl_b`, `jwl_r1`, `jwl_r2`, `jwl_omega`, `jwl_rho0` | Real | JWL (``eos = 'jwl'``): \f$A\f$, \f$B\f$, \f$R_1\f$, \f$R_2\f$, \f$\omega\f$ and reference density (required). |
| `jwl_t0`  | Real   | JWL: reference temperature (optional).          |
| `vinet_k0`, `vinet_k0p`, `vinet_rho0`, `vinet_gruneisen` | Real | Vinet (``eos = 'vinet'``): bulk modulus, its pressure derivative, reference density, Gruneisen coefficient (required). |
| `vinet_gruneisen_a`, `vinet_t0` | Real | Vinet: density slope of the Gruneisen coefficient, reference temperature (optional, default 0). |

Fluid material parameters. All parameters except for sigma should be prepended with `fluid_pp(i)` where $i$ is the fluid index.

\*: Parameters that work only with `model_eqns = 2`.

\*\*: Parameters that work only with `model_eqns = 3`.

The table lists the fluid material parameters, which define the material properties of the compressible fluids used in the simulation.

- `fluid_pp(i)%%gamma` and `fluid_pp(i)%%pi_inf` define \f$\Gamma\f$ and \f$\Pi\f$ as parameters of the $i$-th fluid in the stiffened gas equation of state.

- `fluid_pp(i)%%Re(1)` and `fluid_pp(i)%%Re(2)` define the shear and volume viscosities of the $i$-th fluid, respectively.

When these parameters are undefined, fluids are treated as inviscid.
Details of implementation of viscosity in MFC can be found in \cite Coralic15.

- `fluid_pp(i)%%k_therm` sets the thermal conductivity of the $i$-th fluid, in units consistent with the rest of the (non-dimensional) case. A positive value on any fluid activates Fourier heat conduction, which adds \f$\nabla\cdot(k\nabla T)\f$ to the energy equation using the thermal-equilibrium mixture temperature and \f$k = \sum_i \alpha_i k_i\f$ (see @ref equations "Equations"). Heat conduction requires `fluid_pp(i)%%cv` to be positive on every fluid that sets it (the mixture temperature is undefined without \f$c_v\f$). It also requires `model_eqns = 2` or `model_eqns = 3` (the mixture conductivity is weighted by volume fractions that `model_eqns = 1` does not carry). In addition, `fluid_pp(i)%%eos` must be the stiffened-gas or ideal-gas equation of state. Conduction, which is independent of `viscous` and can be enabled in an otherwise inviscid run, is not supported with `igr`, nor with `chemistry` (which already carries its own mixture-averaged conduction through `chem_params%%diffusion`). With `proj_method` the conducted heat enters the pressure equation, \f$\partial_t p \mathrel{+}= -\nabla\cdot\mathbf{q}/\Gamma\f$, and the energy follows from the solved pressure. It stays explicit, so the thermal limit (`TCFL`) often sets the time step.

- `fluid_pp(i)%%cv`, `fluid_pp(i)%%qv`, and `fluid_pp(i)%%qvp` define $c_v$, $q$, and $q'$ as parameters of the $i$-th fluid in the stiffened gas equation of state.

- `fluid_pp(i)%%G` is required for `hypoelasticity`.

- `fluid_pp(i)%%eos` selects the equation of state of fluid $i$ (read by all three targets; `src/common/m_eos.fpp`). `stiffened_gas` uses `gamma` and `pi_inf`; `ideal_gas` uses `gamma` and must not set `pi_inf`. The state-dependent families `mie_gruneisen`, `jwl` and `vinet`, which set neither, are each a Mie-Gruneisen form about a reference curve \f$p_{ref}(\rho)\f$, \f$e_{ref}(\rho)\f$,
  \f[ p = p_{ref}(\rho) + \Gamma_G(\rho)\,\rho\,\big(e - e_{ref}(\rho)\big), \qquad \Gamma_G = \Gamma_0 + a\,\mu, \qquad \mu = \rho/\rho_0 - 1, \f]
  and only the selected family's `<prefix>_*` parameters may be set, with all values dimensional in the case's own units.
  - `mie_gruneisen`: the reference curve is the shock Hugoniot \f$u_s = c_0 + s\,u_p + s_2 u_p^2 + s_3 u_p^3\f$ (`mg_c0`, `mg_s`, `mg_s2`, `mg_s3`), with \f$p_H = \rho_0 u_s u_p\f$ and \f$e_H = p_H \mu / (2\rho_0(1+\mu))\f$, and \f$p_{ref} = \rho_0 c_0^2 \mu\f$ in tension (\f$\mu < 0\f$); \f$\Gamma_0\f$ = `mg_gruneisen`, \f$a\f$ = `mg_gruneisen_a`. A cubic fit is clamped at the compression where it turns over. `mg_s >= 1` is required.
  - `jwl`: the reference curve is the isentrope \f$p_{ref} = A e^{-R_1 V} + B e^{-R_2 V}\f$, \f$V = \rho_0/\rho\f$, with \f$\Gamma_G = \omega\f$ constant (`jwl_a`, `jwl_b`, `jwl_r1`, `jwl_r2`, `jwl_omega`, `jwl_rho0`). `jwl_r1 > jwl_r2 > 0` is required.
  - `vinet`: the reference curve is the Vinet cold curve \f$p_{ref} = 3K_0 (1-x) x^{-2} e^{\eta(1-x)}\f$, \f$x = (\rho_0/\rho)^{1/3}\f$, \f$\eta = 3(K_0'-1)/2\f$, which is also an isentrope (`vinet_k0`, `vinet_k0p`, `vinet_rho0`); \f$\Gamma_0\f$ = `vinet_gruneisen`, \f$a\f$ = `vinet_gruneisen_a`. `vinet_k0p > 1` is required.
  - `<prefix>_t0` is the temperature at \f$\rho_0\f$ on the reference curve, from which the temperature is integrated (with `cv`); it is needed only when a temperature is (`T_wrt`, or an Arrhenius `rburn%%ta`).
  - A state-dependent fluid requires `model_eqns = 2` or `3`, `riemann_solver = 1`, `2` or `5`, and `wave_speeds = 1`. It is not supported with bubbles, particles, `igr`, `relativity`, `mhd`, `chemistry`, `relax` or `ib`. Every patch's initial state must lie inside the equation of state. Examples: `examples/1D_mg_impact`, `examples/1D_mg_acoustic`, `examples/1D_isentropic_release` (`--eos jwl` or `vinet`).

> **Stored-form parameters:** The values `gamma`, `pi_inf`, and `Re(1)`/`Re(2)` are **not** the raw physical quantities. MFC expects transformed stored forms:
> - `gamma` = \f$1/(\gamma-1)\f$, not \f$\gamma\f$ itself
> - `pi_inf` = \f$\gamma\,\pi_\infty / (\gamma - 1)\f$, not \f$\pi_\infty\f$ itself
> - `Re(1)` = \f$1/\mu\f$ (inverse viscosity), not \f$\mu\f$ itself
>
> Setting `gamma = 1.4` for air is a common mistake. The correct value is `1.0 / (1.4 - 1.0) = 2.5`.
> See @ref sec-stored-forms and @ref sec-material-values in the Equations reference for the full table.

### 6. Simulation Algorithm {#sec-simulation-algorithm}

See @ref equations "Equations" for the mathematical models these parameters control.

| Parameter                  | Type    | Description                                    |
| ---:                       | :----:  |          :---                                  |
| `bc_[x,y,z]%%beg[end]`     | Integer | Beginning [ending] boundary condition in the $[x,y,z]$-direction (negative integer, see table [Boundary Conditions](#boundary-conditions)) |
| `bc_[x,y,z]%%vb[1,2,3]`\f$^\ddagger\f$   | Real    | Velocity in the (x,1), (y, 2), (z,3) direction applied to `bc_[x,y,z]%%beg` |
| `bc_[x,y,z]%%ve[1,2,3]`\f$^\ddagger\f$   | Real    | Velocity in the (x,1), (y, 2), (z,3) direction applied to `bc_[x,y,z]%%end` |
| `model_eqns`               | Integer | Multicomponent model: [1] \f$\Gamma/\Pi_\infty\f$; [2] 5-equation; [3] 6-equation |
| `alt_soundspeed` *         | Logical | Alternate sound speed and \f$K \nabla \cdot u\f$ for 5-equation model |
| `adv_n`   	               | Logical | Solving directly for the number density (in the method of classes) and compute void fraction from the number density |
| `mpp_lim`	                 | Logical | Clip volume fractions to [0, 1] in the equation of state (breaks interface pressure equilibrium; see below) |
| `mixture_err`              | Logical | Mixture properties correction |
| `time_stepper`             | Integer | Runge--Kutta order [1-3] |
| `adap_dt`                  | Logical | Strang splitting scheme with adaptive time stepping |
| `recon_type`               | Integer | Reconstruction Type: [1] WENO; [2] MUSCL |
| `adap_dt_tol`              | Real    | Tolerance for adaptive time stepping in Strang splitting scheme|
| `adap_dt_max_iters`        | Integer | Max iteration for adaptive time stepping in Strang splitting scheme |
| `weno_order`	             | Integer | WENO order [1,3,5] |
| `weno_eps`	               | Real    | WENO perturbation (avoid division by zero) |
| `mapped_weno`	             | Logical | WENO-M (WENO with mapping of nonlinear weights) |
| `wenoz`	                   | Logical | WENO-Z |
| `wenoz_q`                  | Real    | WENO-Z power parameter q (only for WENO7) |
| `teno`                     | Logical | TENO (Targeted ENO) |
| `teno_CT`                  | Real    | TENO threshold for smoothness detection |
| `null_weights`             | Logical | Null WENO weights at boundaries |
| `mp_weno`                  | Logical | Monotonicity preserving WENO |
| `muscl_order`              | Integer | MUSCL order [1,2] |
| `muscl_lim`                | Integer | MUSCL Slope Limiter: [1] minmod; [2] monotonized central; [3] Van Albada; [4] Van Leer; [5] SUPERBEE |
| `muscl_char`               | Logical | Limit the slopes of pressure, normal velocity and partial densities in characteristic variables (default F) |
| `int_comp`                 | Integer | Interface Compression [0] Off [1] THINC [2] MTHINC (default 0) |
| `face_bound`               | Integer | Positivity bound on reconstructed face states: [0] Off [1] Primitive bound, `model_eqns = 2` [2] Zhang-Shu bound, `model_eqns = 2` or `3` (default 0) |
| `flux_lim`                 | Integer | Flux limiter for post-process: [1] minmod; [2] MUSCL; [3] OSPRE; [4] SUPERBEE |
| `ic_eps`                   | Real    | Interface compression threshold (default: 1e-4) |
| `ic_beta`                  | Real    | Interface compression sharpness parameter (default: 1.6) |
| `riemann_solver`           | Integer | Riemann solver algorithm: [1] HLL; [2] HLLC; [4] HLLD (MHD or hypoelasticity); [5] Lax-Friedrichs |
| `hll_u_interface`          | Logical | HLL Method 2 (u-interface) for volume fraction advection (default F) |
| `low_Mach`                 | Integer | Low Mach number correction for HLLC Riemann solver: [0] None; [1] Pressure (\cite Chen22); [2] Velocity (\cite Thornber08)	 |
| `avg_state`	               | Integer | Averaged state evaluation method: [1] Roe average*; [2] Arithmetic mean  |
| `wave_speeds`              | Integer | Wave-speed estimation: [1] Direct (\cite Batten97); [2] Pressure-velocity* (\cite Toro09)	 |
| `weno_Re_flux`             | Logical | Compute velocity gradient using scalar divergence theorem	 |
| `weno_Re_flux_compact`     | Logical | With `weno_Re_flux`, take the face-normal velocity gradient as the difference across the face (default T in Cartesian coordinates) |
| `weno_avg`          	     | Logical | Arithmetic mean of left and right, WENO-reconstructed, cell-boundary values |
| `dt`                       | Real    | Time step size |
| `t_step_start`             | Integer | Simulation starting time step |
| `t_step_stop`              | Integer | Simulation stopping time step |
| `t_step_save`              | Integer | Frequency to output data |
| `t_step_print`             | Integer | Frequency to print the current step number to standard output (default 1) |
| `cfl_adap_dt`              | Logical | CFL based adaptive time-stepping |
| `cfl_const_dt`             | Logical | CFL based non-adaptive time-stepping |
| `cfl_dt`                   | Logical | Enable CFL-based time stepping |
| `cfl_target`               | Real    | Specified CFL value |
| `ramp_ratio`               | Real    | Maximum factor by which the adaptive time step may grow per time step |
| `n_start`                  | Integer | Save file from which to start simulation |
| `t_save`                   | Real    | Time duration between data output |
| `t_stop`                   | Real    | Simulation stop time |
| `surface_tension`          | Logical | Activate surface tension |
| `surface_tension_model`    | Integer | Surface tension model: [1] Capillary stress (default); [2] Balanced-force CSF (on faces in the pressure solve with `proj_method`) |
| `curvature_cap`            | Real    | Largest interface curvature times the local cell width; the capillary force is capped above it (default: no cap) |
| `viscous`                  | Logical | Activate viscosity |
| `hypoelasticity`           | Logical | Activate hypoelasticity* |
| `riemann_hypo_ADC`         | Logical | Enable hypo anti-diffusion correction for HLLC/HLLD (default F) |
| `ADC_kappa`                | Real    | ADC sensor scaling parameter (default 1.0) |
| `hypo_hll_interface_rhs`   | Logical | HLL uses interface-consistent hypo RHS (default F) |
| `igr`                      | Logical | Enable solution via information geometric regularization (IGR) \cite Cao24 (2D and 3D only) |
| `igr_order`                | Integer | Order of reconstruction for IGR [3,5] |
| `alf_factor`               | Real    | Alpha factor for IGR entropic pressure (default 10) |
| `igr_pres_lim`             | Logical | Limit IGR pressure to avoid negative values (default F) |
| `igr_iter_solver`          | Integer | Solution method for IGR elliptic solve [1] Jacobi [2] Gauss-Seidel |
| `num_igr_iters`            | Integer | Number of iterations for for the IGR elliptic solve (default 2) |
| `num_igr_warm_start_iters` | Integer | Number of iterations for the IGR elliptic solve at the first time step (default 50) |
| `proj_method`\f$^\dagger\f$ | Logical | All-Mach pressure projection (default F) |
| `proj_tol`                 | Real    | Projection solve tolerance, relative to the initial residual (default 1e-6) |
| `proj_max_iters`           | Integer | Maximum iterations of the projection pressure solve (default 100) |
| `proj_mg_omega`            | Real    | Multigrid coarse-grid correction scale for Poisson-like (low-Mach) levels, in (0, 2) (default 1.8) |
| `proj_mg_sweeps`           | Integer | Symmetric red-black smoothing sweeps per multigrid level (default 2) |
| `proj_mg_kcycle`           | Integer | Multigrid levels between K-cycle coarse corrections: [-1] automatic [0] V-cycles [N] every N levels (default -1) |
| `proj_mg_k_ranks`          | Integer | Rank count at and above which `proj_mg_kcycle = -1` uses K-cycles (default 1024) |
| `proj_mg_bottom`           | Integer | Multigrid bottom solve: [-1] automatic [1] exact [2] V-cycle (default -1) |
| `proj_mg_cg_ranks`         | Integer | Largest rank count that `proj_mg_bottom = -1` solves exactly (default 8192) |
| `proj_mg_trunc`            | Real    | Multigrid truncation depth, in screening lengths; 0 never truncates (default 1) |
| `proj_lag_corr`            | Integer | Stage-lag correction: [0] off [1] partial densities and volume fractions [2] also momentum (default 1) |
| `proj_woods_modulus`       | Logical | Six-equation model: solve with Wood's modulus instead of the frozen one (default F) |
| `proj_max_acfl`            | Real    | Cap on the projection time step, as a multiple of the explicit acoustic one (default 0: no cap) |

- \* Options that work only with `model_eqns = 2`.
- \f$^\dagger\f$ Options that work only with ``cyl_coord = 'F'``.
- \f$^\ddagger\f$ Options that work only with `bc_[x,y,z]%[beg,end] = -15` and/or `bc_[x,y,z]%[beg,end] = -16`.

The table lists simulation algorithm parameters, which specify
the options of the algorithms that integrate the governing equations of the multi-component flow from the initial condition.
Models and assumptions that are used to formulate and discretize the governing equations are described in \cite Wilfong26 and \cite Bryngelson21.
Details of the simulation algorithms and implementation of the WENO scheme can be found in \cite Coralic15.

- `bc_[x,y,z]%[beg,end]` specifies the boundary conditions at the beginning and the end of domain boundaries in each coordinate direction by a negative integer from -1 through -16.
See table [Boundary Conditions](#boundary-conditions) for details.
Boundary condition patches can be used with non-characteristic boundary conditions.
Their use is detailed in [Boundary Condition Patches](#boundary-condition-patches).

- `bc_[x,y,z]%%vb1`, `vb2` and `vb3` are the x, y and z components of the wall velocity at `bc_[x,y,z]%%beg`, and `bc_[x,y,z]%%ve1`, `ve2` and `ve3` those at `bc_[x,y,z]%%end` (default 0).
They are read only by the wall conditions, which set each ghost value to `2*v_wall - u` of its mirror cell.
Because a no-slip wall (`-16`) applies all three components, the wall can slide. A slip wall (`-15`) applies only the wall-normal one (`vb1`/`ve1` on an x boundary, `vb2`/`ve2` on y, `vb3`/`ve3` on z) and extrapolates the tangential velocity.
Because a tangential wall velocity acts on the flow only through the viscous stress, it needs `viscous = T`.

- `model_eqns` specifies the choice of the multi-component model that is used to formulate the dynamics of the flow using integers from 1 through 3,
where `model_eqns = 1`, `2`, and `3` correspond to \f$\Gamma\f$-\f$\Pi_\infty\f$ model (\cite Johnsen08), 5-equation model (\cite Allaire02), and 6-equation model (\cite Saurel09), respectively.
The difference of the two models is assessed by (\cite Schmidmayer20).
Note that some code parameters are only compatible with the 5-equation model.

- `alt_soundspeed` activates the source term in the advection equations for the volume fractions, \f$K\nabla\cdot \underline{u}\f$, that regularizes the speed of sound in the mixture region when the 5-equation model is used. It requires exactly two fluid components (\f$K\f$ is a two-fluid closure).
\cite Schmidmayer20 assesses the effect and use of the source term.

- `adv_n` activates the direct computation of number density by the Riemann solver, instead of the computation of number density from the void fraction in the method of classes.

- `mpp_lim` clips each partial density to \f$\alpha_i\rho_i \ge 0\f$ and each volume fraction to \f$0 \le \alpha_i \le 1\f$, then renormalizes \f$\sum_i \alpha_i = 1\f$ wherever the mixture \f$\rho\f$, \f$\Gamma\f$, \f$\Pi_\infty\f$ and Reynolds numbers are formed. These places are the conservative-to-primitive conversion and the time-step estimate, the reconstructed face states of every Riemann solver (HLLC also passes the clipped \f$\alpha\f$ into the volume-fraction flux), and the viscous stresses.
The transported \f$\alpha_i\f$ is not changed in the 5-equation model but is changed in the 6-equation model with `relax = F`. There, after every Runge-Kutta stage and before pressure relaxation, the clip sets \f$\alpha_i\f$, \f$\alpha_i\rho_i\f$ and \f$\alpha_i\rho_i e_i\f$ of any phase with a negative \f$\alpha_i\f$ or \f$\alpha_i\rho_i\f$ to zero. The clip also caps \f$\alpha_i\f$ at 1 and renormalizes \f$\sum_i \alpha_i = 1\f$ in the conserved state. The zeroing is not conservative.
Either way, the clip changes the \f$\alpha_i\f$ that the mixture rule sees but not the total energy. In the 5-equation model, the clipped cell and face values feed \f$\Gamma\f$ and \f$\Pi_\infty\f$ while the transported \f$\alpha_i\f$ keeps its under- or overshoot. In the 6-equation model, the conserved \f$\alpha_i\f$ is edited after the energy update. The face-state clip applies to both. A material interface moving at uniform pressure and velocity then loses pressure equilibrium once an \f$\alpha\f$ under- or overshoots. In `examples/2D_advection` (water/air, \f$N = 50\f$), the maximum \f$|p - p_0|/p_0\f$ is \f$2.5\times10^{-3}\f$ with the 6-equation model and \f$2.7\times10^{-2}\f$ with the 5-equation model with `mpp_lim = T`. Without it, the values are \f$3.7\times10^{-11}\f$ and \f$1.9\times10^{-11}\f$, respectively, at the same interface width (#2476; see @ref validation_multiphase_riemann). An undershoot of \f$\delta\f$ next to a stiff fluid moves the pressure by about \f$\delta\,\gamma\pi_\infty\f$ (250 Pa for \f$\delta\f$ = 1e-7 in water, \f$\gamma\pi_\infty\f$ = 2.35e9 Pa).
Leave it off unless a case aborts or produces a negative density without it, as can happen near strong shocks or cavitation.
To keep volume fractions bounded without it, initialize nominally pure regions with a small volume fraction of the other fluids (e.g. \f$10^{-8}\f$, as in `examples/2D_advection`) instead of exactly zero. Also prefer MUSCL with a TVD limiter (`recon_type = 2`, `muscl_lim`). In an audit of the examples (#2476), every MUSCL case kept \f$0 \le \alpha_i \le 1\f$ with `mpp_lim = F`. These cases include `examples/2D_shockbubble` run with MUSCL, whose WENO5 version undershoots to \f$\alpha = -9\times10^{-3}\f$ without `mpp_lim` (\f$-7\times10^{-4}\f$ with it). Setting `mp_weno = T` did not remove that undershoot.
Two uses are not a limiter. AMR with `num_fluids > 1` requires this option (coarse/fine volume-fraction consistency), so these runs keep this error. When `bubbles_euler = T` and `num_fluids > 1`, it selects the multi-component bubbly-liquid closure (liquid fractions scaled to \f$1 - \alpha_{\text{void}}\f$).
The case validator warns when it is on outside these two uses.

- `mixture_err` activates correction of solutions to avoid imaginary speed of sound at each grid cell.

- `time_stepper` specifies the order of the Runge-Kutta (RK) time integration scheme that is used for temporal integration in simulation, from the 1st to 5th order by corresponding integer.
Note that `time_stepper = 3` specifies the total variation diminishing (TVD), third order RK scheme (\cite Gottlieb98).

- `adap_dt` activates the Strang operator splitting scheme, which splits flux and source terms in time marching, with an adaptive time stepping strategy for the source term. The scheme requires ``bubbles_euler = 'T'``, ``polytropic = 'T'``, ``adv_n = 'T'`` and `time_stepper = 3`. Additionally, it can be used with ``bubbles_lagrange = 'T'`` and `time_stepper = 3`. By default, `adap_dt_tol` and `adap_dt_max_iters` are 1e-4 and 100, respectively.

- `weno_order` specifies the order of the WENO scheme that is used for spatial reconstruction of variables. The integers 1, 3, 5, and 7 correspond to the 1st, 3rd, 5th, and 7th order, respectively.

- `weno_eps` specifies the lower bound of the WENO nonlinear weights. It is recommended to set `weno_eps` to $10^{-6}$ for WENO-JS, and to $10^{-40}$ for other WENO variants.

- `mapped_weno` activates the WENO-M scheme in place of the default WENO-JS scheme (\cite Henrick05). WENO-M is a variant of the WENO scheme that remaps the nonlinear WENO-JS weights by assigning larger weights to non-smooth stencils, which reduces dissipation compared to the default WENO-JS scheme at the expense of higher computational cost. Only one of `mapped_weno`, `wenoz`, and `teno` can be activated.

- `wenoz` activates the WENO-Z scheme in place of the default WENO-JS scheme (\cite Borges08). WENO-Z is a variant of the WENO scheme that further reduces the dissipation compared to the WENO-M scheme. It has similar computational cost to the WENO-JS scheme.

- `wenoz_q` specifies the power parameter `q` used in the WENO-Z scheme. It controls how aggressively the smoothness coefficients scale the weights, where a higher value of `wenoz_q` increases the sensitivity to smoothness, which improves stability but worsens numerical dissipation. Because `q=1` is fixed for WENO3 and WENO5, `wenoz_q` must not be set for these orders. For WENO7, `wenoz_q` can be set to 2, 3, or 4.

- `teno` activates the TENO scheme in place of the default WENO-JS scheme (\cite Fu16). TENO is a variant of the ENO scheme that is the least dissipative, but could be less robust for extreme cases. It uses a threshold to identify smooth and non-smooth stencils, and applies optimal weights to the smooth stencils. TENO, which does not support grid stretching, is only available for `weno_order = 5` and `7` and requires `teno_CT` to be set.

- `teno_CT` specifies the threshold for the TENO scheme, a dimensionless constant, also known as $C_T$, that sets a threshold to identify smooth and non-smooth stencils. Larger values make the scheme more robust but also more dissipative. A recommended value for teno_CT is `1e-6`. When adjusting this parameter, it is recommended to try values like `1e-5` or `1e-7` for TENO5. A smaller value can be used for TENO7.

- `null_weights` activates nullification of the nonlinear WENO weights at the buffer regions outside the domain boundaries when the Riemann extrapolation boundary condition is specified (`bc_[x,y,z]%%beg[end] = -4`).

- `mp_weno` activates monotonicity preservation in the WENO reconstruction (MPWENO) such that the values of reconstructed variables do not reside outside the range spanned by WENO stencil (\cite Balsara00; \cite Suresh97).

- `muscl_order` specifies the order of the MUSCL scheme that is used for spatial reconstruction of variables. The integers 1 and 2 correspond to the 1st and 2nd order, respectively. When using `muscl_order = 2`, `muscl_lim` must be defined.

- `muscl_lim` specifies the slope limiter that is used in 2nd order MUSCL Reconstruction by an integer from 1 through 5,
where `muscl_lim = 1`, `2`, `3`, `4`, and `5` correspond to minmod, monotonized central, Van Albada, Van Leer, and SUPERBEE, respectively.
Each is the textbook limiter: the slope is nonzero whenever a cell's two one-sided differences have the same sign.

- `muscl_char = T` limits the acoustic waves \f$p \pm \rho c\, u_n\f$ and the entropy parts of the partial densities, \f$\alpha_k\rho_k\f$ less \f$\alpha_k\rho_k\, \delta p / \rho c^2\f$, in place of \f$p\f$, \f$u_n\f$ and \f$\alpha_k\rho_k\f$; other variables are limited as they are. It is not available in 3D cylindrical coordinates, where the azimuthal sweep reconstructs a Cartesian form of the velocity.
Limiting \f$p\f$ and \f$u_n\f$ separately turns part of an outgoing acoustic wave into an incoming one wherever the limiter acts, as at a characteristic boundary.
With MC, Van Albada and Van Leer, characteristic boundaries reflect much less with `muscl_char = T`.
It requires `muscl_order = 2`, `model_eqns = 2` and stiffened-gas fluids, and does not support chemistry, Euler-Euler bubbles, MHD, hypo- or hyperelasticity, relativity, continuum damage or surface tension.

- `int_comp` activates interface compression in the variable reconstruction using [1] THINC or [2] MTHINC (default off), with control parameters (`ic_eps`, and `ic_beta`).

- `face_bound` scales each cell's reconstructed face states toward the cell state, by one factor per cell and direction and only as far as a bound requires (\cite Zhang10). The limiter is inactive wherever the face states already satisfy every bound. Thus, on resolved smooth flow, the limiter leaves the reconstruction, and its order, unchanged.
`face_bound = 1` keeps face density and \f$p + p_\infty\f$ positive; with chemistry it also bounds the face gas constant and temperature (`model_eqns = 2`).
`face_bound = 2` is the Zhang-Shu bound for stiffened-gas fluids in the 5- and 6-equation models, single- or multi-fluid. This bound keeps face density and \f$p + p_\infty\f$ positive and caps the face \f$(p + p_\infty)/\rho\f$ at 1000 times its largest value over the cell and its two neighbours. This cap prevents a face scaled down to a near-zero density from setting an unbounded wave speed. The bound also keeps volume fractions in \f$[0, 1]\f$ and keeps the conservative interior point \f$(\bar U - w(U_L + U_R))/(1 - 2w)\f$ admissible, with \f$w\f$ the Gauss-Lobatto end weight: 1/12 for WENO5, 1/6 for WENO3. It bounds the total density, not each fluid's partial density, and the volume fractions only on the faces: with several fluids, one fluid can still turn negative inside a positive mixture (`examples/2D_shockbubble` with WENO5 reaches \f$\alpha_1\rho_1 = -1.2\times10^{-2}\f$ with or without it; see issue #2617). Under these bounds, the cell averages provably stay positive when \f$\Delta t \sum_d \max(|u_d| + c)/\Delta x_d \le w\f$ (forward Euler, hence each SSP-RK stage). The runs in @ref validation_positivity use larger steps and stay positive.
Use it when a shock collapses onto a near-vacuum region (blast and implosion centres, cavitation), where unlimited WENO faces go negative and the sound speed becomes NaN.

- `riemann_solver` specifies the choice of the Riemann solver that is used in simulation by an integer: 1, 2, 4, or 5 (3 is not accepted).
`riemann_solver = 1`, `2`, and `5` correspond to the HLL, HLLC, and Lax-Friedrichs Riemann solvers, respectively (\cite Toro09).
When `viscous` is on, the HLLC viscous work \f$\mathbf{u}\cdot\boldsymbol\tau\f$ at a face takes the tangential velocity as the central average of the left and right states, not the contact-upwinded state. At a no-slip wall face (domain `bc = -16` or an immersed-boundary ghost), the upwinded choice depended on the compiler and device because the contact speed is round-off while the two tangential velocities differ by order one across the mirror. Away from walls, the two choices differ by the reconstruction error.
`riemann_solver = 4` is the HLLD solver for MHD or hypoelasticity simulations. For MHD it resolves 5 of the full seven-wave structure of the MHD equations (\cite Miyoshi05).

- `hll_u_interface`: Selects between two HLL discretizations of volume fraction advection (`riemann_solver = 1`):
  - **Default** (``'F'``): \f$\partial_t \alpha_k + u\,\partial_x \alpha_k = 0\f$
  - **u-interface** (``'T'``, consistent with HLLC): \f$\partial_t \alpha_k + \partial_x(\alpha_k\, u) = \alpha_k\,\partial_x u\f$

- `low_Mach` specifies the choice of the low Mach number correction scheme for the HLLC Riemann solver, where `low_Mach = 0` is the default value and does not apply any correction scheme. `low_Mach = 1` and `2` apply the anti-dissipation pressure correction method (\cite Chen22) and the improved velocity reconstruction method (\cite Thornber08), respectively. This feature requires `model_eqns = 2` or `3`. `low_Mach = 1` works for `riemann_solver = 1` and `2`, but `low_Mach = 2` only works for `riemann_solver = 2`.

- `avg_state` specifies the choice of the method to compute averaged variables at the cell-boundaries from the left and the right states in the Riemann solver by an integer of 1 or 2,
where `avg_state = 1` and `2` correspond to Roe- and arithmetic averages, respectively.

- `wave_speeds` specifies the choice of the method to compute the left, right, and middle wave speeds in the Riemann solver by an integer of 1 and 2,
where `wave_speeds = 1` and `2` correspond to the direct method (\cite Batten97), and the indirect method that approximates the pressures and velocity (\cite Toro09), respectively.

- `weno_Re_flux` activates the scalar divergence theorem in computing the velocity gradients using WENO-reconstructed cell boundary values.
If this option is false, the velocity gradient is computed using a finite difference scheme of order 2, which is independent of the WENO order.

- `weno_Re_flux_compact` (requires `weno_Re_flux`, Cartesian coordinates) replaces, on every face, the face-normal velocity gradient of the viscous flux by the difference across the face, `(u_{j+1} - u_j)/(x_{j+1} - x_j)`, which is the gradient that `weno_Re_flux = F` uses. The tangential and cross gradients keep the WENO chain. The option is on by default wherever it applies (`weno_Re_flux = T` in Cartesian coordinates). `weno_Re_flux_compact = F` gives the earlier WENO-chain face gradient. When the option is on, the viscous time-step cap is the face-difference one (0.56/0.61/0.64 in 1D/2D/3D) instead of 1.
  The WENO chain (face values, divergence-theorem cell gradient, reconstruction of that gradient, face mean) has a damping rate of exactly zero at the checkerboard wavenumber. In a periodic box, a seeded \f$u(y) = (-1)^j\f$ mode decays at rate 0.000 with `weno_Re_flux` and at \f$4\nu/\Delta y^2\f$ (20.5 at \f$\nu = 0.005\f$, 32 cells) with `weno_Re_flux = F` or this option. A smooth mode decays at the exact nu k^2 either way.
  At a no-slip wall (`bc_y%%beg = -16`), the odd-mirror ghost forces that band, and the velocity next to the wall alternates about the exact profile (up to 6 % of the bulk velocity in the first four cells of a 32-cell channel with HLLC, 12 % in the hot-wall thermal channel), an alternation that the option removes.
  The face difference has the explicit viscous time-step limit of `weno_Re_flux = F`, which is below that of the WENO chain. The adaptive viscous step is capped to this limit (see `cfl_target`).
  The option does not touch the tangential and cross terms or the immersed-boundary walls (use `ib_visc_compact`, whose band covers faces near a body). The two options can be combined. `weno_Re_flux` requires `weno_avg = T` (see `weno_avg`).

- `weno_avg` activates the arithmetic average of the left and right, WENO-reconstructed, cell-boundary values.
This option requires `weno_Re_flux` to be true because cell boundary values are only utilized when employing the scalar divergence method in the computation of velocity gradients.
The validator rejects `weno_Re_flux = T` with `weno_avg = F`. Without the average, a cell's gradient is the difference of its own two reconstructed face values, `(vR(j) - vL(j))/dx`. With linear weights, this gradient is the fourth-order central difference, and the operator damps every mode but the checkerboard, as with the average. The nonlinear WENO weights of grid-scale noise break that behavior. In a viscous periodic box at rest, noise of 1e-6 grows to 1e-2 by t = 10 in 2D and 3D at any time step (#2435), while with `weno_avg = T` it decays. Because the same gradient also misses a jump between two cells, an impulsive start next to a wall gives zero wall shear at the first step (#2391).

- `surface_tension` activates surface tension when set to ``'T'``. Requires `sigma` to be set and `num_fluids`. The color function in each patch should be assigned such that `patch_icpp(i)%%cf_val = 1` in patches where `patch_icpp(i)%%alpha = 1 - eps` and `patch_icpp(i)%%cf_val = 0` in patches where `patch_icpp(i)%%alpha = eps`.

- `surface_tension_model` selects how the capillary force enters. `1` (default) adds the capillary stress tensor of Schmidmayer et al. as a momentum flux and its work as an energy source. `2` is a balanced-force continuum surface force: the HLLC flux takes the pressure less the face capillary pressure \f$\sigma\kappa_f c\f$, with the interface curvature \f$\kappa = -\nabla\cdot(\nabla c/|\nabla c|)\f$, so a drop at its Laplace pressure stays at rest when its curvature is uniform. In 2D axisymmetric coordinates the curvature includes the azimuthal term \f$-n_r/r\f$ and the capillary stress axis and hoop terms are not used. It requires `model_eqns = 2`, HLLC and `wave_speeds = 1`, and does not yet support 3D cylindrical coordinates or AMR. With `proj_method` the Riemann solver is not used: model `2` adds the capillary acceleration \f$\sigma\kappa\nabla c/\rho\f$ on cell faces, where the pressure gradient of the solve balances it, and the HLLC requirements above do not apply. There \f$c\f$ is the volume fraction of the first fluid and the curvature is not smoothed, whereas the HLLC form filters the color function and averages the curvature across the interface.

- `curvature_cap` \f$C\f$ bounds the capillary pressure jump at \f$\sigma C/h\f$, \f$h\f$ the smallest width of the cell, for either model: a radius of curvature below \f$h/C\f$ (a fragment of a few cells) is not resolved by the curvature estimate, which then sets an unbounded capillary pressure. Model 2 caps \f$|\kappa|\f$ at \f$C/h\f$. Model 1 has no curvature of its own: it scales \f$\nabla c\f$ by \f$\min(1, C/(h|\kappa|))\f$ with the curvature \f$\kappa\f$ of model 2, which scales its stress (homogeneous of degree one in \f$\nabla c\f$) and so keeps it conservative. On an interface resolved by more than \f$1/C\f$ cells per radius the cap does not act. It does not support AMR, 3D cylindrical coordinates or model 2 with `proj_method`.

- `viscous` activates viscosity when set to ``'T'``, which requires `Re(1)` and `Re(2)` to be set.

- `hypoelasticity`, which activates elastic stress calculations for fluid-solid interactions, requires `G` to be set in `fluid_pp`, and `fd_order` to be set (1, 2, or 4). It is compatible with HLL (`riemann_solver = 1`), HLLC (`riemann_solver = 2`), and HLLD (`riemann_solver = 4`). The Riemann solver choice determines how the elastic stress source term \f$\mathbf{S}^e\f$ is discretized:
  - **HLL**: finite-difference velocity gradient (default), or interface-consistent velocity gradient when ``hypo_hll_interface_rhs = 'T'`` (matches HLLC).
  - **HLLC**: interface-consistent velocity gradient from the Riemann solution.
  - **HLLD**: dual-pass approach resolving the elastic wave structure. Requires 2D+ and exactly 2 fluid components.
  - For hypoelastic HLLD, use characteristic boundary conditions (`bc_{x,y,z}%%beg/end` between -5 and -12) only where the domain boundary remains in a fluid region throughout the simulation. Keep material interfaces and solids out of the nearby cells used by the boundary calculation. A material present only at the numerical volume-fraction floor is allowed, even if it has nonzero `G`. These boundaries treat acoustic waves only. `alt_soundspeed` is supported.

- `riemann_hypo_ADC`: Enables anti-diffusion correction (ADC) for hypoelastic HLLC or HLLD. It blends the HLLC/HLLD flux locally toward the more diffusive HLL flux where a jump sensor (total normal stress, tangential velocity, and tangential stress) detects a strong contact or material interface. This improves robustness and reduces interfacial overshoots. Where the sensor activates, this gain in robustness comes at the expense of contact and shear resolution. `ADC_kappa` (default 1.0) scales the reference jump that normalizes the sensor. Smaller values blend more toward HLL (more diffusive and robust). The option is off by default, and leaving it off is recommended. In MFC's tested hypoelastic cases, including strong shock-interface interactions, HLLD is stable and accurate without ADC. The option is a robustness fallback intended for regimes with intense shocks and intense shear at material interfaces.

- `proj_method` advances the five-equation (`model_eqns = 2`) or six-equation (`model_eqns = 3`) model with the pressure solved implicitly, so the time step is limited by the flow speed rather than the sound speed (see @ref equations "Equations").
The pressure solve replaces the Riemann solver: `riemann_solver`, `wave_speeds` and `avg_state` are optional and ignored, and `low_Mach` is not allowed.
The `proj_mg_*` parameters set the multigrid preconditioner of the pressure solve; the defaults suit most cases, and [Projection method iterative solve tuning](#sec-projection-solve-tuning) explains how to choose them.
Immersed boundaries (`ib`) must be stationary, no-slip, adiabatic, inert and without blowing or injection (no `moving_ibm`, `slip`, `ib_slip_ccst`, `thermal_bc`, `wall_column`, `surface_reaction`, `v_blow`, `inj_fluid`, `inj_species` or `inj_tau`). They are not supported with `amr`, `ib_flux_wall`, `ib_mass_relax > 0`, `ib_heat_wrt` or particle clouds. The pressure solve closes the faces of the cells a body covers, so it sees a staircase wall with no flow through it, while the ghost cells set the velocity condition at the body's surface for advection and viscosity. A slip wall is rejected because that staircase stalls the flow along any wall that does not lie on cell faces. The recorded body force (`ib_force_wrt`) is the pressure solved in each RK stage on those faces, weighted by the stage's share of the step, plus the viscous flux through them.
A restart rebuilds the face velocity from the cell velocities, as it is not saved, so a restarted run agrees with an uninterrupted one to about 1e-4 in relative terms, not bit for bit. With `cfl_adap_dt` it takes its first step from the limits of the state it resumes, without the acoustic-limited step or ramp of a fresh start (see `proj_max_acfl`).

- `proj_mg_omega` scales the coarse-grid correction on Poisson-like (low-Mach) levels; each level eases it toward 1 as compressibility dominates.
It must lie in (0, 2) for the preconditioner to stay symmetric positive definite.

- `proj_mg_kcycle` sets how often a K-cycle replaces a V-cycle's coarse correction with two flexible-CG steps, which keeps iteration counts from growing with the grid:
  - `-1` (default): V-cycles when the hierarchy is truncated (`proj_mg_trunc`); otherwise V-cycles below `proj_mg_k_ranks` ranks and K-cycles every 2 levels at or above it.
  - `0`: plain V-cycles.
  - `N > 0`: a K-cycle every `N` levels.

- `proj_mg_k_ranks` is the rank count at and above which `proj_mg_kcycle = -1` uses K-cycles (every 2 levels) in solves that reach the bottom untruncated.

- `proj_mg_bottom` selects the bottom solve, the problem left at one cell per rank, gathered to every rank:
  - `-1` (default): exact with V-cycles up to `proj_mg_cg_ranks` ranks, else the V-cycle.
  - `1`: exact (dense factorization up to 128 cells, else CG).
  - `2`: one V-cycle that coarsens it further.

- `proj_mg_cg_ranks` is the largest rank count that `proj_mg_bottom = -1` solves exactly, with V-cycles. Past it, the cost of an exact bottom solve, which every rank repeats, outgrows the iterations it saves.

- `proj_mg_trunc` stops the multigrid at the first level whose spacing spans this many screening lengths (about c*dt, the acoustic CFL in cells). That level is only smoothed; the coarser levels and the gathered bottom solve are skipped. `0` never truncates.

- `proj_lag_corr` corrects the stage lag: each stage transports with the face velocity from before the pressure solve, and the correction moves the transported variables by the difference afterwards.
  - `0`: off.
  - `1` (default): partial densities and volume fractions, which keeps density on the isentrope of its pressure.
  - `2`: also momentum.

- `proj_woods_modulus` uses the Wood's modulus rather than the frozen modulus sum(alpha_k K_k).

- `proj_max_acfl` caps the projection time step, with `cfl_adap_dt` or `cfl_const_dt`, at this multiple of the explicit acoustic one. With the default, 0, only the advective limit applies, so these modes need a positive value or a body force to bound `dt` for fluid at rest. With `cfl_adap_dt` the first step is acoustic-limited and `dt` then grows by at most `ramp_ratio` per step (1.1 when `ramp_ratio` is unset).

#### Boundary Condition Patches {#boundary-condition-patches}

| Parameter              | Type    | Description                                                     |
| ---:                   | :----:  |          :---                                                   |
| `num_bc_patches`       | Integer | Number of boundary condition patches                            |
| `dir`*                 | Integer | Direction of the boundary patch. [1]: x; [2]: y; [3]: z         |
| `loc`*                 | Integer | Location of the patch in the domain                             |
| `type`*                | Integer | The geometry of the patch. [1]: Line [2]: Circle [3]: Rectangle |
| `x[y,z]_centroid`*     | Real    | Centroid of the boundary patch in the x[y,z]-direction          |
| `length_x[y,z]`*       | Real    | Length of the boundary patch in the x[y,z]-direction            |
| `radius`*              | Real    | Radius of the boundary patch                                    |
*: These parameters should be prepended with `patch_bc(j)%` where $j$ is the patch index.

Boundary condition patches can be used with the following boundary condition types:
- `-2` reflective
- `-3` ghost cell extrapolation
- `-15` slip wall
- `-16` no-slip wall
- `-17` Dirichlet

Line segments along each domain edge are supported for 2D simulations. Squares and circles on each face are supported for 3D simulations.
With ``cyl_coord = 'T'`` in 3D, a circle on an x face takes its centroid in Cartesian y and z (y = r sin(theta), z = r cos(theta), as for the initial-condition patches). On the wall r = R (`dir = 2`, `loc = 1`) it takes `centroid(1)` = x and `centroid(3)` = theta, and measures theta as arc length R (theta - theta_c). A patch on the axis face (`dir = 2`, `loc = -1`) is rejected, in 2D axisymmetric runs too.

#### Constant Time-Stepping

- `dt` specifies the constant time step size used in the simulation.
The value of `dt` must be small enough to satisfy the Courant-Friedrichs-Lewy (CFL) condition.

- `t_step_start` and `t_step_stop` define the time steps at which the simulation starts and ends.

`t_step_save` is the time step interval for data output during simulation.
To newly start the simulation, set `t_step_start = 0`. To restart the simulation from $k$-th time step, set `t_step_start = k`. See @ref running "Restarting Cases".
When `t_step_start > 0`, `./mfc.sh run` skips `pre_process` by default, since it would otherwise overwrite the
restart data being resumed from. Pass `-t pre_process` explicitly (as in the restart workflow) if regenerating it is intended.

#### Adaptive Time-Stepping

- `cfl_adap_dt` enables adaptive time stepping with a constant CFL when true.

- `cfl_const_dt` enables constant `dt` time-stepping where `dt` results in a specified CFL for the initial condition.

- `cfl_target` specifies the target CFL value, which bounds the acoustic number in each direction as well as the diffusive numbers \f$D\,\Delta t\sum_d \Delta x_d^{-2}\f$ of viscosity (`VCFL`, \f$D = (4\mu/3 + \mu_b)/\rho\f$) and conduction (`TCFL`, \f$D = k/(\rho c_v)\f$). RK3 remains stable up to about 0.63 (0.5 for RK1 and RK2).
  The viscous number is min(`cfl_target`, cap), where the cap is about 0.9 of the largest VCFL measured stable with SSP-RK3 for the viscous stencil in use (periodic box with seeded noise, 1D/2D/3D).
  The cap is 0.56/0.61/0.64 for the face-difference gradient (`weno_Re_flux = F`, `weno_Re_flux_compact`), 0.67/0.72 (2D/3D) for `ib_visc_compact`, and 1 for the WENO chain of `weno_Re_flux` (measured stable to about 1.6 in 2D and capped at 1 so that a run never exceeds the `VCFL <= 1` check of `run_time_info`).
  When the cap sets the step, a one-time warning says so, and for a fixed `dt`, the simulation warns at start-up when dt exceeds the capped viscous step of the initial state. `chem_params%%transport_dt` and `igr` are not capped.

- `ramp_ratio`, which must be at least 1, limits how much the adaptive time step can grow from one time step to the next. `dt` is capped at `ramp_ratio` times the previous `dt`. When it is unset, the time step growth is unlimited.

- `n_start` specifies the save file to start at.

- `t_save` specifies the time interval between data output during the simulation.

- `t_stop` specifies at what time the simulation should stop.

To newly start the simulation, set `n_start = 0`. To restart the simulation from $k$-th time step, see @ref running "Restarting Cases".

### 7. Formatted Output {#sec-formatted-output}

| Parameter               | Type    | Description                                    |
| ---:                    | :----:  |          :---                                  |
| `format`                | Integer | Output format. [1]: Silo-HDF5; [2] Binary	|
| `precision`             | Integer | [1] Single; [2] Double	 |
| `parallel_io`           | Logical | Parallel I/O	|
| `file_per_process`      | Logical | Whether or not to write one IO file per process |
| `cons_vars_wrt`         | Logical | Write conservative variables |
| `prim_vars_wrt`         | Logical | Write primitive variables	|
| `rank_time_wrt`         | Logical | Print the per-phase wall-time budget of the AMR step, the block-balance report and the AMR memory table |
| `alpha_rho_wrt(i)`      | Logical | Add the partial density of the fluid $i$ to the database |
| `rho_wrt`               | Logical | Add the mixture density to the database	 |
| `mom_wrt(i)`            | Logical | Add the $i$-direction momentum to the database	 |
| `vel_wrt(i)`            | Logical | Add the $i$-direction velocity to the database	  |
| `E_wrt`                 | Logical | Add the total energy to the database	 |
| `pres_wrt`              | Logical | Add the pressure to the database	|
| `alpha_wrt(i)`          | Logical | Add the volume fraction of fluid $i$ to the database	|
| `alpha_rho_e_wrt(i)`    | Logical | Add the partial internal energy of fluid $i$, `alpha_rho_e<i>` (6-equation model, `model_eqns = 3`, only; `cons_vars_wrt` writes all of them) |
| `gamma_wrt`             | Logical | Add the specific heat ratio function to the database	|
| `heat_ratio_wrt`        | Logical | Add the specific heat ratio to the database	|
| `ib_force_wrt`          | Logical | Record the immersed-boundary force history to `D/ib_forces.dat` (default off) |
| `ib_force_stride`       | Integer | Stride, in time steps, of the per-step immersed-boundary force record (default 1) |
| `ib_surface_wrt`        | Logical | Write the wall temperature and gasified mass flux at each surface point of the non-injecting IBs of a chemistry run, at every save (default off) |
| `ib_heat_wrt`           | Logical | Record each immersed body's mass loss and heat exchange rates to `D/ib_heat.dat` (default off) |
| `ib_state_wrt`          | Logical | Parameter to handle writing IB state on saves and outputting the state as a point mesh to SILO files. |
| `pi_inf_wrt`            | Logical | Add the liquid stiffness function to the database |
| `pres_inf_wrt`          | Logical | Add the liquid stiffness to the formatted database	 |
| `c_wrt`                 | Logical | Add the sound speed to the database	 |
| `T_wrt`                 | Logical | Add each fluid's temperature to the database (needs `cv` > 0) |
| `omega_wrt(i)`          | Logical | Add the $i$-direction vorticity to the database	 |
| `schlieren_wrt`         | Logical | Add the numerical schlieren to the database|
| `qm_wrt`                | Logical | Add the Q-criterion to the database (3D Cartesian only)|
| `liutex_wrt`            | Logical | Add the Liutex to the database (3D Cartesian only)|
| `cf_wrt`                | Logical | Write color function field |
| `chem_wrt_Y(i)`         | Logical | Write the mass fraction of species $i$ as `Y_<species name>` (chemistry; `prim_vars_wrt` writes all of them) |
| `chem_wrt_T`            | Logical | Write temperature field for chemistry output |
| `fft_wrt`               | Logical | Enable FFT output |
| `sim_data`              | Logical | Write interface and energy data files (post_process) |
| `down_sample`           | Logical | Enable output downsampling |
| `fd_order`              | Integer | Order of finite differences for computing the vorticity and the numerical Schlieren function [1,2,4] |
| `schlieren_alpha(i)`    | Real    | Intensity of the numerical Schlieren computed via `alpha(i)` |
| `probe_wrt`             | Logical | Write the flow chosen probes data files for each time step	|
| `num_probes`            | Integer | Number of probes	|
| `probe(i)%[x,y,z]`      | Real	  | Coordinates of probe $i$	|
| `output_partial_domain` | Logical | Output part of the domain |
| `[x,y,z]_output%%beg`    | Real    | Beginning of the output domain in the [x,y,z]-direction |
| `[x,y,z]_output%%end`    | Real    | End of the output domain in the [x,y,z]-direction |
| `lag_txt_wrt`           | Logical | Write Lagrangian bubble data to `.dat` files |
| `lag_header`            | Logical | Write header to Lagrangian bubble `.dat` files |
| `lag_db_wrt`            | Logical | Write Lagrangian bubble data to silo/hdf5 database files |
| `lag_id_wrt`            | Logical | Add the global bubble idea to the database file |
| `lag_pos_wrt`           | Logical | Add the bubble position to the database file |
| `lag_pos_prev_wrt`      | Logical | Add the previous bubble position to the database file |
| `lag_vel_wrt`           | Logical | Add the bubble translational velocity to the database file |
| `lag_rad_wrt`           | Logical | Add the bubble radius to the database file |
| `lag_rvel_wrt`          | Logical | Add the bubble radial velocity to the database file |
| `lag_r0_wrt`            | Logical | Add the bubble initial radius to the database file |
| `lag_rmax_wrt`          | Logical | Add the bubble maximum radius to the database file |
| `lag_rmin_wrt`          | Logical | Add the bubble minimum radius to the database file |
| `lag_dphidt_wrt`        | Logical | Add the bubble subgrid velocity potential to the database file |
| `lag_pres_wrt`          | Logical | Add the bubble pressure to the database file |
| `lag_mv_wrt`            | Logical | Add the bubble vapor mass to the database file |
| `lag_mg_wrt`            | Logical | Add the bubble gas mass to the database file |
| `lag_betaT_wrt`         | Logical | Add the bubble heat flux model coefficient to the database file |
| `lag_betaC_wrt`         | Logical | Add the bubble mass flux model coefficient to the database file |
| `lag_temp_wrt`          | Logical | Write particle temperature in K when heat transfer is enabled |
| `lag_voidfrac_wrt`      | Logical | Add the particle volume fraction in the host cell to the database file (`particles_lagrange` only) |

The table lists formatted database output parameters, which define the output variables, the output file types and data formats, and the options for post-processing.

- `format` specifies the choice of the file format of data file outputted by MFC by an integer of 1 and 2, where `format = 1` and `2` correspond to Silo-HDF5 format and binary format, respectively, both of which are supported by `./mfc.sh viz` (see @ref visualization "Flow Visualization"). Silo-HDF5 requires the h5py Python package; binary has no extra dependencies.

- `precision` specifies the choice of the floating-point format of the data file outputted by MFC by an integer of 1 and 2, where `precision = 1` and `2` correspond to single-precision and double-precision formats, respectively.

- `parallel_io` activates parallel input/output (I/O) of data files. It is highly recommended to activate this option in a parallel environment. With Cray MPICH, new files are striped over all Lustre OSTs (the MPI-IO hint striping_factor = -1), replacing the directory's or site's layout.
When parallel I/O is active, MFC inputs and outputs a single file throughout pre-process, simulation, and post-process, regardless of the number of processors used.
Parallel I/O enables the use of different numbers of processors in each process (e.g., simulation data generated using 1000 processors can be post-processed using a single processor).

- `file_per_process` deactivates shared file MPI-IO and activates file per process MPI-IO.
The default behavior is to use a shared file. File per process is useful when running on >10K ranks.
If `file_per_process` is true, then pre_process, simulation, and post_process must be run with the same number of ranks.

- `cons_vars_wrt` and `prim_vars_wrt` activate the output of conservative and primitive state variables into the database.

- ``[variable's name]_wrt`` activates the output of each specified variable into the database.

- `schlieren_alpha(i)` specifies the intensity of the numerical Schlieren of $i$-th component and must be specified for every fluid when `schlieren_wrt` is enabled.

- `fd_order` specifies the order of the finite difference scheme used to compute the vorticity from the velocity field and the numerical schlieren from the density field using an integer of 1, 2, and 4,
where `fd_order = 1`, `2`, and `4` correspond to the first, second, and fourth-order finite difference schemes.

- `probe_wrt` activates the output of state variables at coordinates specified by `probe(i)%[x;y,z]`.

- `ib_state_wrt` is used to trigger post-processing of the IB state, which is written out as a point mesh in the SILO files. When no IBs are moving, it also triggers force and torque calculation so that those values may be written to the output state files.

- `ib_force_wrt` records the force, torque and kinematics of every immersed boundary in a single shared text file, `D/ib_forces.dat`, described below. It needs no other output flag and turns on the force and torque calculation itself when no body moves. It is off by default. Writing the history every step is a cost at large rank counts that a run should opt into instead of inheriting. For runs long enough that the history itself becomes large, `ib_force_stride` writes only every N-th step.

- `ib_surface_wrt` writes, at every save, one text file per rank, `D/ib_surface_<rank>_<save>.dat`. The file, which has no header, has a line per surface point of each non-injecting IB (`inj_species` = 0) of a chemistry run, with columns `x y z ib nx ny nz area T_wall mdot`. `ib` is the global IB index, `(nx, ny, nz)` the level-set normal, `T_wall` the surface temperature [K] and `mdot` the gasified mass flux [kg/m^2/s] from the surface solve (0 on an inert surface). `area` [m^2, or m per unit depth in 2D] is the surface that each point stands for. Summing `area` times `mdot` over an IB's lines gives its mass loss rate [kg/s], and `mdot`/`rho_solid` is the local surface regression rate. The points are the ghost points within two cell sizes \f$h = V_\mathrm{cell}^{1/d}\f$ of the surface, each weighted by cell volume/(2h). For circles, spheres and cylinder sides, the weight is also scaled by \f$(R/(R - \mathrm{depth}))^{d-1}\f$, the area ratio between the surface and the layer in which the point sits. The areas then sum to the surface area without bias (a sphere at R = 12h: within 0.3%; a circle at R = 20h: within about 1%); other shapes keep the uncorrected band, which underestimates a convex surface by about \f$(d-1)\,h/R\f$.

#### Immersed-boundary force history {#sec-ib-force-history}

`D/ib_forces.dat` holds one fixed-width record per body per written step. Its twenty columns are

| Columns | Quantity |
| ---:    | :---     |
| 1       | body id (the global `patch_ib` index) |
| 2       | time |
| 3-5     | force, x/y/z |
| 6-8     | torque, x/y/z |
| 9-11    | velocity, x/y/z |
| 12-14   | angular velocity, x/y/z |
| 15-17   | angles about x/y/z |
| 18-20   | centroid, x/y/z |

The force and torque are the momentum that the fluid exchanges with the body. They are the inviscid and viscous fluxes of the latest RK stage, summed over the faces between body cells and fluid cells, with the torque taken about the centroid using each face's centre. These are the fluxes that the right-hand side differences. With `proj_method`, the pressure part is instead the pressure solved in each RK stage, weighted by the stage's share of the step. For hypoelastic HLLD, which assembles two flux sets, they are the hat-L flux at a fluid cell's right face and the hat-R flux at its left. For a moving body (`moving_ibm` > 0), the momentum flux is taken through a face that moves with the wall. The momentum density of the face (the mean of its fluid and body cell) times the wall's normal velocity (`vel` + `angular_vel` x the lever arm, along the face normal) is removed from the flux, so the force is that of the body frame and does not depend on the body's velocity through the grid. Because this correction uses the state, not the face mass flux, a leak of the staircase ghost cells does not enter it. Collision and body forces (`bf_x` etc. times `mass`) are added to them.

The file carries no header line, because every record sits at a computed byte offset and a header would shift them all. Each record is exactly 353 bytes including its newline (`I10` followed by nineteen `1X,ES17.9E3` fields), so the whole file loads with `numpy.loadtxt` and a single body or step can be read without scanning it:

```
row    = t_step / ib_force_stride - t_step_start / ib_force_stride - 1
offset = (row * num_ibs + ib_id - 1) * 353
```

Rows count from the first step that the run records, not from `t_step`, so that row 0 is the first row of the file whether the run starts at step 0 or resumes from a restart. The first recorded step is the first multiple of `ib_force_stride` after `t_step_start`; `t_step_start` itself is skipped because at that point the force is still the one from before the run began. The last row is the run's final step if that step is a multiple of `ib_force_stride`, and otherwise the last multiple before it.

A resumed run writes `D/ib_forces_<t_step_start>.dat` (`D/ib_forces_n<n_start>.dat` with `cfl_dt`) instead of overwriting `D/ib_forces.dat`. When each run resumes from the final step of the run before it, the files concatenate in order with no row repeated and none of the `ib_force_stride` sampling missing, which holds for any stride with a fixed `dt`. Because the step counter restarts at 0 in each run for `cfl_dt`, only `ib_force_stride = 1` gives an unbroken history, and a larger stride can leave up to `ib_force_stride - 1` unrecorded steps at the end of each run. A run killed mid-way has no final row and may hold rows past the restart from which it is resumed.

Because rows are written in global body-id order, the file is byte-identical however the domain is decomposed, and no merge step is needed after a parallel run.

#### Immersed-boundary heat history {#sec-ib-heat-history}

`ib_heat_wrt` writes `D/ib_heat.dat` alongside, whether or not `ib_force_wrt` is set. That file has the same rows and resumed-run naming (`ib_force_stride`, row and offset formulas above, 101-byte records: `I10` and five `1X,ES17.9E3` fields). Its six columns are, per unit depth in 2D,

| Columns | Quantity |
| ---:    | :---     |
| 1       | body id (the global `patch_ib` index) |
| 2       | time |
| 3       | gasification rate [kg/s], positive when the body loses mass |
| 4       | face mass outflow [kg/s] |
| 5       | heat rate Q [W], positive into the body |
| 6       | Stored `Twall` value [K] |

For `thermal_bc = 2`, the stored `Twall` is the initial gas-layer reference only when `thermal_layer > 0`. Otherwise, the stored value has no physical significance. Use `ib_surface_wrt` for the per-point surface temperature used in ghost reconstruction, including the fallback temperature where recorded.

The body's mass loss is the gasification rate, which is the surface-solve mass flux integrated over the body, \f$\sum\f$ `area`\f$\cdot\f$`mdot` of the `ib_surface_wrt` points (0 for an inert body). Columns 4 and 5 are the step's mass out of and energy into the body summed over its faces, as for `thermal_bc = 3` above. For a `thermal_bc = 3` body, Q also includes \f$c_s (T - 298.15\,\mathrm{K})\f$ times column 3, so there Q is exactly the fluid's part of \f$m c_s\, dT/dt\f$ (add `heat_power` and radiation for the whole balance). For a `thermal_bc = 2` body with `emissivity` \f$> 0\f$, the radiative loss \f$\varepsilon\sigma(T_s^4-T_\mathrm{rad}^4)\f$ leaves through the surface solve and is in none of the columns: for a whole-body energy balance, add its integral over the surface, the sum over the `ib_surface_wrt` lines of `area` times \f$\varepsilon\sigma(T_\mathrm{wall}^4-T_\mathrm{rad}^4)\f$. The face mass outflow, which also carries the mass that the ghost-cell reconstruction does not conserve, is not the gasification rate. On a reacting cylinder at 20 cells per diameter, this mass can be a net inflow several times the gasification rate. As for the force, a row carries the exchange over the previous step and `Twall` at its end, so that with `ib_force_stride = 1`, \f$\sum\f$ (column 3)\f$\cdot\Delta t\f$ over the rows approximates the mass that the body lost (the gasification rate is the last Runge-Kutta stage's, not stage-weighted like columns 4 and 5). For a larger stride, where a row holds one step of every `ib_force_stride`, the sum no longer applies. Because every body is summed, a fixed-`Twall` reacting surface gets its mass loss and a heated wall its heat transfer. Both `ib_heat_wrt` and `thermal_bc = 3` require `chemistry` and Cartesian coordinates. `thermal_bc = 3` also requires fixed bodies, while `ib_heat_wrt` also records moving bodies (not with `amr`). A moving body's heat is booked in its own frame, in which each face's energy flux is taken as \f$f_E - \mathbf{V}_b\cdot\mathbf{f}_{mom} + \tfrac12|\mathbf{V}_b|^2 f_m\f$ (\f$\mathbf{V}_b = \mathbf{V} + \boldsymbol\omega\times\mathbf{r}\f$ at the face). This is because the lab flux also carries the wall's pressure and viscous work and the energy of the gas that the wall moves through, which are not heat into the body. Because the grid faces do not move with the wall, the gas energy \f$E - \rho\mathbf{u}\cdot\mathbf{V}_b + \tfrac12\rho|\mathbf{V}_b|^2\f$ and the mass of every cell that the body covers or uncovers at each Runge-Kutta placement are added to columns 5 and 4 (the swept cells). Column 5 is the energy that the body takes, not the conducted heat alone: the mass of column 4 carries its enthalpy with it. A wall that should be impermeable still exchanges a little mass through the ghost cells and the swept cells (column 4 is then not zero), so that an adiabatic wall (`thermal_bc = 0`) books a small spurious \f$Q\f$, of either sign, for a held body as well as a moving one. Pressure work is not in it (a moving body is booked in its own frame, above). For a circle at 100 m/s in 1000 K gas, the measured \f$\int Q\,dt\f$ at 80 us (J/m) is -0.023, -0.008 and -0.0035 at 16, 32 and 64 cells per diameter, and for the same body held in gas at -100 m/s it is +0.003, +0.020 and +0.016. For an impermeable adiabatic wall, \f$Q_c = Q + h_0\,\dot m_\mathrm{out}\f$ removes the enthalpy of the exchanged mass, where \f$\dot m_\mathrm{out}\f$ is column 4 and \f$h_0\f$ is the specific total enthalpy of the undisturbed gas in the body frame (\f$h + |\mathbf{V}_b|^2/2\f$). \f$\int Q_c\,dt\f$ is then +0.004, +0.002, +0.001 (moving) and +0.002, +0.001, +0.0008 (held), values that are the same for the twin to a factor of two and halve per grid doubling. At 200 m/s in 500 K gas, the moving and held \f$Q_c\f$ also agree (0.011 and 0.012 at 16 cells per diameter, 0.006 and 0.006 at 32, at 10 us) and halve, but they do not vanish. \f$Q_c\f$ does not apply to an isothermal wall, where the exchanged mass carries an enthalpy between that of the wall and of the gas. Neither does it apply to a gasifying surface, whose mass flow is real. A restart reads `Twall` from `restart_data/ib_state` only for `thermal_bc = 3` bodies. State files from before the record grew to 22 fields (the last is the `ib_mass_relax` bank) cannot be restarted, in which case the run stops with a message naming the file.

- `output_partial_domain` activates the output of part of the domain specified by `[x,y,z]_output%%beg` and `[x,y,z]_output%%end`.
This is useful for large domains where only a portion of the domain is of interest.
It is not supported when `precision = 1` and `format = 1`.
It also cannot be enabled with `flux_wrt`, `heat_ratio_wrt`, `pres_inf_wrt`, `c_wrt`, `omega_wrt`, `ib`, `schlieren_wrt`, `qm_wrt`, or `liutex_wrt`.

#### 7.1 Adaptive Mesh Refinement (AMR) {#sec-amr}

Block-structured AMR places refined blocks over the base grid and rebuilds them around high density gradients every
`amr_regrid_int` steps. Conservative ghost fills, refluxing and restriction couple the blocks to the base grid.
@ref amr describes the algorithm, supported physics and limitations. AMR requires `model_eqns = 2` or `3`,
`time_stepper = 1`, `2` or `3`, WENO or IGR, and a uniform Cartesian grid.

| Parameter               | Type    | Description |
| ---:                    | :----:  | :--- |
| `amr`                   | Logical | Enable AMR (default F) |
| `amr_block_beg(i)`      | Integer | Initial block start, level-0 cell index in direction $i$ (inclusive) |
| `amr_block_end(i)`      | Integer | Initial block end, level-0 cell index in direction $i$ (inclusive) |
| `amr_regrid_int`        | Integer | Steps between regrids; 0 keeps the initial block (default 0) |
| `amr_tag_eps`           | Real    | Tagging threshold on the normalized density jump; > 0 with regrid (default 0.1) |
| `amr_tag_abs`           | Logical | Tag on the absolute jump; `amr_tag_eps` then has the units of the tagged variable (default F) |
| `amr_tag_var`           | Integer | Tagged variable: 1 total density, 2 volume fraction of fluid 1, 3 velocity magnitude (needs `amr_tag_abs`), 4 pressure (not with relativity), 5 vorticity (magnitude times the cell size against `amr_tag_eps`; 2D/3D), 6 temperature (chemistry), 7 mass fraction of species `amr_tag_species` (chemistry, needs `amr_tag_abs`) (default 1) |
| `amr_tag_species`       | Integer | Species index tagged by `amr_tag_var = 7` (default 1) |
| `amr_buf`               | Integer | Padding around tagged cells in coarse cells; >= 1 with regrid (default 3) |
| `amr_cluster_eff`       | Real    | Minimum tag efficiency of a clustered box, in (0, 1] (default 0.7) |
| `amr_blocking_factor`   | Integer | Minimum box width in coarse cells (default 4; 1 = none) |
| `amr_max_grid_size`     | Integer | Maximum box width in coarse cells; 0 derives it from the decomposition, tiling regrid boxes down to 16 cells until there is one per rank (default 0) |
| `amr_max_blocks`        | Integer | Maximum number of blocks (default 1024) |
| `amr_max_level`         | Integer | Number of refined levels (default 1) |
| `amr_ref_ratio`         | Integer | Refinement ratio, 2 or 4; 4 allows one level (default 2) |
| `amr_subcycle`          | Logical | `amr_ref_ratio` steps per parent step on each refined level, any depth; `time_stepper = 2` or `3` (default F) |
| `amr_prolong`           | Integer | Prolongation: 1 limited linear, 2 quartic with a positivity fallback (default 1) |
| `amr_place_owner`       | Logical | Place each block on the rank owning most of its coarse cells (default F) |
| `amr_snap`              | Integer | Regrid hysteresis in coarse cells, <= `amr_buf - 2`; under regrid only with `amr_max_level = 1` (default 0; set by the toolchain then) |
| `amr_device_pack`       | Logical | Fused device pack/unpack of the coarse-patch exchange (default F; set by the toolchain for every AMR case) |

Each save writes the block hierarchy and fine solution next to the level-0 restart data; a restart reads the block geometry from it, not from `amr_block_beg`/`amr_block_end`.

### 8. Acoustic Source {#sec-acoustic-source}

| Parameter                             | Type    | Description |
| ---:                                  | :----:  | :--- |
| `acoustic_source`                     | Logical | Acoustic source module activation |
| `num_source`                          | Integer | Number of acoustic sources |
| `acoustic(i)%%support`                | Integer | Geometry of spatial support for the acoustic source |
| `acoustic(i)%%dipole`                 | Logical | Dipole source activation (optional; default = false -> monopole) |
| `acoustic(i)%%loc(j)`                 | Real    | $j$-th coordinate of the point that defines the acoustic source location |
| `acoustic(i)%%pulse`                  | Integer | Acoustic wave form: [1] Sine [2] Gaussian [3] Square [4] Broadband  |
| `acoustic(i)%%npulse`                 | Real    | Number of pulse cycles |
| `acoustic(i)%%mag`                    | Real    | Pulse magnitude	|
| `acoustic(i)%%frequency`              | Real    | Sine/Square - Frequency of the acoustic wave  (exclusive) |
| `acoustic(i)%%wavelength`             | Real    | Sine/Square - Wavelength of the acoustic wave (exclusive) |
| `acoustic(i)%%gauss_sigma_time`       | Real    | Gaussian - Gaussian pulse time width in terms of sigma  (exclusive) |
| `acoustic(i)%%gauss_sigma_dist`       | Real    | Gaussian - Gaussian pulse spatial width in terms of sigma (exclusive) |
| `acoustic(i)%%delay`                  | Real    | Time delay of the acoustic wave (optional for `%%pulse = 1` or `3`; default = 0) |
| `acoustic(i)%%dir`                    | Real    | Planer - Direction of acoustic propagation |
| `acoustic(i)%%length`                 | Real    | 2D/3D Planer - Spatial pulse length |
| `acoustic(i)%%height`                 | Real    | 3D Planer - Spatial pulse height |
| `acoustic(i)%%foc_length`             | Real    | Transducer - Focal length of the transducer |
| `acoustic(i)%%aperture`               | Real    | Transducer - Aperture of the transducer |
| `acoustic(i)%%num_elements`           | Integer | Transducer array - Number of transducer elements in a transducer array |
| `acoustic(i)%%element_on`             | Integer | Transducer array - Element number that is on (optional; default = 0 -> all elements) |
| `acoustic(i)%%element_spacing_angle`  | Real    | 2D Transducer array - Spacing angle (in rad) between adjacent transducer elements |
| `acoustic(i)%%element_polygon_ratio`  | Real    | 3D Transducer array - Ratio of polygon side length to transducer element radius |
| `acoustic(i)%%rotate_angle`           | Real    | 3D Transducer array - Rotation angle of the transducer array (optional; default = 0) |
| `acoustic(i)%%bb_num_freq`            | integer | Number of frequencies in broadband wave |
| `acoustic(i)%%bb_bandwidth`           | Real    | The bandwidth of each frequency in the broadband wave |
| `acoustic(i)%%bb_lowest_freq`         | Real    | The lower frequency bound of the broadband wave |
| `acoustic(i)%%support_width`          | Real    | Spatial kernel width in cells (base-grid cells with AMR; default 2.5); when set, the kernel is cell-averaged |

Details of the transducer acoustic source model can be found in \cite Maeda17.

- `acoustic_source` activates the acoustic source module.

- `num_source` defines the total number of source planes by an integer.

- `%%support` specifies the choice of the geometry of acoustic source distribution (see table [Acoustic Supports](#acoustic-supports) for details).

- `%%dipole` changes the default monopole (one-sided) source to a dipole source, which is only available for planar waves.

- `%%loc(j)` specifies the location of the acoustic source in the $j$-th coordinate direction. For planar support the location defines the midpoint of the source plane. For transducer arrays, the location defines the center of the transducer or transducer array, which is not the focal point (for 3D it is the tip of the spherical cap, and for 2D it is the tip of the arc).

- `%%pulse` specifies the acoustic wave form, where `%%pulse = 1`, `2`, `3` and `4` correspond to sinusoidal wave, Gaussian wave, square wave and broadband wave, respectively. The implementation of the broadband wave is based on \cite Tam05

- `%%npulse` specifies the number of cycles of the generated acoustic wave. Only applies to `%%pulse = 1 and 3` (sine and square waves), and must be an integer for non-planar waves.

- `%%mag` specifies the peak amplitude of the acoustic wave.

- `%%frequency` and `%%wavelength` specify the frequency and wavelength of the acoustic wave, respectively. These parameters are exclusive, and exactly one of them must be specified for `%%pulse = 1` or `3` (sine or square waves). They are related by the speed of sound in the medium: `frequency = speed_of_sound / wavelength`.

- `%%gauss_sigma_time` and `%%gauss_sigma_dist` specify the time and spatial widths of the Gaussian pulse in terms of sigma, respectively. In particular, `%%gauss_sigma_time` is the standard deviation in the Gaussian equation. These parameters are exclusive, and exactly one of them must be specified for `%%pulse = 2` (Gaussian wave). They are related by the speed of sound in the medium: `gauss_sigma_dist = speed_of_sound * gauss_sigma_time`.

- `%%delay` specifies the time delay of the acoustic wave. This parameter is optional for `%%pulse = 1` or `3` (sine or square waves) and defaults to 0. It must be specified for `%%pulse = 2` (Gaussian wave). Note that setting the delay to 0 for a Gaussian pulse results in a half-Gaussian pulse, and delays that are too small may cut off the pulse at the start of the simulation. `4*gauss_sigma_time` is a typical value for the delay of a Gaussian pulse.

- `%%dir` specifies the direction of acoustic wave propagation for planar waves. The direction is defined by the angle in degrees from the x-axis in the x-y plane. It applies to both 2D and 3D simulations of planar waves (support is infinite in z-direction for 3D).

- `%%length` specifies the spatial length of the 2D or 3D planar wave, which is the length of the source plane perpendicular to the direction of wave propagation.

- `%%height` specifies the spatial height of the planar wave. Since `%%dir` is in the x-y plane, the height is perpendicular to the direction of wave propagation.

- `%%foc_length` specifies the focal length of the transducer for transducer waves, which is the distance from the transducer to the focal point.

- `%%aperture` specifies the aperture of the transducer, which is the diameter of the projection of the transducer arc onto the y-axis (2D) or spherical cap onto the y-z plane (3D). To simulate a transducer enclosing half of the circle/sphere, set the aperture to double the focal length. For the transducer array, it is the total aperture of the array.

- `%%num_elements` specifies the number of transducer elements in a transducer array.

- `%%element_on` specifies the element number of the transducer array that is on, where the element number starts from 1. If all elements are on, set `%%element_on` to 0.

- `%%element_spacing_angle` specifies the spacing angle between adjacent transducers in radians. Because the total aperture (`%%aperture`) is set, each transducer element is smaller if `%%element_spacing_angle` is larger.

- `%%element_polygon_ratio` specifies the ratio of the polygon side length to the aperture diameter of each transducer element in a circular 3D transducer array. The polygon side length is calculated by using the total aperture (`%%aperture`) as the circumcircle diameter and `%%num_elements` as the number of sides of the polygon. The ratio is used to specify the aperture size of each transducer element in the array as a ratio of the total aperture.

- `%%rotate_angle` specifies the rotation angle of the 3D circular transducer array along the x-axis (principal axis) and is optional with a default of 0.

- `%%bb_num_freq` specifies the number of discretized frequencies in the broadband acoustic wave. If `%%bb_num_freq` is 1, the acoustic wave will be a discrete tone (i.e. single frequency sine wave).

- `%%bb_bandwidth` specifies the bandwidth of the discretized frequencies.

- `%%bb_lowest_freq` specifies the lower frequency bound of the broadband acoustic wave. The upper frequency bound is calculated as `%%bb_lowest_freq + %%bb_num_freq * %%bb_bandwidth`. The wave is no longer broadband below the lower bound and above the upper bound.

### 9. Sub-grid Bubble Models {#sec-bubble-models}

| Parameter          | Type    | Description                                    |
| ---:               | :----:  |          :---                                  |
| `bubbles_euler`    | Logical | Ensemble-averaged bubble modeling |
| `bubbles_lagrange` | Logical | Volume-averaged bubble modeling |
| `bubble_model`     | Integer | [1] Gilmore; [2] Keller--Miksis; [3] Rayleigh-Plesset |
| `Ca`               | Real    | Cavitation number |
| `Web`              | Real    | Weber number |
| `Re_inv`           | Real    | Inverse Reynolds number |
| `fluid_rho`        | Real    | Reference fluid density |
| `bub_pp%%R0ref`*\f$^{\dagger\ddagger}\f$  | Real    | Reference bubble radius |
| `bub_pp%%p0ref`*\f$^{\dagger\ddagger}\f$  | Real    | Reference pressure |
| `bub_pp%%rho0ref`*\f$^{\dagger\ddagger}\f$| Real    | Reference density |
| `bub_pp%%T0ref`\f$^{\dagger\ddagger}\f$   | Real    | Reference temperature |
| `bub_pp%%ss`*\f$^{\dagger\ddagger}\f$     | Real    | Surface tension between host and gas (bubble) |
| `bub_pp%%pv`*\f$^{\dagger\ddagger}\f$     | Real    | Vapor pressure of host |
| `bub_pp%%vd`\f$^\dagger\f$ \f$^\ddagger\f$     | Real    | Vapor diffusivity in gas (bubble) |
| `bub_pp%%mu_l`*\f$^{\dagger\ddagger}\f$   | Real    | Viscosity of host in liquid state |
| `bub_pp%%mu_v`\f$^\dagger\f$     | Real    | Viscosity of host in vapor state |
| `bub_pp%%mu_g`\f$^\dagger\f$     | Real    | Viscosity of gas (bubble) |
| `bub_pp%%gam_v`\f$^{\dagger\ddagger}\f$   | Real    | Specific heat ratio of host in vapor state |
| `bub_pp%%gam_g`*\f$^{\dagger\ddagger}\f$  | Real    | Specific heat ratio of gas (bubble) |
| `bub_pp%%M_v`\f$^{\dagger\ddagger}\f$     | Real    | Molecular weight of host |
| `bub_pp%%M_g`\f$^{\dagger\ddagger}\f$     | Real    | Molecular weight of gas (bubble) |
| `bub_pp%%k_v`\f$^{\dagger\ddagger}\f$     | Real    | Thermal conductivity of host in vapor state |
| `bub_pp%%k_g`\f$^{\dagger\ddagger}\f$     | Real    | Thermal conductivity of gas (bubble) |
| `bub_pp%%cp_v`\f$^\ddagger\f$     | Real    | Specific heat capacity in constant pressure of host in vapor state |
| `bub_pp%%cp_g`\f$^\ddagger\f$     | Real    | Specific heat capacity in constant pressure of gas (bubble) |
| `bub_pp%%R_v`\f$^{\dagger\ddagger}\f$     | Real    | Gas constant of host in vapor state |
| `bub_pp%%R_g`\f$^{\dagger\ddagger}\f$     | Real    | Gas constant of gas (bubble) |

- \* These parameters are required for ensemble-averaged bubble model.
- \f$^\dagger\f$  These parameters are required for ensemble-averaged bubble model with `polytropic = F`.
- \f$^\ddagger\f$  These parameters are required for volume-averaged bubble model with `polytropic = F`.

This table lists the sub-grid bubble model parameters, which both the ensemble-averaged and volume-averaged bubble models can use.

- `bubbles_euler` activates the ensemble-averaged bubble model.

- `bubbles_lagrange` activates the volume-averaged bubble model.

- `bubble_model` specifies a model for spherical bubble dynamics by an integer of `1`, `2`, or `3`,
where `bubble_model = 1`, `2`, and `3` correspond to the Gilmore, Keller-Miksis, and Rayleigh-Plesset models, respectively.

- `bub_pp` specifies simulation parameters for the EE and/or EL bubble model.

Implementation of the parameters into the model follows \cite Ando10.

See @ref equations "Equations" Section 9 for the bubble dynamics equations.

#### 9.1 Ensemble-Averaged Bubble Model

| Parameter         | Type    | Description                                    |
| ---:              | :----:  |          :---                                  |
| `bubbles_euler`   | Logical | Ensemble-averaged bubble modeling	|
| `polytropic`      | Logical | Polytropic gas compression |
| `thermal` 		    | Integer | Thermal model: [1] Adiabatic; [2] Isothermal; [3] Transfer |
| `polydisperse`    | Logical | Polydispersity in equilibrium bubble radius R0 |
| `nb`              | Integer | Number of bins: [1] Monodisperse; [$>1$] Polydisperse |
| `poly_sigma`      | Real 	  |	Standard deviation for probability density function of polydisperse bubble populations |
| `qbmm`            | Logical |	Quadrature by  method of moments |
| `dist_type`       | Integer |	Joint probability density function for bubble radius and velocity (only for ``qbmm = 'T'``) |
| `sigR`            | Real    |	Standard deviation for the probability density function of bubble radius (only for ``qbmm = 'T'``) (EE)|
| `sigV`            | Real    |	Standard deviation for the probability density function of bubble velocity (only for ``qbmm = 'T'``) (EE)|
| `rhoRV`           | Real    |	Correlation coefficient for the joint probability density function of bubble radius and velocity (only for ``qbmm = 'T'``) |

This table lists the ensemble-averaged bubble model parameters.

- `polytropic` activates polytropic gas compression in the bubble.
When ``polytropic = 'F'``, the gas compression is modeled as non-polytropic due to heat and mass transfer across the bubble wall with constant heat and mass transfer coefficients based on (\cite Preston07).

- `thermal` specifies a model for heat transfer across the bubble interface by an integer from 1 through 3,
where `thermal = 1`, `2`, and `3` correspond to no heat transfer (adiabatic gas compression), isothermal heat transfer, and heat transfer with a constant heat transfer coefficient based on \cite Preston07, respectively.

- `polydisperse` activates polydispersity in the bubble model through a probability density function (PDF) of the equilibrium bubble radius. Simpson's rule is used for integrating the log-normal PDF of equilibrium bubble radius for polydisperse populations.

- `nb` specifies the number of discrete bins that define the probability density function (PDF) of the equilibrium bubble radius.

- `poly_sigma` specifies the standard deviation of the log-normal PDF of equilibrium bubble radius for polydisperse populations.

- `qbmm` activates quadrature by method of moments, which assumes a PDF for bubble radius and velocity.

- `dist_type` specifies the initial joint PDF of bubble radius and bubble velocity required in qbmm, where `dist_type = 1`  and `2` correspond to binormal and lognormal-normal distributions, respectively.

- `sigR` specifies the standard deviation of the PDF of bubble radius required in the QBMM feature.

- `sigV` specifies the standard deviation of the PDF of bubble velocity required in the QBMM feature.

- `rhoRV` specifies the correlation coefficient of the joint PDF of bubble radius and bubble velocity required in the QBMM feature.

#### 9.2 Volume-Averaged Bubble Model

| Parameter             | Type    | Description                                                    |
| ---:                  | :---:   | :---                                                           |
| `bubbles_lagrange`    | Logical | Lagrangian subgrid bubble model switch                         |
| `nBubs_glb`           | Integer | Global number of bubbles                                       |
| `coupling`            | Integer | 1 (`one_way`): one-way coupling, 2 (`two_way`): two-way coupling |
| `cluster_type`        | Integer | Method to find p_inf                                           |
| `pressure_corrector`  | Logical | Cell pressure correction term                                  |
| `smooth_type`         | Integer | Smoothing function. 1: Gaussian, 2:Delta 3x3                   |
| `heatTransfer_model`  | Logical | Activates the interface heat transfer model                    |
| `massTransfer_model`  | Logical | Activates the interface mass transfer model                    |
| `write_bubbles`       | Logical | Write files to track the bubble evolution each time step       |
| `write_bubbles_stats` | Logical | Write the maximum and minimum radius of each bubble            |
| `write_void_evol`     | Logical | Write stats about the void fraction evolution over time        |
| `epsilonb`            | Real    | Standard deviation scaling for the gaussian function           |
| `charwidth`           | Real    | Domain virtual depth (z direction, for 2D simulations)         |
| `charNz`              | Integer | Number of cells in the virtual depth direction                 |
| `valmaxvoid`          | Real    | Maximum void fraction permitted                                |
| `vel_model`           | Integer | Model for translational motion (default 0, disabled)           |
| `drag_model`          | Integer | Model for drag force (default 0, disabled)                     |
| `gravity_force`       | Logical | Enable gravity force (default false)                           |
| `pressure_force`      | Logical | Enable pressure force (default true)                           |
| `input_path`          | String  | Path to bubble input file (default: `./input/lag_bubbles.dat`) |
| `kahan_summation`     | Logical | Use Kahan compensated summation when accumulating the void fraction |

- `nBubs_glb` Total number of bubbles, whose initial conditions are read from the file given by `input_path`.

- `input_path` Path to the bubble input file (default `./input/lag_bubbles.dat`). Each row specifies the initial state of one bubble, with columns `xPosition/x0  yPosition/x0  zPosition/x0  xVel/c0  yVel/c0  zVel/c0  radius/x0  interfaceVelocity/c0`. See `examples/3D_lagrange_shbubcollapse/input/lag_bubbles.dat` for a checked-in example, or the other Lagrange example cases (e.g. `examples/2D_lagrange_bubblescreen/case.py`), which generate this file programmatically. Supplying this file without a particle cloud is deprecated and will be removed in a future release: give the same rows to an `EL_BUBBLE` particle cloud with `packing_method = "file"` instead.

- `coupling` Specifies the Euler-Lagrange coupling method. `one_way` (1) enables a one-way coupling approach, where the bubbles do not influence the Eulerian field. `two_way` (2) activates the two-way coupling approach based on \cite Maeda18, where the effect of the bubbles is added in the Eulerian field as source terms.

- `cluster_type` Specifies the method to find p_inf (pressure that drives the bubble dynamics). [1] activates the bilinear interpolation of the pressure field, whereas [2] enables the bubble dynamic closure based on \cite Maeda18, and the full model is obtained when `pressure_corrector` is true.

- `smooth_type` Specifies the smoothening method of projecting the lagrangian bubbles in the Eulerian field, where [1] activates the gaussian kernel function described in  \cite Maeda18. [2] activates the delta kernel function, where the effect of the bubble is only seen in the specific bubble location cell.

- `heatTransfer_model` Activates the heat transfer model at the bubble's interface based on (\cite Preston07).

- `massTransfer_model` Activates the mass transfer model at the bubble's interface based on (\cite Preston07).

- `vel_model` activates translational motion of the bubbles (\cite Wilfong26), where [1] selects tracer bubbles, which are advected with the local carrier velocity \f$\underline{u}\f$ so that \f$\dot{\underline{x}}_b = \underline{u}(\underline{x}_b)\f$. [2] selects Newton's second law, which integrates \f$m_b \ddot{\underline{x}}_b = \underline{F}_D + \underline{F}_p + \underline{F}_g\f$, where \f$m_b\f$ is the bubble mass and the right-hand side collects the drag, pressure, and gravity forces below. The carrier velocity at the bubble is interpolated with a Lagrange polynomial of order set by `fd_order`, which must be specified when `vel_model > 0`.

    - `drag_model` selects the drag force \f$\underline{F}_D\f$ acting on the slip velocity \f$\underline{u}_{\rm rel} = \underline{u}_b - \underline{u}\f$, with bubble radius \f$a\f$ and Reynolds number \f$Re\f$: [0] no drag (default); [1] free-slip drag (clean-interface creeping-flow limit, \cite Hadamard1911, \cite Rybczynski1911), \f$\underline{F}_D = -4\pi a\,\underline{u}_{\rm rel}/Re\f$; [2] no-slip Stokes drag (rigid sphere, \cite Stokes1851), \f$\underline{F}_D = -6\pi a\,\underline{u}_{\rm rel}/Re\f$; [3] Levich drag (clean bubble at high \f$Re\f$, \cite Levich1962), \f$\underline{F}_D = -12\pi a\,\underline{u}_{\rm rel}/Re\f$. See \cite Magnaudet2000 for a review of these bubble-drag regimes.
    - `pressure_force` (default true) enables the pressure-gradient force \f$\underline{F}_p = -V_b\,\nabla p\f$, where \f$V_b = \frac{4}{3}\pi a^3\f$ is the bubble volume.
    - `gravity_force` (default false) enables the body force \f$\underline{F}_g = m_b\,\underline{g}\f$, with \f$\underline{g}\f$ the acceleration set by the body-force parameters.

- `kahan_summation` uses Kahan compensated summation when smearing the bubble contributions onto the Eulerian void fraction, which reduces the round-off sensitivity of the accumulation to the summation order. This summation is not compatible with `--mixed` precision builds.

- Restarts need ``parallel_io = 'T'``, which writes the bubble restart file.

#### 9.3 Euler-Lagrange Solid Particle Model

| Parameter                                 | Type    | Description                                                         |
| ---:                                      | :---:   | :---                                                                |
| `particles_lagrange`                      | Logical | Lagrangian solid particle model switch                              |
| `particle_pp%%cp_particle`                | Real    | Particle specific heat in J/(kg K)                                  |
| `particle_pp%%T0_particle`                | Real    | Initial temperature of every particle in K                          |
| `particle_params%%heat_transfer`          | Integer | 0 off (default), 1 Stokes, 2 Ranz-Marshall, 3 Gunn, 4 Fox, 5 Sun    |
| `particle_params%%Pr`                     | Real    | Gas Prandtl number (default 0.70)                                   |
| `particle_pp%%rho0ref_particle`           | Real    | Particle material density                                           |
| `particle_params%%nparticles_glb`         | Integer | Global number of particles                                          |
| `particle_params%%input_path`             | String  | Path to the particle input file (default: `input/particles.dat`)    |
| `particle_params%%coupling`               | Integer | 1 (`one_way`): one-way coupling, 2 (`two_way`): two-way coupling    |
| `particle_params%%vel_model`              | Integer | Motion: 0 fixed (default), 1 tracer, 2 Newton's second law          |
| `particle_params%%qs_force`               | Integer | Quasi-steady drag: 0 off, 1 Gidaspow, 2 Parmar, 3 Osnes             |
| `particle_params%%qs_fluct_force`         | Logical | Quasi-steady drag fluctuation force                                 |
| `particle_params%%pressure_gradient_force`| Logical | Pressure-gradient force                                             |
| `particle_params%%added_mass_force`       | Integer | Added-mass force: 0 off, 1 on                                       |
| `particle_params%%mu_ref(i)`              | Real    | Reference viscosity of fluid $i$ for the drag (inviscid cases)      |
| `particle_params%%suth(i)`                | Real    | Sutherland constant of fluid $i$ (optional)                         |
| `particle_params%%interpolation_order`    | Integer | Even order (2 to 8) of the fluid-to-particle barycentric interpolation |
| `particle_params%%charwidth`              | Real    | Domain virtual depth (z direction, for 2D simulations)              |
| `particle_params%%valmaxvoid`             | Real    | Maximum particle volume fraction permitted                          |
| `particle_params%%write_particles`        | Logical | Write the particle evolution to `D/lag_particle_evol_<rank>.dat`    |
| `particle_params%%write_void_evol`        | Logical | Write the volume fraction evolution over time                       |
| `particle_params%%load_balance`           | Logical | Place and move the rank cuts by the particle load (default F)       |

- `particles_lagrange` activates the Euler-Lagrange solid particle model, which individually tracks rigid spherical particles inside the fluid domain.

- Requires a 2D or 3D case.

- Runs on the 5-equation model `model_eqns = 2`.

- Particle post-processing output (`lag_db_wrt`) needs ``parallel_io = 'T'``. Restarts work with either I/O mode but need an MPI build because the particle restart file `restart_data/lustre_lag_particles_<step>.dat` is always written with MPI-IO.

- `input_path` Path to the particle input file, in which each row specifies one particle, with columns `x  y  z  u  v  w  radius`. Any extra columns are ignored.

- `load_balance` places the cuts between ranks by the particle load (see @ref running "Running", Load Balancing Lagrangian Particles).

- `qs_force` selects the quasi-steady drag correlation: Gidaspow \cite Gidaspow1994, Parmar et al. \cite Parmar2010 with the volume-fraction correction of \cite Sangani1991, or Osnes et al. \cite Osnes2023, whose Loth et al. \cite Loth2021 single-particle drag uses the continuous reformulation of \cite Daoud2026. In inviscid cases without chemistry, the drag viscosity of fluid $i$ is `mu_ref(i)`, corrected with Sutherland's law when `suth(i)` is given.

- For quasi-steady heat exchange, set `particle_params%%heat_transfer` to a nonzero model and supply positive `particle_pp%%cp_particle` and `particle_pp%%T0_particle`. The seven columns of the particle file stay unchanged. Use one nonreacting gas with `fluid_pp(1)%%eos = "ideal_gas"`, positive `cv` and the usual MFC input \f$1/(\gamma-1)\f$ for `gamma`. The model uses the drag viscosity even when drag is off. Set `mu_ref(1)` for inviscid cases.

- A particle gains power \f$Q_p=\pi d_p (\mu_f \gamma c_{v,f}/Pr) Nu (T_f-T_p)\f$ and evolves according to \f$m_p c_{p,p} dT_p/dt=Q_p\f$, including at zero slip and with fixed positions. Two-way and four-way coupling deposit \f$-Q_p\f$ in the gas. Collisions do not exchange heat. Resolve the thermal relaxation time \f$m_p c_{p,p}/(\pi d_p k_f Nu)\f$ with the explicit time step.

- Choose Stokes (\f$Nu=2\f$), Ranz-Marshall \cite RanzMarshall1952, Gunn \cite Gunn1978, Fox \cite Fox1978 or Sun \cite Sun2015. Gunn and Sun use \f$Re_m=(1-\alpha_p)Re_p\f$ with the solids fraction limited to 0.62. Below 0.1, Sun blends smoothly into Ranz-Marshall. The Sun fit covers \f$0.1\leq\alpha_p\leq0.5\f$ and \f$1\leq Re_m\leq100\f$.

- With heat transfer on, `write_particles` appends temperature in K to the evolution file. Set `lag_temp_wrt = T` for temperature in Lagrangian text or Silo output. A thermal restart requires a checkpoint written with heat transfer enabled.

- `qs_fluct_force` adds the stochastic quasi-steady force fluctuations of \cite Osnes2023 and \cite Lattanzi2022, which are advanced once per time step as an Ornstein-Uhlenbeck process whose relaxation rate uses the radial distribution function of \cite MaAhmadi1986. `qs_fluct_force` needs a quasi-steady drag model (`qs_force > 0`).

- `pressure_gradient_force` and `added_mass_force` use the fluid pressure, density and velocity gradients at the particles, taken from the reconstructed cell-face states.

- `added_mass_force` needs two-way coupling (`coupling = "two_way"`), which computes the fluid acceleration it uses.

- Two-way coupling needs `pressure_gradient_force = T`. Because the gas momentum source carries the full pressure gradient, the gas would also take the particles' share without the force on the particles.

- `fd_order` sets the stencil of the gradients in the two-way source terms and the particle halo width, with values of `fd_order = 2` or `4`.

- The interpolation stencil must stay within the ghost layers holding valid data. Thus, `interpolation_order` is at most 8, and at most `4 + fd_order` with the pressure-gradient or added-mass force (6 for `fd_order = 2`).

- The Gaussian kernel of \cite Maeda18 projects particle quantities onto the grid, a projection that for two-way coupling (`particle_params%%coupling = "two_way"`) also gives the momentum and energy source terms on the fluid.

- The Lagrangian post-processing flags `lag_db_wrt`, `lag_txt_wrt`, `lag_id_wrt`, `lag_pos_wrt`, `lag_pos_prev_wrt`, `lag_vel_wrt` and `lag_rad_wrt` also apply to particles, which are written as the lag_particles point mesh in the Silo output. `lag_voidfrac_wrt` adds the particle volume fraction in each particle's host cell.

- Restart is **only supported with the same number of MPI ranks as the original run**. Each rank will read the particles that it previously wrote, just like `bubbles_lagrange`. The simulation aborts otherwise.

- Because the restart file keeps each particle's `qs_fluct_force` state and random seed, a restarted run continues the same random sequence. `added_mass_force` uses the fluid acceleration from the previous Runge-Kutta stage, which is not saved, so the first stage after a restart uses zero fluid acceleration. For `added_mass_force = 1`, a restarted run therefore differs slightly from an uninterrupted one (about 5e-5 relative in the particle velocities over the next 10 steps of the regression case). Without the added-mass force, restarts reproduce the uninterrupted run to round-off. This can be fixed in the future if necessary, although at the restart state of the runs of interest the added-mass should be small to negligible since the shock would have already gone over the particles.

- Combinations not supported yet with `particles_lagrange`:
  - `bubbles_lagrange` and `bubbles_euler`
  - `ib`
  - `igr`
  - `cyl_coord`
  - body forces (`bf_x`, `bf_y`, `bf_z`): the particles get no gravity
  - state-dependent equations of state: the particle forces use the stiffened-gas `gamma` and `pi_inf`
  - the bubble-only outputs (`lag_rvel_wrt`, `lag_r0_wrt`, `lag_rmax_wrt`, `lag_rmin_wrt`, `lag_dphidt_wrt`, `lag_pres_wrt`, `lag_mv_wrt`, `lag_mg_wrt`, `lag_betaT_wrt`, `lag_betaC_wrt`)

### 10. Velocity Field Setup {#sec-velocity-field-setup}

| Parameter              | Type    | Description |
| ---:                   | :----:  | :--- |
| `perturb_flow`         | Logical | Perturb the initial velocity field by random noise |
| `perturb_flow_fluid`   | Integer | Fluid density whose flow is to be perturbed |
| `perturb_flow_mag`     | Real    | Set the magnitude of flow perturbations |
| `perturb_sph`          | Logical | Perturb the initial partial density by random noise |
| `perturb_sph_fluid`    | Integer | Fluid component whose partial density is to be perturbed |
| `mixlayer_vel_profile` | Logical | Set the mean streamwise velocity to hyperbolic tangent profile |
| `mixlayer_vel_coef`    | Real    | Coefficient for the hyperbolic tangent profile of a mixing layer |
| `mixlayer_perturb`     | Logical | Perturb the initial velocity field using a spectrum-based synthetic turbulence generation method |
| `mixlayer_perturb_k0`  | Real    | Base wavenumber for mixing layer perturbation |
| `mixlayer_perturb_nk`  | Integer | Number of perturbation modes for mixing layer |
| `simplex_perturb`      | Logical | Enable simplex noise perturbation of initial conditions |
| `simplex_params%%perturb_vel(d)`, `perturb_vel_freq(d)`, `perturb_vel_scale(d)`, `perturb_vel_offset(d,j)` | Logical, Real | Simplex-noise perturbation of velocity component $d$: switch, spatial frequency, relative amplitude, coordinate offset in direction $j$ |
| `simplex_params%%perturb_dens(i)`, `perturb_dens_freq(i)`, `perturb_dens_scale(i)`, `perturb_dens_offset(i,j)` | Logical, Real | The same for the partial density of fluid $i$ |

The table lists the optional velocity field parameters,
which define initial velocity profiles and perturbations.

- `perturb_flow` activates the perturbation of initial velocity by random noise.

- `perturb_flow_fluid` specifies the fluid component whose flow will be perturbed.

- `perturb_flow` activates the perturbation of initial velocity by random noise.

- `perturb_sph` activates the perturbation of initial partial density by random noise.

- `perturb_sph_fluid` specifies the fluid component whose partial density is to be perturbed.

- `simplex_perturb` (pre-process, 2D and 3D) adds simplex noise \f$N \in [-1, 1]\f$ to the initial condition after the patches are laid down. For each velocity component $d$ with ``simplex_params%%perturb_vel(d) = 'T'``, the perturbation is \f$u_d \mathrel{+}= |\mathbf{u}|\, s\, N(f(\mathbf{x} + \mathbf{o}))\f$, with \f$s\f$ = `perturb_vel_scale(d)`, \f$f\f$ = `perturb_vel_freq(d)` and \f$o_j\f$ = `perturb_vel_offset(d,j)`. Thus, the perturbation scales with the local speed and vanishes where the gas is at rest. For each fluid $i$ with ``perturb_dens(i) = 'T'``, the partial density is scaled by \f$1 + s\,N\f$ with the `perturb_dens_*` values of that fluid. Different offsets decorrelate the fields. The noise is deterministic.

- `mixlayer_vel_profile` activates setting the mean streamwise velocity to a hyperbolic tangent profile and works only for `n > 0`.

- `mixlayer_vel_coef` is a parameter for the hyperbolic tangent profile of a mixing layer when ``mixlayer_vel_profile = 'T'``. The mean streamwise velocity profile is given as:

\f[ u = \mathtt{patch\_icpp(1)\%vel(1)} \cdot \tanh( y_{cc} \cdot \mathtt{mixlayer\_vel\_coef}) \f]

- `mixlayer_perturb` activates the velocity perturbation for a temporal mixing layer with hyperbolic tangent mean streamwise velocity profile, using an inverter version of the spectrum-based synthetic turbulence generation method proposed by \cite Guo23. This option only works for `p > 0` and ``mixlayer_vel_profile = 'T'``.

### 11. Phase Change Model {#sec-phase-change}
| Parameter              | Type    | Description                                    |
| ---:                   | :----:  |          :---                                  |
| `relax`                | Logical | Activates Phase Change model |
| `relax_model`          | Integer | Phase change model: [5] pT-equilibrium; [6] pTg-equilibrium |
| `palpha_eps`           | Real    | tolerance of the Newton Solver to activate pT-equilibrium  |
| `ptgalpha_eps`         | Real    | tolerance of the Newton Solver to activate pTg-equilibrium |

- `relax` Activates the Phase Change model.

- `relax_model` Specifies the phase change model to be used: [5] enables pT-equilibrium, while [6] activates pTg-equilibrium (if criteria are met).

- `palpha_eps` Specifies the tolerance for the Newton Solvers used in the pT-equilibrium model.

- `ptgalpha_eps` Specifies the tolerance used for the Newton Solvers used in the pTg-equilibrium model.

### 12. Artificial Mach Number {#sec-artificial-mach-number}
| Parameter              | Type    | Description                                    |
| ---:                   | :----:  |          :---                                  |
| `pi_fac`               | Real    | Ratio of artificial and true \f$\pi_\infty\f$ values|

- `pi_fac` specifies the ratio of artificial and true \f$\pi_\infty\f$ values (artificial \f$\pi_\infty\f$ / true \f$\pi_\infty\f$).
This parameter enables the use of the true \f$\pi_\infty\f$ in bubble dynamics models when the \f$\pi_\infty\f$ given in the `case.py` file is an artificial value.

### 13. Body Forces

| Parameter            | Type    | Description                                                              |
| ---:                 | :---:   | :---                                                                     |
| `bf_x[y,z]`          | Logical | Enable body forces in the x[y,z] direction                               |
| `k_x[y,z]`           | Real    | Magnitude of oscillating acceleration                                    |
| `w_x[y,z]`           | Real    | Frequency of oscillating acceleration                                    |
| `p_x[y,z]`           | Real    | Phase shift of oscillating acceleration                                  |
| `g_x[y,z]`           | Real    | Magnitude of background acceleration                                     |
| `bf_spatial_support` | Logical | Enable spatially supported body force (Wei & Freund, JFM 2005)           |

`k_x[y,z]`, `w_x[y,z]`, `p_x[y,z]`, and `g_x[y,z]` define an oscillating acceleration in the `x[y,z]` direction with the form

\f[ a_{x[y,z]} = g_{x[y,z]} + k_{x[y,z]}\sin\left(w_{x[y,z]}t + p_{x[y,z]}\right). \f]

By convention, positive accelerations in the `x[y,z]` direction are in the positive `x[y,z]` direction.

When `bf_spatial_support` is enabled, the body force is given a localized spatial envelope following Wei & Freund (JFM, 2005), which is parameterized through the `spatial_bf` derived type with attributes `amp`, `x_centroid`, `y_centroid`, `conv_vel`, `sigma`, and per-mode arrays `freq(1:8)`, `phase(1:8)`.
Unlike the domain-wide `k/w/p/g` forcing above, it seeds a downstream instability at a fixed streamwise location with a ladder of forcing frequencies.
`x` is the streamwise direction by convention for this forcing. The `x` component advects with the mean flow via a `conv_vel*t` term, while the cross-stream (`y`) component does not.
The source is constructed from a streamfunction, so it is divergence-free. The corresponding `u*f` work term is added to the energy equation.
This forcing is implemented for **2D cases only**; enabling it in 1D or 3D is rejected at startup.

#### Mean pressure gradient forcing

| Parameter        | Type | Description                                                              |
| ---:             | :---: | :---                                                                    |
| `mean_dpdx(i)`   | Real | Imposed mean pressure gradient \f$\partial\bar p/\partial x_i\f$ (initial value if controlled; default 0) |
| `mean_mflux(i)`  | Real | Target fluid-averaged bulk mass flux \f$Q_i^\ast\f$; enables the controller in direction `i` |
| `mean_dpdx_gain` | Real | Controller gain \f$G\f$, required with `mean_mflux`, \f$0 < G < 4/3\f$; needs a constant `dt` (no `cfl_adap_dt`) |

These parameters drive a flow through a periodic direction with a mean pressure gradient, as in particle-resolved random-array studies (e.g. Tenneti, Garg & Subramaniam, IJMF 2011).
Unlike `bf_x[y,z]`, the source \f$f_i = -\partial\bar p/\partial x_i\f$ is a force per unit volume, independent of density.
It is added to the momentum equation, and the work \f$\mathbf{u}\cdot\mathbf{f}\f$ is added to the energy equation.
When immersed boundaries are present, the force is not applied inside the bodies, and the fluid volume, mass flux and work in the controller are summed over fluid cells only.

When `mean_mflux(i)` is set, \f$f_i\f$ is updated once per time step to hold the fluid-averaged bulk mass flux \f$Q_i = \sum \rho u_i\,dV / \sum dV\f$ at \f$Q_i^\ast\f$ according to

\f[ f_i^{n+1} = f_i^n + \frac{G}{\Delta t}\left(Q_i^\ast - 2Q_i^n + Q_i^{n-1}\right). \f]

A value of \f$G = 1\f$ removes the flux error in one step for a constant drag. A smaller \f$G\f$ converges in roughly \f$1/G\f$ steps with less impulsive forcing.
\f$t\f$, \f$Q_{1:3}\f$, and \f$\partial\bar p/\partial x_{1:3}\f$ are written every step to `mean_dpdx.dat` in the case directory.
The controller state is not saved in restart files. On restart, set `mean_dpdx` to the last value in `mean_dpdx.dat`.
Each forced direction must be periodic (`bc_x[y,z]%%beg = bc_x[y,z]%%end = -1`) and Cartesian.

#### Mean gas temperature source (thermostat)

| Parameter        | Type | Description                                                              |
| ---:             | :---: | :---                                                                    |
| `mean_qdot`      | Real | Uniform heat source per unit volume \f$\dot q\f$ (initial value if controlled; default 0) |
| `mean_temp`      | Real | Target mass-averaged fluid temperature \f$T_b^\ast\f$ (the mixing-cup \f$T_m\f$ with `mean_temp_wall`); enables the controller |
| `mean_temp_gain` | Real | Controller gain \f$G\f$, required with `mean_temp`, \f$0 < G < 4/3\f$; needs a constant `dt` (no `cfl_adap_dt`) |
| `mean_temp_wall` | Real | Wall temperature \f$T_s\f$ of a thermally developed state; makes the source local (requires `mean_temp`) |

The thermal analogue of the mean pressure gradient is a uniform volumetric heat source, which holds the bulk gas temperature of a periodic domain (statistically stationary heat transfer, cf. the thermally fully developed periodic formulation of Tenneti, Sun, Garg & Subramaniam, IJHMT 58, 2013, and Sun, Tenneti & Subramaniam, IJHMT 86, 2015).
\f$\dot q\f$ is added to the energy equation. When immersed boundaries are present, the source is not applied inside the bodies, and the controller sums run over fluid cells only.
The source requires `chemistry`. Because the controlled quantity is the temperature, gas-phase heat release lowers the source needed, and the controller holds \f$T_b^\ast\f$ net of chemistry (\f$\dot q\f$ may become negative).

When `mean_temp` is set, \f$\dot q\f$ is updated once per time step from the mass-averaged fluid temperature \f$T_b = \sum \rho T\,dV / \sum \rho\,dV\f$, the quantity the energy budget acts on:

\f[ \dot q^{n+1} = \dot q^n + \frac{G\,\overline{\rho c_v}}{\Delta t}\left(T_b^\ast - 2T_b^n + T_b^{n-1}\right), \f]

with \f$\overline{\rho c_v} = \sum \rho c_v\,dV / \sum dV\f$, the same controller as `mean_mflux` (deadbeat for \f$G = 1\f$ and a constant heat loss).
\f$t\f$, \f$T_b\f$, the mixing-cup temperature \f$T_m = \sum \rho u_1 T\,dV / \sum \rho u_1\,dV\f$, \f$\dot q\f$, and the fluid volume \f$V_f\f$ (source power \f$\dot q V_f\f$) are written every step to `mean_temp.dat` in the case directory.
As for `mean_dpdx`, the controller state is not saved in restart files. On restart, set `mean_qdot` to the last value in `mean_temp.dat`.
The domain must be Cartesian and periodic in \f$x\f$; the \f$y\f$ and \f$z\f$ directions may be periodic or walls (`-15`, `-16`).

When `mean_temp_wall` is set, the source instead gives the thermally fully developed state of flow past isothermal walls at \f$T_s\f$ (Sun, Tenneti & Subramaniam, IJHMT 86, 2015). In this state, \f$T = T_s + \psi\, e^{-\beta x}\f$ with \f$\psi\f$ periodic.
MFC solves for \f$\psi = T - T_s\f$ with the source of the \f$e^{-\beta x}\f$ factor,

\f[ S = \beta\left[\rho c_p u_1 \psi - \partial_x(\lambda\psi) - \lambda\,\partial_x\psi + \beta\lambda\psi\right], \f]

with local \f$c_p\f$ and conductivity \f$\lambda\f$ and central differences in \f$x\f$.
The controller (on \f$T_m\f$, below) sets the source total \f$\dot q V_f\f$. \f$\beta\f$ is the root of \f$\dot q V_f = \beta(A_1 + \beta A_2)\f$ that tends to \f$\dot q V_f/A_1\f$ as \f$A_2 \to 0\f$, where \f$A_1 = \sum [\rho c_p u_1 \psi - \partial_x(\lambda\psi) - \lambda\,\partial_x\psi]\,dV\f$ and \f$A_2 = \sum \lambda\psi\,dV\f$. The terms in the first sum, which are the same discrete terms that the source applies, are evaluated once per step at its first stage and held through the Runge-Kutta stages like \f$\dot q\f$ and \f$\beta\f$. Thus, the balance holds with immersed boundaries and varying properties. The mode requires `chem_params%%diffusion`, `mean_mflux(1) > 0` (a held streamwise flow for the mixing-cup temperature), and every wall (`bc_y,z` of `-15`, `-16`, and every immersed boundary) isothermal at `mean_temp_wall`.
At steady state, \f$\beta\f$ is the streamwise decay rate of \f$T - T_s\f$ and the walls' heat equals \f$-\dot q V_f\f$.
\f$\beta\f$, \f$A_1\f$ and \f$A_2\f$ are written as columns 7-9 of `mean_temp.dat`.
In this mode, the controller holds the mixing-cup temperature \f$T_m\f$ at `mean_temp`, not \f$T_b\f$. In flows with streamlines of very different speed (e.g. periodic particle arrays), the slowest-decaying mode can sit on a fast, unobstructed streak that carries little mass but much of the flux. Holding the mass mean let this mode grow without bound, while the flux-weighted \f$T_m\f$ feeds it back.
Keep \f$|T_s - T_m|\f$ small (a few percent of \f$T_m\f$). The cold or hot core of the developed state is several times deeper than \f$|T_s - T_m|\f$, and large amplitudes bias \f$\beta\f$ through the property changes.
Known limitation: in periodic arrays of spheres at 12 cells per diameter, \f$\beta\f$ drifted by more than 1% over the run and the hot-wall and cold-wall runs disagreed. The cause is not yet understood. Do not rely on arrays for a Nusselt number. The plane channel (`examples/2D_thermal_channel`, within 0.1% of the analytic 7.54) is the validated use. Viscous heating also biases a single-wall-temperature run at high Mach number, and a hot and a cold run cancel this bias to first order. The source has no viscous-heating term. Thus, when viscous heating is not small compared with the wall heat (Brinkman number \f$\mu W^2/(\lambda |T_s - T_m|)\f$ of order one), the controller removes it through \f$\beta\rho c_p u_1\psi\f$, mostly from the fast cold core, which then cools without bound. In a case with 20 spheres, the run at Mach 0.3 (Brinkman 0.77) cools from 300 K to 1 K by \f$tW/D\f$ = 8.3 and aborts. The run at Mach 0.2 (0.34) completes.
Known issue: only the plane channel (`examples/2D_thermal_channel`, \f$\mathrm{Nu} = 7.541\f$ for constant properties) is verified. In flows with streamlines of very different speed, the hot and cold wall cases relax at different rates and \f$\beta\f$ is not converged. Treat such results as unverified.

### 14. Magnetohydrodynamics (MHD)

| Parameter                | Type    | Description                                              |
| ---:                     | :---:   | :---                                                     |
| `mhd`                    | Logical | Enable ideal MHD simulation                              |
| `relativity`             | Logical | Enable relativistic MHD simulation                       |
| `hyper_cleaning`         | Logical | Enable hyperbolic (GLM) divergence cleaning for `div B`  |
| `hyper_cleaning_speed`   | Real    | Cleaning wave speed `c_h`                                |
| `hyper_cleaning_tau`     | Real    | Cleaning damping timescale `tau`                         |
| `Bx[y,z]`                | Real    | Initial magnetic field in the x[y,z] direction           |
| `Bx0`                    | Real    | Constant magnetic field in the x direction (1D only)     |

- `mhd` is currently only available for single-component flows and 5-equation model. Its compatibility with most other features is work in progress.

- `relativity` only works for `mhd` enabled and activates relativistic MHD (RMHD) simulation.

- `hyper_cleaning` \cite Dedner02 only works with `mhd` in 2D/3D and reduces numerical `div B` errors by propagation and damping. It is currently not compatible with HLLD (`riemann_solver = 4`).

- `hyper_cleaning_speed` sets the propagation speed of divergence-cleaning waves.

- `hyper_cleaning_tau` sets the decay timescale for divergence-cleaning, with damping that acts on the current-stage \f$\psi\f$ in every run. Earlier versions applied it only when `run_time_info`, `probe_wrt`, `ib` or `bubbles_lagrange` was set, which means that their results with all of these off differ.

- `Bx0` is only used in 1D simulations to specify the constant magnetic field in the x direction. It must be specified in 1D simulations. `Bx` must not be used in them.

- `Bx`, `By`, and `Bz` are used to specify the initial magnetic field in the x, y, and z directions, respectively. They must be specified in all 1D/2D/3D MHD simulations, with the exception of `Bx` in 1D simulations.

Note: In 1D/2D/3D simulations, all three velocity components are treated as state variables and must be specified in the case file.

Note: For relativistic flow, the conservative and primitive densities are different. `rho_wrt` outputs the primitive (rest mass) density.

### 15. Elasticity

| Parameter         | Type    | Description                                         |
| ---:              | :---:   | :---                                                |
| `hypoelasticity`  | Logical | Enable hypoelasticity simulation                    |
| `cont_damage`     | Logical | Enable continuum damage model                       |
| `tau_star`        | Real    | Threshold stress for continuum damage model         |
| `cont_damage_s`   | Real    | Power `s` for continuum damage model                |
| `alpha_bar`       | Real    | Damage factor (rate) for continuum damage model     |
| `reactive_burn`   | Logical | Enable condensed-phase reactive burn                |
| `rburn%%k`         | Real    | Reactive-burn rate coefficient [1/s]                |
| `rburn%%pign`      | Real    | Reactive-burn ignition pressure threshold [Pa]      |
| `rburn%%pref`      | Real    | Reactive-burn reference pressure for the drive [Pa] |
| `rburn%%n`         | Real    | Reactive-burn pressure-drive exponent               |
| `rburn%%ta`        | Real    | Reactive-burn activation temperature [K] (0 = off)  |
| `rburn%%substeps`  | Integer | Operator-split burn sub-steps per time step (0 = source in the flow RHS) |

- `cont_damage` activates the continuum damage model for hypoelastic solid materials (requires `hypoelasticity = T`; HLL/HLLC only). Damage is produced by tensile maximum principal Cauchy stress beyond `tau_star` (\f$\geq 0\f$) at rate `(alpha_bar*(sigma_1 - tau_star))**cont_damage_s` and is transported with the damageable-solid partial mass. See @ref equations for the model statement (\cite Cao19; \cite Spratt24). `tau_star`, `cont_damage_s` (\f$> 0\f$), and `alpha_bar` (\f$\geq 0\f$) are empirically determined.

- `reactive_burn` converts a "reactant" fluid into a "product" fluid (`num_fluids = 2`, ``chemistry = 'F'``) via a programmed pressure burn `dlambda/dt = rburn%%k (1 - lambda) ((p - rburn%%pign)/rburn%%pref)^rburn%%n`. Because the two fluids share the same `gamma`/`pi_inf` and differ only in `qv`, the conversion releases `qv` through the mixture EOS, which gives a reactive-Euler/ZND detonation model on the diffuse-interface framework. The model runs on the 5-equation (`model_eqns = 2`) and 6-equation (`model_eqns = 3`) multi-fluid models. Setting `rburn%%ta > 0` multiplies the rate by an Arrhenius factor `exp(-rburn%%ta/T)`, where `T` is the reactant phasic temperature, which gives temperature-driven ignition instead of a pure pressure switch. For `rburn%%substeps = N > 0`, the burn is not added to the flow right-hand side. After each full time step, the flow is frozen and the burn equation is integrated over `dt` in N equal sub-steps per cell, each of which re-evaluates the mixture pressure from the frozen internal energy. Thus, a burn faster than the acoustic step does not limit that step. A sub-step that would carry the progress variable past one converts the remaining reactant and ends that cell's burn for the step. This burn model is not supported with `amr`.

### 16. Cylindrical Coordinates

When ``cyl_coord = 'T'`` is set in 3D, the following constraints must be met:

- `bc_y%%beg = -14`  enables the axis boundary condition

- `bc_z%%beg = bc_z%%end = -1`  enables periodic boundary conditions in the azimuthal direction

- `z_domain%%beg = 0`  sets the azimuthal starting point to 0

- `z_domain%%end = 2*math.pi` to set the azimuthal ending point to \f$2\pi\f$ (note, requires `import math` in the case file)

- `y_domain%%beg = 0`  starts the radial direction at the axis (annular 3D domains are not supported)

When ``cyl_coord = 'T'`` is set in 2D, the following constraints must be met:

- `bc_y%%beg = -2` to enable reflective boundary conditions

With ``cyl_coord = 'T'`` in either dimension, these are rejected because their geometric terms are not implemented: `mhd`, `synthetic_turbulence`, `qm_wrt`, `liutex_wrt` and `sim_data`. In 3D, `bubbles_lagrange` is also rejected.

Immersed boundaries in 2D axisymmetric coordinates are bodies of revolution: a circle on the axis is a sphere, and one off it a torus. Their face fluxes are summed over the rings the faces sweep (area \f$2\pi r\,\Delta s\f$), so `D/ib_forces.dat` holds the force on the whole 3D body. The radial force and the torque, which cancel around the ring, are recorded as zero. For a moving body (`moving_ibm = 1` or `2`), `patch_ib(i)%%mass` is the mass of the 3D body, and the body translates along the axis only: `patch_ib(i)%%vel(2)` and `patch_ib(i)%%angular_vel(1:3)` must be 0, and moving particle clouds are rejected. `ib_uncover_fill` applies as in Cartesian coordinates (its mean is of intensive states, so it takes no ring weights); `ib_mass_relax`, `ib_heat_wrt`, `thermal_bc = 3`, `ib_flux_wall` and `ib_visc_compact` remain Cartesian-only.

Immersed boundaries in 3D cylindrical coordinates are placed in Cartesian space, \f$(x, y, z) = (x, r\sin\theta, r\cos\theta)\f$: `patch_ib(i)%%x_centroid`, `y_centroid` and `z_centroid` are Cartesian, and a body may sit on the axis or straddle \f$\theta = 0\f$. A cell is marked by its Cartesian centre, and image points are found in Cartesian space and mapped back to \f$(x, r, \theta)\f$, across the axis where needed. Velocities are rotated between \f$(u_x, u_r, u_\theta)\f$ and Cartesian components. The face fluxes are summed with the faces' areas and rotated to Cartesian components, so `D/ib_forces.dat` holds the Cartesian force and torque. Supported are bodies of geometry 8, 9, 10 or 13 (sphere, cuboid, cylinder along \f$x\f$, ellipsoid), fixed or moving (`moving_ibm = 1` or `2`, with `vel` and `angular_vel` in Cartesian components), without collisions (`collision_model = 0`), `kin_model` or particle clouds, and the TSC image points (`ib_ip_interp = 2`, no `ib_second_order_vel`). Within 6 cells of the axis, where the azimuthal filter smooths each ring, a body must cover whole rings or none (a body on the axis, moving along it, or one clear of it); a body that does not, at start-up or wherever it moves, aborts the simulation. On several ranks the halo holds an image point up to about 10 cells from its ghost point along \f$x\f$ and \f$r\f$; where the azimuthal cells \f$r\Delta\theta\f$ are wider than \f$\Delta x\f$ or \f$\Delta r\f$, a ghost point lies deeper in the body, and a body across an \f$x\f$ or \f$r\f$ rank boundary can abort with "Ghost Point and Image Point on Different Processors" (refine \f$\theta\f$ or use fewer ranks).

Also rejected with ``cyl_coord = 'T'``:

- `bf_y` and `bf_z`: in cylindrical coordinates they would be a uniform radial or azimuthal acceleration (singular at the axis), not a Cartesian gravity. `bf_x`, along the axis, is allowed.
- `mixlayer_vel_profile` and `mixlayer_perturb`: the temporal mixing layer is planar about `y = 0`.
- In 2D (axisymmetric), `recon_type = 2` (MUSCL): its slopes ignore the grid spacing, so the half-width axis cell gets a wrong slope. Use WENO.
- In 3D, `simplex_perturb`: the noise is evaluated in \f$(x, r, \theta)\f$, so it is multivalued at the axis.

Block-structured AMR (``amr = 'T'``) works in 2D axisymmetric coordinates, on any number of levels, with
`model_eqns = 2` and either `amr_prolong`. Blocks may rest on the axis. The transfers between levels and the reflux are weighted by
the cell volume \f$r\,\Delta r\f$, so the \f$r\,\Delta r\f$-weighted mass, axial momentum and energy are conserved to
round-off. Surface tension works on the blocks, with the axis-row capillary terms on a block's own axis rows.
`alt_soundspeed`, `chemistry`, `ib`, `bubbles_lagrange`, `hypoelasticity` and `acoustic_source` are rejected with it.
In 3D cylindrical coordinates AMR takes one refined level (`amr_max_level = 1`) on a periodic azimuth (`bc_z%%beg = bc_z%%end = -1`),
and every block spans the whole azimuth (`amr_block_beg(3) = 0`, `amr_block_end(3) = p`); `surface_tension`, `viscous` and
heat conduction (`fluid_pp(i)%%k_therm > 0`) are rejected with it. See @ref amr.

### 17. Chemistry

| Parameter                     | Type    | Description                                              |
| ---:                          | :---:   | :---                                                     |
| `chemistry`                   | Logical | Enable chemistry simulation                              |
| `chem_params%%diffusion`       | Logical | Enable multispecies diffusion                            |
| `chem_params%%reactions`       | Logical | Enable chemical reactions                                |
| `chem_params%%gamma_method`    | Integer | Methodology for calculating the heat capacity ratio      |
| `chem_params%%transport_model` | Integer | Methodology for calculating the diffusion coefficients   |
| `chem_params%%reaction_substeps` | Integer | Sub-steps for operator-split reaction integration (0 = off) |
| `chem_params%%adap_substeps`   | Logical | Per-rank adaptive sub-step count driven by local stiffness  |
| `chem_params%%transport_dt`    | Logical | Limit the adaptive dt by the local chemistry transport      |
| `chem_params%%reaction_substeps_max` | Integer | Sub-step ceiling when `adap_substeps` is enabled       |
| `cantera_file`                | String  | Cantera-format mechanism file (e.g., .yaml)              |
| `surface_cantera_file`        | String  | Cantera-format mechanism file for heterogeneous surface chemistry |
| `surface_phase`               | String  | Cantera interface phase name for heterogeneous surface chemistry |

- `chem_params%%transport_model` specifies the methodology for calculating diffusion coefficients and other transport properties, `1` for mixture-average, `2` for Unity-Lewis
- When ``chemistry = 'T'``, species mass fractions are kept in [0, 1] by construction. Because reconstructed face values are limited onto the simplex (Zhang & Shu 2010), the species fluxes sum to the mass flux (Larrouturou 1991). For HLLC, the species fluxes are the upwind mass fractions times the mass flux (other Riemann solvers keep only the sum consistency). The diffusion correction velocity carries the van Leer-limited upwind mass fractions (second order where smooth, between the neighbouring values, renormalised to sum 1). The \f$\alpha\f$-QSS reaction substep keeps non-negative compositions non-negative without clipping. As a last resort, any cell still outside the bounds at the end of an RK stage is cleaned as in PeleC (clean_massfrac), where its partial densities are clipped to [0, \f$\rho\f$] and \f$\rho\f$ is reset to their sum, and velocity and specific energy are kept. The number of fluid-cell cleanings (per cell per RK stage) is printed. Cell averages provably stay non-negative when, in every cell, dt times the outgoing mass flux per unit length, summed over directions, is at most the reconstruction's Gauss-Lobatto endpoint weight (1/12 for WENO5, 1/6 for WENO3, 1/2 for MUSCL) times \f$\rho\f$. At usual CFL numbers, and for the diffusion terms, the limiter and upwinding are standard practice and not a proof, and the fallback cleanup is the safety net.
- `chem_params%%reaction_substeps` controls how the reaction source is integrated. With `0` (default), the net production rates are added to the flow right-hand side and advanced by the flow time stepper. That is stable only while `dt` times the largest chemical eigenvalue stays below the RK3 limit of 2.5. For H2/O2, that eigenvalue is about 7e7 1/s at 1500 K and 3e8 1/s at 2000 K, so an ignition kernel needs `dt` of a few 1e-8 s or less. A larger `dt` (a coarse grid at a fixed CFL) diverges at the kernel, as `examples/2D_ibm_burning_grain` does. For a value `> 0`, the reaction is instead integrated by operator splitting after each flow update. Every cell's constant-density, constant-internal-energy reactor is advanced over the timestep with that many sub-steps of an <b>\f$\alpha\f$-QSS</b> (quasi-steady-state) integrator. This integrator is a matrix-free, Jacobian-free predictor-corrector (Mott/CHEMEQ2) that splits the net rate into creation/destruction parts and applies a Pade \f$\alpha\f$-weighting. Thus, it stays stable on stiff mechanisms where an explicit source diverges. Operator splitting, which decouples the (often much faster) chemical timescale from the flow timestep, is required for stiff mechanisms, e.g. hydrocarbons such as GRI-Mech methane, which otherwise diverge on the first step
- When `reaction_substeps = 0` and `run_time_info = T`, the simulation prints one `WARNING: explicit chemistry is outside its stability limit` line (step and time) the first time `dt` times the largest species loss rate of any cell exceeds the real-axis stability limit of the Runge-Kutta scheme (2.51 for `time_stepper = 3`, 2 otherwise) and also prints `Explicit chemistry: max dt*|lambda_max|` at the end of the run. The loss rate bounds the spectral radius of the chemical Jacobian (within a factor of about 0.8 to 1.1 for H2/O2). The limit is crossed some steps before species leave [0, 1]. Reduce `dt` or set `reaction_substeps > 0`. A cell with exactly zero radicals is not detected until the radicals are nonzero.
- `chem_params%%adap_substeps` (default `F`) makes each rank choose its \f$\alpha\f$-QSS sub-step count per flow step from the largest chemical stiffness among its own cells. The count sits at `reaction_substeps` (the floor) in inert or burned gas and increases toward `reaction_substeps_max` (the ceiling) only across the reaction front. It uses no MPI collectives. When enabled, `reaction_substeps >= 1` and `reaction_substeps_max >= reaction_substeps` are required

- `chem_params%%transport_dt` (default `F`) replaces the constant `fluid_pp%%Re` in the viscous time-step limit with the local mixture transport. The limit is dt <= `cfl_target`*\f$\Delta x^2\f$/(d*D), with d the number of dimensions (explicit diffusion is stable while the d per-direction diffusion numbers sum below the limit). D is the largest of \f$\mu\f$/\f$\rho\f$ (with `viscous`), and \f$\lambda\f$/(\f$\rho\f$ c_v) and the mixture-averaged diffusivities of the species present, Y_k != 0 (with `chem_params%%diffusion`). The limit uses c_v, not c_p, because a cell cannot expand within a step. An absent species has no diffusion to destabilize. Because the Y_k != 0 test is a step, in which a species at 1e-30 counts and a species at 0 does not, dt can decrease by that species' diffusivity ratio as it appears (about 2.6 for H2 and 4.3 for H relative to hot air at 1500 K, 1 atm, mixture-averaged transport). Because `cfl_const_dt` sets dt once from the initial state, dt does not follow hot gas, flames or radicals that appear later. Use `cfl_adap_dt` for those. Because mixture transport grows steeply with temperature, near hot walls and flames a dt limited by the free-stream viscosity can exceed the explicit diffusion limit. The option requires `cfl_adap_dt` or `cfl_const_dt`, and `viscous` or `chem_params%%diffusion`. A non-Newtonian `mu_max` or bulk viscosity (`fluid_pp%%Re(2)`) still bounds dt when it is tighter. The option is not supported with `igr`

- `cantera_file` specifies the chemical mechanism file. If the file is part of the standard Cantera library, only the filename is required. Otherwise, the file must be located in the same directory as your `case.py` file.

- `surface_cantera_file` and `surface_phase`, which must be specified together when a surface mechanism is used, specify the Cantera mechanism file and interface phase used for heterogeneous surface chemistry.

MFC generates and compiles the mechanism's Fortran routines itself. Supported mechanism features and the Cantera-only mixing-layer initialization are described in @ref thermochemistry "Thermochemistry Implementation".

### 18. Chemistry-Specific Boundary Conditions

| Parameter          | Type    | Description                                                                 |
| ---:               | :----:  | :---                                                                        |
| `bc_[x,y,z]%%isothermal_in`    | Logical | Enable isothermal wall at the domain entrance (minimum coordinate).         |
| `bc_[x,y,z]%%isothermal_out`   | Logical | Enable isothermal wall at the domain exit (maximum coordinate).             |
| `bc_[x,y,z]%%Twall_in`         | Real    | Temperature [K] of the entrance isothermal wall.                            |
| `bc_[x,y,z]%%Twall_out`        | Real    | Temperature [K] of the exit isothermal wall.                                |

This boundary condition can be used for fixed-temperature (isothermal) walls at the domain extremities. It requires a heat-conduction path so the wall flux can be evaluated: either a reacting flow with ``chemistry = 'T'`` and ``chem_params%%diffusion = 'T'``, or Fourier conduction with ``fluid_pp(i)%%k_therm`` > 0. The corresponding domain boundary must be set to a slip wall (`bc_[x,y,z]%[beg,end]` = -15) or a no-slip wall (`bc_[x,y,z]%[beg,end]` = -16). For chemistry, it evaluates both heat and species fluxes. For Fourier conduction it evaluates the heat flux.



### 19. Non-Newtonian (Herschel-Bulkley) Viscosity {#sec-non-newtonian}

| Parameter                         | Type    | Description                                                          |
| ---:                              | :----:  | :---                                                                 |
| `fluid_pp(i)%%non_newtonian`      | Logical | Enable Herschel-Bulkley non-Newtonian viscosity for fluid \f$i\f$.  |
| `fluid_pp(i)%%K`                  | Real    | Consistency index \f$K\f$.                                          |
| `fluid_pp(i)%%nn`                 | Real    | Flow index \f$n\f$ (\f$n<1\f$ shear-thinning, \f$n>1\f$ shear-thickening). |
| `fluid_pp(i)%%tau0`               | Real    | Yield stress \f$\tau_0\f$; set to 0 for pure power-law.             |
| `fluid_pp(i)%%hb_m`               | Real    | Papanastasiou regularization parameter \f$m\f$; required when `tau0 > 0`. |
| `fluid_pp(i)%%mu_min`             | Real    | Lower viscosity clamp \f$\mu_{\min}\f$.                              |
| `fluid_pp(i)%%mu_max`             | Real    | Upper viscosity clamp \f$\mu_{\max}\f$ (required).                  |
| `fluid_pp(i)%%mu_bulk`            | Real    | Reserved; non-Newtonian bulk viscosity is not yet supported. The validator rejects it on a non-Newtonian fluid; on a Newtonian fluid it is accepted and ignored. |

The effective dynamic viscosity is computed from the Papanastasiou-regularized Herschel-Bulkley model

\f[
\mu_{\rm eff}(\dot\gamma) = \frac{\tau_0}{\dot\gamma}\!\left(1 - e^{-m\,\dot\gamma}\right) + K\,\dot\gamma^{n-1},
\qquad
\dot\gamma = \sqrt{2\,D_{ij}D_{ij}},
\f]

where \f$D_{ij} = \frac{1}{2}(\partial_i u_j + \partial_j u_i)\f$ is the strain-rate tensor and \f$\dot\gamma\f$ is the scalar shear rate.
The result is clamped to \f$[\mu_{\min},\,\mu_{\max}]\f$.

Special cases:

- `tau0 = 0`: pure power-law fluid, \f$\mu_{\rm eff} = K\,\dot\gamma^{n-1}\f$.
- `tau0 = 0`, `nn = 1`: Newtonian fluid with constant viscosity \f$\mu = K\f$.
- `tau0 > 0`, `nn = 1`: Bingham plastic.

Usage notes:

- Requires `viscous = T`. `fluid_pp(i)%%Re(1)` must be set. Use `1.0/K` to register the fluid as viscous (the HB model overrides \f$\mu_{\rm eff}\f$ cell-by-cell). `fluid_pp(i)%%Re(2)` (bulk viscosity) must not be set for a non-Newtonian fluid.
- `mu_max` is required; `mu_min` is inactive if omitted (no lower clamp applied).
- Positivity requirements: `K`, `nn`, and `mu_max` must be positive. `mu_min` and `hb_m` must be positive when set, and `tau0` must be non-negative.
- Requires `model_eqns = 2` or `3` and is incompatible with `igr`.
- Supported only with `riemann_solver = 1` (HLL) or `riemann_solver = 2` (HLLC).
- The HB parameters (`K`, `nn`, `tau0`, `hb_m`, `mu_min`, `mu_max`, `mu_bulk`) may only be set on a fluid with `non_newtonian = T`. The validator rejects them otherwise.
- All HB parameters are non-dimensional (scaled by \f$\rho_{\rm ref} U_{\rm ref} L_{\rm ref}\f$), so that \f$1/\mu_{\rm eff}\f$ equals the local effective Reynolds number.
- For cylindrical geometry (`cyl_coord = T`), the shear rate uses the cylindrical strain-rate tensor, including the hoop strain \f$u_r/r\f$ and, in 3D, the \f$1/r\f$ metric terms of the azimuthal derivatives and \f$-u_\theta/r\f$ in \f$D_{r\theta}\f$.

### 20. GPU Performance (NVIDIA UVM)

| Parameter                  | Type    | Description                                              |
| ---:                       | :---:   | :---                                                     |
| `nv_uvm_out_of_core`      | Logical | Enable NVIDIA Unified Virtual Memory out-of-core execution |
| `nv_uvm_pref_gpu`         | Logical | Prefer GPU placement for NVIDIA UVM allocations          |
| `nv_uvm_igr_temps_on_gpu` | Integer | Store IGR temporaries on GPU with UVM                    |

- These parameters, which are for NVIDIA Grace-Hopper and similar architectures with hardware-managed unified memory, allow MFC to run problems larger than GPU memory by paging data between host and device.

### 21. Synthetic Turbulence

| Parameter                          | Type    | Description                                            |
| ---:                                | :---:   | :---                                                    |
| `synthetic_turbulence`              | Logical | Enable synthetic turbulence forcing                    |
| `synth_seed`                        | Integer | Random seed for wave vector generation                 |
| `synth_n_shells`                    | Integer | Number of energy shells                                |
| `synth_U_inf`                       | Real    | Advection velocity for the synthetic turbulence field  |
| `synth_n_waves_per_shell(s)`        | Integer | Number of random wave vectors in shell `s`             |
| `synth_k_shell(s)`                  | Real    | Wave-number magnitude of shell `s`                     |
| `synth_amp_shell(s)`                | Real    | Forcing amplitude of shell `s`                         |
| `num_turbulent_sources`             | Integer | Number of Gaussian forcing zones                       |
| `turb_pos(i,1[,2,3])`                | Real    | Center of forcing zone `i` (x[,y,z])                   |
| `synth_L(i,1[,2,3])`                 | Real    | Full extent of forcing zone `i` (x[,y,z])              |

- `synthetic_turbulence` superimposes a divergence-free, time-advected sum of Fourier modes onto the momentum and energy equations to mimic isotropic turbulence entering the domain.

- Each of the `synth_n_shells` energy shells is defined by a wave-number magnitude `synth_k_shell(s)`, a forcing amplitude `synth_amp_shell(s)`, and `synth_n_waves_per_shell(s)` randomly oriented wave vectors drawn using `synth_seed`.

- `synth_U_inf` advects the turbulent field in the x-direction at a constant velocity.

- Forcing is applied only within Gaussian-windowed zones. Each of the `num_turbulent_sources` zones must specify its center `turb_pos(i,:)` and full extents `synth_L(i,:)` for every active dimension (x, and y, z if `n > 0`/`p > 0`).

## Enumerations

### Boundary conditions {#boundary-conditions}

| #    | Type           | Description |
| ---: | :----:         | :---        |
|  -1  | Normal         | Periodic |
|  -2  | Normal         | Reflective |
|  -3  | Normal         | Ghost cell extrapolation |
|  -4  | Normal         | Riemann extrapolation |
|  -5  | Characteristic | Slip wall |
|  -6  | Characteristic | Non-reflecting subsonic buffer |
|  -7  | Characteristic | Non-reflecting subsonic inflow |
|  -8  | Characteristic | Non-reflecting subsonic outflow |
|  -9  | Characteristic | Force-free subsonic outflow |
|  -10 | Characteristic | Constant pressure subsonic outflow |
|  -11 | Characteristic | Supersonic inflow |
|  -12 | Characteristic | Supersonic outflow |
|  -14 | Normal         | Axis * |
|  -15 | Normal         | Slip wall |
|  -16 | Normal         | No-slip wall |

*: This boundary condition is only used for `bc_y%%beg` when using cylindrical coordinates (``cyl_coord = 'T'`` and 3D). For axisymmetric problems, use `bc_y%%beg = -2` with ``cyl_coord = 'T'`` in 2D.

Table [Boundary Conditions](#boundary-conditions) lists the boundary conditions supported by MFC. Their number (`#`) corresponds to the input value in `input.py` labeled `bc_[x,y,z]%[beg,end]` (see table [Simulation Algorithm Parameters](#sec-simulation-algorithm)).
The entries labeled "Characteristic." are characteristic boundary conditions based on \cite Thompson87 and \cite Thompson90.
They work with WENO and MUSCL reconstruction. The boundary cell's right-hand side comes from the characteristic (LODI) relations. Faces next to it whose reconstruction stencil would reach the ghost cells instead take fluxes interpolated from the interior physical fluxes: face 1/2 for WENO3 and MUSCL2, and faces 1/2 and 3/2 for WENO5. WENO1 and MUSCL1 need no such faces; WENO7 closes only the boundary cell.

With `proj_method`, the boundaries may be periodic (-1), reflective or walls (-2, -15, -16), extrapolation (-3) or Dirichlet (-17), whole or as boundary patches. A Dirichlet face carries the normal velocity of its ghost cell, ramped by `bc_[x,y,z]%%vel_in_ramp`, and is neither predicted nor pressure-corrected, so it feeds the domain a prescribed volume flux. An extrapolation face is closed to the pressure solve unless `bc_[x,y,z]%%pres_out` is set for that direction, when it is a pressure outlet held at that value, through which flow can leave; an inflow needs one, or the fluid it brings in can only compress.

### Generalized Characteristic Boundary conditions

| Parameter                     | Type    | Description |
| ---:                          | :----:  | :--- |
| `bc_[x,y,z]%%grcbc_in`         | Logical | Enable grcbc for subsonic inflow |
| `bc_[x,y,z]%%grcbc_out`        | Logical | Enable grcbc for subsonic outflow (pressure)|
| `bc_[x,y,z]%%grcbc_vel_out`    | Logical | Enable grcbc for subsonic outflow (pressure + normal velocity) |
| `bc_[x,y,z]%%vel_in`           | Real Array | Inflow velocities in x, y and z directions |
| `bc_[x,y,z]%%vel_in_ramp`      | Real | Duration of a smooth start-up of the inflow velocity (0 = none) |
| `bc_[x,y,z]%%vel_in_t0`        | Real | Time at which that ramp begins |
| `bc_[x,y,z]%%vel_in_frac0`     | Real | Fraction of the final inflow velocity held before the ramp |
| `bc_[x,y,z]%%vel_out`          | Real Array | Outflow velocities in x, y and z directions |
| `bc_[x,y,z]%%pres_in`          | Real    | Inflow pressure |
| `bc_[x,y,z]%%pres_out`         | Real    | Outflow pressure (also, under `proj_method`, the pressure of that direction's extrapolation outlets) |
| `bc_[x,y,z]%%alpha_rho_in`     | Real Array | Inflow density |
| `bc_[x,y,z]%%alpha_in`         | Real Array | Inflow void fraction |

This boundary condition can be used for subsonic inflow (`bc_[x,y,z]%[beg,end]` = -7) and subsonic outflow (`bc_[x,y,z]%[beg,end]` = -8) characteristic boundary conditions. These are based on \cite Pirozzoli13. They enable inflow and outflow conditions to be provided outside the computational domain.

`bc_[x,y,z]%%vel_in_ramp` starts the inflow smoothly instead of holding it constant, which is what a jet or a tunnel accelerating from rest requires: the start-up is the event of interest, not a transient to be discarded. The inflow velocity is scaled by \f$f(t) = f_0 + (1 - f_0)\left[1 + \tanh\left(6 (t - t_0)/\tau - 3\right)\right]/2\f$, with \f$\tau\f$ = `vel_in_ramp`, \f$t_0\f$ = `vel_in_t0` and \f$f_0\f$ = `vel_in_frac0`, so it leaves \f$\approx f_0\f$ of the final velocity at \f$t_0\f$ and is within half a percent of the final velocity at \f$t_0 + \tau\f$. A boundary with `vel_in_ramp = 0` is held constant, as before. The ramp acts on a GRCBC inflow (`grcbc_in`) or on the ghost-cell velocity of a Dirichlet (-17) boundary or boundary patch normal to that direction, such as a nozzle set into a wall.

### Patch types {#patch-types}

| #    | Name                    | Dim.  | Smooth | Description |
| ---: | :----:                  | :---: |  :---: | :--- |
| 1    | Line segment 	         | 1     | N      | Requires `x_centroid` and `length_x`. |
| 2    | Circle 		             | 2     | Y      | Requires `[x,y]_centroid` and `radius`. |
| 3    | Rectangle 	             | 2     | N      | Coordinate-aligned. Requires `[x,y]_centroid` and `length_[x,y]`. |
| 4    | Sweep line 	           | 2     | Y      | Not coordinate aligned. Requires `[x,y]_centroid` and `normal(i)`. |
| 5    | Ellipse 		             | 2     | Y      | Requires `[x,y]_centroid` and `radii(i)`. |
| 6    | N/A 		                 | N/A   | N/A    | No longer exists. Empty. |
| 7    | N/A        	           | N/A   | N/A    | No longer exists. Empty. |
| 8    | Sphere 		             | 3     | Y      | Requires `[x,y,z]_centroid` and `radius` |
| 9    | Cuboid 		             | 3     | N      | Coordinate-aligned. Requires `[x,y,z]_centroid` and `length_[x,y,z]`. |
| 10   | Cylinder 		           | 3     | Y      | Requires `[x,y,z]_centroid`, `radius`, and `length_x`. The axis is x; rotate it with `angles`. |
| 11   | Sweep plane 	           | 3     | Y      | Not coordinate-aligned. Requires `x[y,z]_centroid` and `normal(i)`. |
| 12   | Ellipsoid 		           | 3     | Y      | Requires `[x,y,z]_centroid` and `radii(i)`. |
| 13   | 2D modal (Fourier)      | 2     | Y      | Requires `x_centroid`, `y_centroid`, `radius`. Optional: `fourier_cos(n)`, `fourier_sin(n)` (n=1..10), `modal_clip_r_to_min`, `modal_r_min`, `modal_use_exp_form`. |
| 14   | 3D spherical harmonic   | 3     | Y      | Requires `x_centroid`, `y_centroid`, `z_centroid`, `radius`. Optional: `sph_har_coeff(l,m)` (l=0..5, m=-l..l). |
| 15   | N/A                     | N/A   | N/A    | No longer exists. Empty.  |
| 16   | 1D bubble pulse         | 1     | N      | Requires `x_centroid`, `length_x` |
| 17   | Spiral                  | 2     | N      | Requires `[x,y]_centroid` |
| 18   | 2D Varcircle            | 2     | Y      | Requires `[x,y]_centroid`, `radius`, and `epsilon` (thickness) |
| 19   | 3D Varcircle            | 3     | Y      | Requires `[x,y,z]_centroid`, `length_z`, `radius`, and `epsilon` (thickness) |
| 20   | 2D Taylor-Green Vortex  | 2     | N      | Requires `[x,y]_centroid`, `length_x`, `length_y`, `vel(1)`, and `vel(2)` |
| 21   | Model                   | 2 & 3 | Y      | Imports a Model (STL/OBJ). Requires `model_id`. |
| 22   | NACA airfoil            | 2 & 3 | N      | Requires `[x,y]_centroid` (leading edge) and `airfoil_id`; in 3D also `z_centroid` and `length_z` (span). The shape of IB geometry 4 and 11, unrotated. |

Table [Patch Types](#patch-types) lists the patch types supported by MFC,
which include types exclusive to one-, two-, and three-dimensional problems.
The patch type number (`#`) corresponds to the input value in `input.py` labeled  `patch_icpp(j)%%geometry` where $j$ is the patch index.
Each patch requires a different set of parameters, which are also listed in this table.

**Geometry 13: 2D modal (Fourier):**
Boundary is at polar angle \f$\theta = \mathrm{atan2}(y - y_{\mathrm{centroid}}, x - x_{\mathrm{centroid}})\f$.

- **Additive form** (default, `modal_use_exp_form` false):
  \f$R_{\mathrm{boundary}} = \mathrm{radius} + \sum_n \bigl[ \mathtt{fourier\_cos}(n)\cos(n\theta) + \mathtt{fourier\_sin}(n)\sin(n\theta) \bigr]\f$.
  Coefficients are absolute, in the same units as `radius` (length).
  If this formula gives \f$R_{\mathrm{boundary}} < 0\f$ at some \f$\theta\f$, it is clipped to zero.
  When `modal_clip_r_to_min` is true, if \f$R_{\mathrm{boundary}} <\f$ `modal_r_min` at some \f$\theta\f$, it is clipped to `modal_r_min`.

- **Exponential form** (`modal_use_exp_form` true):
  \f$R_{\mathrm{boundary}} = \mathrm{radius} \times \exp\bigl( \sum_n [\ldots] \bigr)\f$.
  Coefficients are relative (dimensionless), and the sum scales the radius.

### Immersed Boundary Patch Types {#immersed-boundary-patch-types}

| #    | Name               | Dim.   | Notes                                             |
| ---: | :----:             | :---:  | :---                                              |
| 2    | 2D Circle          | 2      |                                                   |
| 3    | 2D Rectangle       | 2      |                                                   |
| 4    | 2D Airfoil         | 2      |                                                   |
| 5    | 2D Model (STL/OBJ) | 2      | Requires `model_id`.                              |
| 6    | 2D Ellipse         | 2      | `length_[x,y]` are the full axes.                 |
| 8    | 3D Sphere          | 3      |                                                   |
| 9    | 3D Cuboid          | 3      |                                                   |
| 10   | 3D Cylinder        | 3      | `length_x` sets the axial length of the cylinder, whose axis is x; use `angles` for other orientations. |
| 11   | 3D Airfoil         | 3      |                                                   |
| 12   | 3D Model (STL/OBJ) | 3      | Requires `model_id`.                              |
| 13   | 3D Ellipsoid       | 3      | `length_[x,y,z]` are the full axes; orient it with `angles`. The moment of inertia of a moving ellipsoid is summed over its cells. |

### Acoustic Supports {#acoustic-supports}

| #    | Name                         | Dim.      | Requirements                                                                            |
| ---: | :----:                       | :---:     | :---                                                                                    |
|  1   | Planar source                | 1D        | `%%loc(1)`, `%%pulse`, `%%npulse`, `%%mag`, and `%%dir`                                 |
|  2   | Planar source                | 2D        | #1 requirements, `%%loc(2)` and `%%length`                                              |
|  3   | Planar source                | 3D        | #2 requirements and `%%height`                                                          |
|  5   | Cylindrical Transducer       | 2D        | `%%loc(1)`, `%%loc(2)`, `%%pulse`, `%%npulse`, `%%mag`, `%%foc_length`, `%%aperture`    |
|  6   | Spherical Transducer         | 2D-Axisym | #5 requirements                                                                         |
|  7   | Spherical Transducer         | 3D        | #5 requirements and `%%loc(3)`                                                          |
|  9   | Arcuate Transducer Array     | 2D        | #5 requirements, `%%num_elements`, `%%element_on`, `%%element_spacing_angle`            |
| 10   | Annular Transducer Array     | 2D-Axisym | #9 requirements                                                                         |
| 11   | Circular Transducer Array    | 3D        | #7 requirements, `%%element_polygon_ratio`, and `%%rotate_angle`                        |

The required parameters for each acoustic support type are listed in [Acoustic Source](#sec-acoustic-source).
The acoustic support number (`#`) corresponds to the acoustic support type `Acoustic(i)%%support`, where $i$ is the acoustic source index.
For each `%%parameter`, prepend the parameter with `acoustic(i)%`.

Additional requirements for all acoustic support types:
- ``acoustic_source = 'T'`` must be used to activate the acoustic source module.

- `num_source` must be set to the total number of acoustic sources.

- `%%support` must be set to the acoustic support number in the table.

- `%%dipole` is only supported for planar sources.

- `%%npulse = 1 or 3` requires exactly one of `%%frequency` or `%%wavelength` to be set and accepts `%%delay` as an optional parameter (default = 0).

- `%%npulse = 2` requires exactly one of `%%gauss_sigma_time` or `%%gauss_sigma_space` to be set and also requires `%%delay` to be set.

Description of the acoustic support types:
- `%%support = 1` specifies an infinite source plane that is normal to the $x$-axis and intersects with the axis at $x=$ `%%loc(1)` in 1D simulation. `%%dir > 0` specifies a rightward propagating wave, and `%%dir < 0` specifies a leftward propagating wave. `%%dir = 0` is not allowed.

- `%%support = 2` specifies a semi-infinite source plane in 2D simulation.
The midplane location is [`%%loc(1)`, `%%loc(2)`] and the normal vector is [cos(`%%dir`), sin(`%%dir`)]. The length of the source plane is `%%length`, and the plane is perpendicular to the direction of wave propagation (defined by `%%dir`).

- `%%support = 3` specifies a semi-infinite source plane in 3D simulation.
The midplane location is [`%%loc(1)`, `%%loc(2)`] and the normal vector is [cos(`%%dir`), sin(`%%dir`)]. The length of the source plane is `%%length`, and the plane is perpendicular to the direction of wave propagation (defined by `%%dir`). Note that `%%loc(3)` is not required because the plane is infinite in the $z$-direction.

- `%%support = 5` specifies a circular transducer in 2D simulation, which is centered at [`%%loc(1)`, `%%loc(2)`] with a focal length of `%%foc_length` and an aperture of `%%aperture`. The center location is not the focal point but the tip of the circular arc (intersection of the arc and the x-axis). The aperture is the length of the projection of the circular arc onto the y-axis. If a semi-circle is desired, set the aperture to double the focal length. Note that this is physically a cylindrical transducer. Due to the complexity of Green's function for 2D wave, no closed-form solution is available for the 2D circular transducer, and an approximation is used (see \cite Maeda17 for details). For the mass source term correction factor, an empirically determined factor of -0.85 replaces the theoretical approximation factor of -0.5 in ($r_{foc}^{-0.5}$).

- `%%support = 6` specifies a spherical transducer in 2D axisymmetric simulation, which is identical to `%%support = 5` in terms of simulation parameters. Note that the equation is exact because this is physically a spherical 3D transducer.

- `%%support = 7` specifies a spherical transducer in 3D simulation, which is centered at [`%%loc(1)`, `%%loc(2)`, `%%loc(3)`] with a focal length of `%%foc_length` and an aperture of `%%aperture`. The center location is not the focal point but the tip of the spherical cap (intersection of the cap and the x-axis). The aperture is the diameter of the projection of the spherical cap onto the y-z plane. If a semi-sphere is desired, set the aperture to double the focal length. Again, the equation is exact.

- `%%support = 9` specifies an arcuate transducer array in 2D simulation. The total aperture of the array is `%%aperture`, which is similar to `%%support = 5`. The parameters `%%num_elements` and `%%element_spacing_angle` specify the number of transducer elements and the spacing angle. The spacing angle is the angle of the gap between adjacent transducer elements in the array. Because the total aperture is set, each transducer element is smaller if the spacing angle is larger. Physically, it represents curved panels. Note that, similar to `%%support = 5`, the mass source term correction factor is empirically determined to be -0.85.

- `%%support = 10` specifies an annular transducer array in 2D axisymmetric simulation. It is identical to `%%support = 9` in terms of simulation parameters and physically represents the annulus obtained by revolving the arc in `%%support = 9` around the x-axis.

- `%%support = 11` specifies a circular transducer array in 3D simulation. The total aperture of the array is `%%aperture`, which is similar to `%%support = 7`. The parameters `%%num_elements`, `%%element_polygon_ratio`, and `%%rotate_angle` specify the number of transducer elements, the ratio of the polygon side length to the transducer element radius, and the rotation angle of the array. The polygon side length is calculated by using the total aperture as the circumcircle diameter, and the number of sides of the polygon as `%%num_elements`. The ratio is used to specify the aperture size of each transducer element in the array, as a ratio of the total aperture. The rotation angle is optional and defaults to 0. Physically, the array represents a circular ring of transducer elements.

### Conservative Variables Ordering

| 5-eqn                           | 6-eqn |
| ----                            |  ---- |
| num_fluids continuity variables | num_fluids continuity variables        |
| num_dims momentum variables     | num_dims momentum variables          |
| 1 energy variable               | 1 energy variable                            |
| num_fluids advection variables  | num_fluids advection variables              |
| N/A                             | num_fluids internal energy variables |

The above variables are used for all simulations.

| 5-eqn                     | 6-eqn |
| ----                      |  ---- |
| sub-grid bubble variables | N/A   |
| hypoelastic variables     | N/A   |

The above variables correspond to optional physics.

### Primitive Variables Ordering

| 5-eqn                         | 6-eqn |
| -----                         | ----  |
| num_fluids densities          | num_fluids densities          |
| num_dims velocities           | num_dims velocities           |
| 1 pressure                    | 1 pressure                    |
| num_fluids volume fractions   | num_fluids volume fractions   |
| N/A                           | num_fluids partial pressures  |

The above variables are used for all simulations.

| 5-eqn | 6-eqn |
| ----  |  ---- |
| sub-grid bubble variables | N/A |
| hypoelastic variables     | N/A |

The above variables correspond to optional physics.

## Projection method iterative solve tuning {#sec-projection-solve-tuning}

With ``proj_method = 'T'``, every Runge-Kutta stage solves a Helmholtz-type equation for the pressure.
This solve usually dominates the cost of a time step, and its parameters trade cost per iteration against the number of iterations.
The defaults suit most cases; this section explains what each parameter does and how to choose values for a new machine or an unusual problem.

### How the solve works

The pressure equation is solved by flexible conjugate gradients (CG) to a residual reduction of `proj_tol`, for at most `proj_max_iters` iterations.
Each iteration is preconditioned by geometric multigrid:

- **Levels.** Each level halves the grid in every direction (an odd size folds its last cell into the last coarse cell), and the coarse operators come from summing the fine ones, so coefficient jumps are kept exactly.
  Coarsening stops once each rank holds one cell, or earlier if the whole problem has at most 128 cells.
- **Smoothing.** Each level runs `proj_mg_sweeps` red-black Gauss-Seidel sweeps before and after its coarse correction.
  The coarse correction is scaled up by as much as `proj_mg_omega` on low-Mach (Poisson-like) levels, to make up for the simple averaging between levels.
- **Bottom solve.** The problem left at one cell per rank is gathered to every rank and solved there (`proj_mg_bottom`).
  An exact solve gives the fewest iterations, but every rank repeats it, so its cost grows with the rank count.
  The V-cycle alternative keeps coarsening that gathered problem (2x2x2 blocks of ranks per level) and costs much less at large rank counts, for a few more iterations.
- **Cycle type.** A V-cycle visits every level once.
  Its iteration count rises as the hierarchy gets deeper, that is, as the global grid grows.
  A K-cycle (`proj_mg_kcycle > 0`) instead gives the coarse problem two flexible-CG steps, each preconditioned by one cycle, on every `proj_mg_kcycle`-th level.
  This keeps iteration counts nearly constant with grid size, but revisits the coarse levels, whose cost is dominated by communication latency, so each iteration costs more.

### Truncating the hierarchy

The pressure equation is screened: a pressure change's influence decays over a screening length of about c*dt, the distance sound travels in one step, which in cells is about the acoustic CFL (the AcCFL column of `run_time.inf`).
Error that varies over longer distances than that has eigenvalues close to the Helmholtz (diagonal) term, so CG resolves it in a few iterations without help from the coarsest levels.
With `proj_mg_trunc > 0` (the default is 1), each solve stops the hierarchy at the first level whose spacing spans at least `proj_mg_trunc` screening lengths, estimated from the finest level; that level is only smoothed.
The coarser levels, which span many ranks and whose cost is communication latency, and the gathered bottom solve (`proj_mg_bottom`) are then skipped, so the multigrid communicates only with neighbouring ranks.
At low Mach number or with long time steps the screening length exceeds what the hierarchy spans, no level qualifies, and the solve stays global as before.
On the 3D Taylor-Green vortex at Mach 0.01 (acoustic CFL 50), 1 was faster than 2 and than no truncation, with fewer iterations, as the coarsest levels hurt convergence as well as costing communication. For a new problem compare 1 and 2 against `proj_mg_trunc = 0`.

### The automatic choice

With the defaults (`proj_mg_kcycle = -1`, `proj_mg_bottom = -1`, `proj_mg_trunc = 1`), a solve whose hierarchy is truncated uses V-cycles and never reaches the bottom.
Truncation fixes the hierarchy's depth by the screening length rather than the grid size, so V-cycle iteration counts stay flat as ranks are added, and K-cycles would only add cost (on the 3D Taylor-Green vortex they also took more iterations).
A solve that is not truncated (low Mach number, long time steps) chooses by rank count:

| Ranks                    | Cycle             | Bottom solve |
| ------------------------ | ----------------- | ------------ |
| below `proj_mg_k_ranks`  | V-cycle           | exact        |
| `proj_mg_k_ranks` and up | K-cycle (every 2) | V-cycle      |

A K-cycle reaches the bottom several times per cycle, so an exact bottom solve, which costs more the more ranks there are, is chosen only with V-cycles; `proj_mg_cg_ranks` then caps it for runs that force `proj_mg_kcycle = 0` on many ranks.

The thresholds depend on the machine (MPI latency for the coarse levels, host speed for the bottom solve) and on the cells per rank.
More cells per rank make the fine-level work larger compared with coarse-level latency, which moves both crossovers to higher rank counts.
The defaults were measured on OLCF Frontier, one rank per MI250X GCD, with 300^3 cells per rank (the 3D Taylor-Green vortex at Mach 0.01).

### Tuning for a machine or problem

Run a short version of the production case (20 to 50 time steps) at the rank count of interest, with ``run_time_info = 'T'``.
Then `run_time.inf` reports the pressure-solve iterations of every step (column "PCG its"), and the simulation's output reports the average time per step.
Compare settings by **time per step**: fewer iterations only help if they do not cost more in total.

1. **Bottom solve.** With V-cycles (`proj_mg_kcycle = 0`), run `proj_mg_bottom = 1` and `2`.
   Once the V-cycle bottom is faster at your rank count, set `proj_mg_cg_ranks` below that count.
   With K-cycles the V-cycle bottom is almost always faster, as the bottom is reached several times per cycle.
2. **Cycle type.** Run `proj_mg_kcycle = 0` (with the better bottom solve from step 1), `2` and `3`.
   V-cycles are cheapest per iteration and usually fastest on few ranks; K-cycles win once the extra V-cycle iterations cost more than the coarse-level revisits.
   Set `proj_mg_k_ranks` near the rank count where `proj_mg_kcycle = 2` starts winning.
   `1` gives the fewest iterations, but on GPUs its coarse-level revisits usually make it the slowest; `3` falls between `0` and `2`.
3. **Sweeps.** With the cycle chosen, try `proj_mg_sweeps = 1` and `3`.
   More sweeps cut iterations but cost more per iteration on every level.

For a weak-scaling study, run steps 1 and 2 at the smallest and largest rank counts.
If one setting wins at both, set it explicitly so every run uses the same solver.

Iteration counts also depend on the physics: lower Mach numbers and larger density contrasts make the pressure equation harder.
If a production case differs strongly from the one used to tune, check its "PCG its" column; a count approaching `proj_max_iters` means the solve is not converging within the iteration limit.

Different solver settings agree to within the solve tolerance, not bit for bit.
Keep them fixed when comparing runs exactly, for example in regression tests.
