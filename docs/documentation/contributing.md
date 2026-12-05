@page contributing Contributing

# Contributing to MFC

We welcome contributions of all kinds: bug fixes, new features, documentation, tests, and issue triage.
This guide covers everything you need to get started and get your changes merged.

## Getting Set Up

1. **Fork and clone**
   ```bash
   git clone https://github.com/<your-user>/MFC.git
   cd MFC
   git remote add upstream https://github.com/MFlowCode/MFC.git
   ```
2. **Build MFC** (see @ref getting-started for full details):
   ```bash
   ./mfc.sh build -j $(nproc)
   ```
3. **Run the test suite** to verify your environment:
   ```bash
   ./mfc.sh test -j $(nproc)
   ```

## Architecture Overview

Understanding MFC's structure helps you know where to make changes and what they affect.

### Three-Phase Pipeline

MFC runs simulations in three phases that are separate Fortran executables:

1. **pre_process** - Reads case parameters and generates initial conditions (patch geometries, flow states) before writing binary grid and flow data to disk.
2. **simulation** - Reads the initial state and advances the solution in time via TVD Runge-Kutta integration while writing solution snapshots at specified intervals.
3. **post_process** - Reads simulation snapshots and computes derived quantities (vorticity, Schlieren, sound speed, etc.) before writing Silo (HDF5-backed) or binary output for visualization.

All three share code in `src/common/`. Only `simulation` is GPU-accelerated.

### Directory Layout

| Directory | Contents |
|-----------|----------|
| `src/simulation/` | Time-stepping, RHS, Riemann solvers, WENO, physics models (GPU-accelerated) |
| `src/pre_process/` | Initial condition generation |
| `src/post_process/` | Derived variable computation and formatted output |
| `src/common/` | Derived types, global parameters, MPI, precision, I/O - shared by all three executables |
| `toolchain/` | Python CLI, parameter system, case validation, build orchestration |
| `tests/` | Golden files for 500+ regression tests |
| `examples/` | Sample case files |
| `docs/` | Doxygen documentation source |

### Simulation Data Flow

Each time step, `simulation` computes the right-hand side through this pipeline:

```
q_cons_vf (conservative variables: density, momentum, energy, volume fractions)
    -> convert to primitive (density, velocity, pressure)
    -> fill halo/ghost cells (MPI exchange + boundary conditions)
    -> WENO or MUSCL reconstruction (left/right states at cell faces)
    -> Riemann solve (numerical fluxes)
    -> flux divergence + source terms (viscous, surface tension, body forces)
    -> RHS assembly
    -> Runge-Kutta update -> q_cons_vf (next stage/step)
```

Key data structures (defined in `src/common/m_derived_types.fpp`):
- `scalar_field` - wraps a 3D `real(stp)` array (`%%sf(i,j,k)`)
- `vector_field` - array of `scalar_field` (`%%vf(1:sys_size)`)
- `q_cons_vf` / `q_prim_vf` - conservative and primitive state vectors

### Build Toolchain

`./mfc.sh` is a shell wrapper that invokes the Python toolchain (`toolchain/main.py`) to orchestrate:

1. **CMake** configures the build (compiler detection, dependencies, GPU backend)
2. **Fypp** preprocesses `.fpp` files into `.f90` (expands GPU macros, code generation)
3. **Fortran compiler** builds three executables from the generated `.f90` files

See @ref parameters for the full list of simulation parameters. See @ref case_constraints for feature compatibility and example configurations.

### How the Build Fits Together

The build pipeline has four layers with a single responsibility each and narrow handoffs
between them.

```
mfc.sh (env bootstrap: CMake, Python venv)
  `- toolchain/main.py -> toolchain/mfc/build.py (config slugs, case.fpp, cmake invocation)
       `- CMakeLists.txt + cmake/{GPU,Fypp,ParamsCodegen,MFCTargets}.cmake
            `- toolchain/mfc/params/generators/cmake_gen.py (writes 18 generated .fpp includes)
```

**`mfc.sh` -> `build.py`.**  `mfc.sh` is a thin shell wrapper that bootstraps CMake and the
Python virtual environment before it runs `toolchain/main.py`, which dispatches to
`build.py`. HPC modules are loaded separately via `source ./mfc.sh load`. To compute a
variant identifier (`<prefix>-<10-hex>`, e.g. `gpu-acc-chem-f93aa400b9`), `build.py` calls
`get_slug`. The prefix names the build flags (GPU backend, precision, debug, MPI, chemistry,
...). Because the hash covers the full configuration plus the case's generated `case.fpp`,
`--case-optimization` builds get per-case slugs. Staging and install trees are namespaced by
slug under `build/staging/` and `build/install/` so that multiple variants coexist without
interfering. Before configuring, `build.py` writes the case-specific `case.fpp` and
`thermochem.fpp` (and the Cantera `m_thermochem.fpp`) into the staging tree.

**CMake layer.**  `cmake/Fypp.cmake` defines `HANDLE_SOURCES`, which sets up one
`add_custom_command` per `.fpp` file to run Fypp at build time.  `cmake/ParamsCodegen.cmake`
registers a single ninja-tracked `add_custom_command` (DEPENDS all `params/*.py`) that invokes
`cmake_gen.py` and writes the 18 generated includes under `build/staging/<slug>/include/<target>/`.
There is no configure-time generation. Because all 18 files are build outputs, a change to any
`params/*.py` triggers only a targeted rebuild instead of a full reconfigure.

**Fypp and per-target stubs.**  Because Fypp resolves `#:include` at parse time, every
`.fpp` file sees exactly the include path for the target being compiled.  Common modules in
`src/common/`, which is compiled once per executable, pick up the per-target generated files
through that include path. Do not gate code on the executable. The per-executable
preprocessor guards (`MFC_PRE_PROCESS`, `MFC_SIMULATION`, `MFC_POST_PROCESS`) are not
allowed and are rejected by the source lint. Stage-varying behaviour is passed in as an
argument or an initialization policy, and stage-only code lives in that stage's
directory.

For which files are manual vs. generated and what each contains, see the
"How to Add a New Simulation Parameter" section below.

## Development Workflow

| Step | Command / Action |
|------|-----------------|
| Sync your fork | `git checkout master && git pull upstream master` |
| Create a branch on your fork | `git checkout -b feature/<short-name>` |
| Code, test, document | Follow the standards below |
| Run tests | `./mfc.sh test` |
| Commit | Clear, atomic commits (see below) |
| Push to your fork | `git push origin feature/<short-name>` |
| Open a PR | From your fork to `MFlowCode/MFC:master`. Every push triggers CI -- bundle changes to avoid flooding the queue |

### Commit Messages

- Start with a concise (50 chars or fewer) summary in imperative mood: `Fix out-of-bounds in EOS module`
- Add a blank line, then a detailed explanation if needed
- Reference related issues: `Fixes #123` or `Part of #456`

## Coding Standards

MFC is written in modern Fortran 2008+ with [Fypp](https://github.com/aradi/fypp) metaprogramming.
The standards below are split into **hard rules** (enforced in CI and review) and **soft guidelines** (goals for new code).

### Hard Rules

These are enforced. CI and reviewers will flag violations.

| Element | Rule |
|---------|------|
| Formatting | Run `./mfc.sh format`; the pre-commit hook (`./mfc.sh precheck`) and CI reject unformatted code |
| Indentation | 4 spaces; continuation lines begin with `&`, one level deeper |
| Case | Lowercase keywords and intrinsics (`do`, `end subroutine`, ...) |
| Modules | `m_<feature>` (e.g. `m_riemann_solvers`) |
| Public subroutines | `s_<verb>_<noun>` (e.g. `s_compute_rhs`) |
| Public functions | `f_<verb>_<noun>` (e.g. `f_create_bbox`) |
| Variables | Every argument has explicit `intent`; use `implicit none`, `dimension`/`allocatable`/`pointer` as appropriate |
| Forbidden | `goto`, `COMMON` blocks, global `save` variables |
| Error handling | Call `s_mpi_abort(<msg>)` -- never `stop` or `error stop` |
| GPU macros | Do not use raw OpenACC/OpenMP pragmas. Use the project's Fypp GPU macros (see below) |
| Compiler support | Code must compile with GNU gfortran, NVIDIA nvfortran, Cray ftn, Intel ifx, and AMD flang |

### Soft Guidelines

Aim for these in new and modified code. Existing code may not meet all of them.

| Element | Guideline |
|---------|-----------|
| Routine size | Prefer subroutine <= 500 lines, helper <= 150, function <= 100, file <= 1000 |
| Arguments | Prefer <= 6; consider a derived-type params struct for more |
| DRY | Avoid duplicating logic; factor shared code into helpers |

## Common Pitfalls

This section documents domain-specific issues that frequently appear in MFC contributions.
Reviewers check contributions against this section.

### Array Bounds and Indexing

- MFC uses **non-unity lower bounds** (e.g., `idwbuff(1)%%beg:idwbuff(1)%%end` with negative ghost-cell indices). Always verify loop bounds match array declarations.
- **Riemann solver indexing:** Left states at `j`, right states at `j+1`. Off-by-one here corrupts fluxes.
- **Grid extents:** `m`, `n`, `p` are cell counts in x, y, z (1D sets `n = p = 0`, 2D sets `p = 0`). The interior is `0:m`, the ghost region `-buff_size:m+buff_size`, and cell boundaries run `x_cb(-1-buff_size:m+buff_size)`. Bounds are carried in `idwint(1:3)` (interior) and `idwbuff(1:3)` (with ghosts).
- **`buff_size` is not a single formula.** It is set per reconstruction scheme in `s_configure_coordinate_bounds` (`src/common/m_helper_basic.fpp`) and floored higher for Lagrange bubbles and immersed boundaries. Read that routine rather than assuming a value.
- **Never hard-code an equation index.** They live in the `eqn_idx` struct (`eqn_idx_info` in `src/common/m_derived_types.fpp`, populated by `s_initialize_eqn_idx` in `src/common/m_global_parameters_common.fpp`): `%%cont`, `%%mom`, `%%E`, `%%adv`, plus the optional ranges `%%bub`, `%%stress`, `%%species`, and `%%B`. Because index positions depend on `model_eqns` and on which features are enabled, changing either moves every index.

### Precision and Type Safety

- **`stp` vs `wp` mixing:** In mixed-precision mode, `stp` (storage) may be half-precision while `wp` (working) is double. Conversions between them must be intentional, especially in MPI pack/unpack and RHS accumulation.
- **No double-precision intrinsics:** `dsqrt`, `dexp`, `dlog`, `dble`, `dabs`, `real(8)`, `real(4)`, `double precision`, and `d`-exponent literals (`1.d0`) are forbidden. Use generic intrinsics with `wp` kind.
- **MPI type matching:** `mpi_p` must match `wp`; `mpi_io_p` must match `stp`. Mismatches corrupt communicated data.
- **Scalars into device routines that loop:** a `GPU_ROUTINE` containing any `GPU_LOOP` (itself or through what it calls) must be called with scalars and never with an array element (`q%%sf(j,k,l)`, `alpha(i)`). Copy the element to a local first and receive results into a local. Cray OpenACC 19 to 21 silently miscompiles the pair at every routine level, whereas OpenMP offload does not ([#1815](https://github.com/MFlowCode/MFC/issues/1815)). The linter enforces this rule inside kernels and device routines.

### Memory and Allocation

- **ALLOCATE/DEALLOCATE pairing:** Every `@:ALLOCATE()` must have a matching `@:DEALLOCATE()`. Missing deallocations leak GPU memory.
- **`@:ACC_SETUP_VFs` / `@:ACC_SETUP_SFs`:** Vector/scalar fields must have GPU pointer setup before use in kernels.
- **Conditional allocation:** If an array is allocated inside an `if` block, its deallocation must follow the same condition.
- **Out-of-bounds access:** Fortran is permissive with assumed-shape arrays. Check that index arithmetic stays within declared bounds.

### MPI Correctness

- **Halo exchange:** Pack/unpack offset calculations (`pack_offset`, `unpack_offset`) must be correct for both interior and periodic boundaries. Off-by-one causes data corruption.
- **GPU data coherence:** Non-RDMA MPI requires `GPU_UPDATE(host=...)` before send and `GPU_UPDATE(device=...)` after receive. Missing these causes stale data.
- **Buffer sizing:** `halo_size` depends on dimensionality and QBMM state. `v_size` must account for extra bubble variables when QBMM is active.
- **Deadlocks:** Mismatched send/recv counts or tags across MPI ranks.
- **All sweep directions:** A change to pack/unpack logic in one direction usually needs the same change in the others.

### Physics and Model Consistency

- **Pressure formula** must match `model_eqns` value. Model 2/3 (multi-fluid), MHD, and hypoelastic each use different EOS formulations. A wrong formula gives wrong physics.
- **Conservative-primitive conversion:** Density recovery, kinetic energy, and pressure each have model-specific paths. Verify the correct branch is taken.
- **Volume fractions** must sum to 1. `alpha_rho_K` must be non-negative. Species mass fractions should be clipped to [0,1].
- **Boundary conditions:** Periodic BCs must match at both ends (`bc_x%%beg` and `bc_x%%end`). Cylindrical coordinates have special requirements (`bc_y%%beg = -14` for axis in 3D).
- **Parameter constraints:** New parameters or physics features must be validated in `toolchain/mfc/case_validator.py`. New features should add corresponding validation.

### Python Toolchain

- New parameters in `toolchain/mfc/params/definitions.py` must have correct types, constraints, and tags.
- Validation in `case_validator.py` must cover new interdependencies.
- CLI schema in `toolchain/mfc/cli/commands.py` must match argument parsing.
- Check subprocess calls for shell injection risks and missing error handling.

### Parameter Plumbing

- **A new derived-type parameter is not auto-broadcast.** `generated_bcast.fpp` covers registered scalars, `FORTRAN_ARRAY_DIMS` arrays, and the derived types that have a hand-written `_emit_<name>` in `toolchain/mfc/params/generators/fortran_gen.py` (`fluid_pp`, `bub_pp`, `lag_params`, `chem_params`, `rburn`). A new one needs its own emitter plus a call site in each target branch that reads it. If it is read on device, it also needs an explicit ``$:GPU_UPDATE(device='[name]')`` in both the target's `m_global_parameters.fpp` and `src/simulation/m_start_up.fpp`. `GPU_DECLARE` alone does not make it device-resident. Regrouping existing scalars into a derived type silently drops their broadcast, which leaves every non-root rank holding the `dflt_real` sentinel. Because single-rank golden files cannot catch this, pair such a change with a `ppn=2` test and confirm that the test fails without the emitter. Conversely, never hand-write an `MPI_BCAST` of a registry scalar in `m_mpi_proxy.fpp`. The source lint rejects it.
- **A `patch_ib` member that immersed-boundary ghost-point code reads must also be set for particle-cloud IBs in `s_assign_particle_cloud_ib_defaults`** (`src/simulation/m_start_up.fpp`). Pre-process writes only position, kinematics and radius to the IB state file. Simulation builds every other property there, writing into a reused `patch_ib` slot. Anything it leaves unset keeps whatever that slot held, which may be a namelist patch's value or uninitialized memory. Such an omission shows up only where that memory is not already zero-filled. A platform-only NaN is the signature of this class, as when a garbage `v_blow` once failed an AMD lane with `ICFL is NaN` while every NVIDIA lane and all local runs passed.
- **Runtime checks go where they run.** Shared constraints belong in `src/common/m_checker_common.fpp`, simulation-only ones in `src/simulation/m_checker.fpp`, and pre- and post-process ones in their own `m_checker.fpp`. Although those two `s_check_inputs` are currently empty, their checks still belong there and not in `m_checker_common`. Fortran checkers hold only checks that need runtime state (compiler, MPI decomposition, Cantera), whereas a `@:PROHIBIT` comparing only input parameters belongs in `toolchain/mfc/case_validator.py`. The source lint rejects any `@:PROHIBIT` in `m_checker*.fpp` unless its subroutine is in `RUNTIME_CHECKER_SUBROUTINES` (`lint_source.py`) or it is preceded by `! lint: runtime-check <reason>`.
- **Analytic initial conditions are compiled into the binary.** Their expressions are AST-validated before compilation, when the case's Fypp include is generated, so that syntax errors and unknown variables surface immediately and by name. Each IC variable maps to an `eqn_idx` expression in `QPVF_IDX_VARS` (`toolchain/mfc/case.py`). Adding a patch-settable conserved variable requires updating that map and the Fortran `eqn_idx` builder together because a mismatch is a silent wrong index.
- **Under `--case-optimization` the baked-in constants are dropped from the namelist.** Thus, changing one requires a rebuild instead of a case-file edit.
- **A Fypp variable that the generated `case.fpp` sets also needs a default in `cmake/Fypp.cmake`.** Because `./mfc.sh` writes a per-case `case.fpp` whose `#:set` lines define those variables, every `./mfc.sh build` sees them. The documentation build and any bare CMake build use the checked-in fallback `src/common/include/case.fpp`, which defines none of them. The `-D <name>=False` list in `cmake/Fypp.cmake` is the only thing keeping those builds alive. As a result, a new `#:set` without a matching `-D` preprocesses fine everywhere a developer looks but fails only in the documentation lane, with a bare `name ... is not defined` from the file that reads it.

### Compiler Portability

- Any compiler-specific code (`#ifdef __INTEL_COMPILER` etc.) must have fallbacks for all supported compilers. CI tests GPU offload with nvfortran and Cray ftn (OpenACC and OpenMP) and AMD flang (OpenMP).
- Fypp macros must expand correctly for both GPU and CPU builds (macros are `#ifdef`'d out for non-GPU).
- No hardcoded GPU architectures without CMake detection.

### Architecture Notes

- **`src/common/` affects all three executables** (pre_process, simulation, post_process). Changes here have wide effects.
- No new global state. Private helpers stay inside their defining module.
- Flag modifications to public subroutine signatures, parameter defaults, or output formats.
- Avoid unnecessary host/device transfers in hot loops, redundant allocations, and algorithmic inefficiency.

## Fypp and GPU

MFC uses [Fypp](https://github.com/aradi/fypp) macros (in `src/common/include/`) to generate accelerator-specific Fortran for OpenACC and OpenMP backends.
Only `simulation` (plus its `common` dependencies) is GPU-accelerated.

- **Raw OpenACC/OpenMP pragmas are not allowed.** Use the project's Fypp GPU macros instead.
- Add `collapse=n` when safe. Declare loop-local variables with ``private='[...]'``.
- Avoid `stop`/`error stop` inside device code.
- Keep macros simple and readable.

See @ref gpuParallelization for the full GPU macro API reference, including all parameters, restrictions, examples, and debugging tools.

## How-To Guides

Step-by-step recipes for common development tasks.

### How to Add a New Simulation Parameter

Adding a parameter touches both the Python toolchain and Fortran source. Follow these steps in order. See @ref parameters for the full list of existing parameters and @ref case_constraints for feature compatibility.

**Step 1: Register in Python** (`toolchain/mfc/params/definitions.py`)

Add a call to `_r()` inside the `_load()` function:

```python
_r("my_param", REAL, {"my_feature_tag"},
   desc="Description of the parameter",
   math=r"\f$\xi\f$")
```

The arguments are:
- **name**: parameter name (must match the Fortran namelist variable)
- **type**: `INT`, `REAL`, `LOG`, `STR`, or `A_REAL` (analytic expression)
- **tags**: set of feature tags for grouping (e.g. `{"bubbles"}`, `{"mhd"}`)
- **desc**: human-readable description (optional, looked up in `DESCRIPTIONS`/`PATTERNS` in `toolchain/mfc/params/descriptions.py` if omitted)
- **math**: LaTeX math symbol in Doxygen format (optional, shown in the Symbol column of @ref parameters)

For indexed families like `fluid_pp`, put the symbol next to its attribute name using tuples:

```python
for f in range(1, NF + 1):
    px = f"fluid_pp({f})%"
    for a, sym in [("gamma", r"\f$\gamma_k\f$"),
                   ("my_attr", r"\f$\xi_k\f$")]:  # <-- add here
        _r(f"{px}{a}", REAL, math=sym)
```

`_r()` only registers the name. To declare, read, and broadcast it in Fortran, also list it in an `_nv()` call with the targets that read it (`_SIM`, `_PRE_SIM`, `_ALL`, ...):

```python
_nv(_SIM, "my_param")
```

Use `_decl()` instead for a variable declared in a target without being read from its namelist.

**Step 2: Add constraints** (same file, `CONSTRAINTS` dict)

If the parameter has valid ranges or choices:

```python
CONSTRAINTS = {
    # ...
    "my_param": {"min": 0, "max": 100},
    # or: "my_param": {"choices": [1, 2, 3]},
}
```

**Step 3: Add dependencies** (same file, `DEPENDENCIES` dict)

If enabling one parameter requires or recommends others:

```python
DEPENDENCIES = {
    # ...
    "my_param": {
        "when_true": {
            "requires": ["other_param"],
            "recommends": ["optional_param"],
        }
    },
}
```

Triggers include `when_true` (logical is `T`), `when_set` (parameter is not `None`), and `when_value` (parameter equals a specific value).

**Step 4: Add physics validation** (`toolchain/mfc/case_validator.py`)

If the parameter has cross-parameter constraints that go beyond simple min/max:

```python
def check_my_feature(self):
    self.prohibit(self.get("my_param", 0) > 0 and self.get("other_param", "F") != "T",
                  "my_param requires other_param = T")
```

Call it from the matching `validate_*` method (`validate_common`, `validate_simulation`, ...). An uncalled check never runs.

If your check enforces a physics constraint, also add a `PHYSICS_DOCS` entry (see [How to Document Physics Constraints](#how-to-document-physics-constraints) below).

**Step 5: Fortran declaration and namelist binding (auto-generated)**

Scalar declarations, GPU declare lines, Doxygen descriptions, and namelist bindings are
auto-generated at build time (ninja-tracked custom command) from the registry and the
`_nv()`/`_decl()` target sets in `toolchain/mfc/params/definitions.py` (arrays and structs via
`FORTRAN_ARRAY_DIMS` and `TYPED_DECLS`). For a plain scalar registered with `_r()` / `_nv()` above,
the next build automatically regenerates the include in `m_global_parameters_common.fpp` (compiled
per target) without any manual Fortran edit. The generation command is ninja-tracked against every
file under `toolchain/mfc/params/`.

Still manual (not auto-generated):

- `TYPE` member definitions inside derived types in `src/common/m_derived_types.fpp`
- Default-value assignments in `s_assign_default_values_to_user_inputs`
- Multi-variable declaration lines (`bc_x/y/z`, `x/y/z_domain`, `x/y/z_output`)
- MPI broadcast residue in `src/*/m_mpi_proxy.fpp` (computed/non-namelist variables such as
  `m_glb`/`n_glb`/`p_glb`, `cfl_dt`, `bc_io`, and complex struct-member array loops).
  Namelist-registry scalars are broadcast via the auto-generated `generated_bcast.fpp`
  include.
- `CASE_OPT_EXTRA_LINES` in `toolchain/mfc/params/generators/fortran_gen.py` for case-optimization constants

Editing any existing file under `toolchain/mfc/params/` (tables or generators) triggers
regeneration on the next build automatically. Only *adding a new file* there requires one
reconfigure. The dependency list is globbed at configure time.

**Step 6: Use in Fortran code**

Reference `my_param` anywhere in the target's modules. It is available as a global after the namelist is read at startup.

### How to Write a GPU Parallel Loop

All GPU loops use Fypp macros. See @ref gpuParallelization for the full API.

**Simple parallel loop** (3D with collapse):

```fortran
$:GPU_PARALLEL_LOOP(collapse=3)
do l = 0, p
    do k = 0, n
        do j = 0, m
            q_sf(j, k, l) = 0._wp
        end do
    end do
end do
$:END_GPU_PARALLEL_LOOP()
```

**With private variables** (temporaries local to each thread):

```fortran
$:GPU_PARALLEL_LOOP(collapse=3, private='[rho, pres, vel]')
do l = 0, p
    do k = 0, n
        do j = 0, m
            rho = q_prim_vf(1)%sf(j, k, l)
            pres = q_prim_vf(eqn_idx%E)%sf(j, k, l)
            ! ... use rho, pres as thread-local ...
        end do
    end do
end do
$:END_GPU_PARALLEL_LOOP()
```

**With reduction:**

```fortran
$:GPU_PARALLEL_LOOP(collapse=3, &
    & reduction='[[my_sum], [my_max]]', &
    & reductionOp='[+, MAX]', &
    & copy='[my_sum, my_max]')
do l = 0, p
    do k = 0, n
        do j = 0, m
            my_sum = my_sum + q_sf(j, k, l)
            my_max = max(my_max, q_sf(j, k, l))
        end do
    end do
end do
$:END_GPU_PARALLEL_LOOP()
```

**Sequential inner loop** within a parallel region:

```fortran
$:GPU_PARALLEL_LOOP(collapse=3)
do l = 0, p
    do k = 0, n
        do j = 0, m
            $:GPU_LOOP(parallelism='[seq]')
            do i = 1, num_fluids
                alpha(i) = q_prim_vf(eqn_idx%adv%beg + i - 1)%sf(j, k, l)
            end do
        end do
    end do
end do
$:END_GPU_PARALLEL_LOOP()
```

Key rules:
- Always pair `$:GPU_PARALLEL_LOOP(...)` with `$:END_GPU_PARALLEL_LOOP()`
- Use `collapse=n` to fuse nested loops when the loop bounds are independent
- Declare all loop-local temporaries in ``private='[...]'``
- Never use `stop` or `error stop` inside a GPU loop

### How to Allocate and Manage GPU Arrays

The full lifecycle of a GPU-resident array:

**Step 1: Declare** with GPU directive for module-level variables:

```fortran
real(wp), allocatable, dimension(:,:,:) :: my_array
$:GPU_DECLARE(create='[my_array]')
```

**Step 2: Allocate** in your initialization subroutine:

```fortran
@:ALLOCATE(my_array(0:m, 0:n, 0:p))
```

`@:ALLOCATE` handles both the Fortran `allocate` and the GPU `enter data create`.

**Step 3: Setup pointer fields** (only needed for derived types with pointer components like `scalar_field`):

```fortran
@:ALLOCATE(my_field%sf(0:m, 0:n, 0:p))
@:ACC_SETUP_SFs(my_field)
```

`@:ACC_SETUP_SFs` registers the pointer with the GPU runtime (required on Cray).

**Step 4: Deallocate** in your finalization subroutine, mirroring every allocation:

```fortran
@:DEALLOCATE(my_array)
```

If an array is allocated inside an `if` block, its deallocation must follow the same condition.

### How to Add an Equation of State

The equation-of-state operators live in `src/common/m_eos.fpp`, together with the mixture closure
rules that combine them (`s_compute_mixture_coefficients`, `s_compute_speed_of_sound` and their
`_dt`/`_avg` variants). Although the closure rules are not themselves equations of state, they must
stay in the same file as the phase chain that they call. On NVHPC that call only inlines within one
file. Separating them costs about a quarter of the grind time while having no effect on the other
backends. See the module-boundary section of @ref gpuParallelization before moving anything out of
`m_eos.fpp`. Adding a second EOS means supplying the following operators instead of grepping for
`gammas`:

| Operator | Gives |
|---|---|
| `s_reference_curve` | the reference curve \f$p_{ref}, e_{ref}\f$ and \f$\Gamma_G\f$ of a state-dependent family - one `case` per family, and nothing else |
| `s_compute_mixture_coefficients` / `_dt` | mixture \f$\Gamma, \Pi_\infty, q_v\f$ from the phase fractions, and their time derivative |
| `f_pressure` / `s_compute_energy` | \f$p(e)\f$ and \f$E(p)\f$ (`s_compute_energy` is in `m_variables_conversion.fpp`) |
| `f_bulk_modulus` | \f$K(p)\f$ - every sound speed in MFC is \f$K/\rho\f$, differing only in how phases are mixed |
| `s_compute_speed_of_sound` / `_avg` | that mixing: Wood's law, 6-equation, bubble-diluted |
| `s_phase_internal_energy` | per-phase internal energy (6-equation model) |
| `f_isentrope_exponent` / `f_isentrope_pressure` | the isentrope \f$p + B = \textrm{const}\,\rho^n\f$ |
| `f_sg_thermal` | the thermal law \f$p + B = (n-1)c_v\rho T\f$ |

The first six are *mechanical* and need only \f$p, \rho, e, c\f$, whereas the last two are *caloric*
and additionally need \f$c_v\f$ and \f$q'_v\f$. Because an EOS that supplies only the mechanical set
cannot support phase change (`m_phase_change` also needs entropy and enthalpy) or reactive burn,
those features must be prohibited for it in `case_validator.py`.

The coefficients arrive in two parameterizations of the same EOS. `gammas`/`pi_infs` are the stored
forms the user supplies (see @ref sec-stored-forms), and `isentrope_n`/`isentrope_B` are the
same EOS as \f$p + B = \textrm{const}\,\rho^n\f$, derived once at start-up. Convert with
the `f_isentrope_*` operators instead of open-coding either relation.

Both parameterizations are resolved once in `s_initialize_eos_module`. A state-dependent family
skips this and computes its coefficients per cell from `s_reference_curve` instead.

**Adding a family** (a new state-dependent parameter set alongside Mie-Gruneisen, JWL and Vinet)
starts with one `EosFamily` entry in `toolchain/mfc/params/eos_families.py`.

From that entry, these are generated and need no hand edit: the Fortran `eos_*` constants, the
`physical_parameters` parameter registration in `definitions.py`, the validator's per-family
required/optional parameter sets and its initial-state coefficient call, both the
`f_is_state_dependent` and `f_has_isentropic_reference` family tests, both layers of
`s_initialize_eos_module`, and the `any_state_dependent_eos` case-optimization flag.

The three things that stay hand-written alongside the entry are the `case` body in
`s_reference_curve` (the per-family mathematics), the mirror function in `toolchain/mfc/eos.py`, and
the family's fields on `physical_parameters` in `src/common/m_derived_types.fpp`. A test checks each
of them against the registry and fails on disagreement. Those four edits are the whole job in the
normal case.

Two further possible edits are guarded by the compiler instead of a test. A missing edit fails
loudly at build with a clear error instead of silently at runtime:

- `m_eos.fpp`'s `use m_constants, only: ...` list must name the new `eos_<suffix>` constant. Because
  the generated family predicates reference it, omitting it fails to compile.
- the `eos_coefficients` type in `src/common/m_derived_types.fpp` needs a new field only if the
  family stores a coefficient the existing ones do not provide. The generated assignment in
  `s_initialize_eos_module` fails to compile if the field is missing.

One caveat: the `gruneisen_a == 0._wp` conjunct of `f_has_isentropic_reference` is a runtime test, not a
family property, and stays hand-written in `m_eos.fpp`.

### How to Add a Test Case

**Step 1: Choose how to define it**

- **A new example:** every `examples/<name>/case.py` becomes a test automatically (`foreach_example` in `toolchain/mfc/test/cases.py`) unless listed in its `cases_to_skip`. Start from a working case such as `examples/1D_sodshocktube/case.py`.
- **A variation:** inside an `alter_*` function called from `list_cases()` in `toolchain/mfc/test/cases.py`, layer parameters on the stack. `define_case_d` builds the case from `BASE_CFG` plus every pushed mod:

```python
stack.push("my_feature", {"my_param": value})
cases.append(define_case_d(stack, '', {}))
stack.pop()
```

To run an existing case file with overrides, use `define_case_f(trace, "examples/<name>/case.py", mods={...})`.

Keep grids small and runtimes short.

**Step 2: Generate golden files**

```bash
./mfc.sh test --generate -o <test_id>
```

Golden files are text, stored as `tests/<UUID>/golden.txt` with `golden-metadata.txt`.

**Step 3: Run**

```bash
./mfc.sh test -j $(nproc)
```

### How to Add a Validation Family {#how-to-add-a-validation-family}

Each family of checks has one page; nothing about it is repeated elsewhere.

1. Create `docs/documentation/validation_<family>.md` starting with its `@page` line (id `validation_<family>`, then the title). Next, add a `**Status:**` line within its first 12 lines giving a status word from @ref validation, the code version and the examples. Follow it with one setup table per check, the reference and how it was obtained, a results table with signed errors, the limits, and a Reproduce section. Cite with `\cite` keys from `docs/references.bib`.
2. Put the example, its checker script and a README under `examples/<name>/`, and keep a small version as a registered test (see How to Add a Test Case).
3. Add one `@subpage` line with the page id to the group page it belongs to (`docs/documentation/validation_group_*.md`). Do not list it on the @ref validation page or describe it in the group page.

`python3 toolchain/mfc/lint_docs.py` (run by `./mfc.sh precheck`) fails if a validation page is in no group or in more than one, if a group page is missing from the Validation page, or if a page has no `**Status:**` line near the top.

### How to Create a New Fortran Module

**Step 1: Create the file**

Name it `src/<target>/m_<feature>.fpp`. CMake auto-discovers `.fpp` files without any build system changes.

**Step 2: Use this boilerplate:**

```fortran
!> @file m_my_feature.fpp
!! @brief Description of the module

#:include 'case.fpp'
#:include 'macros.fpp'

module m_my_feature

    use m_derived_types
    use m_global_parameters
    use m_mpi_proxy

    implicit none

    private; public :: s_initialize_my_feature, &
                       s_compute_my_feature, &
                       s_finalize_my_feature

    ! Module-level data
    real(wp), allocatable, dimension(:,:,:) :: work_array

contains

    !> Initialize module data
    impure subroutine s_initialize_my_feature()
        @:ALLOCATE(work_array(0:m, 0:n, 0:p))
    end subroutine s_initialize_my_feature

    !> Core computation
    subroutine s_compute_my_feature(q_prim_vf, rhs_vf)
        type(scalar_field), dimension(sys_size), intent(in) :: q_prim_vf
        type(scalar_field), dimension(sys_size), intent(inout) :: rhs_vf
        ! ...
    end subroutine s_compute_my_feature

    !> Clean up module data
    impure subroutine s_finalize_my_feature()
        @:DEALLOCATE(work_array)
    end subroutine s_finalize_my_feature

end module m_my_feature
```

**Step 3: Register the module in the architecture docs**

Add your module name to the appropriate category in `docs/module_categories.json`. This ensures it appears on the @ref architecture "Code Architecture" page. The precheck linter will fail if a module is missing from this file.

Key conventions:
- `private` by default, explicitly `public` for the module API
- Initialize/finalize subroutines for allocation lifecycle
- Every `@:ALLOCATE` has a matching `@:DEALLOCATE`
- Every argument has explicit `intent`

### Working with the Precision System

MFC supports double (default), single, and mixed precision. The types are defined in `src/common/m_precision_select.f90`:

| Type | Purpose | Example |
|------|---------|---------|
| `wp` | Working precision (computation) | `real(wp) :: velocity` |
| `stp` | Storage precision (I/O, field storage) | `real(stp), pointer :: sf(:,:,:)` |
| `mpi_p` | MPI type matching `wp` | `call MPI_BCAST(var, 1, mpi_p, ...)` |
| `mpi_io_p` | MPI type matching `stp` | Used in parallel I/O |

Rules:
- Use `real(wp)` for all computational variables
- Literal constants need the `_wp` suffix: `1.0_wp`, `3.14159_wp`, `1e-6_wp`
- Use **generic** intrinsics only: `sqrt`, `abs`, `sin`, `exp`, `log`, `max`, `min`
- **Forbidden** double-precision intrinsics: `dsqrt`, `dexp`, `dlog`, `dble`, `dabs`, `real(8)`, `real(4)`, `double precision`, `1.d0`-style literals
- Conversions between `stp` and `wp` must be intentional, especially in MPI pack/unpack

### How to Extend MPI Halo Exchange

Halo exchange is `s_mpi_sendrecv_variables_buffers` in `src/common/m_mpi_common.fpp`. With `pbc_loc = -1` or `1` it fills one side as a global shift; with `pbc_loc = 0` it exchanges with both neighbours of a direction at once (`s_populate_variables_buffers` uses this). Side `t` packs into `buff_send`/`buff_recv` from `boff = (t - 1)*buffer_count`; the buffers are allocated twice the largest face.

To add new data to the halo exchange:

**Step 1: Update buffer sizing** (`src/common/m_mpi_common.fpp`)

`v_size` determines how many variables are packed per cell and is set in two places that must agree, namely at initialization (sizes `halo_size` and the buffers) and per call in `s_mpi_sendrecv_variables_buffers`, together with `buffer_counts`. Add a branch to both:

```fortran
v_size = sys_size + my_extra_fields   ! init
v_size = nVar + my_extra_fields       ! per call, then recompute buffer_counts
```

**Step 2: Add pack loop** (same subroutine)

Pack each cell's variables contiguously, with extra fields after the `nVar` state variables (x-direction shown):

```fortran
$:GPU_PARALLEL_LOOP(collapse=3, private='[r]')
do l = 0, p
    do k = 0, n
        do j = 0, buff_size - 1
            r = boff + nVar + v_size*(j + buff_size*(k + (n + 1)*l))
            buff_send(r) = real(my_data%sf(j + pack_offset, k, l), kind=wp)
        end do
    end do
end do
$:END_GPU_PARALLEL_LOOP()
```

**Step 3: GPU data coherence**

The pack and unpack loops run inside `do t = 1, nt` (one pass per side). The existing transfer copies only the sent elements between host and device for non-RDMA MPI and posts every receive and send in `s_mpi_halo_transfer`, so new fields need no change there.

**Step 4: Add unpack loop** mirroring the pack loop with `unpack_offset`.

### How to Add a Post-Processing Output Variable

Post-processing derived variables live in `src/post_process/m_derived_variables.fpp`.

**Step 1: Register the switch.** Add a `my_var_wrt` logical for post_process in `definitions.py` (`_r` plus `_nv(_POST, ...)`, as in the parameter guide above). Count it in `s_initialize_data_output_module` (`m_data_output.fpp`) so that the database holds the right number of variables:

```fortran
if (my_var_wrt) out%dbvars = out%dbvars + 1
```

Because derived variables are written through the shared `out%%q_sf` buffer, no per-variable allocation is needed.

**Step 2: Create derivation subroutine:**

```fortran
subroutine s_derive_my_variable(q_prim_vf, q_sf)
    type(scalar_field), dimension(sys_size), intent(in) :: q_prim_vf
    real(wp), dimension(-offset_x%beg:m + offset_x%end, &
                        -offset_y%beg:n + offset_y%end, &
                        -offset_z%beg:p + offset_z%end), &
        intent(inout) :: q_sf
    integer :: i, j, k

    do k = -offset_z%beg, p + offset_z%end
        do j = -offset_y%beg, n + offset_y%end
            do i = -offset_x%beg, m + offset_x%end
                q_sf(i, j, k) = ! ... compute from q_prim_vf ...
            end do
        end do
    end do
end subroutine s_derive_my_variable
```

**Step 3: Call from output** in `s_save_data` (`src/post_process/m_start_up.fpp`):

```fortran
if (my_var_wrt) then
    call s_derive_my_variable(q_prim_vf, out%q_sf)
    write (varname, '(A)') 'my_variable'
    call s_write_field(varname, t_step)
end if
```

### Modifying `src/common/`

Code in `src/common/` is compiled into all three executables (pre_process, simulation, post_process). Changes here have wide effects.

Checklist:
- Test all three targets: `./mfc.sh test -a` (post_process runs only with `-a`)
- GPU macros in common code need no guard: only `simulation` is built with offload flags
- Check that new `use` statements don't create circular dependencies
- New modules need `implicit none` and explicit `intent` on all arguments

### Debugging

See @ref troubleshooting for debugging workflows, profiling tools, GPU diagnostic environment variables, common build/runtime errors, and fixes.

### How to Document Physics Constraints {#how-to-document-physics-constraints}

When adding a new `check_` method to `case_validator.py`, document its physics by adding an entry to the `PHYSICS_DOCS` dict at the top of the file:

```python
PHYSICS_DOCS = {
    ...
    "check_my_feature": {
        "title": "My Feature Constraint",          # Required: human-readable title
        "category": "Thermodynamic Constraints",    # Required: groups the constraint in docs
        "explanation": "Why this constraint exists.", # Required: plain English
        "math": r"\alpha > 0",                      # Optional: LaTeX formula
        "references": ["Wilfong26"],                # Optional: BibTeX keys from references.bib
        "exceptions": ["IBM cases"],                # Optional: when constraint doesn't apply
    },
}
```

The @ref physics_constraints "Physics Constraints" page is **auto-generated**. Run `./mfc.sh generate` to rebuild it.
The generator merges your `PHYSICS_DOCS` entry with the AST-extracted `prohibit()`/`warn()` calls
so that stage, severity, and parameter information appear automatically.

**Fields:**

| Field | Required | Description |
|-------|----------|-------------|
| `title` | Yes | Section heading in generated docs |
| `category` | Yes | Grouping category (e.g., "Mixture Constraints") |
| `explanation` | Yes | Plain English description of the physics |
| `math` | No | LaTeX formula (rendered by Doxygen's MathJax) |
| `references` | No | List of BibTeX cite keys from `docs/references.bib` |
| `exceptions` | No | List of cases where the constraint doesn't apply |

**Categories** in use (a new one is allowed): Thermodynamic Constraints, Mixture Constraints, Domain and Geometry, Velocity and Dimensional Consistency, Model Equations, Boundary Conditions, Bubble Physics, Feature Compatibility, Numerical Schemes, Acoustic Sources, Post-Processing, Combustion, IC Extrusion.

## Testing

MFC has 500+ regression tests. See @ref testing for the full guide.

- **Add tests** for any new feature or bug fix
- Use `./mfc.sh test --generate` to create golden files for new cases
- Keep tests fast by using small grids and short runtimes
- Test with `-a` to include post-processing validation

## CI Pipeline

Every push to a PR triggers CI. Understanding the pipeline helps you fix failures quickly.

### Lint Gate (runs first, blocks the build and test jobs)

All six checks must pass before any builds start. `./mfc.sh precheck` runs the following checks locally with example-case validation but skips the slow rendering and Fortran-compile unit tests in the toolchain lint:

1. **Formatting** - `./mfc.sh format` must leave no diff
2. **Spelling** - `./mfc.sh spelling`
3. **Toolchain lint** - `./mfc.sh lint` (ruff + Python unit tests)
4. **Source lint** - `toolchain/mfc/lint_source.py`, including:
   - Raw `!$acc` or `!$omp` directives (must use Fypp GPU macros)
   - Double-precision intrinsics (`dsqrt`, `dexp`, `dble`, etc.)
5. **Doc references** - validates documentation cross-references
6. **Parameter docs** - `toolchain/mfc/lint_param_docs.py`

### Build and Test Matrix

After the lint gate passes:

- **GitHub-hosted:** Ubuntu and macOS, GNU and Intel (Ubuntu only), MPI, `reldebug` and no-debug, plus one single-precision lane
- **NVHPC containers:** CPU build and test, GPU build only. PRs build the oldest and newest version in the matrix (currently 25.5 and 26.3); pushes to master build every version from 25.5 to 26.3
- **HPC runners:** Frontier (GPU only: Cray ftn OpenACC/OpenMP, AMD flang OpenMP) and Phoenix (NVHPC GPU with OpenACC and OpenMP). Each lane builds once and runs the suite as two concurrent shards (`.github/scripts/cluster-lane.sh`). What runs depends on the event (`.github/scripts/cluster-mode.sh`). Draft PRs and pushes to master run nothing on the clusters. A ready PR runs a smoke pass in which Frontier Cray OpenACC and Phoenix NVHPC OpenMP each build and then run up to 120 of the tests the change selects, or nothing if no cluster job reads what it changed. A ready PR runs every lane, the whole suite, case-optimization and the benchmarks if it carries the `ci:clusters` label, touches GPU macros, MPI, the build system or the cluster CI scripts, or adds or changes a line with a `GPU_*` macro. A manual run and the 6-hourly scheduled run on master do the same. The scheduled run is skipped once the commit has passed, or failed twice. Frontier is non-blocking. While a cluster fails in the scheduled master run, an issue titled "Phoenix CI failing on master" or "Frontier CI failing on master" lists the failed and no-result (cancelled or timed out) jobs and the merges since the last green run. The issue closes on the next green run. When a lane that passed in its last scheduled run fails with more than one merge since, the Cluster Bisect workflow first reruns the failed tests on the red commit. If they fail again, it rebuilds the lane on the commits in between and comments the first bad commit on the issue. If they pass, it says that the failure did not reproduce
- **Retries:** Tests get up to 3 attempts before failing
- **Benchmark comment:** when a PR's benchmarks finish, one comment on the PR (updated in place) compares each case's grind time with master and marks a change beyond the lane's usual run-to-run noise
- **Weekly runs on master:** weak and strong scaling on Frontier (`scaling.yml`), and the suite with the compilers' runtime checks on (`checks.yml`). For scaling, an issue opens when efficiency or grind time leaves the tolerances in `.github/scripts/scaling-check.py`. The runtime checks use AMD flang on Frontier and NVHPC on a hosted runner. Each keeps an issue listing the tests that trap
- **Cleanliness check:** Compiler warnings are compared with master and reported but not enforced

### Common CI Failures

| Failure | Fix |
|---------|-----|
| Formatting check | Run `./mfc.sh format` and commit the result |
| Raw pragma detected | Replace `!$acc`/`!$omp` with Fypp GPU macros (see @ref gpuParallelization) |
| Double-precision intrinsic | Use generic intrinsic with `wp` kind (e.g., `sqrt` not `dsqrt`) |
| Golden file mismatch | If intentional: `./mfc.sh test --generate --only <UUID>` |

See @ref troubleshooting for detailed debugging workflows.

## Documentation

- Add or update **Doxygen docstrings** in source files for new public routines
- Update **markdown docs** under `docs/` if user-facing behavior changes
- Provide a minimal **example case** in `examples/` for new features when practical

## Submitting a Pull Request

1. **PRs come from your fork.** Do not create branches on `MFlowCode/MFC` directly. Push to your fork and open a PR from there against `MFlowCode/MFC:master`.
2. **One PR = one logical change.** Split large changes into focused PRs.
3. **Fill out the PR template.**
4. **Link issues** with `Fixes #<id>` or `Part of #<id>`.
5. **Ensure CI passes** before requesting review. Run `./mfc.sh test` locally first. Run `./mfc.sh format`. The pre-commit hook runs `./mfc.sh precheck` and blocks the commit if a check fails.
6. **Describe your testing**: what you ran, which compilers/platforms you used.

## Code Review and Merge

- Respond to reviewer comments promptly
- Push focused updates. Because each push re-runs CI, batch your fixes
- A maintainer will merge your PR once all reviews are approved and CI is green

If your PR is large or architectural, consider opening an issue first to discuss the approach.
