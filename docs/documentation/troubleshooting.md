@page troubleshooting Troubleshooting Guide

This guide covers debugging tools, common issues, and troubleshooting workflows for MFC.

## Quick Reference

### Debugging Flags

| Flag | Command | Purpose |
|------|---------|---------|
| `-v` | build, run, test | Show commands being executed |
| `-vv` | build, run, test | Full compiler/cmake output |
| `-vvv` | build | Add cmake dependency debugging |
| `-d` | all | Write debug log to file |
| `--debug` | build | Full debug: all runtime checks, minimal optimization |
| `--reldebug` | build | Lightweight debug: key runtime checks, `-Og`/`-O1` |
| `--gcov` | build | Build with code coverage |
| `--no-gpu` | build | Disable GPU to isolate issues |
| `--no-mpi` | build | Disable MPI to isolate issues |

### Profiling Flags

| Flag | Command | Purpose |
|------|---------|---------|
| `--ncu` | run | NVIDIA Nsight Compute (kernel profiling) |
| `--nsys` | run | NVIDIA Nsight Systems (timeline profiling) |
| `--rcu` | run | AMD rocprof-compute |
| `--rsys` | run | AMD rocprof |

### Useful Commands

```bash
./mfc.sh validate case.py      # Check case for errors before running
./mfc.sh build --debug         # Build with debug symbols
./mfc.sh build -vv             # Build with full compiler output
./mfc.sh run case.py -v        # Run with verbose output
./mfc.sh test --only <UUID>    # Run a specific test
./mfc.sh clean                 # Clean and start fresh
./mfc.sh viz case_dir/ --list-vars --step 0  # Inspect post-processed data
```

---

## Debugging Workflow

### Build Fails?

```
1. Run with -vv to see full error output
   ./mfc.sh build -vv

2. If dependency issue, try -vvv for cmake debug
   ./mfc.sh build -vvv

3. Try disabling features to isolate:
   ./mfc.sh build --no-gpu      # Rule out GPU issues
   ./mfc.sh build --no-mpi      # Rule out MPI issues

4. Clean and rebuild:
   ./mfc.sh clean && ./mfc.sh build
```

### Run Fails?

```
1. Validate your case first:
   ./mfc.sh validate case.py

2. Run with verbose output:
   ./mfc.sh run case.py -v

3. Check for NaN or constraint errors in output

4. Try with fewer MPI ranks:
   ./mfc.sh run case.py -n 1

5. Build in debug mode for better error messages:
   ./mfc.sh build --debug
   ./mfc.sh run case.py
```

### Test Fails?

```
1. Run the specific failing test:
   ./mfc.sh test --only <UUID>

2. Run serially for clearer output:
   ./mfc.sh test --only <UUID> -j 1

3. Check test output in:
   build/tests/<UUID>/

4. If changes are intentional, regenerate golden files:
   ./mfc.sh test --generate --only <UUID>
```

---

## Build Debugging

### Verbosity Levels

MFC supports three verbosity levels for builds:

**`-v` (Level 1):** Shows build progress with file counts
```bash
./mfc.sh build -v
# Shows: [1/42] Compiling m_global_parameters.fpp.f90
```

**`-vv` (Level 2):** Full compiler commands and cmake output
```bash
./mfc.sh build -vv
# Shows: Full compiler invocations with all flags
# Useful for: Seeing exact compiler errors, checking flags
```

**`-vvv` (Level 3):** Adds cmake dependency debugging
```bash
./mfc.sh build -vvv
# Shows: cmake --debug-find output
# Useful for: Finding why cmake can't locate MPI, HDF5, etc.
```

### Debug Builds

MFC has two debug build modes:

**Full Debug** (`--debug`) - for local development and deep investigation:

```bash
./mfc.sh build --debug
```

This mode sets `CMAKE_BUILD_TYPE=Debug`, enables all runtime checks (`-fcheck=all` on gfortran, `-C` on NVHPC,
`-K trap=fp` on Cray, `-check all` on Intel), minimizes optimization (`-O0` or `-Og`), and adds debug symbols. It
catches the widest range of bugs but runs ~5x slower than Release.

**RelDebug** (`--reldebug`) - lightweight debug used by CI:

```bash
./mfc.sh build --reldebug
```

This mode sets `CMAKE_BUILD_TYPE=RelDebug` and keeps key runtime checks (compiler-dependent: bounds and/or pointer
checking, FP traps) and compile-time warnings. However, it uses `-Og`/`-O1` and drops expensive checks like `do`, `mem`,
and `recursion`. It runs ~2x faster than full Debug while catching most real bugs. See the table below for the exact
flags of each compiler.

| Compiler | Full Debug (`--debug`) | RelDebug (`--reldebug`) |
|----------|----------------------|------------------------|
| gfortran | `-O0 -fcheck=all,no-array-temps` | `-Og -fcheck=bounds,pointer` |
| Intel ifx | `-Og -check all` | `-Og -check bounds` |
| NVHPC | `-O0 -C -Mbounds`, on CPU also `-Ktrap=fp` | `-O1 -Mbounds`, on CPU also `-Ktrap=fp` |
| Cray ftn | `-O0 -K trap=fp` | `-O1 -K trap=fp` |
| AMD flang (CPU) | `-O0`, plus `-ffpe-trap=invalid,zero,overflow -finit-local=0xff` where the compiler has them | the same |

The floating-point traps of NVHPC and AMD flang on CPU stop some of the suite's own tests on `master` today. These
failures are known and not yet triaged. Some may be values computed and then discarded, and others real bugs. The weekly
Runtime Checks workflow lists them in the issues "Runtime checks fail with AMD flang on CPU" and "Runtime checks fail
with NVHPC on CPU". If a test of yours traps and is listed there, compare with `master` before assuming your change is
at fault or innocent.

Both modes define `MFC_DEBUG` and enable debug logging via `@:LOG()`.

### Code Coverage

Build with code coverage instrumentation:

```bash
./mfc.sh build --gcov
```

This build is useful for identifying which code paths the tests exercise.

### Isolating Issues

When builds fail, isolate the problem by disabling features:

```bash
# Rule out GPU compiler issues
./mfc.sh build --no-gpu

# Rule out MPI issues
./mfc.sh build --no-mpi

# Rule out precision issues
./mfc.sh build --single    # Single precision
./mfc.sh build --mixed     # Mixed precision
```

### Stale Remembered Configuration

`./mfc.sh` stores the last build configuration (MPI, GPU, debug, reldebug, single, and so on) in `build/lock.yaml` and
reuses it. Thus, a `--debug` or `--single` from an earlier command applies to later `build`, `run` and `test` commands
that do not repeat the flag. If a run is unexpectedly slow, a test tolerance or skip depends on precision, or binaries
are rebuilt, check the `Switching from ...` line. Then state the options you want explicitly (for example
`--no-debug --no-reldebug --no-single`). See [Building MFC](@ref getting-started).

### Clean Rebuild

Sometimes a clean rebuild fixes issues:

```bash
./mfc.sh clean
./mfc.sh build -j $(nproc)
```

Or manually:
```bash
rm -rf build/
./mfc.sh build -j $(nproc)
```

---

## Runtime Debugging

### Case Validation

**Always validate your case before running:**

```bash
./mfc.sh validate case.py
```

This checks for:
- Syntax errors in case.py
- Invalid parameter values
- Constraint violations (incompatible parameter combinations)
- Typos in parameter names (with "did you mean?" suggestions)

**Example output:**
```
Errors:
  [red] weno_order=7 but must be one of: [1, 3, 5]
  [red] Unknown parameter 'weno_ordr' - did you mean 'weno_order'?

Warnings:
  [yellow] bubbles=True recommends setting: nb, polytropic
```

For more detailed validation output:
```bash
./mfc.sh validate case.py -d
```

### Verbose Runs

Add verbosity to see what is happening:

```bash
# Show the exact command being run
./mfc.sh run case.py -v

# Show job script details
./mfc.sh run case.py -vv
```

### Debug Log

Write detailed debug information to a log file:

```bash
./mfc.sh run case.py -d
```

This command creates a debug log with detailed internal state that is useful for reporting issues.

### Running with Fewer Ranks

To isolate parallel issues, try running with fewer MPI ranks:

```bash
./mfc.sh run case.py -n 1    # Single rank
./mfc.sh run case.py -n 2    # Two ranks
```

---

## Test Debugging

### Running Specific Tests

Run only a specific test by UUID (`./mfc.sh test -l` lists them):

```bash
./mfc.sh test --only <UUID>
```

Run several specific tests by passing several UUIDs, which are ORed:
```bash
./mfc.sh test --only <UUID1> <UUID2>
```

Non-UUID terms are labels, and a case must carry all of them, so two unrelated labels select nothing (see
[Selection and Execution Pitfalls](@ref selection-and-execution-pitfalls)).

### Serial Test Execution

Run tests serially for clearer output:

```bash
./mfc.sh test -j 1
```

### Test Output Location

Test outputs are written to:
```
build/tests/<UUID>/
```

This directory contains:
- Input files generated from case.py
- Output files from each stage (pre_process, simulation, post_process)
- Any error messages or logs

### Regenerating Golden Files

If you intentionally changed physics/numerics, regenerate reference files:

```bash
# Regenerate for specific tests
./mfc.sh test --generate --only <UUID>

# Regenerate for a range of tests
./mfc.sh test --generate --from <UUID1> --to <UUID2>
```

### Understanding Test Failures

**"Golden file mismatch"** means numerical results differ from reference values.

Possible causes:
1. **Intentional changes:** Regenerate golden files with `--generate`
2. **Compiler differences:** Different compilers produce slightly different results
3. **Precision settings:** Single vs double precision
4. **Platform differences:** CPU architecture, GPU differences

**GPU test passes with both ranks on one GPU but differs on two:** a device-binding bug, such as device data updated
before the rank is bound to its GPU. AMD CI can hide such a bug. See [Silent-Failure Traps](@ref silent-failure-traps)
and test a 2-rank GPU change both ways.

**"Submitting batch file for Interactive failed"** (the name is the queue system, here the interactive launcher): the
job script that `./mfc.sh run` generated returned a non-zero status. The message gives its path. Run that script by hand
and read its output (`./mfc.sh run ... -v` prints the submit command). In CI, a Slurm `TIMEOUT` or a launch failure like
this is no result for the PR. See [Silent-Failure Traps](@ref silent-failure-traps).

---

## Performance Profiling

### NVIDIA GPU Profiling

**Nsight Compute** (kernel-level analysis):
```bash
./mfc.sh run case.py --ncu
# Or with additional ncu flags:
./mfc.sh run case.py --ncu --set full
```

**Nsight Systems** (timeline/system analysis):
```bash
./mfc.sh run case.py --nsys
# Or with additional nsys flags:
./mfc.sh run case.py --nsys -o profile_output
```

### AMD GPU Profiling

**rocprof-compute** (kernel analysis):
```bash
./mfc.sh run case.py --rcu
```

**rocprof** (system profiling):
```bash
./mfc.sh run case.py --rsys
```

### Performance vs Correctness

If results seem wrong, first verify correctness:
1. Run `./mfc.sh validate case.py`
2. Compare against a known working case
3. Try `--debug` build for better error detection

If results are correct but slow:
1. Use profiling tools above to identify bottlenecks
2. Try `--case-optimization` for production runs (10x speedup)
3. Check GPU utilization with `nvidia-smi` or `rocm-smi`

---

## Common Build Errors

### "CMake could not find MPI"

**Cause:** MPI is not installed or not in PATH.

**Fix:**
- **Ubuntu/Debian:** `sudo apt install libopenmpi-dev openmpi-bin`
- **macOS (Homebrew):** `brew install open-mpi`
- **HPC systems:** `module load openmpi` or use `./mfc.sh load`

Verify: `mpirun --version`

### "CMake could not find a Fortran compiler"

**Cause:** No Fortran compiler installed or not in PATH.

**Fix:**
- **Ubuntu/Debian:** `sudo apt install gfortran`
- **macOS (Homebrew):** `brew install gcc`
- **HPC systems:** `module load gcc` or `module load nvhpc`

### "Fypp preprocessing failed"

**Cause:** Syntax error in `.fpp` files or missing Fypp.

**Fix:**
1. Ensure Fypp is installed: `pip install fypp`
2. Check the specific error line in the output
3. Run `./mfc.sh format` to check for formatting issues

### Build fails with GPU/OpenACC errors

**Cause:** GPU compiler not properly configured.

**Fix:**
1. Verify GPU compiler is available:
   - NVIDIA: `nvfortran --version`
   - AMD: `ftn --version` or `amdflang --version`
2. Load appropriate modules: `module load nvhpc` or `module load rocm`
3. Set CUDA compute capability if needed: `export MFC_CUDA_CC=80`
4. Try building without GPU first: `./mfc.sh build --no-gpu`

### NVHPC 26.5 GPU build is rejected

**Symptom:** configuring a `--gpu acc` or `--gpu mp` build with NVHPC 26.5 stops with "NVHPC 26.5 cannot run MFC on GPUs".

**Cause:** every MFC kernel written as a collapsed loop aborts at its first launch under 26.5, whatever the case, with `Out of memory allocating 115074924544 bytes of device memory`. Because this is a compiler bug (25.11 and 26.9 do not show it, and no compiler flag avoids it), the build is refused and is not left to fail at run time.

**Fix:** use another NVHPC release. CPU builds with 26.5 are not affected.

### NVHPC GPU link fails with "multiple definition" errors

**Cause:** NVHPC names each object's device-code symbol (in `.nvFatBinSegment`) after its truncated full build path. In a deep directory, the truncated names of different objects collide. The link then stops with `multiple definition of` errors naming such symbols.

**Fix:** Build from a checkout with a shorter path.

### `--no-gpu` build still uses NVHPC

**Cause:** CMake takes its compilers from `FC`, `CC` and `CXX`. An NVHPC module that sets `FC=nvfortran` therefore makes every build an NVHPC build. `--no-gpu` only turns off GPU offload.

**Fix:** for a GNU build, name the compilers explicitly (and use an MPI built with them):
```bash
CC=gcc CXX=g++ FC=gfortran ./mfc.sh build --no-gpu
```

### "Module not found" on HPC

**Cause:** Required modules not loaded.

**Fix:**
1. Use MFC's module loader if available for your system:
   ```bash
   source ./mfc.sh load -c <cluster> -m <mode>
   ```
2. Or manually load modules:
   ```bash
   module load gcc openmpi cmake python
   ```

---

## Common Runtime Errors

### "Case parameter constraint violations"

**Cause:** Invalid combination of simulation parameters.

**Fix:**
1. Run `./mfc.sh validate case.py` for detailed diagnostics
2. Check the specific constraint mentioned
3. Review similar examples in `examples/`

Common issues:
- Grid dimensions (`m`, `n`, `p`) not matching dimensionality
- `weno_order` too high for grid size
- Boundary conditions not matching domain setup

### "NaN detected"

**Cause:** Numerical instability.

**Fix:**
1. Reduce time step (`dt`)
2. Check initial conditions for unphysical values
3. Verify boundary conditions are appropriate
4. Try a more diffusive scheme initially
5. Check CFL condition

### GPU not detected

**Cause:** GPU drivers or runtime not configured.

**Fix:**
1. Verify GPU is visible:
   - NVIDIA: `nvidia-smi`
   - AMD: `rocm-smi`
2. Check compiler supports GPU offloading
3. Ensure correct modules are loaded
4. Set `OMP_TARGET_OFFLOAD=MANDATORY` to force GPU (fails fast if unavailable)

### MPI errors or hangs

**Cause:** MPI configuration issues or deadlocks.

**Fix:**
1. Verify MPI works: `mpirun -n 2 hostname`
2. Try with fewer ranks: `./mfc.sh run case.py -n 1`
3. Check for incompatible MPI/compiler combinations
4. On clusters, ensure you are using the correct MPI for the interconnect

### hcoll initialisation error at start-up with NVHPC's Open MPI

**Symptom:** with the HPC-X Open MPI bundled with NVHPC, a run with more than one rank aborts at start-up with an `hcoll` initialisation error. A run with one rank works.

**Fix:** disable the hcoll collectives component:
```bash
export OMPI_MCA_coll_hcoll_enable=0
```

---

## Visualization Issues

### "No 'binary/' or 'silo_hdf5/' directory found"

**Cause:** Post-processing has not been run, or the case directory path is wrong.

**Fix:**
1. Run post_process first:
   ```bash
   ./mfc.sh run case.py -t post_process
   ```
2. Verify the path points to the case directory (containing `binary/` or `silo_hdf5/`)

### "Variable 'X' not found"

**Cause:** The requested variable was not written during post-processing.

**Fix:**
1. List available variables:
   ```bash
   ./mfc.sh viz case_dir/ --list-vars --step 0
   ```
2. Ensure your case file enables the desired output (e.g., ``prim_vars_wrt = 'T'``, ``cons_vars_wrt = 'T'``)

### "h5py is required to read Silo-HDF5 files"

**Cause:** The case was post-processed with `format=1` (Silo-HDF5) but `h5py` is not installed.

**Fix:**
- Install h5py: `pip install h5py`
- Or re-run post_process with `format=2` in your case file to produce binary output

### Visualization looks wrong or has artifacts

**Possible causes and fixes:**
1. **Color range:** Try setting explicit `--vmin` and `--vmax` values
2. **Wrong variable:** Use `--list-vars` to check available variables
3. **3D slice position:** Adjust `--slice-axis` and `--slice-value` to view the correct plane

---

## Getting Help

If you cannot resolve an issue:

1. **Search existing issues:** [GitHub Issues](https://github.com/MFlowCode/MFC/issues)

2. **Check documentation:** [MFC Documentation](https://mflowcode.github.io/)

3. **Open a new issue** with:
   - Your OS and compiler versions
   - The exact command you ran
   - Complete error output (use `-vv` for builds)
   - Your case file (if applicable)
   - Output of `./mfc.sh validate case.py`

4. **Use the CLI help:**
   ```bash
   ./mfc.sh --help
   ./mfc.sh <command> -h
   ```
