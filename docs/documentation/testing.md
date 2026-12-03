@page testing Testing

To run MFC's test suite, run
```shell
./mfc.sh test -j <thread count>
```

The command generates and runs test cases whose output is compared with previous runs from versions of MFC that are considered accurate.
*golden files*, stored in the `tests/` directory, contain this data, aggregating the `.dat` files generated when running MFC.
To maintain a high level of stability and accuracy, a test is considered passing when our error tolerances are met.
`./mfc.sh test` has the following unique options:
- `-l` outputs the full list of tests
- `--from` (`-f`) and `--to` (`-t`) restrict testing to a range of contiguous slugs
- `--only` (`-o`) restricts testing to a non-contiguous range of tests whose trace contains a given whole trace element (see [Selection and Execution Pitfalls](#selection-and-execution-pitfalls) for the exact matching rules)
- `--test-all` (`-a`) test post process and ensure the Silo database files are correct
- `--percent` (`-%`) to specify a percentage of the test suite to select at random and test
- `--max-attempts` (`-m`) the maximum number of attempts to make on a test before considering it failed
- `--max-tests` caps the run at that many tests, evenly spaced through the selected ones. The canary tests and any test whose own files changed run beyond the cap
- `--no-examples` skips the testing of cases in the examples folder
- `--no-chemistry` skips every case that uses chemistry (``chemistry = 'T'``), including reacting example cases
- Cases with a known GPU-only difference on NVHPC < 25.11 (`NVHPC_GPU_KNOWN_DIFFERENCE_UUIDS` in `toolchain/mfc/test/test.py`, recorded in #2181) are skipped on GPU builds with an old `nvfortran` and are listed with a visible reason line. No tolerance is widened for these cases, which CPU builds and other compilers still run.
- `--no-build` runs against existing binaries without rebuilding. Some cases (chemistry, analytic initial conditions) need a separate build that `./mfc.sh build` does not produce. Build everything the suite needs with `./mfc.sh test --dry-run <options>`. If any required binary is missing, `--no-build` stops before running any case and lists what is missing.
- `--rdma-mpi` runs additional tests where RDMA MPI is enabled.

To specify a computer, pass the `-c` flag to `./mfc.sh run` like so:
```shell
./mfc.sh test -j <thread count> -- -c <computer name>
```
where `<computer name>` could be `phoenix` or any of the others in the [templates](https://github.com/MFlowCode/MFC/tree/master/toolchain/templates).
You can create new templates with the appropriate run commands or omit this option.
The `--` in the above command passes options to the `./mfc.sh run` command that underlies `./mfc.sh test`.

The comparison tolerance, set per case in `compute_tolerance` (`toolchain/mfc/test/case.py`), defaults to 1e-12 and is looser for cases whose physics amplifies round-off (examples, hypoelasticity, IBM, bubbles and others). The tolerance of a single case is set with `override_tol` on a `define_case_d` call. Set an `override_tol` from the spread seen across compiler and device lanes, not from one machine. In single precision, the override is floored at the default single-precision tolerance. Where single-precision round-off is measured to exceed that floor, `override_tol_single` sets the single comparison of that case alone (the double comparison keeps `override_tol`). Goldens are regression guards, not validation. When a default or an algorithm that a test exercises changes, regenerate the affected goldens with `./mfc.sh test --generate --only <UUID>` in the same change. Also re-run the checker script of any validation family the test belongs to (@ref validation) to confirm that its results still hold.

Since the build configuration is remembered between commands (`build/lock.yaml`), pass `--no-debug --no-reldebug --no-single` explicitly when you need a plain build after a debug or single-precision one.

CI runs the test suite on GitHub-hosted runners, in NVHPC containers and on cluster runners (see the CI section of [Contributing](@ref contributing)). A GPU change that involves more than one MPI rank should be tested with both ranks on one GPU and on two GPUs ([Silent-Failure Traps](@ref silent-failure-traps)).

Besides the golden comparison, every case with ``chemistry = 'T'`` must keep its saved species mass fractions in [0, 1] and must not let the species clean-up fallback move more than roundoff-scale density (`Species cleanup at step ...` in the output). A failure of either check names the step or variable.

### Creating Tests

Creating and updating test cases can be done with the following command line arguments:
- `--generate` to generate golden files for a new test case
- `--add-new-variables`, which is similar to `--generate`, generates a golden file with the new variables of an updated test without changing the original values or starting from scratch.
- `--remove-old-tests` to remove the directories of tests that no longer exist

When generating golden files for new test cases, it is recommended to specify a range, as described in the previous section, so that the golden files of existing test cases are not regenerated.

Adding a new test case can be done by modifying [cases.py](https://github.com/MFlowCode/MFC/tree/master/toolchain/mfc/test/cases.py), whose function `list_cases` is responsible for generating the list of test cases.
Loops and conditionals are used to vary the parameters, whose defaults can be found in the `BASE_CFG` case object within [case.py](https://github.com/MFlowCode/MFC/tree/master/toolchain/mfc/test/case.py).
The function operates on two variables:

- `stack`: A stack that holds the variations to the default case parameters.
Pushing and popping the stack inside loops and conditionals makes test case descriptions easier to nest because it holds the variations that are common to all future test cases within the same indentation level (in most scenarios).

- `cases`: A list that holds fully formed `Case` objects and is returned at the end of the function.

Internally a test case is described as:
```python
@dataclasses.dataclass(init=False)
class Case:
    trace:  str
    params: dict
    ppn:    int
```

where:
- The `trace` is a string that contains a human-readable description of what parameters were varied, or more generally what the case is meant to test.
**Each `trace` must be distinct.**
- `params` is the fully resolved case dictionary, as would appear in a Python case input file.
- `ppn` is the number of processes per node to use when running the case.

To illustrate, consider the following excerpt from `list_cases`:

```python
for weno_order in [3, 5]:
  stack.push(f"weno_order={weno_order}", {'weno_order': weno_order})

  for mapped_weno, mp_weno in [('F', 'F'), ('T', 'F'), ('F', 'T')]:
      stack.push(f"(mapped_weno={mapped_weno},mp_weno={mp_weno})", {
          'mapped_weno': mapped_weno,
          'mp_weno':     mp_weno
      })

      if not (mp_weno == 'T' and weno_order != 5):
          cases.append(define_case_d(stack, '', {}))

      stack.pop()

  stack.pop()
```

When pushing to the stack or creating a new case with the `define_case_d` function, you must specify:
- `stack`: The current stack.
- `trace`: A human-readable string describing what you are currently varying.
- `variations`: A Python dictionary with case parameter variations.
- (Optional) `ppn`: The number of processes per node to use (default is 1).

An empty trace (that is, the empty string `""`) does not appear in the final trace, although any case parameter variations associated with it are still applied.

Finally, the case is appended to the `cases` list, which will be returned by the `list_cases` function.

### Selection and Execution Pitfalls {#selection-and-execution-pitfalls}

Each of these fails quietly.

- **`--only` matches whole trace elements, not substrings.** The flag ANDs labels and ORs
  UUIDs (`_filter_only` in `toolchain/mfc/test/test.py`). `--only bubbles` matches nothing,
  because the trace element is `Bubbles`. `--only low_Mach=1 low_Mach=2` asks for cases
  carrying both labels at once and also matches nothing. An empty selection then exits
  **143**, which looks like an external kill and not like an empty filter. Pass UUIDs when
  you want the union of several groups.
- **`Chemistry` is the one label not read off the trace.** Any case with ``chemistry='T'``
  answers to it because the label selects a *build* and not just a test. Frontier AMD's GPU
  lane compiles its chemistry binaries in a separate SLURM job invoked with `-o Chemistry`
  (`.github/workflows/common/build.sh`) and then tests with `--no-build`. Thus, a chemistry
  case that the filter misses is never compiled there and fails with a missing binary.
  Examples are auto-registered as `<dim> -> Example -> <dirname>` and therefore can never
  carry the label by hand. A chemistry case that you add gets this behavior automatically.
  Do not re-add the label to a trace to compensate, since the UUID is a hash of the trace
  and a renamed trace orphans the golden directory.
- **Sibling `define_case_d` calls at the same stack level are never combined.** Thus, two
  switches that matter only together get no effective coverage unless one is pushed onto the
  stack and the other is defined beneath it. For example, `avg_state=1` is read only when
  `wave_speeds=2`. Check reachability before trusting that a flag is tested.
- **`--no-build` silently runs whatever binary is already on disk**, including one built for
  a different configuration. Chemistry has its own configuration that a plain
  `./mfc.sh build` never produces, so a `--no-build` run can report failures from stale
  binaries and hide real compile breaks. Run chemistry-touching sets without it.
- **A case that needs a build of its own is red on exactly one lane.** Anything that changes
  what `MFCTarget.get_slug` hashes, most often an analytic initial condition (a `patch_icpp`
  value written as an expression and not as a number), gives the case a separate `case.fpp`
  and install directory. Most lanes pre-build every such variant with
  `./mfc.sh test --dry-run -a`. Since Frontier AMD gpu-omp cannot afford to (each amdflang
  device link is ~1 h), it pre-builds only the default and the chemistry configurations.
  When the test job then runs `--no-build`, `srun` reports
  `execve(): .../pre_process: No such file or directory`, which reads like a filesystem
  fault an hour and a half into the run. Prefer geometric variation to analytic (cuboid
  bounds are plain numbers), or skip the example via `cases_to_skip`.
  `toolchain/mfc/lint_test_suite.py` enforces this in the lint gate, before any cluster job
  is queued.
- **Identify the newest binary by the binary's own mtime**, not by its install directory's.
  A stale configuration's directory can be newer than a fresh build's.
- **The pre-commit hook is shared by all worktrees.** `./mfc.sh` installs it into the
  repository's common hooks directory (`git rev-parse --git-path hooks`, which honors
  `core.hooksPath`), as a symlink to the `.githooks/pre-commit` of whichever checkout ran
  `./mfc.sh` first. Remove or re-link it if that checkout is deleted.
- **`/tmp` is node-local.** Scratch does not survive a compute-node change, and its absence
  is silence rather than an error. Keep patches and resource baselines on a shared filesystem.
- **An unexplained golden-file difference is a bug report, not noise to be regenerated
  away.** Regenerate only the affected tests.

Tests are generated programmatically in `toolchain/mfc/test/cases.py`, where a test's UUID
is the CRC32 of its trace string. `./mfc.sh test -l` lists every test.

### Testing Post Process

To test the post-processing code, append the `-a` or `--test-all` option:
```shell
./mfc.sh test -a -j 8
```

In addition to turning most write parameters (`*_wrt`) on, this argument will re-run the test stack with ``parallel_io='T'``, which generates silo_hdf5 files.
The silo files are then searched using `h5dump` to ensure that there are no `NaN`s or `Infinity`s.
Adding this option does not guarantee that accurate `.silo` files are generated but does ensure that the post-process code does not fail or produce malformed data.
