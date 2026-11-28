@page testing Testing

## Testing

To run MFC's test suite, run
```shell
./mfc.sh test -j <thread count>
```

It will generate and run test cases, comparing their output to previous runs from versions of MFC considered accurate.
*golden files*, stored in the `tests/` directory contain this data, aggregating `.dat` files generated when running MFC.
A test is considered passing when our error tolerances are met in order to maintain a high level of stability and accuracy.
`./mfc.sh test` has the following unique options:
- `-l` outputs the full list of tests
- `--from` (`-f)` and `--to` (`t`) restrict testing to a range of contiguous slugs
- `--only` (`-o`) restricts testing to a non-contiguous range of tests whose trace contains a given whole trace element (see [Selection and Execution Pitfalls](#selection-and-execution-pitfalls) for the exact matching rules)
- `--test-all` (`a`) test post process and ensure the Silo database files are correct
- `--percent` (`%`) to specify a percentage of the test suite to select at random and test
- `--max-attempts` (`-m`) the maximum number of attempts to make on a test before considering it failed
- `--max-tests` caps the run at that many tests, evenly spaced through the selected ones; the canary tests and any test whose own files changed run beyond the cap
- `--no-examples` skips the testing of cases in the examples folder
- `--no-chemistry` skips every case that uses chemistry (``chemistry = 'T'``), including reacting example cases
- Cases with a known GPU-only difference on NVHPC < 25.11 (`NVHPC_GPU_KNOWN_DIFFERENCE_UUIDS` in `toolchain/mfc/test/test.py`, tracked in #2181) are skipped on GPU builds with an old `nvfortran`, with a visible reason line; tolerances are not widened. CPU builds and other compilers run them.
- `--no-build` runs against existing binaries without rebuilding. Some cases (chemistry, analytic initial conditions) need their own build, which `./mfc.sh build` does not produce; build everything the suite needs with `./mfc.sh test --dry-run <options>`. If any required binary is missing, `--no-build` stops before running any case and lists what is missing.
- `--rdma-mpi` runs additional tests where RDMA MPI is enabled.

To specify a computer, pass the `-c` flag to `./mfc.sh run` like so:
```shell
./mfc.sh test -j <thread count> -- -c <computer name>
```
where `<computer name>` could be `phoenix` or any of the others in the [templates](https://github.com/MFlowCode/MFC/tree/master/toolchain/templates)).
You can create new templates with the appropriate run commands or omit this option.
The use of `--` in the above command passes options to the `./mfc.sh run` command underlying the `./mfc.sh test`.

The comparison tolerance is set per case in `compute_tolerance` (`toolchain/mfc/test/case.py`): a default of 1e-12, looser for cases whose physics amplifies round-off (examples, hypoelasticity, IBM, bubbles and others), and `override_tol` on a `define_case_d` call for a single case. Set an `override_tol` from the spread seen across compiler and device lanes, not from one machine, and in single precision it is floored at the default single-precision tolerance. Where single-precision round-off is measured to exceed that floor, `override_tol_single` sets the single comparison of that case alone (the double comparison keeps `override_tol`). Goldens are regression guards, not validation: when a default or an algorithm a test exercises changes, regenerate the affected goldens with `./mfc.sh test --generate --only <UUID>` in the same change, and re-run the checker script of any validation family the test belongs to (@ref validation) to confirm its results still hold.

The build configuration is remembered between commands (`build/lock.yaml`), so pass `--no-debug --no-reldebug --no-single` explicitly when you need a plain build after a debug or single-precision one.

CI runs the test suite on GitHub-hosted runners, in NVHPC containers and on cluster runners; see the CI section of [Contributing](@ref contributing). A GPU change that involves more than one MPI rank should be tested with both ranks on one GPU and on two GPUs ([Silent-Failure Traps](@ref silent-failure-traps)).

Besides the golden comparison, every case with ``chemistry = 'T'`` must keep its saved species mass fractions in [0, 1] and must not let the species clean-up fallback move more than roundoff-scale density (`Species cleanup at step ...` in the output); a failure names the step or variable.

### Creating Tests

Creating and updating test cases can be done with the following command line arguments:
- `--generate` to generate golden files for a new test case
- `--add-new-variables` to similar to `--generate`, but rather than generating a golden file from scratch, it generates a gold file with new variables for an updated test without changing the original golden file values.
- `--remove-old-tests` to remove the directories of tests that no longer exist

It is recommended that a range be specified when generating golden files for new test cases, as described in the previous section, in an effort not to regenerate the golden files of existing test cases.

Adding a new test case can be done by modifying [cases.py](https://github.com/MFlowCode/MFC/tree/master/toolchain/mfc/test/cases.py).
The function `list_cases` is responsible for generating the list of test cases.
Loops and conditionals are used to vary parameters, whose defaults can be found in the `BASE_CFG` case object within [case.py](https://github.com/MFlowCode/MFC/tree/master/toolchain/mfc/test/case.py).
The function operates on two variables:

- `stack`: A stack that holds the variations to the default case parameters.
By pushing and popping the stack inside loops and conditionals, it is easier to nest test case descriptions, as it holds the variations that are common to all future test cases within the same indentation level (in most scenarios).

- `cases`: A list that holds fully-formed `Case` objects, that will be returned at the end of the function.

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

If a trace is empty (that is, the empty string `""`), it will not appear in the final trace, but any case parameter variations associated with it will still be applied.

Finally, the case is appended to the `cases` list, which will be returned by the `list_cases` function.

### Selection and Execution Pitfalls {#selection-and-execution-pitfalls}

Each of these fails quietly rather than loudly.

- **`--only` matches whole trace elements, not substrings**, and it ANDs labels while ORing
  UUIDs (`_filter_only` in `toolchain/mfc/test/test.py`). `--only bubbles` matches nothing,
  because the trace element is `Bubbles`; `--only low_Mach=1 low_Mach=2` asks for cases
  carrying both labels at once and also matches nothing. An empty selection then exits
  **143**, which reads like an external kill rather than an empty filter. Pass UUIDs when
  you want the union of several groups.
- **`Chemistry` is the one label not read off the trace.** Any case with ``chemistry='T'``
  answers to it, because it selects a *build* and not just a test: Frontier AMD's GPU lane
  compiles its chemistry binaries in a separate SLURM job invoked with `-o Chemistry`
  (`.github/workflows/common/build.sh`) and then tests with `--no-build`, so a chemistry
  case the filter misses is never compiled there and fails with a missing binary. Examples
  are auto-registered as `<dim> -> Example -> <dirname>` and so can never carry the label
  by hand. If you add a chemistry case, you get this for free; do not re-add the label to
  a trace to compensate, since the UUID is a hash of the trace and renaming orphans the
  golden directory.
- **Sibling `define_case_d` calls at the same stack level are never combined.** Two switches
  that only matter together therefore get no effective coverage unless one is pushed onto
  the stack and the other defined beneath it — `avg_state=1`, for instance, is only read
  when `wave_speeds=2`. Check reachability before trusting that a flag is tested.
- **`--no-build` silently runs whatever binary is already on disk**, including one built for
  a different configuration. Chemistry has its own configuration that a plain `./mfc.sh
  build` never produces, so a `--no-build` run can report failures from stale binaries and
  hide real compile breaks. Run chemistry-touching sets without it.
- **A case that needs a build of its own is red on exactly one lane.** Anything that changes
  what `MFCTarget.get_slug` hashes — most often an analytic initial condition, i.e. a
  `patch_icpp` value written as an expression rather than a number — gives the case its own
  `case.fpp` and its own install directory. Most lanes pre-build every such variant with
  `./mfc.sh test --dry-run -a`, but Frontier AMD gpu-omp cannot afford to (each amdflang
  device link is ~1 h), so it pre-builds only the default and the chemistry configurations;
  the test job then runs `--no-build` and `srun` reports `execve(): .../pre_process: No such
  file or directory`, which reads like a filesystem fault an hour and a half into the run.
  Prefer geometric variation to analytic (cuboid bounds are plain numbers), or skip the
  example via `casesToSkip`. `toolchain/mfc/lint_test_suite.py` enforces this in the lint
  gate, before any cluster job is queued.
- **Identify the newest binary by the binary's own mtime**, not by its install directory's:
  a stale configuration's directory can be newer than a fresh build's.
- **The pre-commit hook lives in the main repository's `.git/hooks/`**, and git exports
  `GIT_DIR` there during a commit, so from a worktree the toolchain lint enumerates the
  other checkout and fails. Run `./mfc.sh precheck` by hand and commit with `--no-verify`.
- **`/tmp` is node-local.** Scratch does not survive a compute-node change, and its absence
  is silence rather than an error. Keep patches and resource baselines on a shared
  filesystem.
- **An unexplained golden-file difference is a bug report, not noise to be regenerated
  away.** Regenerate only the affected tests.

Tests are generated programmatically in `toolchain/mfc/test/cases.py`; a test's UUID is the
CRC32 of its trace string, and `./mfc.sh test -l` lists every one.

### Testing Post Process

To test the post-processing code, append the `-a` or `--test-all` option:
```shell
./mfc.sh test -a -j 8
```

This argument will re-run the test stack with ``parallel_io='T'``, which generates silo_hdf5 files.
It will also turn most write parameters (`*_wrt`) on.
Then, it searches through the silo files using `h5dump` to ensure that there are no `NaN`s or `Infinity`s.
Although adding this option does not guarantee that accurate `.silo` files are generated, it does ensure that the post-process code does not fail or produce malformed data.
