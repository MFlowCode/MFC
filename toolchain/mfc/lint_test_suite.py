"""Check that no test-suite case needs a build of its own.

A case gets its own hashed install directory whenever anything feeding
`MFCTarget.get_slug` differs from the default build: an analytic initial condition (a
`patch_icpp` expression, codegen'd into a per-case `case.fpp`), a chemistry mechanism,
or any future `case.fpp` input. The test jobs run `./mfc.sh test --no-build`, so a case
whose slug was never pre-built is handed a binary that does not exist:

    error: execve(): .../build/install/gpu-mp-eca8fb2b47/bin/pre_process: No such file
    or directory

What gets pre-built is lane-dependent. Most lanes run `./mfc.sh test --dry-run -a`,
which builds every case-specific variant. The Frontier AMD gpu-omp lane cannot: each
amdflang device link is ~1 h, so `.github/scripts/cluster-lane.sh` splits its build into
concurrent jobs (base, chem-h2o2, chem-other, eos), and only these slugs exist afterwards:

    base -> ./mfc.sh build                                  (the default build)
    chem -> ./mfc.sh test --dry-run -a -o Chemistry         (cases the Chemistry label
                                                             selects, which
                                                             test.case_filter_labels
                                                             derives from the params,
                                                             not only from the trace;
                                                             chem-h2o2 and chem-other
                                                             split them with h2o2.yaml
                                                             and '!h2o2.yaml')
    eos  -> ./mfc.sh test --dry-run -a -o eos=mie_gruneisen (cases whose trace has an
                                                             "eos=mie_gruneisen" segment)

So the invariant checked here is that every golden test case's slug is one of those: the
default build's, or one shared with a case `--only Chemistry` or `--only eos=mie_gruneisen`
selects. The eos variant exists because eos_state_dependent is a compile-time constant in
every build (Case.get_fpp's _prepend), and all Mie-Gruneisen, JWL and Vinet cases share one slug. A case that
fails this check is fine on every other lane and red on that one, roughly 1.5 h into
the run, which is why it is worth catching in the lint gate instead.

Fixes, in order of preference:
  * an example: add it to `cases_to_skip` in `toolchain/mfc/test/cases.py`, as every
    `*_convergence` and `*_analytical` example already is;
  * a suite case that needs spatial variation: get it geometrically rather than
    analytically (e.g. a cuboid patch, whose bounds are plain numbers);
  * a genuinely new chemistry mechanism: nothing to do -- `--only Chemistry` labels any
    case that turns chemistry on, so the `chem` pre-build already covers it. A case that
    still lands here needs its own build for some other reason.

If that lane's build commands change, update `_allowed_slugs` to match them.
"""

from __future__ import annotations

import contextlib
import fnmatch
import io
import os
import sys
from pathlib import Path

# The targets a golden test can launch. The slug is per target, so all three are checked.
TARGET_NAMES = ("pre_process", "simulation", "post_process")

CHEMISTRY_LABEL = "Chemistry"

# The label the eos pre-build selects on; see the module docstring.
EOS_LABEL = "eos=mie_gruneisen"


def _import_toolchain(repo_root: Path):
    toolchain_dir = str(repo_root / "toolchain")
    if toolchain_dir not in sys.path:
        sys.path.insert(0, toolchain_dir)

    from mfc import state

    # get_fpp reads this argument, which only a real ./mfc.sh invocation sets. The test
    # suite never builds with case optimization, so the default is the honest value.
    state.gARG.setdefault("case_optimization", False)

    from mfc.build import get_target
    from mfc.run import input
    from mfc.test.cases import list_cases
    from mfc.test.test import case_filter_labels

    return get_target, input, list_cases, case_filter_labels


def _materialize(builder, input_module):
    """Build a slug-able case, muting the case files' own chatter (they print diagnostics).

    `get_slug` resolves a chemistry case's mechanism through `get_cantera_solution`, which
    lives on MFCInputFile rather than on the TestCase the suite hands out, so the params go
    back through MFCInputFile -- rooted at the test's own directory, where the run would
    look for a mechanism shipped beside the case.
    """
    with contextlib.redirect_stdout(io.StringIO()):
        case = builder.to_case()
        return input_module.MFCInputFile("case.py", case.get_dirpath(), case.params)


def _golden_cases(list_cases, input_module):
    """(builder, case) for every golden test, skipping the self-driving convergence runs."""
    for builder in list_cases():
        if builder.kind != "golden":
            continue
        yield builder, _materialize(builder, input_module)


def _slugs(case, targets) -> dict:
    return {target.name: target.get_slug(case) for target in targets}


def _allowed_slugs(cases, targets, input_module, case_filter_labels) -> dict:
    """Per target, the slugs the split pre-build leaves on disk.

    `./mfc.sh build` with no case file builds `input.load(None, [], {})` -- an empty
    case. Which cases `--only Chemistry` / `--only eos=mie_gruneisen` select is asked of the filter itself so
    the two cannot drift. The Chemistry label comes from the params as well as the trace (so auto-registered
    examples are covered); the eos label is a trace segment only.
    """
    default_case = input_module.load(None, [], {})
    allowed = {name: {slug} for name, slug in _slugs(default_case, targets).items()}

    for builder, case in cases:
        # to_case() re-runs an example's case.py, which prints its own diagnostics.
        with contextlib.redirect_stdout(io.StringIO()):
            labels = case_filter_labels(builder, include_chemistry=True)
        if CHEMISTRY_LABEL not in labels and EOS_LABEL not in labels:
            continue
        for name, slug in _slugs(case, targets).items():
            allowed[name].add(slug)

    return allowed


@contextlib.contextmanager
def _chdir(path: Path):
    """cases.py names example case files relative to the repo root, and get_slug builds
    paths from the cwd. pytest runs from toolchain/, so anchor both here."""
    previous = os.getcwd()
    os.chdir(path)
    try:
        yield
    finally:
        os.chdir(previous)


def check_no_case_specific_builds(repo_root: Path) -> list:
    get_target, input_module, list_cases, case_filter_labels = _import_toolchain(repo_root)

    with _chdir(repo_root):
        targets = [get_target(name) for name in TARGET_NAMES]
        cases = list(_golden_cases(list_cases, input_module))
        allowed = _allowed_slugs(cases, targets, input_module, case_filter_labels)

        errors = []
        for builder, case in cases:
            unbuilt = sorted(name for name, slug in _slugs(case, targets).items() if slug not in allowed[name])
            if unbuilt:
                errors.append(f"  {builder.get_uuid()}  {builder.trace}\n      needs its own build of: {', '.join(unbuilt)}")

    return errors


def check_amr_flags_tested(repo_root: Path) -> list:
    """AMR_VETTED_FLAGS must be backed by tests: every entry is set true by some AMR test, is inert, or is recorded in
    AMR_UNTESTED_FLAGS - and a recorded entry that a test now covers must be dropped, so that list only shrinks."""
    _, _, list_cases, _ = _import_toolchain(repo_root)
    from mfc.case_validator import AMR_INERT_FLAGS, AMR_UNTESTED_FLAGS, AMR_VETTED_FLAGS

    with _chdir(repo_root), contextlib.redirect_stdout(io.StringIO()):
        params = [builder.to_case().params for builder in list_cases() if builder.kind == "golden"]
    on = {k for p in params if p.get("amr") == "T" for k, v in p.items() if v == "T"}
    untested = {flag for flag in AMR_VETTED_FLAGS if flag not in AMR_INERT_FLAGS and not fnmatch.filter(on, flag)}
    errors = [f"  {flag}: vetted for AMR but no AMR test sets it true (add a test)" for flag in sorted(untested - set(AMR_UNTESTED_FLAGS))]
    errors += [f"  {flag}: listed in AMR_UNTESTED_FLAGS but tested or no longer vetted (drop it)" for flag in sorted(set(AMR_UNTESTED_FLAGS) - untested)]
    return errors


def main():
    repo_root = Path(__file__).resolve().parents[2]

    errors = check_amr_flags_tested(repo_root)
    if errors:
        print("AMR allowlist check failed (AMR_VETTED_FLAGS in toolchain/mfc/case_validator.py):")
        for e in errors:
            print(e)
        sys.exit(1)

    errors = check_no_case_specific_builds(repo_root)

    if errors:
        print("Test suite check failed: these cases need a build no CI lane pre-builds.")
        print("Every lane but Frontier AMD gpu-omp would build them on demand; that one")
        print("hands the test a binary that does not exist. See this file's docstring.")
        print("")
        for e in errors:
            print(e)
        sys.exit(1)


if __name__ == "__main__":
    main()
