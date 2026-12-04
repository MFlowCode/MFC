"""Tests for .github/scripts/bench-record.py: environment(), harness() and the defaults it flags.

A benchmark's `env` separates a change of compiler from a change of code on the dashboard. It used to
hash toolchain/modules alone, so #2303 (AFAR 24.3.0 -> 24.4.0, set in toolchain/bootstrap/modules.sh)
left Frontier AMD's `env` unchanged and its +4% read as a code regression. Likewise `cmd` separates a
change to how bench.py runs a case, and `dflt` flags MFC defaults a case relies on: #2486 changed three
IBM defaults and slowed the ibm case 21% with its `def` unchanged.
"""

import importlib.util
from pathlib import Path

import pytest
import yaml

REPO = Path(__file__).resolve().parents[2]
_spec = importlib.util.spec_from_file_location("bench_record", REPO / ".github/scripts/bench-record.py")
bench_record = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(bench_record)
_spec = importlib.util.spec_from_file_location("bench_backfill", REPO / ".github/scripts/bench-backfill.py")
bench_backfill = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(bench_backfill)

CLUSTERS = ("frontier", "frontier_amd", "phoenix")
LOADER = "toolchain/bootstrap/modules.sh"
FC = 'export FC="${OLCF_AFAR_ROOT}/bin/amdflang"'  # Frontier AMD's (and Tuolumne AMD's) compiler


def _envs(edit=None):
    """Each cluster's env over the repository's files, `edit(path, text) -> text` applied to them."""

    def read(path):
        text = (REPO / path).read_text()
        return (edit(path, text) if edit else text).encode()

    return {c: bench_record.environment(c, read) for c in CLUSTERS}


def _replace(path, old, new):
    def edit(p, text):
        if p != path:
            return text
        assert old in text, f"{old!r} is not in {path}"
        return text.replace(old, new, 1)

    return edit


@pytest.mark.parametrize(
    "path, old, new, moved",
    [
        # Frontier AMD's compiler, set in the loader: #2303
        (LOADER, "OLCF_AFAR_ROOT:-/ccs/", "OLCF_AFAR_ROOT:-/ccs/newer/", {"frontier_amd"}),
        # Tuolumne AMD's path, in the else of the same branch
        (LOADER, "OLCF_AFAR_ROOT:-/p/", "OLCF_AFAR_ROOT:-/p/newer/", set()),
        # the Cray library path every computer but Carpenter and the AMD flang ones takes
        (LOADER, 'export LD_LIBRARY_PATH="$CRAY_LD_LIBRARY_PATH:$LD_LIBRARY_PATH"', 'export LD_LIBRARY_PATH="$CRAY_LD_LIBRARY_PATH"', {"frontier", "phoenix"}),
        # the loader's own code, run for every computer: none
        (LOADER, 'MODULES="$(echo "$MODULES" | xargs)"', 'MODULES="$(echo $MODULES)"', set()),
        # a message or a comment: none
        (LOADER, FC, f'# a comment\n    log "a message"\n    {FC}', set()),
        ("toolchain/modules", "\np-gpu ", "\np-gpu another/1.0 ", {"phoenix"}),
        ("toolchain/modules", "\nfcce-all ", "\nfcce-all another/1.0 ", {"frontier"}),
        ("toolchain/modules", "\nf-all ", "\nf-all another/1.0 ", {"frontier_amd"}),
        ("toolchain/templates/phoenix-bench.mako", "mfc.sh load -c p", "mfc.sh load  -c p", {"phoenix"}),
        ("toolchain/templates/frontier.mako", "MPICH_GPU_SUPPORT_ENABLED:-1}", "MPICH_GPU_SUPPORT_ENABLED:-0}", {"frontier_amd"}),
    ],
)
def test_a_change_moves_the_env_of_the_clusters_it_reaches(path, old, new, moved):
    before, after = _envs(), _envs(_replace(path, old, new))
    assert {c for c in CLUSTERS if before[c] != after[c]} == moved


def test_moving_a_command_into_a_branch_that_still_runs_it_changes_nothing():
    # as #2032 did when it nested Frontier AMD's AFAR path in an if/else beside Tuolumne AMD's
    nested = f"if [ \"$u_c\" '==' 'f' ]; then\n    {FC}\nelse\n    {FC}\nfi"
    assert _envs(_replace(LOADER, FC, nested)) == _envs()


RUN = ["run", "/a/runner/MFC/pr/benchmarks/ibm/case.py", "--targets", "pre_process", "simulation", "post_process", "--output-summary", "/a/runner/build/benchmarks/ab12/ibm.yaml"]
RUN += ["-c", "frontier", "--gpu", "acc", "-g", "0", "1", "2", "3", "-n", "4", "--", "--gbpp", "4"]
LOCK = {"debug": False, "gpu": "acc", "mpi": True}


def test_harness_ignores_the_checkout_output_paths_and_gpu_ids():
    elsewhere = [a.replace("/a/runner", "/b/other").replace("ab12", "cd34") for a in RUN]
    elsewhere[elsewhere.index("-g") + 1 : elsewhere.index("-n")] = ["4", "5", "6", "7"]
    assert bench_record.harness(elsewhere, LOCK, {}) == bench_record.harness(RUN, LOCK, {})


@pytest.mark.parametrize(
    "command, lock, env",
    [
        ([a if a != "4" or i < len(RUN) - 1 else "16" for i, a in enumerate(RUN)], LOCK, {}),  # the --gbpp bench.py adds
        ([a for a in RUN if a != "post_process"], LOCK, {}),  # the targets bench.py passes
        (RUN, {**LOCK, "debug": True}, {}),  # the build configuration
        (RUN, LOCK, {"HSA_TOOLS_LIB": "librocm-debug-agent.so.2"}),  # a variable bench.py sets, as #1800 did
    ],
)
def test_harness_moves_with_what_bench_py_adds(command, lock, env):
    assert bench_record.harness(command, lock, env) != bench_record.harness(RUN, LOCK, {})


def test_the_backfill_still_rebuilds_the_command_bench_py_runs():
    # bench-backfill.py rebuilds `cmd` for past lines from RUN; it stops if bench.py stops matching it
    assert bench_backfill.RUN in (REPO / "toolchain/mfc/bench.py").read_text()


SIM = "src/simulation/m_global_parameters.fpp"
COMMON = "src/common/m_global_parameters_common.fpp"


def _defaults(edit=None):
    def read(path):
        text = (REPO / path).read_text()
        return (edit(path, text) if edit else text).encode()

    return bench_record.defaults(read)


@pytest.fixture(scope="module")
def ibm():
    return bench_record.case_params(str(REPO / "benchmarks/ibm/case.py"), "gpu")


def test_defaults_are_simulations_assignments():
    d = _defaults()
    assert d["ib_visc_compact"] == ".true." and d["weno_Re_flux"] == ".false."
    assert d["m"] == "-100" and d["fluid_pp%gamma"] == "-1.e6_wp"  # dflt_int and dflt_real resolved, from the common routine
    assert d["bc_y%vb2"] == "0._wp"  # a fypp loop unrolled
    assert d["fluid_pp%eos"] == "1"  # a constant the toolchain generates


def test_the_ibm_case_sees_2486s_defaults(ibm):
    old = _replace(SIM, "ib_wall_order = -1", "ib_wall_order = 1")
    before = _defaults(lambda p, t: _replace(SIM, "ib_visc_compact = .true.", "ib_visc_compact = .false.")(p, old(p, t)))
    assert bench_record.default_changes(before, _defaults(), ibm) == ["ib_visc_compact: .false. -> .true.", "ib_wall_order: 1 -> -1"]


def test_a_default_the_case_sets_or_leaves_switched_off_is_not_flagged(ibm):
    after = _defaults(_replace(SIM, "weno_eps = dflt_real", "weno_eps = 1.e-10_wp"))  # ibm sets weno_eps
    assert bench_record.default_changes(_defaults(), after, ibm) == []
    after = _defaults(_replace(SIM, "amr_buf = 3", "amr_buf = 4"))  # ibm leaves amr off
    assert bench_record.default_changes(_defaults(), after, ibm) == []
    assert bench_record.default_changes(_defaults(), after, {**ibm, "amr": "T"}) == ["amr_buf: 3 -> 4"]


def test_a_new_input_or_rewritten_assignments_are_not_a_change(ibm):
    added = _defaults(_replace(SIM, "ib_uncover_fill = .false.", "ib_uncover_fill = .false.\n        ib_new_thing = 7"))
    assert bench_record.default_changes(_defaults(), added, ibm) == []
    # a fypp loop written out
    loop = "\n".join(("#:for DIM in ['x', 'y', 'z']", "            #:for DIR in [1, 2, 3]", "                bc_${DIM}$%vb${DIR}$ = 0._wp"))
    loop += "\n                bc_${DIM}$%ve${DIR}$ = 0._wp\n            #:endfor\n        #:endfor"
    flat = "\n".join(f"bc_{d}%{v}{i} = 0._wp" for d in "xyz" for i in (1, 2, 3) for v in ("vb", "ve"))
    assert _defaults(_replace(SIM, loop, flat)) == _defaults()
    # an assignment moved into the shared routine simulation calls
    moved = _defaults(lambda p, t: _replace(COMMON, "case_dir = '.'", "case_dir = '.'\n        run_time_info = .false.")(p, _replace(SIM, "run_time_info = .false.", "")(p, t)))
    assert moved == _defaults()


def test_record_writes_cmd_and_dflt(tmp_path, ibm):
    result = {"metadata": {"invocation": ["bench", "--mem", "4", "-o", "x.yaml", "--", "-c", "frontier", "--gpu", "acc", "-n", "4"]}}
    case = {"description": {"slug": "ibm", "path": str(REPO / "benchmarks/ibm/case.py"), "args": RUN[RUN.index("-c") : RUN.index("--")]}}
    result["cases"] = {"ibm": {**case, "output_summary": {"invocation": RUN, "lock": LOCK, "simulation": {"grind": 1.5}}, "env": {}}}
    (tmp_path / "bench.yaml").write_text(yaml.safe_dump(result))
    old = _replace(SIM, "ib_wall_order = -1", "ib_wall_order = 1")
    base_read = lambda path: old(path, (REPO / path).read_text()).encode()  # noqa: E731
    read = lambda path: (REPO / path).read_bytes()  # noqa: E731
    lane = (str(tmp_path / "bench.yaml"), "frontier", "gpu", "acc", "abc", "2026-11-26", "x")
    rec = bench_record.record(*lane, read=read, base_read=base_read)
    assert rec["cases"]["ibm"]["cmd"] == bench_record.harness(RUN, LOCK, {})
    assert rec["cases"]["ibm"]["dflt"] == ["ib_wall_order: 1 -> -1"]
    assert "dflt" not in bench_record.record(*lane, read=read)["cases"]["ibm"]


def test_the_slug_comes_from_the_commits_own_template():
    # #2574 renamed Frontier's slugs (famd -> f, f -> fcce); a backfill reads older commits with today's script
    files = {"toolchain/modules": "f-all cce/1\nfamd-all afar/1\n", "toolchain/templates/frontier_amd.mako": ". ./mfc.sh load -c famd -m g\n"}

    def read(path):
        if path not in files:
            raise OSError(path)
        return files[path].encode()

    before = bench_record.environment("frontier_amd", read)
    files["toolchain/modules"] = "f-all cce/2\nfamd-all afar/1\n"
    assert bench_record.environment("frontier_amd", read) == before  # Cray CCE's lines were not this lane's
    files["toolchain/modules"] = "f-all cce/2\nfamd-all afar/2\n"
    assert bench_record.environment("frontier_amd", read) != before


def test_each_frontier_lane_reads_its_compilers_template_before_and_after_the_rename():
    # frontier.mako was Cray CCE's template and is now AMD flang's (frontier_amd.mako -> frontier.mako, frontier.mako -> frontier_cce.mako)
    old = {"toolchain/templates/frontier.mako": "cce\n", "toolchain/templates/frontier_amd.mako": "amd\n"}
    new = {"toolchain/templates/frontier_cce.mako": "cce\n", "toolchain/templates/frontier.mako": "amd\n"}

    def reader(files):
        def read(path):
            if path not in files:
                raise OSError(path)
            return files[path].encode()

        return read

    for lane in ("frontier", "frontier_amd"):
        assert bench_record.environment(lane, reader(old)) == bench_record.environment(lane, reader(new))
    assert bench_record.environment("frontier", reader(new)) != bench_record.environment("frontier_amd", reader(new))
