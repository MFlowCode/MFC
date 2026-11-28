"""Tests for environment() in .github/scripts/bench-record.py.

A benchmark's `env` separates a change of compiler from a change of code on the dashboard. It used to
hash toolchain/modules alone, so #2303 (AFAR 24.3.0 -> 24.4.0, set in toolchain/bootstrap/modules.sh)
left Frontier AMD's `env` unchanged and its +4% read as a code regression.
"""

import importlib.util
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
_spec = importlib.util.spec_from_file_location("bench_record", REPO / ".github/scripts/bench-record.py")
bench_record = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(bench_record)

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
        ("toolchain/modules", "\nf-all ", "\nf-all another/1.0 ", {"frontier"}),
        ("toolchain/modules", "\nfamd-all ", "\nfamd-all another/1.0 ", {"frontier_amd"}),
        ("toolchain/templates/phoenix-bench.mako", "mfc.sh load -c p", "mfc.sh load  -c p", {"phoenix"}),
        ("toolchain/templates/frontier_amd.mako", "MPICH_GPU_SUPPORT_ENABLED=1", "MPICH_GPU_SUPPORT_ENABLED=0", {"frontier_amd"}),
    ],
)
def test_a_change_moves_the_env_of_the_clusters_it_reaches(path, old, new, moved):
    before, after = _envs(), _envs(_replace(path, old, new))
    assert {c for c in CLUSTERS if before[c] != after[c]} == moved


def test_moving_a_command_into_a_branch_that_still_runs_it_changes_nothing():
    # as #2032 did when it nested Frontier AMD's AFAR path in an if/else beside Tuolumne AMD's
    nested = f"if [ \"$u_c\" '==' 'famd' ]; then\n    {FC}\nelse\n    {FC}\nfi"
    assert _envs(_replace(LOADER, FC, nested)) == _envs()
