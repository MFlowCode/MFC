import glob
import itertools
import math
import os
import re
import shutil
import struct
import sys
import threading
import time
import typing
from random import sample, seed

import rich
import rich.table
from rich.panel import Panel

from .. import common, sched
from ..build import HDF5, POST_PROCESS, PRE_PROCESS, SIMULATION, _compiler_version, build
from ..common import MFCException, console_safe, does_command_exist, format_list_to_string, get_program_output, log_tail
from ..gpu_diagnostics import (
    GPU_FAULT_MARKER,
    fault_diagnostic_env,
    is_gpu_memory_fault,
    rocm_debug_agent_path,
    summarize_rocm_debug_agent,
)
from ..packer import packer
from ..packer import tol as packtol
from ..packer.pack import PackEntry
from ..params.namelist_parser import get_fortran_constants
from ..printer import cons
from ..state import ARG
from .case import TEST_TIMEOUT_SECONDS, TestCase
from .cases import list_cases

nFAIL = 0
nPASS = 0
nSKIP = 0
current_test_number = 0
total_test_count = 0
nRESCUED = 0  # cases that failed and were recovered by a retry (#1798)
errors = []
failed_tests = []  # Track failed test details for summary
test_start_time = None  # Track overall test duration

# Early abort thresholds
MIN_CASES_BEFORE_ABORT = 20
FAILURE_RATE_THRESHOLD = 0.3

# Global abort flag for thread-safe early termination
# This flag is set when the failure rate exceeds the threshold, signaling
# all worker threads to exit gracefully. This avoids raising exceptions
# from worker threads which could leave the scheduler in an undefined state.
abort_tests = threading.Event()


class TestTimeoutError(MFCException):
    pass


# ib_state_*.dat record layout (s_pack_ib_state in src/common/m_helper.fpp): ib_state_nfields reals per IB,
# with x/y/z_centroid at fields 17:19.
_NFIELDS_PER_IB = get_fortran_constants().get("ib_state_nfields", 22)  # the constant is missing when src/ is unavailable
_CENTROID_SLICE = slice(16, 19)
_RADIUS_FIELD = 19

# el_<kind>_0.dat record layout, written by s_write_el_state_0_file in src/pre_process/m_data_output.fpp:
# x y z u v w radius, plus the interface velocity for bubbles.
_NFIELDS_PER_EL = {"bubbles": 8, "particles": 7}
_EL_RADIUS_FIELD = 6


def _read_state_records(filepath: str, single: bool, nfields: int):
    if not os.path.isfile(filepath):
        raise MFCException(f"Expected state file does not exist: {filepath}")

    # Records are real(wp), so the on-disk field width follows the build's working precision. wp is
    # single only under --single (--mixed keeps wp double, narrowing only stp), so this keys off the
    # build flag alone, not the case's `precision` (which selects database output format).
    field_size = 4 if single else 8
    fmt = "<" + ("f" if single else "d") * nfields
    record_size = nfields * field_size

    with open(filepath, "rb") as state_file:
        data = state_file.read()

    if len(data) % record_size != 0:
        raise MFCException(f"State file size is not a multiple of one {nfields}-field record: {filepath}")

    return [struct.unpack(fmt, data[offset : offset + record_size]) for offset in range(0, len(data), record_size)]


def _assert_particle_cloud_centres(case: TestCase, cloud_idx: int, centres, radii, num_dims: int, tolerance: float, source: str):
    """Check one cloud's centres against its region and its pair spacing (the sum of radii plus min_spacing)."""
    prefix = f"particle_cloud({cloud_idx})%"
    geometry = case.params.get(f"{prefix}cloud_geometry", 1)
    packing_method = case.params.get(f"{prefix}packing_method", 1)
    centroid = [case.params.get(f"{prefix}{axis}_centroid", 0.0) for axis in "xyz"]

    # lattice sites can fall past the box (issue #1730), so only rejection packing is bounds-checked
    if geometry == 1 and packing_method == 1:
        half_lengths = [case.params.get(f"{prefix}length_{axis}", 0.0) / 2.0 for axis in "xyz"]
        for centre in centres:
            if any(abs(centre[axis] - centroid[axis]) > half_lengths[axis] + tolerance for axis in range(num_dims)):
                raise MFCException(f"particle_cloud({cloud_idx}) box particle lies outside its cloud bounds in {source}")
    elif geometry == 20:  # hemisphere shell, flat face normal to y in 2D and z in 3D
        shell_inner_radius = case.params[f"{prefix}shell_inner_radius"]
        shell_outer_radius = case.params[f"{prefix}shell_outer_radius"]
        for centre in centres:
            radial_distance = math.dist(centre[:num_dims], centroid[:num_dims])
            if radial_distance < shell_inner_radius - tolerance or radial_distance > shell_outer_radius + tolerance:
                raise MFCException(f"particle_cloud({cloud_idx}) shell particle centre lies outside the shell radii in {source}")
            if centre[num_dims - 1] - centroid[num_dims - 1] < -tolerance:
                raise MFCException(f"particle_cloud({cloud_idx}) shell particle centre lies behind the flat face in {source}")

    # file clouds take their centres as given
    if packing_method == 3:
        return
    min_spacing = case.params.get(f"{prefix}min_spacing", 0.0)
    # a periodic cloud wraps at its box lengths
    periodic = case.params.get(f"{prefix}periodic", 0) == 1
    lengths = [case.params[f"{prefix}length_{axis}"] if periodic else math.inf for axis in "xyz"[:num_dims]]
    for i, centre in enumerate(centres):
        for j in range(i + 1, len(centres)):
            separations = [abs(a - b) for a, b in zip(centre, centres[j])]
            if math.hypot(*(min(s, length - s) for s, length in zip(separations, lengths))) < radii[i] + radii[j] + min_spacing - tolerance:
                raise MFCException(f"particle_cloud({cloud_idx}) particles overlap in {source}")


def _assert_particle_clouds(case: TestCase, particle_type: int, centres, radii, source: str):
    """Walk the clouds of one particle_type in generation order, checking each one's slice of centres."""
    # single precision carries ~1e-7 absolute error at O(1) coordinates
    tolerance = 1.0e-6 if ARG("single") else 1.0e-12
    num_dims = 3 if (case.params.get("p", 0) or 0) > 0 else 2 if (case.params.get("n", 0) or 0) > 0 else 1
    start = 0
    for cloud_idx in range(1, (case.params.get("num_particle_clouds", 0) or 0) + 1):
        if case.params.get(f"particle_cloud({cloud_idx})%particle_type", 1) != particle_type:
            continue
        count = case.params.get(f"particle_cloud({cloud_idx})%num_particles", 0) or 0
        if start + count > len(centres):
            raise MFCException(f"particle_cloud({cloud_idx}) expected {count} particles in {source}, found {len(centres) - start}")
        _assert_particle_cloud_centres(case, cloud_idx, centres[start : start + count], radii[start : start + count], num_dims, tolerance, source)
        start += count


def _assert_particle_cloud_ib_state(case: TestCase):
    if (case.params.get("num_particle_clouds", 0) or 0) <= 0 or case.params.get("ib_state_wrt", "F") != "T":
        return
    # file_per_process writes a different path and record layout (per-rank files with leading
    # num_local_ibs / gbl_patch_id integers); this reader only handles the single-file layout.
    if case.params.get("file_per_process", "F") == "T":
        return

    records = _read_state_records(os.path.join(case.get_dirpath(), "restart_data", "ib_state_0.dat"), ARG("single"), _NFIELDS_PER_IB)
    cloud_records = records[case.params.get("num_ibs", 0) or 0 :]
    _assert_particle_clouds(case, 1, [record[_CENTROID_SLICE] for record in cloud_records], [record[_RADIUS_FIELD] for record in cloud_records], "ib_state_0.dat")


def _assert_particle_cloud_el_state(case: TestCase):
    num_particle_clouds = case.params.get("num_particle_clouds", 0) or 0
    el_kind, el_type = ("bubbles", 2) if case.params.get("bubbles_lagrange", "F") == "T" else ("particles", 3)
    if not any(case.params.get(f"particle_cloud({i})%particle_type", 1) == el_type for i in range(1, num_particle_clouds + 1)):
        return

    filename = f"el_{el_kind}_0.dat"
    rows = _read_state_records(os.path.join(case.get_dirpath(), "restart_data", filename), ARG("single"), _NFIELDS_PER_EL[el_kind])
    _assert_particle_clouds(case, el_type, [tuple(row[:3]) for row in rows], [row[_EL_RADIUS_FIELD] for row in rows], filename)


_CONS_FILE = re.compile(r"D/cons\.(\d+)\.(\d+)\.(\d+)\.dat")
_CLEANUP_REPORT = re.compile(r"Species cleanup at step (\d+)(?:, AMR level \d+)?: (\d+) cell cleanings, sum \|d rho\| =\s*(\S+)")


_SURFACE_SOLVE_REPORT = re.compile(r"Immersed-boundary surface chemistry: .*")


def _assert_surface_energy_solve(case: TestCase, stdout: str):
    """A thermal_bc = 2 surface whose energy balance has a root must solve at every ghost point: the run-end report of
    non-converged or ill-posed (zero-distance) surface solves, which fall back to an inert wall, fails the case."""
    if not any(key.endswith("%thermal_bc") and int(val) == 2 for key, val in case.params.items()):
        return
    report = _SURFACE_SOLVE_REPORT.search(stdout)
    if report:
        raise MFCException(f"thermal_bc = 2 surface solve fell back to an inert wall: {report.group(0)}")


def _assert_species_bounds(case: TestCase, pack, stdout: str, single: bool = False):
    """With chemistry, saved mass fractions lie in [0, 1] and the fallback clean-up (m_species_bounds) stays at roundoff scale.

    The clean-up restores the bounds before output, so the saved fields rarely show a limiter failure; its per-step report does.
    IB reacting-surface cases clean up ~1e-10 of the density per step, so the limit is far above that and far below a real failure.
    The limit is absolute (density units of the case, summed over cells and stages).
    """
    if case.params.get("chemistry", "F") != "T":
        return

    cleanup_limit = 1.0e-4 if single else 1.0e-8
    for step, cells, mass in _CLEANUP_REPORT.findall(stdout):
        # Fortran ES10.3 drops the E of a three-digit exponent: 1.000-100
        moved = float(re.sub(r"(\d)([+-]\d{3})$", r"\1E\2", mass))
        # A cell with no mass left is counted but not cleaned, so it adds no density
        if not moved <= cleanup_limit or (int(cells) > 0 and moved == 0.0):
            raise MFCException(f"species clean-up at step {step}: {cells} cells, {mass} of density moved; a mass fraction left [0, 1] beyond roundoff")

    # Per (rank, step): conservative variables by index. Species are the last equations and cons.1 is the density.
    snapshots = {}
    for path, entry in pack.entries.items():
        match = _CONS_FILE.fullmatch(path)
        if match:
            snapshots.setdefault(match.group(2, 3), {})[int(match.group(1))] = entry.doubles
    if not snapshots:
        raise MFCException("no D/cons.*.dat output to check the species mass fractions in")

    n_species = case.to_input_file().get_cantera_solution().n_species
    tol = 1.0e-5 if single else 1.0e-12
    for (rank, step), eqns in snapshots.items():
        top = max(eqns)
        for index in range(top - n_species + 1, top + 1):
            for rho, rho_y in zip(eqns[1], eqns[index]):
                if rho_y < -tol * rho or rho_y > (1.0 + tol) * rho:
                    raise MFCException(f"species mass fraction cons.{index} leaves [0, 1] (rank {rank}, step {step}): Y = {rho_y / rho:.3e}")


def case_filter_labels(case, include_chemistry: bool = False) -> typing.Set[str]:
    """The set of labels --only matches a case against: its trace elements and its UUID.

    With include_chemistry, also "Chemistry" and the mechanism's file name (e.g.
    "h2o2.yaml") for any case that turns chemistry on, whatever its trace says. That label selects a build, not just a test: on
    Frontier AMD's GPU lane the chemistry binaries are compiled by a separate
    SLURM job invoked with `-o Chemistry` (.github/workflows/common/build.sh),
    because amdflang needs ~1 h per device link and building base + chemistry
    serially overruns the walltime. The test job then runs `--no-build`, so a
    chemistry case this filter misses is never compiled there and dies at run
    time with a missing binary rather than a test failure.

    Deriving it from the params rather than the name is what makes that sound.
    Examples are auto-registered from examples/ with a trace of
    "<dim> -> Example -> <dirname>", which no hand-written label can reach.

    Behind a flag because reading the params means building the case, which for
    an Example executes its case.py. __filter deliberately runs on builders and
    defers to_case() until after filtering, so paying that for every case on a
    `--only <UUID>` run would be a real regression for no gain.
    """
    check = set(case.trace.split(" -> "))
    check.add(case.get_uuid())

    if include_chemistry:
        params = case.to_case().params
        if params.get("chemistry", "F") == "T":
            # The mechanism selects the binary too, so CI can build each one in its own process.
            check.update({"Chemistry", os.path.basename(params.get("cantera_file", ""))} - {""})

    return check


def _is_uuid(term):
    return len(term) == 8 and all(c in "0123456789abcdefABCDEF" for c in term)


def _truncate(trace: str, width: int = 50) -> str:
    return trace if len(trace) <= width else trace[: width - 3] + "..."


def _filter_only(cases, skipped_cases):
    """Filter cases by --only terms using AND for labels, OR for UUIDs.

    Matching is case-insensitive.
    Labels (non-UUID terms): case must match ALL labels (AND logic); a label written "!L" must not match.
    UUIDs (8-char hex terms): case must match ANY UUID (OR logic).
    Mixed: keep case if all labels match OR any UUID matches.
    """

    uuids = [t for t in ARG("only") if _is_uuid(t)]
    labels = [t for t in ARG("only") if not _is_uuid(t)]

    labels = [t.lower() for t in labels]
    uuids = [u.lower() for u in uuids]

    include_chemistry = "chemistry" in labels

    for case in cases[:]:
        check = {c.lower() for c in case_filter_labels(case, include_chemistry)}

        label_ok = all((label[1:] not in check) if label.startswith("!") else (label in check) for label in labels) if labels else True
        uuid_ok = any(u in check for u in uuids) if uuids else True

        if labels and uuids:
            keep = label_ok or uuid_ok
        elif labels:
            keep = label_ok
        else:
            keep = uuid_ok

        if not keep:
            cases.remove(case)
            skipped_cases.append(case)

    return cases, skipped_cases


# Cases with a known GPU-only result difference on NVHPC < 25.11 (CPU builds and 25.11+ pass): the pinned Phoenix compiler
# is 25.5. The cause is not identified, so the skip is reported per case and tolerances stay untouched. See
# https://github.com/MFlowCode/MFC/issues/2181
# 009447E8 (uniform-box H2/air ignition) shows it without any flow: species differ by up to 1e-3 from the CPU result; it needs -O1 or higher.
# 8994884D (1D CJ detonation front formation) differs by 2e-2 relative and 1E0EF4E5 (2D flame-vortex pair) by 1e-3 in a minor species on 25.5; both agree to 2e-6 on 25.11.
NVHPC_GPU_KNOWN_DIFFERENCE_UUIDS = {"124D7972", "009447E8", "8994884D", "1E0EF4E5"}
NVHPC_GPU_FIXED_VERSION = (25, 11)


def nvhpc_gpu_known_difference(uuid: str, gpu: str, fc_version: str) -> bool:
    """True if `uuid` is a known difference for a GPU build with `fc_version` (first line of `FC --version`).

    An unparsable or non-nvfortran version never matches, so the case runs.
    """
    match = re.match(r"nvfortran\s+(\d+)\.(\d+)", fc_version)
    return uuid in NVHPC_GPU_KNOWN_DIFFERENCE_UUIDS and gpu != "no" and bool(match) and (int(match[1]), int(match[2])) < NVHPC_GPU_FIXED_VERSION


def gpu_fc_version(fc_version: str, probe=lambda: _compiler_version("nvfortran")) -> str:
    """`fc_version` unless it names no known compiler (a wrapper such as mpifort or ftn that hides it): then `nvfortran --version`."""
    return fc_version if re.search(r"\b(nvfortran|gnu|cray|ifx|ifort|flang|clang)", fc_version, re.I) else probe()


def cap_evenly(cases: list, cap: int, runs=lambda case: True, keep=lambda case: False) -> typing.Tuple[list, list]:
    """Keep at most `cap` of the cases that will run, spread evenly over the list; return (kept, dropped).

    The list is ordered by feature, so an even spread samples every area where the
    first `cap` cases would sample one. Cases for which `runs` is false are left in
    place and do not count: something later skips them anyway. Cases for which
    `keep` is true are always kept, and the spread fills what is left of the cap.
    """
    pool = [c for c in cases if runs(c)]
    if cap <= 0 or len(pool) <= cap:
        return cases, []
    rest = [c for c in pool if not keep(c)]
    room = max(cap - (len(pool) - len(rest)), 0)
    kept = {id(c) for c in pool if keep(c)} | {id(rest[i * len(rest) // room]) for i in range(min(room, len(rest)))}
    return [c for c in cases if id(c) in kept or not runs(c)], [c for c in pool if id(c) not in kept]


def __filter(cases_) -> typing.Tuple[typing.List[TestCase], typing.List[TestCase]]:
    cases = cases_[:]
    selected_cases = []
    skipped_cases = []

    # Check "--from" and "--to" exist and are in the right order
    found_from, found_to = (False, False)
    from_i = -1
    for i, case in enumerate(cases):
        if case.get_uuid() == ARG("from"):
            from_i = i
            found_from = True
            # Do not "continue" because "--to" might be the same as "--from"
        if found_from and case.get_uuid() == ARG("to"):
            cases = cases[from_i : i + 1]
            skipped_cases = [case for case in cases_ if case not in cases]
            found_to = True
            break

    if not found_to:
        raise MFCException("Testing: Your specified range [--from,--to] is incorrect. Please ensure both IDs exist and are in the correct order.")

    if len(ARG("only")) > 0:
        cases, skipped_cases = _filter_only(cases, skipped_cases)

        if not cases:
            raise MFCException(f"--only filter matched zero test cases. Specified: {ARG('only')}. Check that UUIDs/names are valid.")

    # Convergence cases are slow (multiple resolutions × MPI ranks). Skip
    # unless the user explicitly opted in via --only "Convergence" (any case) or a
    # specific convergence UUID. A label like --only "2D" must not
    # accidentally pull in "Convergence -> 2D -> ..." cases.
    if not ARG("list"):
        only_terms = ARG("only")
        only_labels = [t for t in only_terms if not _is_uuid(t)]
        only_uuids = [t for t in only_terms if _is_uuid(t)]

        convergence_uuids = {c.get_uuid() for c in cases if getattr(c, "kind", "golden") == "convergence"}
        user_wants_convergence = "convergence" in {t.lower() for t in only_labels} or any(u.upper() in convergence_uuids for u in only_uuids)

        if not user_wants_convergence:
            convergence_cases = [c for c in cases if getattr(c, "kind", "golden") == "convergence"]
            for c in convergence_cases:
                cases.remove(c)
                skipped_cases.append(c)

    for case in cases[:]:
        # The Lagrangian restart file is written with MPI-IO
        lag_restart = case.restart_check and case.mods.get("particles_lagrange", "F") == "T"
        if (case.ppn > 1 or lag_restart) and not ARG("mpi"):
            cases.remove(case)
            skipped_cases.append(case)

    for case in cases[:]:
        if ARG("single"):
            skip = [
                "low_Mach",
                "Hypoelasticity",
                "teno",
                "Chemistry",
                "Phase Change model 6",
                "Axisymmetric",
                "Transducer",
                "Transducer Array",
                "Cylindrical",
                "HLLD",
                "Example",
                "Body-Frame Force",
                # 200-step acoustic propagation drifts past the single tolerance; the AMR nonpolytropic
                # pair's override_tol=5e-9 is unsatisfiable below single epsilon
                "AMR -> 1D -> acoustic",
                "nonpolytropic",
                # Single-precision pressure noise (1e-7 of 1e5 Pa over a 1e-5 m cell) accelerates the quiescent gas by ~1e-3 of
                # the uniform-acceleration signal, and a one-step shift of the contact onset flips the rebound; both exceed the single tolerance.
                # Double builds agree to 1e-12 across O0, O3 and reldebug.
                "Constant Acceleration",
                "Wall Collision",
                # A Mach 1.66 shock on 12 cells per diameter: single-precision round-off moves the front by about 1e-4 relative at 100,
                # 200 and 300 steps alike (measured 1.0e-4 to 1.1e-4 against the 1e-4 tolerance), (WENO-JS too).
                "Shock Curtain",
                # Single precision moves the near-zero momentum entries of the flow past a slip cylinder (|rho v| of 0.5 against 3e2 in the
                # bulk) by 2e-4 relative after 50 steps; the lane allows 1e-4. Double builds agree to 1e-7 across GNU and NVHPC on an A100.
                "Slip Cylinder",
                # WENO5 weights acting on a near-uniform gas amplify single-precision round-off: the moving-circle mass budget and the
                # bow-shock stand-off differ from the double golden by up to 9e-3 (absolute) after 100-150 steps, against the 1e-4 tolerance.
                "Mass Budget",
                "Bow Shock Standoff",
            ]
            if any(label in case.trace for label in skip):
                cases.remove(case)
                skipped_cases.append(case)

    for case in cases[:]:
        if ARG("gpu") != "no":
            skip = ["Gauss Seidel"]
            if any(label in case.trace for label in skip):
                cases.remove(case)

    fc = os.environ.get("FC", "").split(maxsplit=1)
    fc_version = gpu_fc_version(_compiler_version(fc[0]) if fc else "") if ARG("gpu") != "no" else ""
    for case in cases[:]:
        if nvhpc_gpu_known_difference(case.get_uuid(), ARG("gpu"), fc_version):
            cons.print(f"[yellow]skipped {case.get_uuid()} ({case.trace}): known difference on NVHPC < 25.11 GPU, see #2181[/yellow]")
            cases.remove(case)
            skipped_cases.append(case)

    # Skip tests that fail under nvfortran in Docker (pass natively/Apptainer):
    #  - 3D_rayleigh_taylor_muscl: segfaults with nvfortran+MPI (seccomp/mprotect)
    # - the six UUIDs: intermittent post-detected NaN on Lagrangian-bubble goldens with the NVHPC 24.1/24.3 compat
    #   images; green on 24.5+ and natively. Four are 2D Lagrange cases, two are AMR+Lagrange.
    if os.environ.get("FC") == "nvfortran" and os.path.exists("/.dockerenv"):
        nvhpc_skip_uuids = {}
        nvhpc_skip_traces = {"rayleigh_taylor_muscl"}
        for case in cases[:]:
            if case.get_uuid() in nvhpc_skip_uuids or any(t in case.trace for t in nvhpc_skip_traces):
                cases.remove(case)
                skipped_cases.append(case)

    if ARG("no_examples"):
        example_cases = [case for case in cases if "Example" in case.trace]
        skipped_cases += example_cases
        cases = [case for case in cases if case not in example_cases]

    if ARG("shard") is not None:
        parts = ARG("shard").split("/")
        if len(parts) != 2 or not all(p.isdigit() for p in parts) or int(parts[1]) < 1 or not 1 <= int(parts[0]) <= int(parts[1]):
            raise MFCException(f"Invalid --shard '{ARG('shard')}': expected 'i/n' with 1 <= i <= n (e.g., '1/2').")
        shard_idx, shard_count = int(parts[0]), int(parts[1])
        skipped_cases += [c for i, c in enumerate(cases) if i % shard_count != shard_idx - 1]
        cases = [c for i, c in enumerate(cases) if i % shard_count == shard_idx - 1]

        if not cases:
            raise MFCException(f"--shard {ARG('shard')} matched zero test cases. Total cases before sharding may be less than shard count.")

    changed = None
    if ARG("only_changes") or ARG("select_enforce"):
        import datetime

        from .. import common
        from .coverage import COVERAGE_MAP_PATH, format_summary, get_changed_files, load_map, select_tests

        entries, meta = load_map(COVERAGE_MAP_PATH)
        if entries is None:
            cons.print("[yellow]Coverage selection: map missing/corrupt — running full suite.[/yellow]")
        else:
            changed = get_changed_files(common.MFC_ROOT_DIR, ARG("changes_branch"), explicit=ARG("changed_files"))
            to_run, to_skip, reason = select_tests(cases, entries, changed)
            cons.print(format_summary(ran=len(to_run), total=len(cases), reason=reason, meta=meta, now=datetime.datetime.now(datetime.timezone.utc).isoformat()))
            if ARG("select_enforce"):
                skipped_cases += to_skip
                cases = to_run
            else:
                cons.print("[dim](shadow mode: running full suite; pass --select-enforce to actually skip)[/dim]")

    if ARG("max_tests") > 0:
        # --no-chemistry drops chemistry cases later; keep them out of the cap's pool.
        runs = (lambda c: c.to_case().params.get("chemistry", "F") != "T") if ARG("no_chemistry") else (lambda c: True)
        # Kept whatever the cap: a test whose own files (its golden data) changed, whether or not the coverage
        # map could be loaded, and the canaries, which selection never skips either.
        if changed is None and (ARG("only_changes") or ARG("select_enforce")):
            from .. import common
            from .coverage import get_changed_files

            changed = get_changed_files(common.MFC_ROOT_DIR, ARG("changes_branch"), explicit=ARG("changed_files"))
        touched = {m.group(1) for f in changed or () if (m := re.match(r"tests/([0-9A-F]{8})/", f))}
        cases, capped = cap_evenly(cases, ARG("max_tests"), runs, lambda c: c.get_uuid() in touched or getattr(c, "canary", False))
        skipped_cases += capped

    if ARG("percent") == 100:
        return cases, skipped_cases

    seed(time.time())

    selected_cases = sample(cases, k=int(len(cases) * ARG("percent") / 100.0))
    skipped_cases += [item for item in cases if item not in selected_cases]

    return selected_cases, skipped_cases


def _uses_chemistry(case: TestCase) -> bool:
    return case.params.get("chemistry", "F") == "T"


def _drop_chemistry_cases(builders, cases, skipped_cases):
    """--no-chemistry: skip every case that sets chemistry = T.

    Keyed on the parameter, not the trace: Example cases built on reacting
    examples need a chemistry build but carry no "Chemistry" trace element.
    The parameter is only known after to_case(), so the builders are passed
    alongside to keep skipped_cases a list of builders like the rest.
    """
    kept = [case for case in cases if not _uses_chemistry(case)]
    return kept, skipped_cases + [builder for builder, case in zip(builders, cases) if _uses_chemistry(case)]


def find_unbuilt(cases, codes) -> typing.List[dict]:
    """Return one entry per (target, build slug) the cases need whose binary is not installed."""
    unbuilt = {}
    checked = set()
    for case, code in itertools.product(cases, codes):
        input_file = case.to_input_file()
        key = (code.name, code.get_slug(input_file))
        if key in unbuilt:
            unbuilt[key]["cases"].append(case)
            continue
        if key in checked:
            continue
        checked.add(key)
        binpath = code.get_install_binpath(input_file)
        if not (os.path.isfile(binpath) and os.access(binpath, os.X_OK)):
            unbuilt[key] = {"target": code.name, "slug": key[1], "binpath": binpath, "cases": [case]}
    return list(unbuilt.values())


def unbuilt_message(unbuilt: typing.List[dict]) -> str:
    n_cases = len({case.get_uuid() for entry in unbuilt for case in entry["cases"]})
    lines = [f"--no-build was given, but {len(unbuilt)} build(s) needed by {n_cases} test case(s) are missing:"]
    for entry in unbuilt:
        cases = entry["cases"]
        more = f" (+{len(cases) - 1} more)" if len(cases) > 1 else ""
        lines.append(f"  {entry['target']} [{entry['slug']}]: {len(cases)} case(s), e.g. {cases[0].trace} ({cases[0].get_uuid()}){more}")
        lines.append(f"    expected {entry['binpath']}")
    lines.append("Build them by rerunning this command with --dry-run in place of --no-build, or drop --no-build to build and test in one go.")
    lines.append("Note that ./mfc.sh build alone does not build case-specific variants such as chemistry.")
    if all(_uses_chemistry(case) for entry in unbuilt for case in entry["cases"]):
        lines.append("All of the affected cases use chemistry; pass --no-chemistry to skip them.")
    return console_safe("\n".join(lines))


def test():
    global nFAIL, nPASS, nSKIP, total_test_count  # noqa: PLW0603
    global errors, failed_tests, test_start_time  # noqa: PLW0603

    test_start_time = time.time()  # Start timing
    # One file per shard: concurrent shards share a checkout in CI.
    shard_tag = f"-{ARG('shard').replace('/', '-of-')}" if ARG("shard") else ""
    failed_uuids_path = os.path.join(common.MFC_TEST_DIR, f"failed_uuids{shard_tag}.txt")
    cases = list_cases()

    # Delete UUIDs that are not in the list of cases from tests/
    if ARG("remove_old_tests"):
        dir_uuids = set(os.listdir(common.MFC_TEST_DIR))
        new_uuids = {case.get_uuid() for case in cases}

        for old_uuid in dir_uuids - new_uuids:
            cons.print(f"[bold red]Deleting:[/bold red] {old_uuid}")
            common.delete_directory(f"{common.MFC_TEST_DIR}/{old_uuid}")

        return

    if ARG("build_coverage_map"):
        from .coverage_build import build_coverage_map

        # Convergence tests are order-of-accuracy checks driven by convergence.py,
        # which fills in grid resolution and patch geometry per refinement level at
        # runtime. Their base params are skeletons (m=n=p=0, no geometry) that cannot
        # run standalone, so the direct-invocation collector cannot map them. Exclude
        # them: absent from the map, select_tests conservatively always-runs them
        # (rung 5), which is the desired behavior for convergence checks anyway.
        convergence = [b for b in cases if getattr(b, "kind", "golden") == "convergence"]
        coverage_cases = [b for b in cases if getattr(b, "kind", "golden") != "convergence"]
        if convergence:
            cons.print(f"[yellow]Excluding {len(convergence)} convergence tests from the coverage map (always-run by design).[/yellow]")

        all_cases = [b.to_case() for b in coverage_cases]
        unique = set()
        for case, code in itertools.product(all_cases, [PRE_PROCESS, SIMULATION, POST_PROCESS]):
            slug = code.get_slug(case.to_input_file())
            if slug not in unique:
                build(code, case.to_input_file())
                unique.add(slug)
        build_coverage_map(common.MFC_ROOT_DIR, all_cases, n_jobs=ARG("jobs") or 1)
        return

    builders, skipped_cases = __filter(cases)
    cases = [_.to_case() for _ in builders]
    if ARG("no_chemistry"):
        cases, skipped_cases = _drop_chemistry_cases(builders, cases, skipped_cases)
    total_test_count = len(cases)

    if ARG("list"):
        table = rich.table.Table(title="MFC Test Cases", box=rich.table.box.SIMPLE)

        table.add_column("UUID", style="bold magenta", justify="center")
        table.add_column("Trace")

        for case in cases:
            table.add_row(case.get_uuid(), case.trace)

        rich.print(table)

        return

    # Some cases require a specific build of MFC for features like Chemistry,
    # Analytically defined patches, and --case-optimization. Here, we build all
    # the unique versions of MFC we need to run cases.
    codes = [PRE_PROCESS, SIMULATION] + ([POST_PROCESS] if ARG("test_all") else [])
    if ARG("no_build"):
        # build() is a no-op under --no-build, so a missing binary would otherwise
        # surface only when its cases run, one failure at a time, often at the end.
        unbuilt = find_unbuilt(cases, codes)
        if unbuilt:
            raise MFCException(unbuilt_message(unbuilt))
    else:
        unique_builds = set()
        for case, code in itertools.product(cases, codes):
            slug = code.get_slug(case.to_input_file())
            if slug not in unique_builds:
                build(code, case.to_input_file())
                unique_builds.add(slug)

    cons.print()

    range_str = f"from [bold magenta]{ARG('from')}[/bold magenta] to [bold magenta]{ARG('to')}[/bold magenta]"

    if len(ARG("only")) > 0:
        range_str = "Only " + format_list_to_string(ARG("only"), "bold magenta", "Nothing to run")

    cons.print(f"[bold]Test {format_list_to_string([x.name for x in codes], 'magenta')}[/bold] | {range_str} ({len(cases)} test{'s' if len(cases) != 1 else ''})")
    cons.indent()

    # Run cases with multiple threads (if available)
    cons.print()
    cons.print("  Progress      Test Name                                        Time(s)   UUID")
    cons.print()

    # Select the correct number of threads to use to launch test cases
    # We can't use ARG("jobs") when the --case-optimization option is set
    # because running a test case may cause it to rebuild, and thus
    # interfere with the other test cases. It is a niche feature so we won't
    # engineer around this issue (for now).
    sched.sched([sched.Task(ppn=case.ppn, func=handle_case, args=[case], load=case.get_cell_count()) for case in cases], ARG("jobs") or 1, ARG("gpus"))

    # Check if we aborted due to high failure rate
    if abort_tests.is_set():
        # Clean up stale failed_uuids.txt so CI doesn't retry wrong tests
        try:
            if os.path.exists(failed_uuids_path):
                os.remove(failed_uuids_path)
        except OSError:
            pass

        total_completed = nFAIL + nPASS
        cons.print()
        cons.unindent()
        if total_completed > 0:
            raise MFCException(f"Excessive test failures: {nFAIL}/{total_completed} failed ({nFAIL / total_completed * 100:.1f}%)")
        raise MFCException(f"Excessive test failures: {nFAIL} failed, but no tests were completed.")

    nSKIP = len(skipped_cases)
    cons.print()
    cons.unindent()

    # Calculate total test duration
    total_duration = time.time() - test_start_time
    minutes = int(total_duration // 60)
    seconds = total_duration % 60

    # Build the summary report
    _print_test_summary(nPASS, nFAIL, nSKIP, minutes, seconds, failed_tests, skipped_cases, nRESCUED)

    # Write failed UUIDs to file for CI retry logic
    if failed_tests:
        with open(failed_uuids_path, "w") as f:
            for test_info in failed_tests:
                f.write(test_info["uuid"] + "\n")
    elif os.path.exists(failed_uuids_path):
        os.remove(failed_uuids_path)

    sys.exit(nFAIL)


def _print_test_summary(passed: int, failed: int, skipped: int, minutes: int, seconds: float, failed_test_list: list, _skipped_cases: list, rescued: int = 0):
    """Print a comprehensive test summary report."""
    total = passed + failed + skipped

    # Build summary header
    if failed == 0:
        status_icon = "[bold green]✓[/bold green]"
        status_text = "[bold green]ALL TESTS PASSED[/bold green]"
        border_style = "green"
    else:
        status_icon = "[bold red]✗[/bold red]"
        status_text = f"[bold red]{failed} TEST{'S' if failed != 1 else ''} FAILED[/bold red]"
        border_style = "red"

    # Format time string
    if minutes > 0:
        time_str = f"{minutes}m {seconds:.1f}s"
    else:
        time_str = f"{seconds:.1f}s"

    # Build summary content
    summary_lines = [
        f"{status_icon} {status_text}",
        "",
        f"  [bold green]{passed:4d}[/bold green] passed",
        f"  [bold red]{failed:4d}[/bold red] failed",
        f"  [bold yellow]{skipped:4d}[/bold yellow] skipped",
    ]
    if rescued:
        # How often a retry actually earned its cost. See #1798: without this the
        # only measurable retry outcomes were the ones that failed anyway.
        summary_lines.append(f"  [yellow]{rescued:4d}[/yellow] recovered by a retry")
    summary_lines += [
        f"  [dim]{'─' * 12}[/dim]",
        f"  [bold]{total:4d}[/bold] total",
        "",
        f"  [dim]Time: {time_str}[/dim]",
    ]

    # Add failed tests details if any
    if failed_test_list:
        summary_lines.append("")
        summary_lines.append("  [bold red]Failed Tests:[/bold red]")
        for test_info in failed_test_list[:10]:  # Limit to first 10
            trace = test_info.get("trace", "Unknown")
            uuid = test_info.get("uuid", "Unknown")
            error_type = test_info.get("error_type", "")
            if len(trace) > 40:
                trace = trace[:37] + "..."
            summary_lines.append(f"    [red]•[/red] {trace}")
            summary_lines.append(f"      [dim]UUID: {uuid}[/dim]")
            if error_type:
                summary_lines.append(f"      [dim]({error_type})[/dim]")
        if len(failed_test_list) > 10:
            summary_lines.append(f"    [dim]... and {len(failed_test_list) - 10} more[/dim]")

    # Add next steps for failures
    if failed > 0:
        summary_lines.append("")
        summary_lines.append("  [bold]Next Steps:[/bold]")
        summary_lines.append("    • Run with [cyan]--generate[/cyan] to update golden files (if changes are intentional)")
        summary_lines.append("    • Check individual test output in [cyan]tests/<UUID>/[/cyan]")
        summary_lines.append("    • Run specific test: [cyan]./mfc.sh test --only <UUID>[/cyan]")

    cons.print()
    cons.raw.print(Panel("\n".join(summary_lines), title="[bold]Test Summary[/bold]", border_style=border_style, padding=(1, 2)))
    cons.print()


def _assert_particle_temperature(case: TestCase):
    """Check that the initial particle temperatures survive the MPI restart and text output."""
    path = os.path.join(case.get_dirpath(), "lag_particles_post_process", "lag_particles_post_process_0.dat")
    if not os.path.isfile(path):
        raise MFCException(f"Test {case}: missing {path}")
    with open(path, encoding="utf-8") as data:
        header = [field.strip() for field in data.readline().split(",")]
        if "temperature" not in header:
            raise MFCException(f"Test {case}: missing temperature column in {path}")
        column = header.index("temperature")
        temperatures = [float(row.split(",")[column]) for row in data if row.strip()]
    expected = case.params["particle_pp%T0_particle"]
    if len(temperatures) != case.params["particle_params%nparticles_glb"] or any(not math.isclose(t, expected, rel_tol=1e-6) for t in temperatures):
        raise MFCException(f"Test {case}: expected {expected} K for every particle in {path}")


def _process_silo_file(silo_filepath: str, case: TestCase, out_filepath: str):
    """Process a single silo file with h5dump and check for NaNs/Infinities."""
    h5dump = f"{HDF5.get_install_dirpath(case.to_input_file())}/bin/h5dump"

    if not os.path.exists(h5dump or ""):
        if not does_command_exist("h5dump"):
            raise MFCException("h5dump couldn't be found.")
        h5dump = shutil.which("h5dump")

    # merge_stderr: h5dump reports the actual reason on stderr, so capturing
    # only stdout would leave the failure path with nothing to show.
    output, err = get_program_output([h5dump, silo_filepath], merge_stderr=True)

    if err != 0:
        # h5dump's own message and the post_process log are the only evidence of
        # why the file could not be read, and both were being discarded: the
        # failure reached CI as a bare path to a file on a machine nobody can
        # reach. Whether the silo file is absent or merely unreadable is the
        # first thing worth knowing.
        # Never let describing the file replace the failure being reported: a
        # broken symlink or an unreadable mount would raise OSError here and
        # swallow the h5dump diagnostic entirely.
        try:
            exists = f"{os.path.getsize(silo_filepath)} bytes" if os.path.exists(silo_filepath) else "missing"
        except OSError as size_exc:
            exists = f"size unknown: {size_exc}"
        # console_safe over the whole message: main.py renders this with Rich
        # markup enabled, and the h5dump output and post_process log are full of
        # bracketed paths. Unescaped, a MarkupError would be raised from inside
        # the very handler meant to report this failure.
        raise MFCException(
            console_safe(
                f"Test {case}: Failed to run h5dump on {silo_filepath} ({exists}).\n"
                f"h5dump said: {output.strip() or '(no output)'}\n"
                f"{log_tail(out_filepath)}\n"
                f"Case dictionary: {case.get_filepath()}."
            )
        )

    if case.params.get("lag_temp_wrt") == "T" and ARG("mpi") and "part_temperature" not in output:
        raise MFCException(f"Test {case}: missing part_temperature in {silo_filepath}")

    if "nan," in output:
        raise MFCException(f"Test {case}: Post Process has detected a NaN. You can find the run's output in {out_filepath}, and the case dictionary in {case.get_filepath()}.")

    if "inf," in output:
        raise MFCException(f"Test {case}: Post Process has detected an Infinity. You can find the run's output in {out_filepath}, and the case dictionary in {case.get_filepath()}.")


def _handle_convergence_case(case: TestCase, start_time: float):
    """Dispatch convergence/order-of-accuracy cases through convergence.py."""
    from .convergence import run_case

    if ARG("dry_run"):
        trace_display = _truncate(case.trace)
        cons.print(f"  (dry-run)     {trace_display:50s}   SKIP    [magenta]{case.get_uuid()}[/magenta]")
        return

    passed, output = run_case(case.convergence_spec)

    log_dir = os.path.join(common.MFC_TEST_DIR, case.get_uuid())
    common.create_directory(log_dir)
    common.file_write(os.path.join(log_dir, "convergence.log"), output)

    duration = time.time() - start_time
    global current_test_number  # noqa: PLW0603
    current_test_number += 1
    progress_str = f"({current_test_number:3d}/{total_test_count:3d})"
    trace_display = _truncate(case.trace)
    cons.print(f"  {progress_str}    {trace_display:50s}  {duration:6.2f}    [magenta]{case.get_uuid()}[/magenta]")

    if not passed:
        raise MFCException(f"Test {case}: convergence rate check failed (see {log_dir}/convergence.log)")


def _handle_case(case: TestCase, devices: typing.Set[int]):
    global current_test_number  # noqa: PLW0603
    start_time = time.time()

    if getattr(case, "kind", "golden") == "convergence":
        _handle_convergence_case(case, start_time)
        return

    # Set timeout using threading.Timer (works in worker threads)
    # Note: we intentionally do not use signal.alarm() here because signals
    # only work in the main thread; sched.sched runs tests in worker threads.
    # threading.Timer works correctly in this threaded context.
    timeout_flag = threading.Event()
    timeout_timer = threading.Timer(TEST_TIMEOUT_SECONDS, timeout_flag.set)
    timeout_timer.start()

    tol = case.compute_tolerance()
    case.delete_output()
    case.create_directory()

    if ARG("dry_run"):
        # Truncate long traces for readability
        trace_display = _truncate(case.trace)
        cons.print(f"  (dry-run)     {trace_display:50s}   SKIP    [magenta]{case.get_uuid()}[/magenta]")
        timeout_timer.cancel()
        return

    try:
        # Check timeout before starting
        if timeout_flag.is_set():
            raise TestTimeoutError("Test case exceeded 1 hour timeout")
        cmd = case.run([PRE_PROCESS, SIMULATION], gpus=devices, env=fault_diagnostic_env(dict(os.environ)))

        # Check timeout after simulation
        if timeout_flag.is_set():
            raise TestTimeoutError("Test case exceeded 1 hour timeout")

        out_filepath = os.path.join(case.get_dirpath(), "out_pre_sim.txt")

        common.file_write(out_filepath, cmd.stdout)

        if cmd.returncode != 0:
            # The debug agent emits ~14k lines per fault, nearly all of it the
            # same disassembly and register dump repeated per wave. Print the
            # summary when there is one; the full capture is in out_pre_sim.txt.
            agent_summary = summarize_rocm_debug_agent(cmd.stdout)
            if agent_summary:
                cons.print(console_safe(agent_summary))
                cons.print(f"    full offload report: {out_filepath}")
            else:
                cons.print(cmd.stdout)
                # Falling back is silent by nature: the raw output is printed
                # and nothing says the summary was expected. That is exactly how
                # a ROCm 6.3.1-only parser sat on the AFAR lane returning
                # nothing for 65,210 lines of real 7.2.0 output. If the agent is
                # reachable and this is a GPU fault, a missing summary means the
                # agent did not load or its format moved again -- say so.
                if is_gpu_memory_fault(cmd.stdout) and rocm_debug_agent_path() is not None:
                    cons.print(
                        "    [yellow]warning[/yellow]: the ROCm debug agent is available and this is a GPU "
                        "memory fault, but no agent report was recognised -- the agent did not load, the run "
                        "was killed before it finished writing (a report is tens of thousands of lines), or "
                        "its output format has changed and summarize_rocm_debug_agent needs updating."
                    )
            # Marked so classify_error buckets it as a GPU memory fault rather
            # than a generic execution failure; the diagnostics that make it
            # actionable are already in the output above.
            if is_gpu_memory_fault(cmd.stdout):
                raise MFCException(f"Test {case}: Failed to execute MFC {GPU_FAULT_MARKER}.")
            raise MFCException(f"Test {case}: Failed to execute MFC.")

        _assert_particle_cloud_ib_state(case)
        _assert_particle_cloud_el_state(case)

        pack, err = packer.pack(case.get_dirpath())
        if err is not None:
            raise MFCException(f"Test {case}: {err}")

        if "Rank Cuts" in case.trace:  # toolchain/mfc/test_load_balance.py compares these cuts with the Python search
            cuts = os.path.join(case.get_dirpath(), "restart_data", "lustre_rank_cuts_0.dat")
            pack.set(PackEntry("restart_data/lustre_rank_cuts_0.dat", [float(v) for v in common.file_read(cuts).split()]))

        if pack.has_bad_values():
            raise MFCException(f"Test {case}: NaN or Inf detected in the case.")

        # A run-only case (kind = "smoke") has nothing the packer can read (parallel_io = T emits only restart_data/);
        # its check is that the run completes with the restart reader's own validation intact.
        if getattr(case, "kind", "golden") != "smoke":
            # An empty pack equals an empty golden, so a golden that writes nothing readable would pass vacuously. The packer reads
            # the serial D/ dump: a case keeping parallel_io = T needs probe output or kind = "smoke".
            if not pack.entries:
                raise MFCException(
                    f"Test {case}: the run produced no output for the golden comparison (D/ is empty). Give the case probe output "
                    'or register it with kind="smoke" if only its execution is meant to be checked.'
                )

            _assert_species_bounds(case, pack, cmd.stdout, ARG("single"))
            _assert_surface_energy_solve(case, cmd.stdout)

            golden_filepath = os.path.join(case.get_dirpath(), "golden.txt")
            if ARG("generate"):
                common.delete_file(golden_filepath)
                pack.save(golden_filepath)
            else:
                if not os.path.isfile(golden_filepath):
                    raise MFCException(f"Test {case}: The golden file does not exist! To generate golden files, use the '--generate' flag.")

                golden = packer.load(golden_filepath)

                if ARG("add_new_variables"):
                    for pfilepath, pentry in list(pack.entries.items()):
                        if golden.find(pfilepath) is None:
                            golden.set(pentry)

                    for gfilepath, gentry in list(golden.entries.items()):
                        if pack.find(gfilepath) is None:
                            golden.remove(gentry)

                    golden.save(golden_filepath)
                else:
                    err, msg = packtol.compare(pack, packer.load(golden_filepath), packtol.Tolerance(tol, tol))
                    if msg is not None:
                        raise MFCException(f"Test {case}: {msg}")

        # Restart roundtrip verification: run to midpoint, restart,
        # and compare restarted output against the straight run.
        if case.restart_check and not ARG("add_new_variables") and not ARG("generate"):
            straight_pack = pack

            if timeout_flag.is_set():
                raise TestTimeoutError("Test case exceeded 1 hour timeout")

            restart_result = case.run_restart([PRE_PROCESS, SIMULATION], devices, env=fault_diagnostic_env(dict(os.environ)))

            if timeout_flag.is_set():
                raise TestTimeoutError("Test case exceeded 1 hour timeout")

            out_filepath_restart = os.path.join(case.get_dirpath(), "out_restart.txt")
            common.file_write(out_filepath_restart, restart_result.stdout)

            if restart_result.returncode != 0:
                cons.print(restart_result.stdout)
                raise MFCException(f"Test {case}: Restart roundtrip run failed.")

            restart_pack, restart_err = packer.pack(case.get_dirpath())
            if restart_err is not None:
                raise MFCException(f"Test {case}: Restart pack error: {restart_err}")

            if restart_pack.has_bad_values():
                raise MFCException(f"Test {case}: NaN or Inf detected in restarted output.")

            # A run-only case (kind = "smoke") has nothing to compare; any other case must, or the round trip passes vacuously.
            if getattr(case, "kind", "golden") != "smoke" and not restart_pack.entries:
                raise MFCException(f"Test {case}: the restart run produced no output to compare (D/ is empty).")
            # A CFL restart resumes from the checkpoint's saved time, so it must match the straight run as well
            if restart_pack.entries:
                _, restart_msg = packtol.compare(restart_pack, straight_pack, packtol.Tolerance(tol, tol))
                if restart_msg is not None:
                    raise MFCException(f"Test {case}: Restart roundtrip mismatch: {restart_msg}")

        # Known CCE-only failure (MFlowCode/MFC#1795): the stationary, stable tracer bubble is reported as "No Lagrangian bubbles
        # remain" on the --test-all re-run only; the primary run and golden comparison still cover it. Remove once resolved.
        KNOWN_TEST_ALL_FAILURES = {"4C751DAF"}

        if ARG("test_all") and case.get_uuid() not in KNOWN_TEST_ALL_FAILURES:
            case.delete_output()
            # Check timeout before launching the (potentially long) post-process run
            if timeout_flag.is_set():
                raise TestTimeoutError("Test case exceeded 1 hour timeout")
            cmd = case.run([PRE_PROCESS, SIMULATION, POST_PROCESS], gpus=devices)
            out_filepath = os.path.join(case.get_dirpath(), "out_post.txt")
            common.file_write(out_filepath, cmd.stdout)

            # post_process must be checked like the simulation path, or an aborting AMR post-process reader goes unnoticed.
            if cmd.returncode != 0:
                cons.print(cmd.stdout)
                raise MFCException(f"Test {case}: post_process failed to execute.")

            if case.params.get("lag_temp_wrt") == "T" and ARG("mpi"):
                _assert_particle_temperature(case)
                if not os.path.isfile(os.path.join(case.get_dirpath(), "silo_hdf5", "p0", "0.silo")):
                    raise MFCException(f"Test {case}: missing initial particle Silo file")

            # glob, not isdir+listdir: no window for the directory to vanish in between.
            for silo_filepath in glob.glob(os.path.join(case.get_dirpath(), "silo_hdf5", "p0", "*")):
                _process_silo_file(silo_filepath, case, out_filepath)

        case.delete_output()

        end_time = time.time()
        duration = end_time - start_time

        current_test_number += 1
        progress_str = f"({current_test_number:3d}/{total_test_count:3d})"
        # Truncate long traces for readability, showing test name prominently
        trace_display = _truncate(case.trace)
        cons.print(f"  {progress_str}    {trace_display:50s}  {duration:6.2f}    [magenta]{case.get_uuid()}[/magenta]")

    except TestTimeoutError as exc:
        log_path = os.path.join(case.get_dirpath(), "out_pre_sim.txt")
        if os.path.exists(log_path):
            log_msg = f"Check the log at: {log_path}"
        else:
            log_msg = f"Log file ({log_path}) may not exist if the timeout occurred early."
        raise MFCException(f"Test {case} exceeded 1 hour timeout. This may indicate a hung simulation or misconfigured case. {log_msg}") from exc
    finally:
        timeout_timer.cancel()  # Cancel timeout timer


def classify_error(exc: Exception) -> str:
    """Bucket a test failure into the categories the retry policy turns on.

    Whether a retry is worth its cost depends on the class: a tolerance mismatch
    re-runs the same binary over the same input and can only reach the same
    comparison, whereas an execution failure may be a transient launcher or node
    problem. Counting rescues without the class cannot tell those apart, which
    is what #1798 needs to distinguish.
    """
    text = str(exc).lower()

    if "tolerance" in text or "golden" in text or "mismatch" in text:
        return "tolerance mismatch"
    if "timeout" in text:
        return "timeout"
    if "nan" in text:
        return "NaN detected"
    # Before the generic branch: a GPU fault's message also contains "failed to
    # execute", and it is the one execution failure a retry provably cannot fix.
    if is_gpu_memory_fault(text):
        return "GPU memory fault"
    if "failed to execute" in text:
        return "execution failed"

    return ""


_DETERMINISTIC_ERRORS = {"tolerance mismatch"}

_ERROR_HINTS = {
    "tolerance mismatch": "Consider --generate to update golden files or check tolerances",
    "timeout": "Test may be hanging - check case configuration",
    "NaN detected": "NaN detected - check numerical stability of the case",
    "execution failed": "Check build logs and case parameters",
    "GPU memory fault": "Check build logs and case parameters",
}


def should_retry(attempt: int, max_attempts: int, aborting: bool, exc: typing.Optional[Exception] = None) -> bool:
    """Whether a failed case gets another attempt.

    Retries here are expensive and, as far as can be measured, rarely help:
    bench.py's equivalent rescued 0 of 235 retried cases, and every recorded
    failed test in a two-week sample shows the full attempt count. See #1798.

    `aborting` is the part that was missing. The suite-wide abort fires when the
    failure rate says the environment itself is broken -- a dead GPU, a bad node
    -- and in that state every remaining attempt is guaranteed to fail. Retrying
    through an abort turns the fail-fast into a slow one.

    Tolerance/golden mismatches are deterministic: the same binary on the same
    input reaches the same comparison, so they are never retried.
    """
    if aborting or (exc is not None and classify_error(exc) in _DETERMINISTIC_ERRORS):
        return False

    return attempt < max_attempts


def handle_case(case: TestCase, devices: typing.Set[int]):
    global nFAIL, nPASS, nSKIP, nRESCUED  # noqa: PLW0603
    global errors, failed_tests  # noqa: PLW0603

    # Check if we should abort before processing this case
    if abort_tests.is_set():
        return  # Exit gracefully if abort was requested

    n_attempts = 0
    last_error = None
    if ARG("single"):
        max_attempts = max(ARG("max_attempts"), 3)
    else:
        max_attempts = ARG("max_attempts")

    while True:
        n_attempts += 1

        try:
            _handle_case(case, devices)
            if ARG("dry_run"):
                nSKIP += 1
            else:
                nPASS += 1
                if n_attempts > 1:
                    # A rescue: the case failed and a retry recovered it. Nothing
                    # recorded this before, so a pass on attempt 3 was
                    # indistinguishable from a pass on attempt 1 -- which is why
                    # the value of retrying could never be measured. See #1798.
                    # The class matters as much as the count: retrying is worth
                    # very different things for a tolerance mismatch than for an
                    # execution failure.
                    nRESCUED += 1
                    cons.print(f"    [yellow]recovered on attempt {n_attempts}[/yellow] ({classify_error(last_error) or 'unclassified'}): {case.trace}")
        except Exception as exc:
            last_error = exc
            if should_retry(n_attempts, max_attempts, abort_tests.is_set(), exc):
                continue
            nFAIL += 1

            # Enhanced real-time failure feedback
            trace_display = _truncate(case.trace)
            cons.print()
            cons.print(f"  [bold red]✗ FAILED:[/bold red] {trace_display}")
            cons.print(f"    UUID: [magenta]{case.get_uuid()}[/magenta]")
            cons.print(f"    Attempts: {n_attempts}")

            cons.print(f"    Error: {exc}")

            error_type = classify_error(exc)
            if error_type in _ERROR_HINTS:
                cons.print(f"    [dim]Hint: {_ERROR_HINTS[error_type]}[/dim]")
            cons.print()

            # Track failed test details for summary
            failed_tests.append({"trace": case.trace, "uuid": case.get_uuid(), "error_type": error_type, "attempts": n_attempts})

            # Still collect for final summary
            errors.append(f"[bold red]Failed test {case} after {n_attempts} attempt(s).[/bold red]")
            errors.append(f"{exc}")

        # Check if we should abort early due to high failure rate
        # Skip this check during dry-run (only builds, doesn't run tests)
        if not ARG("dry_run"):
            total_completed = nFAIL + nPASS
            if total_completed >= MIN_CASES_BEFORE_ABORT:
                failure_rate = nFAIL / total_completed
                if failure_rate >= FAILURE_RATE_THRESHOLD:
                    cons.print(f"\n[bold red]CRITICAL: {failure_rate * 100:.1f}% failure rate detected after {total_completed} tests.[/bold red]")
                    cons.print("[bold red]This suggests a systemic issue (bad build, broken environment, etc.)[/bold red]")
                    cons.print("[bold red]Aborting remaining tests to fail fast.[/bold red]\n")
                    # Set abort flag instead of raising exception from worker thread
                    abort_tests.set()
                    return  # Exit gracefully

        return
