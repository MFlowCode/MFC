"""
MFC amr_check command - compare the interior of an AMR block, cell for cell, with a uniform fine-grid run.

Away from its edges a block advances the same cells as the uniform fine grid, so the two must agree to roundoff. The
block's initial data is interpolated from the coarse grid, so this holds only when that interpolation reproduces the
fine-grid initial condition (piecewise-constant patches on coarse cell faces do); the command checks that first.
"""

import glob
import itertools
import json
import math
import os
import subprocess
import sys

from .common import MFC_ROOT_DIR, MFCException, create_directory, file_write, system
from .printer import cons
from .run import input as run_input
from .state import ARG

DIMS = ("m", "n", "p")


def _active(params):
    return [d for d, k in enumerate(DIMS) if (params.get(k) or 0) > 0]


def block(params):
    """(lo, hi) level-0 cell indices of the block per active dimension: the case's own, else the central half."""
    out = []
    for d in _active(params):
        cells = params[DIMS[d]] + 1
        lo = params.get(f"amr_block_beg({d + 1})", cells // 4)
        out.append((lo, params.get(f"amr_block_end({d + 1})", lo + cells // 2 - 1)))
    return out


def ratio(params):
    return params.get("amr_ref_ratio") or 2


def variants(params, steps):
    """The case with one static block, and the same case on a uniform grid at the block's resolution."""
    if any(params.get(k) == "T" for k in ("cfl_dt", "cfl_adap_dt", "cfl_const_dt")):
        raise MFCException("amr_check needs a fixed dt: both runs must take the same time steps.")
    if params.get("t_step_start", 0) != 0:
        raise MFCException("amr_check starts both runs from the initial condition: set t_step_start = 0.")
    both = {**params, "t_step_stop": steps, "t_step_save": steps, "parallel_io": "F"}
    amr = {**both, "amr": "T", "amr_regrid_int": 0}
    for d, (lo, hi) in zip(_active(params), block(params)):
        amr.update({f"amr_block_beg({d + 1})": lo, f"amr_block_end({d + 1})": hi})
    fine = {k: v for k, v in both.items() if not k.startswith("amr")}
    rr = ratio(params)
    fine.update({DIMS[d]: rr * (params[DIMS[d]] + 1) - 1 for d in _active(params)})
    # an acoustic kernel keeps its physical width: rr times as many fine cells as the block's level-0 cells
    for i in range(1, int(params.get("num_source", 1) or 1) + 1 if params.get("acoustic_source") == "T" else 1):
        fine[f"acoustic({i})%support_width"] = rr * params.get(f"acoustic({i})%support_width", 2.5)
    if params.get("amr_subcycle") == "T":
        fine.update({"dt": params["dt"] / rr, "t_step_stop": rr * steps, "t_step_save": rr * steps})
    return amr, fine


def reach(params, steps):
    """Coarse cells from a block edge that the edge can influence in `steps` steps: one stencil per Runge-Kutta stage."""
    stencil = (2 if params.get("recon_type") in (2, "muscl") else params.get("weno_order", 5) // 2 + 1) + 1
    stages = params["time_stepper"] if isinstance(params.get("time_stepper"), int) else 3
    rr = ratio(params)
    return math.ceil(steps * stages * (rr if params.get("amr_subcycle") == "T" else 1) * stencil / rr) + 1


def load_fields(dirpath, step):
    """{variable: {cell index tuple: value}} from the serial D/cons.* files of one save, all ranks."""
    rows = {}
    for path in glob.glob(os.path.join(dirpath, "D", f"cons.*.{step:06d}.dat")):
        with open(path) as f:
            rows.setdefault(int(os.path.basename(path).split(".")[1]), []).extend(tuple(map(float, line.split())) for line in f if line.strip())
    fields = {}
    for var, data in rows.items():
        index = [{x: i for i, x in enumerate(sorted({r[d] for r in data}))} for d in range(len(data[0]) - 1)]
        fields[var] = {tuple(index[d][r[d]] for d in range(len(index))): r[-1] for r in data}
    return fields


def _cells(blk):
    return itertools.product(*(range(lo, hi + 1) for lo, hi in blk))


def radii(params):
    """Fine-cell radius by y index for a cylindrical case (uniform annulus), else None."""
    if params.get("cyl_coord") != "T":
        return None
    beg, end = params["y_domain%beg"], params["y_domain%end"]
    if beg <= 0.0:
        raise MFCException(
            "amr_check with cyl_coord needs an annulus (y_domain%beg > 0) and a block clear of its inner wall: the half-width axis cell keeps the uniform fine grid from nesting the coarse cells."
        )
    cells = ratio(params) * (params["n"] + 1)
    return [beg + (j + 0.5) * (end - beg) / cells for j in range(cells)]


def restrict(fine, blk, rr, r=None):
    """Mean of the fine cells under each block cell, weighted by the radius r (fine y index) when given."""
    corners = list(itertools.product(range(rr), repeat=len(blk)))

    def w(c, corner):
        return 1.0 if r is None else r[rr * c[1] + corner[1]]

    return {var: {c: sum(w(c, o) * f[tuple(rr * i + k for i, k in zip(c, o))] for o in corners) / sum(w(c, o) for o in corners) for c in _cells(blk)} for var, f in fine.items()}


# physics whose ghost fill carries more than the conserved state: a block stays off the domain faces (m_amr's
# s_amr_init_domain_faces)
_CLOSED = ("igr", "surface_tension", "hypoelasticity", "qbmm", "bubbles_lagrange", "ib", "chemistry", "mhd", "relativity")


def open_edges(params, blk):
    """Per active dimension, whether the block's low and high edges rest on a reflective (-2) or ghost-extrapolation (-3)
    domain face. There the block fills its ghosts from its own cells as the uniform grid does, so the edge is not a
    coarse-fine interface and the depth ignores it."""
    if any(params.get(k) == "T" for k in _CLOSED):
        return [(False, False) for _ in blk]
    out = []
    for d, (lo, hi) in zip(_active(params), blk):
        ok = d == 0 or params.get("cyl_coord") != "T"
        xyz = "xyz"[d]
        out.append(
            (
                ok and lo == 0 and params.get(f"bc_{xyz}%beg") in (-2, -3),
                ok and hi == params[DIMS[d]] and params.get(f"bc_{xyz}%end") in (-2, -3),
            )
        )
    return out


def depth_errors(a, b, blk, edges=None):
    """Largest |a - b| / max|b| over the variables, per depth (cells from the nearest block edge that is a coarse-fine
    interface; edges marks those resting on a domain face, which do not count)."""
    edges = edges or [(False, False) for _ in blk]
    far = 1 << 30  # no coarse-fine edge in any direction
    worst = {}
    for var, ref in b.items():
        scale = max(map(abs, ref.values())) or 1.0
        for c in _cells(blk):
            depth = min([far] + [i - lo for i, (lo, _), (ol, _) in zip(c, blk, edges) if not ol] + [hi - i for i, (_, hi), (_, oh) in zip(c, blk, edges) if not oh])
            worst[depth] = max(worst.get(depth, 0.0), abs(a[var][c] - ref[c]) / scale)
    return worst


def verdict(initial, final, active, reach, tol, ic_on_blocks=False):  # pylint: disable=redefined-outer-name
    """(passed, reason). The core is the block cells at least `reach` cells from every block edge."""
    core = [d for d in final if d >= reach]
    if not core:
        return False, f"the block is too small: no cell is {reach} cells from its edges (fewer --steps or a larger block)"
    if not ic_on_blocks and max(initial.values()) > tol:
        return False, f"the initial data differs by {max(initial.values()):.1e}: interpolating the coarse initial condition does not reproduce the fine one"
    if max(active[d] for d in core) == 0.0:
        return False, "the core did not change during the run: put part of the flow inside the block"
    err = max(final[d] for d in core)
    return err <= tol, f"core differs from the fine-grid run by {err:.1e} (tolerance {tol:.1e})"


def absolute_paths(params, dirpath):
    """The parameters, with each file named relative to the case directory made absolute: the runs use other directories."""
    return {k: os.path.join(dirpath, v) if isinstance(v, str) and os.path.isfile(os.path.join(dirpath, v)) else v for k, v in params.items()}


def write_case(dirpath, params):
    create_directory(dirpath)
    case = os.path.join(dirpath, "case.json")
    file_write(case, json.dumps(params, indent=4) + "\n")
    return case


def _run(dirpath, params):
    case = write_case(dirpath, params)
    log = os.path.join(dirpath, "out.txt")
    with open(log, "w") as out:
        cmd = [os.path.join(MFC_ROOT_DIR, "mfc.sh"), "run", case, "-t", "pre_process", "simulation", *ARG("--")]
        if system(cmd, print_cmd=False, stdout=out, stderr=subprocess.STDOUT).returncode != 0:
            raise MFCException(f"amr_check: the run failed, see {log}.")


def amr_check():
    """Run the case with a block and on the uniform fine grid, then compare the block's interior."""
    case = run_input.load(ARG("input"), do_print=False)
    steps, tol = ARG("steps"), ARG("tol")
    blk, far, r = block(case.params), reach(case.params, steps), radii(case.params)
    work = os.path.join(case.dirpath, "amr_check")
    saves = {}
    for name, params in zip(("amr", "fine"), variants(absolute_paths(case.params, case.dirpath), steps)):
        cons.print(f"Running the {name} case in {os.path.join(work, name)}...")
        _run(os.path.join(work, name), params)
        saves[name] = [load_fields(os.path.join(work, name), t) for t in (0, params["t_step_stop"])]
    fine = [restrict(f, blk, ratio(case.params), r) for f in saves["fine"]]
    edges = open_edges(case.params, blk)
    initial, final = (depth_errors(a, f, blk, edges) for a, f in zip(saves["amr"], fine))
    active = depth_errors(fine[1], fine[0], blk, edges)
    passed, reason = verdict(initial, final, active, far, tol, ARG("ic_on_blocks"))
    on_faces = [f"{'xyz'[d]} {side}" for d, oe in zip(_active(case.params), edges) for side, o in zip(("low", "high"), oe) if o]
    cons.print(f"Block {blk}, {steps} step(s); core = cells at least {far} from every coarse-fine block edge.")
    if on_faces:
        cons.print(f"Edges resting on a domain face (not coarse-fine, so not counted): {', '.join(on_faces)}.")
    cons.print("  depth  |amr - fine|")
    for depth in sorted(d for d in final if d < far):
        cons.print(f"  {depth:5d}  {final[depth]:.1e}")
    if any(d >= far for d in final):
        cons.print(f"  >={far:3d}  {max(v for d, v in final.items() if d >= far):.1e}  core")
    cons.print(f"[bold {'green]✓ PASS' if passed else 'red]✗ FAIL'}[/]: {reason}")
    sys.exit(0 if passed else 1)
