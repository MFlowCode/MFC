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


def variants(params, steps, levels=1):
    """The case with one static block (nesting `levels` static levels), and the same case on a uniform grid at the
    innermost level's resolution."""
    if any(params.get(k) == "T" for k in ("cfl_dt", "cfl_adap_dt", "cfl_const_dt")):
        raise MFCException("amr_check needs a fixed dt: both runs must take the same time steps.")
    if params.get("t_step_start", 0) != 0:
        raise MFCException("amr_check starts both runs from the initial condition: set t_step_start = 0.")
    both = {**params, "t_step_stop": steps, "t_step_save": steps, "parallel_io": "F"}
    amr = {**both, "amr": "T", "amr_regrid_int": 0, "amr_max_level": levels}
    for d, (lo, hi) in zip(_active(params), block(params)):
        amr.update({f"amr_block_beg({d + 1})": lo, f"amr_block_end({d + 1})": hi})
    fine = {k: v for k, v in both.items() if not k.startswith("amr")}
    rr = ratio(params) ** levels
    fine.update({DIMS[d]: rr * (params[DIMS[d]] + 1) - 1 for d in _active(params)})
    # an acoustic kernel keeps its physical width: rr times as many fine cells as the block's level-0 cells
    for i in range(1, int(params.get("num_source", 1) or 1) + 1 if params.get("acoustic_source") == "T" else 1):
        fine[f"acoustic({i})%support_width"] = rr * params.get(f"acoustic({i})%support_width", 2.5)
    if params.get("amr_subcycle") == "T":
        fine.update({"dt": params["dt"] / rr, "t_step_stop": rr * steps, "t_step_save": rr * steps})
    return amr, fine


def reach(params, steps, level=1):
    """Level-0 cells from a level-`level` block edge that the edge can influence in `steps` steps: one stencil of that
    level's cells per Runge-Kutta stage."""
    stencil = (2 if params.get("recon_type") in (2, "muscl") else params.get("weno_order", 5) // 2 + 1) + 1
    stages = params["time_stepper"] if isinstance(params.get("time_stepper"), int) else 3
    rr = ratio(params) ** level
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


def radii(params, rr=None):
    """Fine-cell radius by y index for a cylindrical case (uniform annulus) at ratio rr, else None."""
    if params.get("cyl_coord") != "T":
        return None
    beg, end = params["y_domain%beg"], params["y_domain%end"]
    if beg <= 0.0:
        raise MFCException(
            "amr_check with cyl_coord needs an annulus (y_domain%beg > 0) and a block clear of its inner wall: the half-width axis cell keeps the uniform fine grid from nesting the coarse cells."
        )
    cells = (rr or ratio(params)) * (params["n"] + 1)
    return [beg + (j + 0.5) * (end - beg) / cells for j in range(cells)]


def restrict(fine, blk, rr, r=None):
    """Mean of the fine cells under each block cell, weighted by the radius r (fine y index) when given."""
    corners = list(itertools.product(range(rr), repeat=len(blk)))

    def w(c, corner):
        return 1.0 if r is None else r[rr * c[1] + corner[1]]

    return {var: {c: sum(w(c, o) * f[tuple(rr * i + k for i, k in zip(c, o))] for o in corners) / sum(w(c, o) for o in corners) for c in _cells(blk)} for var, f in fine.items()}


# physics whose ghost fill carries more than the conserved state: a block stays off the domain faces (m_amr's
# s_amr_init_domain_faces)
# boundary codes a block may rest on (f_amr_open_code): reflective, ghost and Riemann extrapolation, the characteristic
# codes, and slip and no-slip walls
OPEN_CODES = (-2, -3, -4, -5, -6, -7, -8, -9, -10, -11, -12, -15, -16, -17)
_CLOSED = ("igr", "surface_tension", "hypoelasticity", "qbmm", "bubbles_lagrange", "ib", "chemistry", "mhd", "relativity")


def open_edges(params, blk):
    """Per active dimension, whether the block's low and high edges rest on a domain face whose code is in OPEN_CODES.
    There the block fills its ghosts from its own cells as the uniform grid does, so the edge is not a coarse-fine
    interface and the depth ignores it."""
    if any(params.get(k) == "T" for k in _CLOSED):
        return [(False, False) for _ in blk]
    out = []
    for d, (lo, hi) in zip(_active(params), blk):
        ok = d == 0 or params.get("cyl_coord") != "T"
        xyz = "xyz"[d]
        out.append(
            (
                ok and lo == 0 and params.get(f"bc_{xyz}%beg") in OPEN_CODES,
                ok and hi == params[DIMS[d]] and params.get(f"bc_{xyz}%end") in OPEN_CODES,
            )
        )
    return out


def depth_errors(a, b, blk, edges=None, keep=None):
    """Largest |a - b| / max|b| over the variables, per depth (cells from the nearest block edge that is a coarse-fine
    interface; edges marks those resting on a domain face, which do not count), over the cells keep admits."""
    edges = edges or [(False, False) for _ in blk]
    far = 1 << 30  # no coarse-fine edge in any direction
    worst = {}
    for var, ref in b.items():
        scale = max(map(abs, ref.values())) or 1.0
        for c in _cells(blk):
            if keep is not None and not keep(c):
                continue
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


def static_blocks(log, blk):
    """The static hierarchy as level-0 (lo, hi) per active dimension, level 1 first: blk, then each nested block the run
    reports ('[amr] static block level L: lo .. hi ..')."""
    chain = [blk]
    with open(log) as f:
        for line in f:
            if "[amr] static block level" in line:
                lo = list(map(int, line.split(" lo")[1].split(" hi")[0].split()))
                hi = list(map(int, line.split(" hi")[1].split()))
                chain.append([(lo[d], hi[d]) for d in range(len(blk))])
    return chain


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
    steps, tol, levels = ARG("steps"), ARG("tol"), ARG("levels")
    rr = ratio(case.params) ** levels
    blk, r = block(case.params), radii(case.params, rr)
    work = os.path.join(case.dirpath, "amr_check")
    saves = {}
    for name, params in zip(("amr", "fine"), variants(absolute_paths(case.params, case.dirpath), steps, levels)):
        cons.print(f"Running the {name} case in {os.path.join(work, name)}...")
        _run(os.path.join(work, name), params)
        saves[name] = [load_fields(os.path.join(work, name), t) for t in (0, params["t_step_stop"])]
    # the innermost block, its cells kept only where every outer level's coarse-fine edges are out of reach
    chain = static_blocks(os.path.join(work, "amr", "out.txt"), blk)
    if len(chain) != levels:
        raise MFCException(f"amr_check: the run reports {len(chain)} static level(s), --levels asks for {levels}.")
    outer = [(b, open_edges(case.params, b), reach(case.params, steps, lev)) for lev, b in enumerate(chain[:-1], 1)]

    def keep(c):
        return all(min([1 << 30] + [i - lo for i, (lo, _), (ol, _) in zip(c, b, e) if not ol] + [hi - i for i, (_, hi), (_, oh) in zip(c, b, e) if not oh]) >= f for b, e, f in outer)

    blk, far = chain[-1], reach(case.params, steps, levels)
    fine = [restrict(f, blk, rr, r) for f in saves["fine"]]
    edges = open_edges(case.params, blk)
    initial, final = (depth_errors(a, f, blk, edges, keep) for a, f in zip(saves["amr"], fine))
    active = depth_errors(fine[1], fine[0], blk, edges, keep)
    passed, reason = verdict(initial, final, active, far, tol, ARG("ic_on_blocks"))
    on_faces = [f"{'xyz'[d]} {side}" for d, oe in zip(_active(case.params), edges) for side, o in zip(("low", "high"), oe) if o]
    cons.print(f"Block {blk}{f' (level {levels})' if levels > 1 else ''}, {steps} step(s); core = cells at least {far} from every coarse-fine block edge.")
    if on_faces:
        cons.print(f"Edges resting on a domain face (not coarse-fine, so not counted): {', '.join(on_faces)}.")
    cons.print("  depth  |amr - fine|")
    for depth in sorted(d for d in final if d < far):
        cons.print(f"  {depth:5d}  {final[depth]:.1e}")
    if any(d >= far for d in final):
        cons.print(f"  >={far:3d}  {max(v for d, v in final.items() if d >= far):.1e}  core")
    cons.print(f"[bold {'green]✓ PASS' if passed else 'red]✗ FAIL'}[/]: {reason}")
    sys.exit(0 if passed else 1)
