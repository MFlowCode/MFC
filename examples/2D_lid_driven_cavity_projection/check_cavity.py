#!/usr/bin/env python3
"""
Centreline velocities of the lid-driven cavity at Re = 5000 (2D_lid_driven_cavity_projection) against Ghia et al. (1982).

    check_cavity.py CASE_DIR [--case-args=--explicit] [--tol TOL]

CASE_DIR is a finished run (pre_process, simulation, post_process). From the last save it takes u/U_lid on the vertical
centreline and v/U_lid on the horizontal one (means of the two cell columns or rows next to the centreline), interpolates them
to the benchmark's interior points (Ghia, Ghia and Shin, J. Comput. Phys. 48:387-411, Tables I and II, Re = 5000) and prints
the largest difference of each. It also prints the largest velocity change over the last 10 time units, which is small when the
flow is steady. Exits 1 if either difference exceeds --tol.
"""

import argparse
import json
import subprocess
import sys

import numpy as np

from mfc.viz import assemble_silo, discover_timesteps

# Interior points of the benchmark at Re = 5000: y and u on x = 0.5, x and v on y = 0.5
GHIA_Y = [0.0547, 0.0625, 0.0703, 0.1016, 0.1719, 0.2813, 0.4531, 0.5, 0.6172, 0.7344, 0.8516, 0.9531, 0.9609, 0.9688, 0.9766]
GHIA_U = [-0.41165, -0.42901, -0.43643, -0.40435, -0.3305, -0.22855, -0.07404, -0.03039, 0.08183, 0.20087, 0.33556, 0.46036, 0.45992, 0.4612, 0.48223]
GHIA_X = [0.0625, 0.0703, 0.0781, 0.0938, 0.1563, 0.2266, 0.2344, 0.5, 0.8047, 0.8594, 0.9063, 0.9453, 0.9531, 0.9609, 0.9688]
GHIA_V = [0.42447, 0.43329, 0.43648, 0.42951, 0.35368, 0.28066, 0.2728, 0.00945, -0.30018, -0.36214, -0.41442, -0.52876, -0.55408, -0.55069, -0.49774]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("case_dir")
    ap.add_argument("--case-args", default="", help="Arguments given to case.py for the run.")
    ap.add_argument("--tol", type=float, default=0.05, help="Fail if a centreline difference / U_lid exceeds this (default 0.05).")
    args = ap.parse_args()

    d = args.case_dir
    case = json.loads(subprocess.run([sys.executable, "case.py", *args.case_args.split()], cwd=d, capture_output=True, text=True, check=True).stdout)
    lid = case["bc_y%ve1"]
    steps = discover_timesteps(d, "silo")

    def velocity(step):
        data = assemble_silo(d, step)
        return data, [np.asarray(data.variables[v]).squeeze() / lid for v in ("vel1", "vel2")]

    data, (u, v) = velocity(steps[-1])
    x, y = (np.asarray(c).ravel() for c in (data.x_cc, data.y_cc))
    i, j = len(x) // 2, len(y) // 2
    err_u = np.abs(np.interp(GHIA_Y, y, 0.5 * (u[i - 1, :] + u[i, :])) - GHIA_U).max()
    err_v = np.abs(np.interp(GHIA_X, x, 0.5 * (v[:, j - 1] + v[:, j])) - GHIA_V).max()
    t_end = (len(steps) - 1) * case["t_save"]
    print(f"{len(x)} x {len(y)} cells, Re = {lid * case['fluid_pp(1)%Re(1)'] * case['patch_icpp(1)%alpha_rho(1)']:g}, t = {t_end:g}")
    print(f"  max |u - Ghia| / U_lid on x = 0.5   {err_u:.4f}")
    print(f"  max |v - Ghia| / U_lid on y = 0.5   {err_v:.4f}")
    back = int(round(10.0 / case["t_save"]))
    if back < len(steps):
        _, (u0, v0) = velocity(steps[-1 - back])
        print(f"  largest change over the last 10 time units / U_lid   {max(np.abs(u - u0).max(), np.abs(v - v0).max()):.4f}")
    ok = max(err_u, err_v) <= args.tol
    print(f"{'PASS' if ok else 'FAIL'}: largest centreline difference {max(err_u, err_v):.4f} (tolerance {args.tol:g})")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
