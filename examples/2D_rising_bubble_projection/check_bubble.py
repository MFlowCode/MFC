#!/usr/bin/env python3
"""
Benchmark quantities of the rising bubble (2D_rising_bubble_projection) against Hysing et al. (2009).

    check_bubble.py CASE_DIR [--case-args '--case 2'] [--tol TOL]

CASE_DIR is a finished run (pre_process, simulation, post_process). At every save, with the bubble's volume fraction as weight:

    y_c           centroid height
    v_c           rise velocity (mean vertical velocity)
    circularity   perimeter of the circle of equal area over the length of the alpha = 0.5 contour (marching squares)

It prints the minimum circularity, the maximum rise velocity and the centroid height at t = 3 against the finest TP2D results of
the benchmark (Int. J. Numer. Meth. Fluids 60:1259-1288). The test case is read from sigma (24.5: case 1, 1.96: case 2). Exits 1
if the maximum rise velocity or the final centroid height is farther than --tol (relative) from the reference; test case 2 at
h = 1/80 is 3 % low in the centroid height.
"""

import argparse
import json
import math
import subprocess
import sys

import numpy as np

from mfc.viz import assemble_silo, discover_timesteps

# TP2D on its finest grid: minimum circularity, maximum rise velocity, centroid height at t = 3
TP2D = {1: (0.9012, 0.2417, 1.0813), 2: (0.5870, 0.2524, 1.1380)}


def contour_length(x, y, field, level=0.5):
    """Length of the level contour by marching squares over cell centres"""
    f = field - level
    neg = f < 0
    mixed = (neg[:-1, :-1] != neg[1:, :-1]) | (neg[:-1, :-1] != neg[:-1, 1:]) | (neg[:-1, :-1] != neg[1:, 1:])
    length = 0.0
    for i, j in np.argwhere(mixed):
        corners = [(i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)]
        pts = []
        for e in range(4):
            (ia, ja), (ib, jb) = corners[e], corners[(e + 1) % 4]
            a, b = f[ia, ja], f[ib, jb]
            if (a < 0) != (b < 0):
                s = a / (a - b)
                pts.append((x[ia] + s * (x[ib] - x[ia]), y[ja] + s * (y[jb] - y[ja])))
        for k in range(0, len(pts) - 1, 2):
            length += math.hypot(pts[k + 1][0] - pts[k][0], pts[k + 1][1] - pts[k][1])
    return length


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("case_dir")
    ap.add_argument("--case-args", default="", help="Arguments given to case.py for the run.")
    ap.add_argument("--tol", type=float, default=0.02, help="Fail if a quantity is farther than this from the reference (default 2 %%).")
    args = ap.parse_args()

    d = args.case_dir
    case = json.loads(subprocess.run([sys.executable, "case.py", *args.case_args.split()], cwd=d, capture_output=True, text=True, check=True).stdout)
    test = 1 if case["sigma"] > 10.0 else 2
    t, y_c, v_c, circ = [], [], [], []
    for k, s in enumerate(discover_timesteps(d, "silo")):
        data = assemble_silo(d, s)
        x, y = (np.asarray(c).ravel() for c in (data.x_cc, data.y_cc))
        gas, v = (np.asarray(data.variables[name]).squeeze() for name in ("alpha2", "vel2"))
        area = gas.sum() * (x[1] - x[0]) * (y[1] - y[0])
        t.append(k * case["t_save"])
        y_c.append((gas * y[None, :]).sum() / gas.sum())
        v_c.append((gas * v).sum() / gas.sum())
        circ.append(2.0 * math.sqrt(math.pi * area) / contour_length(x, y, gas))
    t, y_c, v_c, circ = map(np.array, (t, y_c, v_c, circ))
    if t[-1] < 3.0 - 1e-6:
        sys.exit("the run ends before t = 3")
    got = (circ.min(), v_c.max(), float(np.interp(3.0, t, y_c)))
    print(f"test case {test}, h = 1/{round(1.0 / (x[1] - x[0]))}, {len(t)} saves")
    print(f"  {'quantity':<24} {'MFC':>8} {'TP2D':>8} {'error':>8}")
    for name, value, ref in zip(("minimum circularity", "maximum rise velocity", "centroid height, t = 3"), got, TP2D[test]):
        print(f"  {name:<24} {value:8.4f} {ref:8.4f} {value / ref - 1:+8.2%}")
    print(f"  at t = {t[int(np.argmin(circ))]:.2f} (circularity), t = {t[int(np.argmax(v_c))]:.2f} (rise velocity)")
    err = max(abs(got[i] / TP2D[test][i] - 1.0) for i in (1, 2))
    ok = err <= args.tol
    print(f"{'PASS' if ok else 'FAIL'}: largest error of the rise velocity and centroid height {err:.2e} (tolerance {args.tol:g})")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
