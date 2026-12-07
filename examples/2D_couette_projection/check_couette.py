#!/usr/bin/env python3
"""
Startup of plane Couette flow (2D_couette_projection) against the exact transient.

    check_couette.py CASE_DIR [--case-args=--explicit] [--tol TOL]

CASE_DIR is a finished run (pre_process, simulation, post_process). At every save after the first, the x-averaged
velocity is compared with

    u(y, t) = U y/H + sum_n 2 U (-1)^n / (n pi) sin(n pi y/H) exp(-nu (n pi/H)^2 t)

and the largest difference over the gap, divided by U, is printed. Exits 1 if the largest of these exceeds --tol.
"""

import argparse
import json
import subprocess
import sys

import numpy as np

from mfc.viz import assemble_silo, discover_timesteps


def load_case(case_dir, case_args):
    """The case dictionary that case.py prints for these arguments"""
    out = subprocess.run([sys.executable, "case.py", *case_args.split()], cwd=case_dir, capture_output=True, text=True, check=True).stdout
    return json.loads(out)


def channel(case):
    """U (or None without a moving wall), H, nu and the body force of a one-fluid channel case"""
    nu = 1.0 / (case["fluid_pp(1)%Re(1)"] * case["patch_icpp(1)%alpha_rho(1)"])
    return case.get("bc_y%ve1"), case["y_domain%end"] - case["y_domain%beg"], nu, case.get("g_x", 0.0)


def check_startup(exact, u_ref, case, case_dir, tol):
    """Print the error of the x-averaged velocity against exact(y, t) at each save; return the exit code"""
    rows = []
    for s in discover_timesteps(case_dir, "silo"):
        t = s * case["dt"]
        if s == 0:
            continue
        d = assemble_silo(case_dir, s)
        y = np.asarray(d.y_cc).ravel() - case["y_domain%beg"]
        u = np.asarray(d.variables["vel1"]).squeeze().mean(axis=0)
        rows.append((t, float(np.abs(u - exact(y, t)).max() / u_ref)))
    if not rows:
        sys.exit(f"{case_dir}: no saves after the first")
    print(f"{case['n'] + 1} cells across the gap, {len(rows)} saves, final step {case['t_step_stop']}")
    print("       t   max |u - exact| / U")
    for t, e in rows[:: max(1, len(rows) // 10)] + ([rows[-1]] if (len(rows) - 1) % max(1, len(rows) // 10) else []):
        print(f"{t:8.3f}   {e:.3e}")
    worst = max(e for _, e in rows)
    ok = worst <= tol
    print(f"{'PASS' if ok else 'FAIL'}: largest error {worst:.3e} (tolerance {tol:g})")
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("case_dir")
    ap.add_argument("--case-args", default="", help="Arguments given to case.py for the run.")
    ap.add_argument("--tol", type=float, default=2.0e-3, help="Fail if max |u - exact| / U exceeds this (default 2e-3).")
    args = ap.parse_args()
    case = load_case(args.case_dir, args.case_args)
    u_wall, h, nu, _ = channel(case)

    def exact(y, t):
        n = np.arange(1, 400)[:, None]
        return u_wall * (y / h + (2.0 * (-1.0) ** n / (n * np.pi) * np.sin(n * np.pi * y / h) * np.exp(-nu * (n * np.pi / h) ** 2 * t)).sum(0))

    sys.exit(check_startup(exact, u_wall, case, args.case_dir, args.tol))


if __name__ == "__main__":
    main()
