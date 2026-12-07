#!/usr/bin/env python3
"""
Nusselt number of Rayleigh-Benard convection (2D_rayleigh_benard_projection) at the two plates.

    check_nusselt.py CASE_DIR [--case-args ''] [--nu-ref NU] [--tol TOL]

CASE_DIR is a finished run (pre_process, simulation, post_process). At every save it takes the plate-averaged wall temperature
gradient, second-order one-sided from the wall temperature and the first two cells, and prints

    Nu = -<dT/dy>_wall H / dT    at the hot and the cold plate (equal when the flow is steady)

at the last save, their means over the last quarter of the run, and the largest Mach number of the run (ideal gas, gamma from
fluid_pp(1)%gamma). With --nu-ref it exits 1 if either plate's final Nu is farther than --tol (relative) from that value;
without it, if the two plates differ by more than --tol. The validation page's reference is Nu = 3.70 at Ra = 4e4, Pr = 7
(H, Ra, Pr and tstop on the parameter line of case.py set to 0.05, 4.0e4, 7.0 and 300.0).
"""

import argparse
import json
import subprocess
import sys

import numpy as np

from mfc.viz import assemble_silo, discover_timesteps


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("case_dir")
    ap.add_argument("--case-args", default="", help="Arguments given to case.py for the run.")
    ap.add_argument("--nu-ref", type=float, help="Reference Nusselt number to compare both plates with.")
    ap.add_argument("--tol", type=float, default=0.01, help="Relative tolerance (default 1 %%).")
    args = ap.parse_args()

    d = args.case_dir
    case = json.loads(subprocess.run([sys.executable, "case.py", *args.case_args.split()], cwd=d, capture_output=True, text=True, check=True).stdout)
    t_hot, t_cold = case["bc_y%Twall_in"], case["bc_y%Twall_out"]
    h, d_t = case["y_domain%end"] - case["y_domain%beg"], t_hot - t_cold
    gamma = 1.0 + 1.0 / case["fluid_pp(1)%gamma"]
    t, hot, cold, mach = [], [], [], []
    for k, s in enumerate(discover_timesteps(d, "silo")):
        data = assemble_silo(d, s)
        v = {name: np.asarray(data.variables[name]).squeeze() for name in ("T1", "vel1", "vel2", "pres", "alpha_rho1")}
        y = np.asarray(data.y_cc).ravel()
        dy, temp = y[1] - y[0], v["T1"]
        grad_hot = (-8.0 * t_hot + 9.0 * temp[:, 0] - temp[:, 1]) / (3.0 * dy)
        grad_cold = (8.0 * t_cold - 9.0 * temp[:, -1] + temp[:, -2]) / (3.0 * dy)
        t.append(k * case["t_save"])
        hot.append(-grad_hot.mean() * h / d_t)
        cold.append(-grad_cold.mean() * h / d_t)
        mach.append(float((np.hypot(v["vel1"], v["vel2"]) / np.sqrt(gamma * v["pres"] / v["alpha_rho1"])).max()))
    t, hot, cold = map(np.array, (t, hot, cold))
    tail = t >= 0.75 * t[-1]
    print(f"{len(y)} cells across the gap, dT = {d_t:.4g} K, t = {t[-1]:g} s, {len(t)} saves")
    print(f"  Nu at the last save        hot {hot[-1]:.4f}   cold {cold[-1]:.4f}")
    print(f"  mean of the last quarter   hot {hot[tail].mean():.4f}   cold {cold[tail].mean():.4f}")
    print(f"  largest Mach number        {max(mach):.2e}")
    if args.nu_ref:
        err = max(abs(hot[-1] / args.nu_ref - 1.0), abs(cold[-1] / args.nu_ref - 1.0))
        print(f"  against Nu = {args.nu_ref:g}          hot {hot[-1] / args.nu_ref - 1:+.2%}   cold {cold[-1] / args.nu_ref - 1:+.2%}")
        what = "largest plate error"
    else:
        err = abs(hot[-1] - cold[-1]) / (0.5 * (hot[-1] + cold[-1]))
        what = "difference between the plates"
    ok = err <= args.tol
    print(f"{'PASS' if ok else 'FAIL'}: {what} {err:.2e} (tolerance {args.tol:g})")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
