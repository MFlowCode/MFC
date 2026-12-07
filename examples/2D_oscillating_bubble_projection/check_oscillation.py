#!/usr/bin/env python3
"""
Frequency and decay rate of the n = 2 bubble oscillation (2D_oscillating_bubble_projection) against linear theory.

    check_oscillation.py CASE_DIR [--case-args=--explicit] [--tol TOL]

CASE_DIR is a finished run (pre_process, simulation, post_process). At every save it finds where the gas fraction crosses 0.5
along the x and the y axis (the two semi-axes) and the equivalent radius of the gas area. From the difference of the semi-axes:

    omega   pi over the mean spacing of its zero crossings; Lamb: omega^2 = n (n^2 - 1) sigma / ((rho_g + rho_l) R^3), n = 2
    beta    slope of the log of its peaks;                  theory: beta = 2 n (n + 1) nu_l / R^2

R is the mean of the ellipse's two semi-axes in case.py. It also prints the relative change of the gas area over the run. Exits 1 if
|omega / omega_Lamb - 1| exceeds --tol.
"""

import argparse
import json
import math
import subprocess
import sys

import numpy as np

from mfc.viz import assemble_silo, discover_timesteps


def crossing(x, a):
    """First position along x where a crosses 0.5, by linear interpolation"""
    i = np.nonzero((a[:-1] - 0.5) * (a[1:] - 0.5) <= 0)[0][0]
    return x[i] + (0.5 - a[i]) * (x[i + 1] - x[i]) / (a[i + 1] - a[i])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("case_dir")
    ap.add_argument("--case-args", default="", help="Arguments given to case.py for the run.")
    ap.add_argument("--tol", type=float, default=0.01, help="Fail if |omega / omega_Lamb - 1| exceeds this (default 1 %%).")
    args = ap.parse_args()

    d = args.case_dir
    case = json.loads(subprocess.run([sys.executable, "case.py", *args.case_args.split()], cwd=d, capture_output=True, text=True, check=True).stdout)
    # Patch 1 is the liquid, patch 2 the bubble; fluid 1 the liquid
    rho_l = case["patch_icpp(1)%alpha_rho(1)"] / case["patch_icpp(1)%alpha(1)"]
    rho_g = case["patch_icpp(2)%alpha_rho(2)"] / case["patch_icpp(2)%alpha(2)"]
    nu_l = 1.0 / (case["fluid_pp(1)%Re(1)"] * rho_l)
    t, a_x, a_y, r_eq = [], [], [], []
    for k, s in enumerate(discover_timesteps(d, "silo")):
        data = assemble_silo(d, s)
        x, y = (np.asarray(c).ravel() for c in (data.x_cc, data.y_cc))
        gas = np.asarray(data.variables["alpha2"]).squeeze()
        t.append(k * case["t_save"])
        a_x.append(crossing(x, gas[:, 0]))
        a_y.append(crossing(y, gas[0, :]))
        r_eq.append(math.sqrt(4.0 * gas.sum() * (x[1] - x[0]) * (y[1] - y[0]) / math.pi))  # one quadrant
    t, diff, r_eq = np.array(t), np.array(a_x) - np.array(a_y), np.array(r_eq)
    radius = 0.5 * (case["patch_icpp(2)%radii(1)"] + case["patch_icpp(2)%radii(2)"])
    z = np.nonzero(diff[:-1] * diff[1:] < 0)[0]
    t_zero = t[z] - diff[z] * (t[z + 1] - t[z]) / (diff[z + 1] - diff[z])
    if len(t_zero) < 3:
        sys.exit("fewer than three zero crossings: the run is too short")
    omega = math.pi / np.mean(np.diff(t_zero))
    peaks = [i for i in range(1, len(diff) - 1) if abs(diff[i]) >= abs(diff[i - 1]) and abs(diff[i]) >= abs(diff[i + 1])]
    beta = -np.polyfit(t[peaks], np.log(np.abs(diff[peaks])), 1)[0]
    omega_lamb = math.sqrt(6.0 * case["sigma"] / ((rho_l + rho_g) * radius**3))
    beta_theory = 12.0 * nu_l / radius**2
    print(f"{round(radius / (x[1] - x[0]))} cells per radius, {len(t)} saves to t = {t[-1]:.3f} ({len(t_zero)} zero crossings, {len(peaks)} peaks)")
    print(f"  omega   {omega:.4f}   Lamb   {omega_lamb:.4f}   {omega / omega_lamb - 1:+.2%}")
    print(f"  beta    {beta:.4f}   theory {beta_theory:.4f}   {beta / beta_theory - 1:+.2%}")
    print(f"  relative change of the gas area   {abs(r_eq[-1] ** 2 / r_eq[0] ** 2 - 1):.2e}")
    err = abs(omega / omega_lamb - 1.0)
    ok = err <= args.tol
    print(f"{'PASS' if ok else 'FAIL'}: frequency error {err:.2e} (tolerance {args.tol:g})")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
