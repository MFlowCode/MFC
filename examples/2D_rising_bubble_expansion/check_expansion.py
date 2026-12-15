#!/usr/bin/env python3
"""
Gas area of the expanding rising bubble (2D_rising_bubble_expansion) against the adiabat at the bubble's height.

    check_expansion.py CASE_DIR [--case-args=--wood] [--tol TOL]

CASE_DIR is a finished run (pre_process, simulation, post_process). At every save it takes the gas fraction below 1 cm under the
outlet and finds the main bubble, the largest connected region with gas fraction above 0.5. With y_c the main bubble's centroid
and A its area, the bubble pressure is

    p_c = p_top + rho_l g (H - y_c) + sigma / sqrt(A / pi)

and the adiabat gives A / A_0 = (p_c0 / p_c)^(1/gamma), gamma = 1.4. It prints the total gas area and the main bubble's area
over their initial values against the adiabat and the isotherm, and the fraction of the adiabatic increase that the total gas
area reaches at the end. p_top = 101325 Pa and g = 98.1 m/s^2 are those of case.py. Exits 1 if that fraction is farther than
--tol from 1 (default: no check; the six-equation model reaches about 0.9 and the five-equation model about 0.5).
"""

import argparse
import json
import math
import subprocess
import sys

import numpy as np
from scipy import ndimage

from mfc.viz import assemble_silo, discover_timesteps

P_TOP, GAMMA = 101325.0, 1.4


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("case_dir")
    ap.add_argument("--case-args", default="", help="Arguments given to case.py for the run.")
    ap.add_argument("--tol", type=float, default=0.0, help="Fail if |fraction of the adiabatic increase - 1| exceeds this (0: no check).")
    args = ap.parse_args()

    d = args.case_dir
    case = json.loads(subprocess.run([sys.executable, "case.py", *args.case_args.split()], cwd=d, capture_output=True, text=True, check=True).stdout)
    depth, g, sigma = case["y_domain%end"], -case["g_y"], case["sigma"]
    rho_l = case["patch_icpp(1)%alpha_rho(1)"] / case["patch_icpp(1)%alpha(1)"]
    rows = []
    for k, s in enumerate(discover_timesteps(d, "silo")):
        data = assemble_silo(d, s)
        x, y = (np.asarray(c).ravel() for c in (data.x_cc, data.y_cc))
        below = y < depth - 0.01
        gas = 1.0 - np.asarray(data.variables["alpha1"]).squeeze()[:, below]
        cell = (x[1] - x[0]) * (y[1] - y[0])
        labels, count = ndimage.label(gas > 0.5)
        if count == 0:
            break
        main_bubble = labels == 1 + int(np.argmax(ndimage.sum(gas, labels, range(1, count + 1))))
        a_main = gas[main_bubble].sum() * cell
        y_c = (gas * main_bubble).sum(axis=0) @ y[below] / (gas * main_bubble).sum()
        rows.append((k * case["t_save"], y_c, a_main, gas.sum() * cell, P_TOP + rho_l * g * (depth - y_c) + sigma / math.sqrt(a_main / math.pi)))
    t, y_c, a_main, a_tot, p_c = np.array(rows).T
    adiabat, isotherm = (p_c[0] / p_c) ** (1.0 / GAMMA), p_c[0] / p_c
    print(f"model_eqns = {case['model_eqns']}, {len(t)} saves to t = {t[-1]:g} s")
    print(f"  {'t [s]':>6} {'y_c [cm]':>9} {'main A/A0':>10} {'total A/A0':>11} {'adiabat':>8} {'isotherm':>9}")
    for i in list(range(0, len(t) - 1, max(1, len(t) // 10))) + [len(t) - 1]:
        print(f"  {t[i]:6.3f} {100 * y_c[i]:9.2f} {a_main[i] / a_main[0]:10.4f} {a_tot[i] / a_tot[0]:11.4f} {adiabat[i]:8.4f} {isotherm[i]:9.4f}")
    frac = (a_tot[-1] / a_tot[0] - 1.0) / (adiabat[-1] - 1.0)
    print(f"total gas area {a_tot[-1] / a_tot[0] - 1:+.2%}, adiabat {adiabat[-1] - 1:+.2%}: {frac:.0%} of the adiabatic increase")
    ok = args.tol <= 0 or abs(frac - 1.0) <= args.tol
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
