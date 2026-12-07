#!/usr/bin/env python3
"""
Startup of plane Poiseuille flow (2D_poiseuille_projection) against the exact transient.

    check_poiseuille.py CASE_DIR [--case-args=--explicit] [--tol TOL]

CASE_DIR is a finished run (pre_process, simulation, post_process). At every save after the first, the x-averaged
velocity is compared with

    u(y, t) = G y (H - y)/(2 nu) - sum_{n odd} 4 G H^2 / (nu (n pi)^3) sin(n pi y/H) exp(-nu (n pi/H)^2 t)

for the body force G (g_x), and the largest difference over the gap, divided by the centreline speed U = G H^2/(8 nu), is
printed. Exits 1 if the largest of these exceeds --tol.
"""

import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "2D_couette_projection"))
from check_couette import channel, check_startup, load_case  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("case_dir")
    ap.add_argument("--case-args", default="", help="Arguments given to case.py for the run.")
    ap.add_argument("--tol", type=float, default=1.0e-3, help="Fail if max |u - exact| / U exceeds this (default 1e-3).")
    args = ap.parse_args()
    case = load_case(args.case_dir, args.case_args)
    _, h, nu, g = channel(case)

    def exact(y, t):
        n = np.arange(1, 400, 2)[:, None]
        decay = (4.0 * g * h**2 / (nu * (n * np.pi) ** 3) * np.sin(n * np.pi * y / h) * np.exp(-nu * (n * np.pi / h) ** 2 * t)).sum(0)
        return g * y * (h - y) / (2.0 * nu) - decay

    sys.exit(check_startup(exact, g * h**2 / (8.0 * nu), case, args.case_dir, args.tol))


if __name__ == "__main__":
    main()
