#!/usr/bin/env python3
"""
Energy and enstrophy of the Re = 1600 Taylor-Green vortex (3D_TaylorGreenVortex_projection) against a spectral DNS.

    check_tgv.py CASE_DIR [--case-args=--explicit] [--tol TOL]

CASE_DIR is a finished run (pre_process, simulation, post_process). At every save it computes, in units of U0 and the
convective time tC = L/U0,

    E         kinetic energy <|u|^2>/2 over the box
    enstrophy <|omega|^2>/2, the vorticity from spectral derivatives of the cell values
    -dE/dt    by differences between the saves

and prints E at 10 tC (and 20 tC if the run reaches it), the peak of -dE/dt and the peak enstrophy with its time, against the
512^3 pseudo-spectral DNS of Dairay et al. (J. Comput. Phys. 337:252-274, 2017). A peak the run ends before is the run's
largest value so far. Exits 1 if |E(10 tC) / E_DNS - 1| exceeds --tol; 64^3, the default grid, is 8 % low.
"""

import argparse
import json
import math
import subprocess
import sys

import numpy as np

from mfc.viz import assemble_silo, discover_timesteps

DNS = {"E10": 0.0744799, "E20": 0.0215364, "peak_dissipation": 0.0128565, "peak_enstrophy": 10.2789, "t_peak": 8.98}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("case_dir")
    ap.add_argument("--case-args", default="", help="Arguments given to case.py for the run.")
    ap.add_argument("--tol", type=float, default=0.1, help="Fail if |E(10 tC) / E_DNS - 1| exceeds this (default 0.1).")
    args = ap.parse_args()

    d = args.case_dir
    case = json.loads(subprocess.run([sys.executable, "case.py", *args.case_args.split()], cwd=d, capture_output=True, text=True, check=True).stdout)
    n = case["m"] + 1
    length = (case["x_domain%end"] - case["x_domain%beg"]) / (2.0 * math.pi)
    u0 = 1600.0 / (case["fluid_pp(1)%Re(1)"] * case["patch_icpp(1)%alpha_rho(1)"] * length)  # Re = rho U0 L / mu = 1600
    k = np.fft.fftfreq(n, 1.0 / n) / length
    t, energy, ens = [], [], []
    for s in discover_timesteps(d, "silo"):
        data = assemble_silo(d, s)
        u = [np.asarray(data.variables[f"vel{c}"]) / u0 for c in (1, 2, 3)]
        t.append(s * case["dt"] * u0 / length)
        energy.append(0.5 * np.mean(u[0] ** 2 + u[1] ** 2 + u[2] ** 2))
        w = [0.0, 0.0, 0.0]
        for i in range(3):
            f = np.fft.fftn(u[i])
            for j in range(3):
                if i != j:
                    shape = [1, 1, 1]
                    shape[j] = n
                    # omega_k = e_kji d_j u_i
                    w[3 - i - j] = w[3 - i - j] + (1.0 if (i - j) % 3 == 1 else -1.0) * np.real(np.fft.ifftn(1j * k.reshape(shape) * f))
        ens.append(0.5 * np.mean(w[0] ** 2 + w[1] ** 2 + w[2] ** 2) * length**2)
    t, energy, ens = map(np.array, (t, energy, ens))
    diss = -np.gradient(energy, t)

    def row(name, value, ref):
        print(f"  {name:<26} {value:9.4f}   DNS {ref:9.4f}   {value / ref - 1:+7.1%}")

    print(f"{n}^3 cells, {len(t)} saves to {t[-1]:.2f} tC")
    if t[-1] < 10.0 - 1e-6:
        sys.exit("the run ends before 10 tC")
    e10 = float(np.interp(10.0, t, energy))
    row("E(10 tC)", e10, DNS["E10"])
    if t[-1] >= 20.0 - 1e-6:
        row("E(20 tC)", float(np.interp(20.0, t, energy)), DNS["E20"])
    row("peak -dE/dt", diss.max(), DNS["peak_dissipation"])
    row("peak enstrophy", ens.max(), DNS["peak_enstrophy"])
    print(f"  time of peak enstrophy     {t[int(np.argmax(ens))]:9.2f}   DNS {DNS['t_peak']:9.2f}")
    err = abs(e10 / DNS["E10"] - 1.0)
    ok = err <= args.tol
    print(f"{'PASS' if ok else 'FAIL'}: E(10 tC) error {err:.2e} (tolerance {args.tol:g})")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
