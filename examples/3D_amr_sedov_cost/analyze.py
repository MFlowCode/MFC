#!/usr/bin/env python3
"""
Density error of a 3D_amr_sedov_cost run against the exact Sedov-Taylor solution.

    python3 analyze.py <run dir> <N> [<run dir> <N> ...]

Reads the final restart file (an AMR run's holds level 0 with the fine data restricted in), averages the density onto 64^3
cells and prints the L1 error relative to the L1 norm of (rho_exact - 1). The exact cell averages sample each 64^3 cell 8^3
times. The similarity solution (ambient pressure neglected) is integrated inward from the strong-shock state.
"""

import sys

import numpy as np

GAM, T_END, M, SUB = 1.4, 0.08, 64, 8
trapz = getattr(np, "trapezoid", None) or np.trapz


def _rhs(eta, y):
    f, g, h = y
    a = f - eta
    fp = (1.5 * f * a - (h / g) * (3 - 2 * GAM * f / eta)) / (a * a - GAM * h / g)
    gp = -g * (fp + 2 * f / eta) / a
    return np.array([fp, gp, h * (3 / a + GAM * gp / g)])


def exact64():
    """Exact density cell averages on the 64^3 grid of the unit box at T_END (E = 1, rho0 = 1)."""
    etas = np.linspace(1.0, 1e-4, 200000)
    y = np.array([2 / (GAM + 1), (GAM + 1) / (GAM - 1), 2 / (GAM + 1)])
    out = [y]
    for e, e2 in zip(etas[:-1], etas[1:]):  # RK4, inward
        dh = e2 - e
        k1 = _rhs(e, y)
        k2 = _rhs(e + dh / 2, y + dh / 2 * k1)
        k3 = _rhs(e + dh / 2, y + dh / 2 * k2)
        k4 = _rhs(e + dh, y + dh * k3)
        y = y + dh / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        out.append(y)
    eta, (f, g, h) = etas[::-1], np.array(out)[::-1].T
    beta = (25 / (16 * np.pi * trapz((0.5 * g * f**2 + h / (GAM - 1)) * eta**2, eta))) ** 0.2
    R = beta * T_END**0.4
    x = (np.arange(M * SUB) + 0.5) / (M * SUB) - 0.5
    ex = np.zeros((M, M, M))
    for i in range(M):  # one x-slab at a time
        r = np.sqrt(x[i * SUB : (i + 1) * SUB][:, None, None] ** 2 + x[None, :, None] ** 2 + x[None, None, :] ** 2)
        e = r / R
        ex[i] = np.where(e < 1, np.interp(e, eta, g), 1.0).reshape(SUB, M, SUB, M, SUB).mean(axis=(0, 2, 4))
    return ex


if __name__ == "__main__":
    ex = exact64()
    ref = np.abs(ex - 1.0).sum()
    args = sys.argv[1:]
    for d, n in zip(args[::2], args[1::2]):
        N = int(n)
        q = np.fromfile(f"{d}/restart_data/lustre_1.dat", dtype=np.float64)
        rho = q[: N**3].reshape(N, N, N).transpose(2, 1, 0)  # Fortran order (x fastest) to [i, j, k]
        s = N // M
        r64 = rho.reshape(M, s, M, s, M, s).mean(axis=(1, 3, 5))
        print(f"{d}: L1_rel = {np.abs(r64 - ex).sum() / ref:.4e}")
