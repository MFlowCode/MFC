"""Convergence-rate tests for ./mfc.sh test.

A "convergence case" runs MFC at several resolutions (or several CFLs), reads
back the conserved variable, fits log(error) vs log(h) for the rate, and
checks that the rate matches the scheme's nominal order. Each case is one
TestCase with kind="convergence" and a ConvergenceSpec attached; test.py
routes it here via run_case().

Four runner flavours, picked by setting spec.runner in cases.py:

  run_h_sweep   vary N (fixed CFL). cell_shift > 0 makes T = K*h and compares
                to np.roll(q(0), +K) — cheap (Nt = O(1) in N) and reports the
                scheme spatial order p directly. cell_shift == 0 runs to one
                full period and compares to q(0).
  run_dt_sweep  fix N, vary CFL. Measures the time-stepper order.
  run_sod_l1    1D L1 self-convergence: compare each N against 2N after
                cell-averaging the fine grid.
  run_amp_sweep fix the grid, sweep an IC jump amplitude A (one step). Fits
                the order of the pressure response in A — an algebraic flux
                regression, not a spatial-convergence test — and asserts it
                two-sided: |fitted - expected_order| <= tol.

Helpers below: _read_field reads a Fortran-unformatted record per rank and
concatenates; _l2_norm and _fit_slope are obvious one-liners; _run_mfc shells
out to ./mfc.sh run and stashes p_all/ in a tempdir.
"""

import dataclasses
import glob
import json
import math
import os
import shutil
import struct
import subprocess
import sys
import tempfile
import typing

import numpy as np

from .. import common, eos
from ..state import ARG

CONS_TOL = 1e-10
MFC = ".\\mfc.bat" if os.name == "nt" else "./mfc.sh"


@dataclasses.dataclass
class ConvergenceSpec:
    """One convergence case. `runner` is the function that drives it."""

    runner: typing.Callable
    case_path: str
    expected_order: float  # scheme order p (or temporal q for dt sweeps)
    tol: float  # passes if measured >= expected_order - tol
    extra_args: typing.List[str] = dataclasses.field(default_factory=list)
    cons_vars: typing.List[typing.Tuple[str, int]] = dataclasses.field(default_factory=list)
    primary_idx: int = 1  # which q_cons_vf{idx} to use for the L2/L1 norm
    num_ranks: int = 1
    # Spatial-sweep cases:
    resolutions: typing.List[int] = dataclasses.field(default_factory=list)
    ndim: int = 1
    domain_len: float = 1.0
    cell_shift: int = 0  # 0 -> period mode; >0 -> compare to K-cell-shifted IC
    # Temporal-sweep cases:
    cfls: typing.List[float] = dataclasses.field(default_factory=list)
    fixed_N: int = 0
    # Amplitude-sweep cases:
    amps: typing.List[float] = dataclasses.field(default_factory=list)
    # amr_check cases: the full case dictionary (no case file)
    params: dict = dataclasses.field(default_factory=dict)
    # files the case reads, {path relative to the case directory: text}
    files: dict = dataclasses.field(default_factory=dict)
    # visc_rate cases: the manufactured flows (_VISC_FLOWS) to check
    flows: typing.List[str] = dataclasses.field(default_factory=list)


# Low-level helpers.


def _read_record(path: str) -> np.ndarray:
    """The one float64 record of a Fortran-unformatted file."""
    with open(path, "rb") as f:
        rec_len = struct.unpack("i", f.read(4))[0]
        return np.frombuffer(f.read(rec_len), dtype=np.float64).copy()


def _read_field(run_dir: str, step: int, var_idx: int, num_ranks: int, expected_size: int) -> np.ndarray:
    """Read q_cons_vf<var_idx>.dat across all ranks, in rank order."""
    arr = np.concatenate([_read_record(os.path.join(run_dir, "p_all", f"p{rank}", str(step), f"q_cons_vf{var_idx}.dat")) for rank in range(num_ranks)])
    if arr.size != expected_size:
        raise common.MFCException(f"Expected {expected_size} cells, got {arr.size}")
    return arr


def _l2_norm(diff: np.ndarray, cell_vol: float) -> float:
    return float(np.sqrt(np.sum(diff**2) * cell_vol))


def _fit_slope(errors: typing.List[float], xs: typing.List[float]) -> float:
    """Least-squares slope of log(errors) vs log(xs)."""
    return float(np.polyfit(np.log(xs), np.log(errors), 1)[0])


def _pairwise_slope(err1: float, err2: float, x1: float, x2: float) -> float:
    return math.log(err2 / err1) / math.log(x2 / x1)


def _run_mfc(case_path: str, tmpdir: str, run_tag: str, args: typing.List[str], num_ranks: int) -> typing.Tuple[dict, str]:
    """Run a private copy of case.py in tmpdir/run_tag; specs that share one case file may run concurrently.

    The run builds: a case with analytic initial conditions carries its own build configuration.
    """
    run_dir = os.path.join(tmpdir, run_tag)
    os.makedirs(run_dir, exist_ok=True)
    case_copy = os.path.join(run_dir, "case.py")
    shutil.copy(case_path, case_copy)
    cfg_run = subprocess.run([sys.executable, case_copy, "--mfc", "{}"] + args, capture_output=True, text=True, check=False)
    if cfg_run.returncode != 0:
        raise common.MFCException(f"case.py failed:\n{cfg_run.stderr}")
    cfg = json.loads(cfg_run.stdout)

    sim = subprocess.run(
        [MFC, "run", case_copy, "-t", "pre_process", "simulation", "-n", str(num_ranks), "--"] + args,
        capture_output=True,
        text=True,
        check=False,
    )
    if sim.returncode != 0:
        raise common.MFCException(f"./mfc.sh run failed for {run_tag}\n{sim.stdout[-3000:]}\n{sim.stderr}")
    return cfg, run_dir


def _conservation_at_step(run_dir: str, Nt: int, cell_vol: float, cons_vars, num_ranks: int, cell_count: int) -> dict:
    """Per-variable |∫q(T) - ∫q(0)| / |∫q(0)|."""
    out = {}
    for name, idx in cons_vars:
        s0 = float(np.sum(_read_field(run_dir, 0, idx, num_ranks, cell_count))) * cell_vol
        sT = float(np.sum(_read_field(run_dir, Nt, idx, num_ranks, cell_count))) * cell_vol
        out[name] = abs(sT - s0) / (abs(s0) + 1e-300)
    return out


def _conservation_lines(history: typing.List[dict], cons_vars) -> typing.Tuple[bool, typing.List[str]]:
    lines = [f"\n  Conservation (need rel. error < {CONS_TOL:.0e}):"]
    passed = True
    for name, _ in cons_vars:
        max_err = max(c[name] for c in history)
        ok = max_err < CONS_TOL
        passed = passed and ok
        lines.append(f"    {name:<14}: max = {max_err:.2e}  {'OK' if ok else 'FAIL'}")
    return passed, lines


def _table_line(values: typing.List[str], widths: typing.List[int]) -> str:
    return "  " + "  ".join(f"{v:>{w}}" for v, w in zip(values, widths))


# Runners.


def run_h_sweep(spec: ConvergenceSpec) -> typing.Tuple[bool, str]:
    """Vary N at fixed CFL.

    cell_shift > 0: T = K*h with v=1 — compare q(T) to np.roll(q(0), +K).
        Cost is O(1) in N; raw rate is p+1, displayed as scheme order p.
    cell_shift == 0: T = full period — compare q(T) to q(0). Rate = p.
    """
    is_shift = spec.cell_shift > 0
    num_ranks = 1 if is_shift else spec.num_ranks  # cell-shift reshape needs single rank
    label = "spatial order" if is_shift else "rate"
    threshold = spec.expected_order - spec.tol

    errors, hs, nts, history = [], [], [], []
    with tempfile.TemporaryDirectory() as tmpdir:
        for N in spec.resolutions:
            h = spec.domain_len / N
            cell_vol = h**spec.ndim
            cell_count = N**spec.ndim
            args = ["-N", str(N)] + spec.extra_args
            if is_shift:
                args += ["--t-end", str(spec.cell_shift * h)]

            cfg, run_dir = _run_mfc(spec.case_path, tmpdir, f"N{N}", args, num_ranks)
            Nt = int(cfg["t_step_stop"])
            q0 = _read_field(run_dir, 0, spec.primary_idx, num_ranks, cell_count)
            qT = _read_field(run_dir, Nt, spec.primary_idx, num_ranks, cell_count)
            ref = q0
            if is_shift:
                # Wave moves at v=+1: q(T)[i] = q(0)[i-K], so np.roll shift=+K.
                shape = (N,) * spec.ndim
                ref = np.roll(
                    q0.reshape(shape, order="F"),
                    shift=spec.cell_shift,
                    axis=tuple(range(spec.ndim)),
                ).flatten(order="F")

            errors.append(_l2_norm(qT - ref, cell_vol))
            hs.append(h)
            nts.append(Nt)
            history.append(_conservation_at_step(run_dir, Nt, cell_vol, spec.cons_vars, num_ranks, cell_count))

    offset = 1 if is_shift else 0
    widths = [6, 6, 10, 14, 13]
    lines = [
        f"  (need {label} >= {threshold:.1f})",
        "",
        _table_line(["N", "Nt", "dx", "L2 error", label.replace(" ", "_")], widths),
        _table_line(["-" * w for w in widths], widths),
    ]
    for i, N in enumerate(spec.resolutions):
        if i == 0:
            r_str = "---"
        else:
            r_str = f"{_pairwise_slope(errors[i - 1], errors[i], hs[i - 1], hs[i]) - offset:.2f}"
        lines.append(_table_line([str(N), str(nts[i]), f"{hs[i]:.6f}", f"{errors[i]:.6e}", r_str], widths))

    rate_passed = True
    if len(errors) > 1:
        fitted = _fit_slope(errors, hs) - offset
        lines.append(f"\n  Fitted {label}: {fitted:.2f}  (need >= {threshold:.1f})")
        rate_passed = fitted >= threshold

    cons_passed, cons_lines = _conservation_lines(history, spec.cons_vars)
    lines += cons_lines
    return rate_passed and cons_passed, "\n".join(lines)


def run_dt_sweep(spec: ConvergenceSpec) -> typing.Tuple[bool, str]:
    """Fix N, vary CFL — measures temporal scheme order."""
    threshold = spec.expected_order - spec.tol
    h = 1.0 / spec.fixed_N

    errors, dts, nts, history = [], [], [], []
    with tempfile.TemporaryDirectory() as tmpdir:
        for cfl in spec.cfls:
            tag = f"cfl{cfl:.4f}".replace(".", "p")
            args = ["-N", str(spec.fixed_N), "--cfl", str(cfl)] + spec.extra_args
            cfg, run_dir = _run_mfc(spec.case_path, tmpdir, tag, args, spec.num_ranks)
            Nt = int(cfg["t_step_stop"])
            q0 = _read_field(run_dir, 0, spec.primary_idx, spec.num_ranks, spec.fixed_N)
            qT = _read_field(run_dir, Nt, spec.primary_idx, spec.num_ranks, spec.fixed_N)
            errors.append(_l2_norm(qT - q0, h))
            dts.append(float(cfg["dt"]))
            nts.append(Nt)
            history.append(_conservation_at_step(run_dir, Nt, h, spec.cons_vars, spec.num_ranks, spec.fixed_N))

    widths = [7, 12, 6, 14, 8]
    lines = [
        f"  N={spec.fixed_N}  (need rate >= {threshold:.1f})",
        "",
        _table_line(["CFL", "dt", "Nt", "L2 error", "rate"], widths),
        _table_line(["-" * w for w in widths], widths),
    ]
    for i, cfl in enumerate(spec.cfls):
        if i == 0:
            r_str = "---"
        else:
            r_str = f"{_pairwise_slope(errors[i - 1], errors[i], dts[i - 1], dts[i]):.2f}"
        lines.append(_table_line([f"{cfl:.3f}", f"{dts[i]:.6e}", str(nts[i]), f"{errors[i]:.6e}", r_str], widths))

    rate_passed = True
    if len(errors) > 1:
        fitted = _fit_slope(errors, dts)
        lines.append(f"\n  Fitted rate: {fitted:.2f}  (need >= {threshold:.1f})")
        rate_passed = fitted >= threshold

    cons_passed, cons_lines = _conservation_lines(history, spec.cons_vars)
    lines += cons_lines
    return rate_passed and cons_passed, "\n".join(lines)


def run_sod_l1(spec: ConvergenceSpec) -> typing.Tuple[bool, str]:
    """1D L1 self-convergence: compare each N against 2N (fine cell-averaged 2:1)."""
    threshold = spec.expected_order - spec.tol

    nts, run_dirs = [], []
    with tempfile.TemporaryDirectory() as tmpdir:
        for N in spec.resolutions:
            cfg, run_dir = _run_mfc(spec.case_path, tmpdir, f"N{N}", ["-N", str(N)] + spec.extra_args, spec.num_ranks)
            nts.append(int(cfg["t_step_stop"]))
            run_dirs.append(run_dir)

        errors, error_resolutions = [], []
        for i in range(len(spec.resolutions) - 1):
            N_c, N_f = spec.resolutions[i], spec.resolutions[i + 1]
            if N_f != 2 * N_c:
                continue
            rho_c = _read_field(run_dirs[i], nts[i], 1, spec.num_ranks, N_c)
            rho_f = _read_field(run_dirs[i + 1], nts[i + 1], 1, spec.num_ranks, N_f)
            avg = 0.5 * (rho_f[0::2] + rho_f[1::2])
            errors.append(float(np.sum(np.abs(rho_c - avg)) * (1.0 / N_c)))
            error_resolutions.append(N_c)

    hs = [1.0 / N for N in error_resolutions]
    widths = [6, 6, 14, 8]
    lines = [
        f"  (need L1 rate >= {threshold:.1f})",
        "",
        _table_line(["N", "Nt", "L1 self-err", "rate"], widths),
        _table_line(["-" * w for w in widths], widths),
    ]
    for i, N in enumerate(error_resolutions):
        if i == 0:
            r_str = "---"
        else:
            r_str = f"{_pairwise_slope(errors[i - 1], errors[i], hs[i - 1], hs[i]):.2f}"
        lines.append(_table_line([str(N), str(nts[i]), f"{errors[i]:.6e}", r_str], widths))

    if len(errors) >= 2:
        fitted = _fit_slope(errors, hs)
        lines.append(f"\n  Fitted rate: {fitted:.2f}  (need >= {threshold:.1f})")
        return fitted >= threshold, "\n".join(lines)
    if len(errors) == 1:
        rate = _pairwise_slope(errors[0], errors[0], hs[0], hs[0])
        lines.append(f"\n  Single pair rate (need >= {threshold:.1f})")
        return rate >= threshold, "\n".join(lines)
    lines.append("\n  ERROR: need >= 2 consecutive 2x-apart resolutions")
    return False, "\n".join(lines)


def _hypo_pressure_2d(run_dir: str, step: int, cell_count: int, cfg: dict) -> np.ndarray:
    """Pressure from conserved fields for the 2-fluid 2D hypoelastic layout.

    Layout: alpha_rho(1:2), rho*u/rho*v(3:4), E(5), alpha(6:7),
    rho*tau_xx/xy/yy(8:10). Inverts the stiffened-gas EOS with the hypoelastic
    strain energy E_e = sum(tau_c^2)/(4G) per volume, shear component doubled
    (mirrors s_compute_pressure in m_variables_conversion.fpp). The caller
    checks p(step 0) against the analytic IC so a layout or EOS drift fails
    loudly instead of silently mismeasuring.
    """
    f = {i: _read_field(run_dir, step, i, 1, cell_count) for i in (1, 2, 3, 4, 5, 8, 9, 10)}
    gamma_coef = float(cfg["fluid_pp(1)%gamma"])  # 1/(gamma - 1); identical fluids
    G = float(cfg["fluid_pp(1)%G"])
    rho = f[1] + f[2]
    dyn_p = 0.5 * (f[3] ** 2 + f[4] ** 2) / rho
    E_e = ((f[8] / rho) ** 2 + 2.0 * (f[9] / rho) ** 2 + (f[10] / rho) ** 2) / (4.0 * G)
    return (f[5] - dyn_p - E_e) / gamma_coef


def run_amp_sweep(spec: ConvergenceSpec) -> typing.Tuple[bool, str]:
    """Fix the grid, sweep the IC tau_xy jump amplitude A; fit response order.

    The tau_xy jump launches shear waves. Measure the baseline-subtracted
    (A = 0 run) pressure response after one step as Linf over the
    interface-adjacent cells. HLLD pairs the same tangential double-star state
    in its momentum and energy fluxes, cancelling the velocity-linear mismatch:
    order 2 in A. HLLC weights them differently: order 1 (the nonzero uniform
    tangential velocity in the case is what exposes it). Asserted two-sided so
    the HLLC control also guards the case's discriminating power.
    """
    errors, tags = [], []
    baseline = None
    with tempfile.TemporaryDirectory() as tmpdir:
        for amp in [0.0] + list(spec.amps):
            tag = f"amp{amp:.4e}".replace(".", "p").replace("-", "m").replace("+", "")
            cfg, run_dir = _run_mfc(spec.case_path, tmpdir, tag, ["--amp", str(amp)] + spec.extra_args, 1)
            Nt = int(cfg["t_step_stop"])
            mx, my = int(cfg["m"]) + 1, int(cfg["n"]) + 1
            p_start = _hypo_pressure_2d(run_dir, 0, mx * my, cfg)
            p_end = _hypo_pressure_2d(run_dir, Nt, mx * my, cfg)
            p_ic = float(cfg["patch_icpp(1)%pres"])
            if np.max(np.abs(p_start - p_ic)) > 1e-8 * abs(p_ic):
                raise common.MFCException(f"{tag}: step-0 pressure differs from IC p = {p_ic} — conserved-layout or EOS drift")
            if not (np.isfinite(p_end).all() and np.min(p_end) > 0.0):
                raise common.MFCException(f"{tag}: nonfinite or nonpositive pressure after {Nt} step(s)")
            resp = (p_end - p_start).reshape((mx, my), order="F")
            if amp == 0.0:
                baseline = resp
                continue
            # Interface-adjacent columns: the contact sits at x = 0.5.
            x_cc = (np.arange(mx) + 0.5) / mx
            mask = np.abs(x_cc - 0.5) <= 1.01 / mx
            errors.append(float(np.max(np.abs((resp - baseline)[mask, :]))))
            tags.append(amp)

    widths = [12, 14, 8]
    lines = [
        f"  (need |fitted order - {spec.expected_order:.1f}| <= {spec.tol:.1f})",
        "",
        _table_line(["amplitude", "interface Linf", "order"], widths),
        _table_line(["-" * w for w in widths], widths),
    ]
    for i, amp in enumerate(tags):
        r_str = "---" if i == 0 else f"{_pairwise_slope(errors[i - 1], errors[i], tags[i - 1], amp):.2f}"
        lines.append(_table_line([f"{amp:.3e}", f"{errors[i]:.6e}", r_str], widths))

    if min(errors) <= 0.0:
        lines.append("\n  ERROR: zero response — case no longer perturbs the solution")
        return False, "\n".join(lines)
    fitted = _fit_slope(errors, tags)
    passed = abs(fitted - spec.expected_order) <= spec.tol
    lines.append(f"\n  Fitted amplitude order: {fitted:.3f}  (need {spec.expected_order:.1f} +/- {spec.tol:.1f})")
    return passed, "\n".join(lines)


def _mg_params(cfg: dict):
    return tuple(float(cfg[f"fluid_pp(1)%mg_{k}"]) for k in ("rho0", "c0", "s", "gruneisen"))


def _worst(errors) -> float:
    """max() drops NaN; a NaN error must fail the comparison, and NaN <= tol does."""
    errors = list(errors)
    return math.nan if any(math.isnan(e) for e in errors) else max(errors)


def run_mg_wave_speed(spec: ConvergenceSpec) -> typing.Tuple[bool, str]:
    """Sweep N; the measured speed of a small acoustic pulse must match the analytic Mie-Gruneisen c.

    The derivative term dPi/drho enters the sound speed but not the pressure, so a pulse is the one
    observable that isolates it: without that term the speed is off by tens of percent. The centroid of
    drho moves at c up to the finite-amplitude correction O(drho/rho), so the check is absolute, not a rate.
    """
    errors = []
    with tempfile.TemporaryDirectory() as tmpdir:
        for N in spec.resolutions:
            cfg, run_dir = _run_mfc(spec.case_path, tmpdir, f"N{N}", ["-N", str(N)] + spec.extra_args, 1)
            rho0, c0, s, gruneisen = _mg_params(cfg)
            gruneisen_a = float(cfg.get("fluid_pp(1)%mg_gruneisen_a", 0.0))
            p0 = float(cfg["patch_icpp(1)%pres"])
            c_exact = eos.sound_speed(rho0, p0, *eos.eos_coefficients(rho0, rho0, c0, s, gruneisen, gruneisen_a))
            Nt = int(cfg["t_step_stop"])
            T = Nt * float(cfg["dt"])
            x_cc = (np.arange(N) + 0.5) / N
            centroids = []
            for step in (0, Nt):
                drho = _read_field(run_dir, step, 1, 1, N) - rho0
                if drho.max() <= 0.0:
                    raise common.MFCException(f"N={N}: no density excess at step {step}; the pulse patch did not take")
                if drho[-1] > 0.01 * drho.max():
                    raise common.MFCException(f"N={N}: pulse reached the boundary after step {step}")
                centroids.append(float(np.sum(x_cc * drho) / np.sum(drho)))
            errors.append(abs((centroids[1] - centroids[0]) / T - c_exact) / c_exact)
    widths = [6, 16]
    lines = [
        f"  analytic c = {c_exact:.6f}  (need every relative error <= {spec.tol:.1e})",
        "",
        _table_line(["N", "rel. speed err"], widths),
        _table_line(["-" * w for w in widths], widths),
    ]
    for i, N in enumerate(spec.resolutions):
        lines.append(_table_line([str(N), f"{errors[i]:.4e}"], widths))
    lines.append(f"\n  Worst relative error: {_worst(errors):.4e}")
    return _worst(errors) <= spec.tol, "\n".join(lines)


def run_mg_hugoniot(spec: ConvergenceSpec) -> typing.Tuple[bool, str]:
    """Sweep the closing speed U of a symmetric impact; shock speed and plateau density must sit on the Hugoniot.

    The shock state is set by the jump conditions with the full EOS, so it lands on u_s = c0 + s u_p
    only if p_ref and e_ref are the curve the parameters describe. The front position comes from the
    integral of the density excess, which is sub-cell accurate.
    """
    rows = []
    with tempfile.TemporaryDirectory() as tmpdir:
        for U in spec.amps:
            tag = f"U{U:.3f}".replace(".", "p")
            cfg, run_dir = _run_mfc(spec.case_path, tmpdir, tag, ["--U", str(U)] + spec.extra_args, 1)
            rho0, c0, s, gruneisen = _mg_params(cfg)
            s2, s3 = (float(cfg.get(f"fluid_pp(1)%mg_{k}", 0.0)) for k in ("s2", "s3"))
            N, Nt = int(cfg["m"]) + 1, int(cfg["t_step_stop"])
            T = Nt * float(cfg["dt"])
            rho = _read_field(run_dir, Nt, 1, 1, N)
            x_cc = (np.arange(N) + 0.5) / N
            rho_s = float(np.median(rho[np.abs(x_cc - 0.5) < 0.02]))
            x_s = 0.5 + float(np.sum((rho[x_cc > 0.5] - rho0)) / N) / (rho_s - rho0)
            u_s, rho_h = eos.hugoniot_state(0.5 * U, rho0, c0, s, s2, s3)
            rows.append((U, (x_s - 0.5) / T, u_s - 0.5 * U, rho_s, rho_h))
    widths = [7, 11, 11, 11, 11]
    lines = [
        f"  (need every relative error <= {spec.tol:.3f})",
        "",
        _table_line(["U", "D measured", "D Hugoniot", "rho_s meas.", "rho_s Hug."], widths),
        _table_line(["-" * w for w in widths], widths),
    ]
    for U, d_m, d_h, r_m, r_h in rows:
        lines.append(_table_line([f"{U:.3f}", f"{d_m:.5f}", f"{d_h:.5f}", f"{r_m:.5f}", f"{r_h:.5f}"], widths))
    worst = _worst(e for _, d_m, d_h, r_m, r_h in rows for e in (abs(d_m - d_h) / d_h, abs(r_m - r_h) / r_h))
    lines.append(f"\n  Worst relative error: {worst:.4e}")
    return worst <= spec.tol, "\n".join(lines)


def _reference(cfg):
    """The reference curve and Gruneisen coefficient of fluid 1 from a case dict, by family."""
    if cfg["fluid_pp(1)%eos"] in ("jwl", 4):
        p = [float(cfg[f"fluid_pp(1)%jwl_{k}"]) for k in ("rho0", "a", "b", "r1", "r2")]
        return (lambda r: eos.jwl_reference(r, *p)), float(cfg["fluid_pp(1)%jwl_omega"])
    p = [float(cfg[f"fluid_pp(1)%vinet_{k}"]) for k in ("rho0", "k0", "k0p")]
    return (lambda r: eos.vinet_reference(r, *p)), float(cfg["fluid_pp(1)%vinet_gruneisen"])


def run_isentropic_release(spec: ConvergenceSpec) -> typing.Tuple[bool, str]:
    """Sweep N; a released fluid whose reference curve is an isentrope must lie on the closed-form isentrope
    through its initial state.

    Left of the contact every cell keeps the left state's entropy, so its (rho, p) must satisfy
    p = p_ref(rho) + C (rho/rho0)^(1 + Gamma_G) with C fixed by (rho0, p0). Pressure is recovered from
    the conserved energy with the same coefficients the solver uses; the reference curve enters both.
    """
    errors = []
    with tempfile.TemporaryDirectory() as tmpdir:
        for N in spec.resolutions:
            cfg, run_dir = _run_mfc(spec.case_path, tmpdir, f"N{N}", ["-N", str(N)] + spec.extra_args, 1)
            reference, gruneisen = _reference(cfg)
            rho0, p0 = float(cfg["patch_icpp(1)%alpha_rho(1)"]), float(cfg["patch_icpp(1)%pres"])
            Nt = int(cfg["t_step_stop"])
            rho, mom, E = (_read_field(run_dir, Nt, k, 1, N) for k in (1, 2, 3))
            x_cc = (np.arange(N) + 0.5) / N
            sel = (x_cc < 0.45) & (rho < 0.98 * rho0)  # the fan and the left star state, clear of the contact
            if sel.sum() < 4:
                raise common.MFCException(f"N={N}: only {int(sel.sum())} released cells left of the contact")
            devs = []
            for r, m_, e_tot in zip(rho[sel], mom[sel], E[sel]):
                gamma, pi, _, _ = eos.coefficients_from_curve(r, reference(r), gruneisen)
                p = (e_tot - 0.5 * m_**2 / r - pi) / gamma
                p_s = eos.reference_isentrope(reference, gruneisen, r, rho0, p0)
                devs.append(abs(p - p_s) / p_s)
            errors.append(_worst(devs))
    widths = [6, 18]
    lines = [f"  (need every relative error <= {spec.tol:.1e})", "", _table_line(["N", "worst |p - p_s|/p_s"], widths), _table_line(["-" * w for w in widths], widths)]
    for N, err in zip(spec.resolutions, errors):
        lines.append(_table_line([str(N), f"{err:.4e}"], widths))
    lines.append(f"\n  Worst relative error: {_worst(errors):.4e}")
    return _worst(errors) <= spec.tol, "\n".join(lines)


# Entry point used by test.py.


def _write_case(tmpdir: str, spec: ConvergenceSpec, params: dict) -> str:
    """tmpdir/case.json for params, with spec.files beside it."""
    for rel, text in spec.files.items():
        os.makedirs(os.path.dirname(os.path.join(tmpdir, rel)), exist_ok=True)
        common.file_write(os.path.join(tmpdir, rel), text)
    case = os.path.join(tmpdir, "case.json")
    common.file_write(case, json.dumps(params))
    return case


def _run_case(spec: ConvergenceSpec, params: dict, tmpdir: str) -> None:
    """Run params (serial I/O) in tmpdir on spec.num_ranks ranks."""
    case = _write_case(tmpdir, spec, {**params, "parallel_io": "F"})
    run = subprocess.run([MFC, "run", case, "-t", "pre_process", "simulation", "-n", str(spec.num_ranks)] + list(ARG("--") or []), capture_output=True, text=True, check=False)
    if run.returncode != 0:
        raise common.MFCException(f"./mfc.sh run failed\n{run.stdout[-3000:]}\n{run.stderr}")


def _saves(params: dict) -> typing.List[int]:
    return list(range(0, int(params["t_step_stop"]) + 1, int(params["t_step_save"])))


def run_amr_check(spec: ConvergenceSpec) -> typing.Tuple[bool, str]:
    """./mfc.sh amr_check on spec.params, applied over the case file spec.case_path if one is named: the block core must match
    the uniform fine-grid run within spec.tol."""
    params = spec.params
    if spec.case_path:
        params = {**json.loads(common.get_py_program_output(spec.case_path, ["--mfc", "{}"])[0]), **params}
    with tempfile.TemporaryDirectory() as tmpdir:
        case = _write_case(tmpdir, spec, params)
        # the arguments after the test command's "--" (e.g. -c <computer>) reach the inner runs, as for every other test, behind the
        # case's own run arguments (a second "--" would hide them)
        extra = spec.extra_args + ([] if "--" in spec.extra_args or not ARG("--") else ["--"]) + list(ARG("--") or [])
        run = subprocess.run([MFC, "amr_check", case, "--tol", str(spec.tol)] + extra, capture_output=True, text=True, check=False)
    return run.returncode == 0, run.stdout[-3000:] + run.stderr[-1000:]


def _cyl_weights(run_dir: str, num_ranks: int) -> np.ndarray:
    """Per-cell r dr (2D) or r dr dtheta (3D) of a cylindrical run (the volume the cylindrical flux form conserves), all ranks in
    rank order."""
    out = []
    for rank in range(num_ranks):
        d0 = os.path.join(run_dir, "p_all", f"p{rank}", "0")
        xcb, ycb = (_read_record(os.path.join(d0, f"{d}_cb.dat")) for d in "xy")
        rdr = 0.5 * (ycb[1:] ** 2 - ycb[:-1] ** 2)
        if os.path.exists(os.path.join(d0, "z_cb.dat")):
            dth = np.diff(_read_record(os.path.join(d0, "z_cb.dat")))
            out.append(np.einsum("k,j,i->kji", dth, rdr, np.ones(len(xcb) - 1)).ravel())
        else:
            out.append(np.tile(rdr, (len(xcb) - 1, 1)).T.ravel())
    return np.concatenate(out)


def run_amr_conservation(spec: ConvergenceSpec) -> typing.Tuple[bool, str]:
    """Run spec.params on spec.num_ranks ranks: each total in spec.cons_vars may drift by at most spec.tol of its total |q| from the
    first save after step 0 (step 0 is pre_process's level-0 data, before the fresh blocks are restricted onto it)."""
    params = {**spec.params, "parallel_io": "F"}
    cells = (int(params["m"]) + 1) * (int(params.get("n", 0)) + 1) * (int(params.get("p", 0)) + 1)
    saves = list(range(int(params["t_step_save"]), int(params["t_step_stop"]) + 1, int(params["t_step_save"])))
    lines, passed = [], True
    with tempfile.TemporaryDirectory() as tmpdir:
        case = os.path.join(tmpdir, "case.json")
        common.file_write(case, json.dumps(params))
        run = subprocess.run([MFC, "run", case, "-t", "pre_process", "simulation", "-n", str(spec.num_ranks)] + list(ARG("--") or []), capture_output=True, text=True, check=False)
        if run.returncode != 0:
            raise common.MFCException(f"./mfc.sh run failed\n{run.stdout[-3000:]}\n{run.stderr}")
        w = _cyl_weights(tmpdir, spec.num_ranks) if params.get("cyl_coord") == "T" else 1.0
        for name, idx in spec.cons_vars:
            q = [w * _read_field(tmpdir, s, idx, spec.num_ranks, cells) for s in saves]
            drift = max(abs(float(np.sum(a)) - float(np.sum(q[0]))) for a in q[1:]) / max(float(np.sum(np.abs(q[0]))), 1e-300)
            passed = passed and drift <= spec.tol
            lines.append(f"  {name:<12}: drift {drift:.2e} of the total |q| (need <= {spec.tol:.2g})  {'OK' if drift <= spec.tol else 'FAIL'}")
    return passed, "\n".join(lines) + "\n"


def run_amr_uniform(spec: ConvergenceSpec) -> typing.Tuple[bool, str]:
    """Run spec.params (a uniform state) on one rank: at every save each conserved variable, on level 0 and on every block cell,
    must stay within spec.tol of its initial value (relative to the largest |q|, floored at 1)."""
    from ..viz.reader import read_amr_restart  # pylint: disable=import-outside-toplevel

    params = {**spec.params, "parallel_io": "F"}
    with tempfile.TemporaryDirectory() as tmpdir:
        _run_case(spec, params, tmpdir)
        worst, nblk = 0.0, 0
        q_init = None
        for s in _saves(params)[1:]:
            q0, blocks = read_amr_restart(tmpdir, s)
            if q_init is None:  # step 0 holds level 0 only
                q_init = np.array([_read_record(os.path.join(tmpdir, "p_all", "p0", "0", f"q_cons_vf{i}.dat")) for i in range(1, len(q0) + 1)])
                init = q_init[:, :1]
                worst = float(np.max(np.abs(q_init - init) / np.maximum(np.abs(init), 1.0)))  # the case must start uniform
            cells = [q0] + [b.q.reshape(b.q.shape[0], -1) for b in blocks]
            nblk = max(nblk, len(blocks))
            worst = max([worst] + [float(np.max(np.abs(c - init) / np.maximum(np.abs(init), 1.0))) for c in cells])
    passed = worst <= spec.tol and nblk > 0
    return passed, f"  max |q - q(0)| over level 0 and {nblk} block(s): {worst:.2e} (need <= {spec.tol:.0e})  {'OK' if passed else 'FAIL'}\n"


def _beta_integral(run_dir: str, step: int, cell_area: float) -> float:
    """Integral of the Lagrangian void fraction over level 0 (D/beta files hold 1 - beta), all ranks."""
    total = 0.0
    for path in glob.glob(os.path.join(run_dir, "D", f"beta.*.*.{step:06d}.dat")):
        with open(path) as f:
            total += sum(1.0 - float(line.split()[-1]) for line in f if line.strip())
    return total * cell_area


def run_lag_beta_integral(spec: ConvergenceSpec) -> typing.Tuple[bool, str]:
    """spec.params (a bubble cloud across a static block's faces) against the same case without AMR: at every save the
    integral of beta dV must agree within spec.tol, relative (the kernels' quadrature error)."""
    params = spec.params
    area = 1.0 / ((int(params["m"]) + 1) * (int(params["n"]) + 1))
    lines, worst = [], 0.0
    with tempfile.TemporaryDirectory() as tmpdir:
        dirs = {name: os.path.join(tmpdir, name) for name in ("amr", "uniform")}
        _run_case(spec, params, dirs["amr"])
        _run_case(spec, {k: v for k, v in params.items() if not k.startswith("amr")}, dirs["uniform"])
        for s in _saves(params):
            a, u = (_beta_integral(dirs[name], s, area) for name in ("amr", "uniform"))
            rel = abs(a - u) / max(abs(u), 1e-300)
            worst = max(worst, rel)
            lines.append(f"  step {s:4d}: beta dV amr {a:.10e}  uniform {u:.10e}  rel. diff {rel:.2e}")
    passed = worst <= spec.tol
    lines.append(f"  worst {worst:.2e} (need <= {spec.tol:.2g})  {'OK' if passed else 'FAIL'}")
    return passed, "\n".join(lines) + "\n"


def _axisym_field(run_dir: str, name: str, step: int) -> typing.Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """x_cc, r_cc, dr and the value of the 1-rank 2D text field D/<name>.*.00.<step>.dat (rows x_cb, y_cb, value; r from 0)."""
    path = glob.glob(os.path.join(run_dir, "D", f"{name}.00.{step:06d}.dat"))[0]
    a = np.loadtxt(path)
    xcb, ycb = np.unique(a[:, 0]), np.unique(a[:, 1])
    xlo = np.concatenate(([2 * xcb[0] - xcb[1]], xcb[:-1])) if len(xcb) > 1 else xcb
    ylo = np.concatenate(([0.0], ycb[:-1]))
    ix, iy = np.searchsorted(xcb, a[:, 0]), np.searchsorted(ycb, a[:, 1])
    return 0.5 * (xcb + xlo)[ix], 0.5 * (ycb + ylo)[iy], (ycb - ylo)[iy], a[:, 2]


def run_lag_axisym(spec: ConvergenceSpec) -> typing.Tuple[bool, str]:
    """2D axisymmetric Lagrangian bubbles (spec.files, at distinct x) at rest in a uniform liquid with a uniform u_r, one Euler
    step of spec.params. The smeared void volume, beta 2 pi r dr dx summed over x within 0.3 of each bubble, must be its
    4/3 pi R^3 within spec.tol; and the energy that two-way coupling adds over one-way, at the beta peak of the first bubble
    (off the axis), must be -beta/(1 - beta) div(p u) = -beta/(1 - beta) p u_r / r within 1e-2 (d(p u_r)/dr alone is zero)."""
    params = {**spec.params, "time_stepper": 1, "t_step_stop": 1, "t_step_save": 1}
    rows = [list(map(float, r.split())) for r in next(iter(spec.files.values())).splitlines() if r.strip()]
    E = int(params["num_fluids"]) + 3
    lines, passed = [], True
    with tempfile.TemporaryDirectory() as tmpdir:
        dirs = {c: os.path.join(tmpdir, c) for c in ("one_way", "two_way")}
        for c, d in dirs.items():
            _run_case(spec, {**params, "lag_params%coupling": c}, d)
        x, r, dr, alphaf = _axisym_field(dirs["two_way"], "beta.*", 1)
        dx = float(np.mean(np.diff(np.unique(x))))
        beta = 1.0 - alphaf
        for b in rows:
            near = np.abs(x - b[0]) < 0.3
            ratio = float(np.sum((beta * 2 * math.pi * r * dr * dx)[near])) / (4.0 / 3.0 * math.pi * b[6] ** 3)
            ok = abs(ratio - 1.0) <= spec.tol
            passed = passed and ok
            lines.append(f"  bubble at r = {b[1]:<6}: smeared volume / V = {ratio:.5f} (need within {spec.tol:.0e} of 1)  {'OK' if ok else 'FAIL'}")
        e1, e2 = (_axisym_field(d, f"cons.{E}", 1)[3] for d in dirs.values())
        i = int(np.argmax(np.where(np.abs(x - rows[0][0]) < 0.3, beta, 0.0)))
        res = (e2[i] - e1[i]) / params["dt"]
        want = -beta[i] / (1.0 - beta[i]) * params["patch_icpp(1)%pres"] * params["patch_icpp(1)%vel(2)"] / r[i]
        rel = abs(res - want) / abs(want)
        passed = passed and rel <= 1.0e-2
        lines.append(f"  energy source at r = {r[i]:.4f}: {res:.6e}, -beta/(1-beta) p u_r/r = {want:.6e}, rel. diff {rel:.2e} (need <= 1e-02)  {'OK' if rel <= 1.0e-2 else 'FAIL'}")
    return passed, "\n".join(lines) + "\n"


def _lag_interface_velocity(run_dir: str) -> float:
    """The one bubble's dR/dt after the last step: the last row of D/lag_bubble_evol_0.dat."""
    with open(os.path.join(run_dir, "D", "lag_bubble_evol_0.dat")) as f:
        rows = [line.split() for line in f if line.strip() and not line.split()[0][0].isalpha()]
    return float(rows[-1][8])


def run_lag_axisym_pinf(spec: ConvergenceSpec) -> typing.Tuple[bool, str]:
    """2D axisymmetric, cluster_type 2: one bubble at rest at equilibrium in the cell on the axis, one Euler step of spec.params,
    whose patches 2.. set the pressure of the rows above the axis so that its 7 x 7 p_inf stencil (rows 0-3: ghost rows below
    the axis mirror rows 1-3) has the bubble cell's pressure as its volume-weighted (2 pi r dr dx) mean. At R = R0, dR/dt = 0,
    the Keller-Miksis dR/dt after one step, less that of the same case with those patches at the background pressure, is
    -dt (p_inf - p_cell) / (rho R0): the p_inf it implies must be p_cell within spec.tol of the largest |p_patch - p_cell|.
    Counting the ghost rows with their negative volumes cancelled rows 1-3, leaving row 3's pressure alone."""
    params = {**spec.params, "time_stepper": 1, "t_step_stop": 1, "t_step_save": 1}
    p1 = params["patch_icpp(1)%pres"]
    extra = range(2, int(params["num_patches"]) + 1)
    dp = max(abs(params[f"patch_icpp({j})%pres"] - p1) for j in extra)
    rho = sum(v for k, v in params.items() if k.startswith("patch_icpp(1)%alpha_rho("))
    R0 = float(next(iter(spec.files.values())).split()[6])
    with tempfile.TemporaryDirectory() as tmpdir:
        dirs = {c: os.path.join(tmpdir, c) for c in ("layered", "uniform")}
        _run_case(spec, params, dirs["layered"])
        _run_case(spec, {**params, **{f"patch_icpp({j})%pres": p1 for j in extra}}, dirs["uniform"])
        v = {c: _lag_interface_velocity(d) for c, d in dirs.items()}
    pinf = p1 - rho * R0 * (v["layered"] - v["uniform"]) / params["dt"]
    rel = abs(pinf - p1) / dp
    passed = rel <= spec.tol
    return passed, (
        f"  dR/dt after one step: layered {v['layered']:+.10e}, uniform {v['uniform']:+.10e}\n"
        f"  implied p_inf {pinf:.10f}, bubble cell p {p1}: |difference| / {dp} = {rel:.2e} (need <= {spec.tol:.2g})  {'OK' if passed else 'FAIL'}\n"
    )


def run_lag_axisym_beta_dbetadt(spec: ConvergenceSpec) -> typing.Tuple[bool, str]:
    """2D axisymmetric, cluster_type 4, two-way: one bubble (spec.files, R0 below the cell size so the kernel width is the cell's)
    growing at dR/dt in a liquid at rest at uniform pressure, one Euler step of spec.params. The only continuity source is then
    alpha_rho (dbeta/dt + [V dV/dt]), the bracket the smeared V dV/dt; dbeta/dt = (dV/dt / V) beta cell by cell, as both use
    one kernel. The smeared V dV/dt must use that kernel too: in each cell with beta above 1e-3 of its peak, [V dV/dt] /
    (dV/dt beta) must be 1 within spec.tol. beta is written after the step (R1 = R0 + dt dR/dt), so it is scaled by
    (R0/R1)^3."""
    params = {**spec.params, "time_stepper": 1, "t_step_stop": 1, "t_step_save": 1}
    row = list(map(float, next(iter(spec.files.values())).split()))
    R0, Rdot, dt = row[6], row[7], params["dt"]
    V, Vdot = 4.0 / 3.0 * math.pi * R0**3, 4.0 * math.pi * R0**2 * Rdot
    with tempfile.TemporaryDirectory() as tmpdir:
        _run_case(spec, params, tmpdir)
        q0, q1 = (_axisym_field(tmpdir, "cons.1", s)[3] for s in (0, 1))
        beta = (1.0 - _axisym_field(tmpdir, "beta.*", 1)[3]) * (R0 / (R0 + dt * Rdot)) ** 3
    src = (q1 - q0) / (dt * q0)
    near = beta > 1.0e-3 * beta.max()
    ratio = (src - Vdot / V * beta)[near] / (Vdot * beta[near])
    worst = float(np.max(np.abs(ratio - 1.0)))
    passed = worst <= spec.tol
    return passed, (
        f"  {int(near.sum())} cells: smeared V dV/dt / (dV/dt beta) in [{ratio.min():.6f}, {ratio.max():.6f}], " f"worst |. - 1| = {worst:.2e} (need <= {spec.tol:.2g})  {'OK' if passed else 'FAIL'}\n"
    )


def _write_field(run_dir: str, step: int, var_idx: int, arr: np.ndarray) -> None:
    """Overwrite the 1-rank serial record p_all/p0/<step>/q_cons_vf<var_idx>.dat with arr."""
    path = os.path.join(run_dir, "p_all", "p0", str(step), f"q_cons_vf{var_idx}.dat")
    data = np.ascontiguousarray(arr, dtype=np.float64).tobytes()
    with open(path, "wb") as f:
        f.write(struct.pack("i", len(data)) + data + struct.pack("i", len(data)))


def run_cbc_hoop(spec: ConvergenceSpec) -> typing.Tuple[bool, str]:
    """Each spec.params[tag] (1 rank, serial I/O): a cylindrical r in [y_domain%beg, y_domain%end] of uniform rho = p = 1, with
    u_r = 0.01 r written into pre_process's initial state, one forward-Euler step with a characteristic bc_y%end (-6 or -12) at
    r = R. With u_r = a r the r-derivatives of p and rho vanish and du_r/dr = a, so the boundary cell's dp/dt and drho/dt are
    the 1D LODI rate plus the hoop term -rho c^2 u_r/r (-rho u_r/r) once, within spec.tol relative; adding the hoop term in
    the CBC as well as in the geometric source doubled it (#2598 review)."""
    a = 0.01
    lines, passed = [], True
    with tempfile.TemporaryDirectory() as tmpdir:
        for idx, (tag, case_params) in enumerate(spec.params.items()):
            params = {**case_params, "parallel_io": "F", "time_stepper": 1, "t_step_start": 0, "t_step_stop": 1, "t_step_save": 1}
            run_dir = os.path.join(tmpdir, str(idx))
            os.makedirs(run_dir)
            case = _write_case(run_dir, spec, params)
            nd = 3 if int(params.get("p", 0)) > 0 else 2
            shape = (int(params.get("p", 0)) + 1, int(params["n"]) + 1, int(params["m"]) + 1)
            G = 1.0 + 1.0 / params["fluid_pp(1)%gamma"]
            r0, r1 = params["y_domain%beg"], params["y_domain%end"]
            dy = (r1 - r0) / shape[1]
            r = (r0 + dy * (np.arange(shape[1]) + 0.5))[None, :, None] * np.ones(shape)
            for target in ("pre_process", "simulation"):
                if target == "simulation":
                    rho = _read_field(run_dir, 0, 1, 1, r.size).reshape(shape)
                    _write_field(run_dir, 0, 3, (rho * a * r).ravel())  # radial momentum
                    _write_field(run_dir, 0, nd + 2, (1.0 / (G - 1.0) + 0.5 * rho * (a * r) ** 2).ravel())  # energy, p = 1
                run = subprocess.run([MFC, "run", case, "-t", target, "-n", "1"] + list(ARG("--") or []), capture_output=True, text=True, check=False)
                if run.returncode != 0:
                    raise common.MFCException(f"./mfc.sh run -t {target} failed for {tag}\n{run.stdout[-3000:]}\n{run.stderr}")
            q = {s: [_read_field(run_dir, s, i, 1, r.size).reshape(shape) for i in range(1, nd + 3)] for s in (0, 1)}
            pres = {s: (G - 1.0) * (v[-1] - 0.5 * sum(m**2 for m in v[1:-1]) / v[0]) for s, v in q.items()}
            # boundary-row rates, averaged over x (and theta)
            dp = float(np.mean((pres[1] - pres[0])[:, -1, :])) / params["dt"]
            drho = float(np.mean((q[1][0] - q[0][0])[:, -1, :])) / params["dt"]
            # reshaped frame at r = R: vel_s = -u_r, dvel_s/ds = a, dp/ds = drho/ds = 0
            R = float(r[0, -1, 0])
            c, u = math.sqrt(G), a * R
            L1 = c * a * (c + u)
            L5 = {-6: 0.0, -12: c * a * (c - u)}[int(params["bc_y%end"])]
            for name, got, lodi, hoop in (("dp/dt", dp, -0.5 * (L1 + L5), -(c**2) * u / R), ("drho/dt", drho, -0.5 * (L1 + L5) / c**2, -u / R)):
                rel = abs(got - (lodi + hoop)) / abs(lodi + hoop)
                ok = rel <= spec.tol
                passed = passed and ok
                lines.append(
                    f"  {tag:<16} {name:<8} at r = R: {got:+.6e}  LODI + hoop {lodi + hoop:+.6e}  (LODI + 2 hoop {lodi + 2 * hoop:+.6e})"
                    f"  rel. diff {rel:.2e} (need <= {spec.tol:.2g})  {'OK' if ok else 'FAIL'}"
                )
    return passed, "\n".join(lines) + "\n"


def _run_targets(case: str, targets: typing.List[str], num_ranks: int) -> None:
    run = subprocess.run([MFC, "run", case, "-t", *targets, "-n", str(num_ranks)] + list(ARG("--") or []), capture_output=True, text=True, check=False)
    if run.returncode != 0:
        raise common.MFCException(f"./mfc.sh run failed\n{run.stdout[-3000:]}\n{run.stderr}")


def _rank_record(run_dir: str, rank: int, step: int, name: str) -> np.ndarray:
    """The one record of the serial (parallel_io = F) file p_all/p<rank>/<step>/<name>.dat."""
    with open(os.path.join(run_dir, "p_all", f"p{rank}", str(step), f"{name}.dat"), "rb") as f:
        rec_len = struct.unpack("i", f.read(4))[0]
        return np.frombuffer(f.read(rec_len), dtype=np.float64).copy()


def run_cyl_wall_swirl(spec: ConvergenceSpec) -> typing.Tuple[bool, str]:
    """3D cylinder (one fluid, model_eqns 2) in solid-body rotation u_theta = A r with the balancing p = 1 + A^2 r^2 / 2, one
    Euler step of spec.params, whose bc_y%end is the wall at r = R. The flow is an exact steady state of both the Euler and the
    Navier-Stokes equations: the viscous torque per unit length on the fluid (viscous minus inviscid run), and the inviscid
    wall-ring radial momentum and density rates, must vanish within spec.tol."""
    params = {**spec.params, "time_stepper": 1, "t_step_stop": 1, "t_step_save": 1, "parallel_io": "F"}
    A, gam = 0.1, 1.0 + 1.0 / params["fluid_pp(1)%gamma"]
    shape = (int(params["p"]) + 1, int(params["n"]) + 1, int(params["m"]) + 1)
    q = {}
    with tempfile.TemporaryDirectory() as tmpdir:
        for visc in ("T", "F"):
            run_dir = os.path.join(tmpdir, visc)
            os.makedirs(run_dir)
            run = {**params, "viscous": visc} if visc == "T" else {k: v for k, v in params.items() if not k.startswith("fluid_pp(1)%Re")}
            case = _write_case(run_dir, spec, run)
            _run_targets(case, ["pre_process"], 1)
            yb = _rank_record(run_dir, 0, 0, "y_cb")
            r = np.broadcast_to((0.5 * (yb[1:] + yb[:-1]))[None, :, None], shape)
            ut, pres = A * r, 1.0 + 0.5 * A * A * r * r
            ic = [np.ones(shape), np.zeros(shape), np.zeros(shape), ut, pres / (gam - 1.0) + 0.5 * ut * ut, np.ones(shape)]
            for i, v in enumerate(ic, 1):
                data = np.ascontiguousarray(v, dtype=np.float64).tobytes()
                with open(os.path.join(run_dir, "p_all", "p0", "0", f"q_cons_vf{i}.dat"), "wb") as f:
                    f.write(struct.pack("i", len(data)) + data + struct.pack("i", len(data)))
            _run_targets(case, ["simulation"], 1)
            q[visc] = [np.array([_rank_record(run_dir, 0, s, f"q_cons_vf{i}").reshape(shape) for i in range(1, 6)]) for s in (0, 1)]
    dt = params["dt"]
    rc, dr = 0.5 * (yb[1:] + yb[:-1]), np.diff(yb)
    dvol = (rc * dr)[None, :, None] * (2.0 * math.pi / shape[0]) * ((params["x_domain%end"] - params["x_domain%beg"]) / shape[2])
    torque = float(np.sum((q["T"][1][3] - q["F"][1][3]) / dt * rc[None, :, None] * dvol)) / (params["x_domain%end"] - params["x_domain%beg"])
    rate = (q["F"][1] - q["F"][0]) / dt
    mom_r, rho = float(np.abs(rate[2][:, -1, :]).max()), float(np.abs(rate[0][:, -1, :]).max())
    ok_t, ok_p = abs(torque) <= spec.tol, max(mom_r, rho) <= spec.tol
    lines = [
        f"  viscous torque per length on the fluid: {torque:+.4e} (exact 0, need |.| <= {spec.tol:.0e})  {'OK' if ok_t else 'FAIL'}",
        f"  inviscid wall-ring max |d(rho u_r)/dt| {mom_r:.3e}, max |d rho/dt| {rho:.3e} (exact 0, need <= {spec.tol:.0e})  {'OK' if ok_p else 'FAIL'}",
    ]
    return ok_t and ok_p, "\n".join(lines) + "\n"


def run_cyl_cross_axis(spec: ConvergenceSpec) -> typing.Tuple[bool, str]:
    """3D cylinder (one fluid, model_eqns 2) holding a uniform flow U across the axis, (u_r, u_theta) = U (sin, cos)(theta) with
    uniform density and pressure, advanced spec.params["t_step_stop"] steps. The flow is an exact steady state of the Euler
    equations, and of the wedge-shaped cells too once their azimuthal faces are projected with the exact half angle: every
    conserved field must stay at its initial value within spec.tol. With the small-angle metric r*dtheta the momentum residual
    is O(dtheta^2/r), O(1) at the axis."""
    params = {**spec.params, "parallel_io": "F"}
    U, gam = 1.5, 1.0 + 1.0 / params["fluid_pp(1)%gamma"]
    shape = (int(params["p"]) + 1, int(params["n"]) + 1, int(params["m"]) + 1)
    last = int(params["t_step_stop"])
    with tempfile.TemporaryDirectory() as tmpdir:
        case = _write_case(tmpdir, spec, params)
        _run_targets(case, ["pre_process"], 1)
        zb = _rank_record(tmpdir, 0, 0, "z_cb")
        th = np.broadcast_to((0.5 * (zb[1:] + zb[:-1]))[:, None, None], shape)
        ic = [np.ones(shape), np.zeros(shape), U * np.sin(th), U * np.cos(th), np.full(shape, 1.0 / (gam - 1.0) + 0.5 * U * U), np.ones(shape)]
        for i, v in enumerate(ic, 1):
            _write_field(tmpdir, 0, i, v)
        _run_targets(case, ["simulation"], 1)
        q = [np.array([_rank_record(tmpdir, 0, s, f"q_cons_vf{i}").reshape(shape) for i in range(1, 6)]) for s in (0, last)]
    names = ("rho", "rho u_x", "rho u_r", "rho u_theta", "E")
    dev = [float(np.abs(q[1][i] - q[0][i]).max()) for i in range(5)]
    passed = bool(np.isfinite(q[1]).all()) and max(dev) <= spec.tol
    lines = [f"  uniform flow U = {U} across the axis after {last} steps: max change " + ", ".join(f"{n} {d:.2e}" for n, d in zip(names, dev))]
    lines.append(f"  (exact 0, need <= {spec.tol:.0e})  {'OK' if passed else 'FAIL'}")
    return passed, "\n".join(lines) + "\n"


def run_amr_cyl_cross_axis(spec: ConvergenceSpec) -> typing.Tuple[bool, str]:
    """run_cyl_cross_axis under AMR (one fluid, a block spanning the azimuth): the uniform flow U across the axis must stay within
    spec.tol at every save, on level 0 (every conserved field at its initial value) and on every block cell (density, axial
    momentum, energy and the magnitude of the (r, theta) momentum, whose two components turn with the block's own theta).
    The transfers between levels treat that momentum pair as a vector, and the fine fluxes on a block's radial faces are matched
    to the chord of the parent face; otherwise the error is O(dtheta^2)."""
    from ..viz.reader import read_amr_restart  # pylint: disable=import-outside-toplevel

    params = {**spec.params, "parallel_io": "F"}
    U, gam = 1.5, 1.0 + 1.0 / params["fluid_pp(1)%gamma"]
    shape = (int(params["p"]) + 1, int(params["n"]) + 1, int(params["m"]) + 1)
    E = 1.0 / (gam - 1.0) + 0.5 * U * U
    with tempfile.TemporaryDirectory() as tmpdir:
        case = _write_case(tmpdir, spec, params)
        _run_targets(case, ["pre_process"], 1)
        zb = _rank_record(tmpdir, 0, 0, "z_cb")
        th = np.broadcast_to((0.5 * (zb[1:] + zb[:-1]))[:, None, None], shape)
        ic = [np.ones(shape), np.zeros(shape), U * np.sin(th), U * np.cos(th), np.full(shape, E), np.ones(shape)]
        for i, v in enumerate(ic, 1):
            _write_field(tmpdir, 0, i, v)
        _run_targets(case, ["simulation"], 1)
        q_init = np.array([v.ravel() for v in ic[:5]])
        worst0, worstb, nblk = 0.0, 0.0, 0
        for s in _saves(params)[1:]:
            q0, blocks = read_amr_restart(tmpdir, s)
            worst0 = max(worst0, float(np.max(np.abs(np.asarray(q0)[:5].reshape(5, -1) - q_init))))
            nblk = max(nblk, len(blocks))
            for b in blocks:
                q = b.q.reshape(b.q.shape[0], -1)
                dev = [q[0] - 1.0, q[1], np.sqrt(q[2] ** 2 + q[3] ** 2) - U, q[4] - E]
                worstb = max([worstb] + [float(np.max(np.abs(d))) for d in dev])
    passed = bool(np.isfinite([worst0, worstb]).all()) and max(worst0, worstb) <= spec.tol and nblk > 0
    out = f"  uniform flow U = {U} across the axis: max change on level 0 {worst0:.2e}, on {nblk} block(s) {worstb:.2e}"
    return passed, out + f" (exact 0, need <= {spec.tol:.0e})  {'OK' if passed else 'FAIL'}\n"


def run_amr_cyl_axisym(spec: ConvergenceSpec) -> typing.Tuple[bool, str]:
    """3D cylindrical AMR (one fluid, a block spanning the azimuth) from an axisymmetric state with radial and swirl momentum that
    vary in x and r: at every save, every conserved field must be the same around each ring within spec.tol, on level 0 and on
    every block. The transfers of the (r, theta) momentum pair between levels keep a pair that does not vary around the ring;
    mapping the pair between a parent and its children by the full turn of the basis does not (it leaves O(dtheta^2), and a
    theta momentum of alternating sign on the children)."""
    from ..viz.reader import read_amr_restart  # pylint: disable=import-outside-toplevel

    params = {**spec.params, "parallel_io": "F"}
    gam = 1.0 + 1.0 / params["fluid_pp(1)%gamma"]
    shape = (int(params["p"]) + 1, int(params["n"]) + 1, int(params["m"]) + 1)
    with tempfile.TemporaryDirectory() as tmpdir:
        case = _write_case(tmpdir, spec, params)
        _run_targets(case, ["pre_process"], 1)
        xb, yb = (_rank_record(tmpdir, 0, 0, f"{d}_cb") for d in "xy")
        x = np.broadcast_to((0.5 * (xb[1:] + xb[:-1]))[None, None, :], shape)
        r = np.broadcast_to((0.5 * (yb[1:] + yb[:-1]))[None, :, None], shape)
        kx, kr = 2.0 * math.pi / (xb[-1] - xb[0]), math.pi / yb[-1]
        ur, ut = 0.3 * np.sin(kr * r) * np.cos(kx * (x - xb[0])), 0.4 * np.sin(kr * r)
        ic = [np.ones(shape), np.zeros(shape), ur, ut, 1.0 / (gam - 1.0) + 0.5 * (ur**2 + ut**2), np.ones(shape)]
        for i, v in enumerate(ic, 1):
            _write_field(tmpdir, 0, i, v)
        _run_targets(case, ["simulation"], 1)
        worst0, worstb, nblk = 0.0, 0.0, 0
        for s in _saves(params)[1:]:
            q0, blocks = read_amr_restart(tmpdir, s)
            q = np.asarray(q0)[:5].reshape((5,) + shape)
            worst0 = max(worst0, float(np.max(np.abs(q - q.mean(axis=1, keepdims=True)))))
            nblk = max(nblk, len(blocks))
            for b in blocks:
                q = np.asarray(b.q)[:5]  # (field, x, r, theta)
                worstb = max(worstb, float(np.max(np.abs(q - q.mean(axis=3, keepdims=True)))))
    passed = bool(np.isfinite([worst0, worstb]).all()) and max(worst0, worstb) <= spec.tol and nblk > 0
    out = f"  axisymmetric radial and swirl flow: max variation around a ring on level 0 {worst0:.2e}, on {nblk} block(s) {worstb:.2e}"
    return passed, out + f" (exact 0, need <= {spec.tol:.0e})  {'OK' if passed else 'FAIL'}\n"


def run_patch_bc_cells(spec: ConvergenceSpec) -> typing.Tuple[bool, str]:
    """pre_process of spec.params (3D cylindrical, serial I/O, 1 rank) with circle patch_bc on the x faces and on r = R: the
    face cells each patch tags must be those whose centre lies in the disk, (y, z) = r (sin theta, cos theta) on an x face and
    (x, R (theta - theta_c)) on r = R, with theta - theta_c wrapped to [-pi, pi)."""
    params = {**spec.params, "parallel_io": "F"}
    with tempfile.TemporaryDirectory() as tmpdir:
        _run_targets(_write_case(tmpdir, spec, params), ["pre_process"], 1)
        xb, yb, zb = (_rank_record(tmpdir, 0, 0, f"{d}_cb") for d in "xyz")
        recs = []
        with open(os.path.join(tmpdir, "p_all", "p0", "0", "bc_type.dat"), "rb") as f:
            while head := f.read(4):
                rec_len = struct.unpack("i", head)[0]
                recs.append(np.frombuffer(f.read(rec_len), dtype=np.int32).copy())
                f.read(4)
    x, r, th = (0.5 * (b[1:] + b[:-1]) for b in (xb, yb, zb))
    lines, passed = [], True
    for i in range(1, int(params["num_bc_patches"]) + 1):
        pb = {k.split("%", 1)[1]: v for k, v in params.items() if k.startswith(f"patch_bc({i})%")}
        c, rad, loc = [pb.get(f"centroid({d})", 0.0) for d in (1, 2, 3)], pb["radius"], (pb["loc"] + 1) // 2
        if pb["dir"] == 1:
            face = recs[loc].reshape(th.size, r.size)
            R2, T2 = np.meshgrid(r, th)
            want = (R2 * np.sin(T2) - c[1]) ** 2 + (R2 * np.cos(T2) - c[2]) ** 2 <= rad**2
        else:
            face = recs[2 + loc].reshape(th.size, -1)
            pad = (face.shape[1] - x.size) // 2
            face = face[:, pad : pad + x.size]
            X2, T2 = np.meshgrid(x, th)
            want = (X2 - c[0]) ** 2 + (yb[-1] * (np.mod(T2 - c[2] + math.pi, 2 * math.pi) - math.pi)) ** 2 <= rad**2
        got = face == pb["type"]
        ok = bool(np.array_equal(got, want))
        passed = passed and ok
        lines.append(f"  patch_bc({i}) (dir {pb['dir']}, loc {pb['loc']}): {int(got.sum())} cells tagged, {int(want.sum())} in the disk, {int((got != want).sum())} differ  {'OK' if ok else 'FAIL'}")
    return passed, "\n".join(lines) + "\n"


def _assemble_2d(run_dir: str, num_ranks: int, step: int, num_vars: int) -> typing.Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Global x_cb, y_cb and the conserved fields (vars, y, x) of a 2D serial-I/O run, placed by each rank's own grid."""
    xs, ys = {}, {}
    blocks = []
    for rank in range(num_ranks):
        xb, yb = (_rank_record(run_dir, rank, step, f"{d}_cb") for d in "xy")
        q = np.array([_rank_record(run_dir, rank, step, f"q_cons_vf{i}").reshape(yb.size - 1, xb.size - 1) for i in range(1, num_vars + 1)])
        xs.update(zip(np.round(xb, 12), xb))
        ys.update(zip(np.round(yb, 12), yb))
        blocks.append((xb, yb, q))
    xg, yg = np.array([xs[k] for k in sorted(xs)]), np.array([ys[k] for k in sorted(ys)])
    out = np.full((num_vars, yg.size - 1, xg.size - 1), np.nan)
    for xb, yb, q in blocks:
        i, j = int(np.argmin(np.abs(xg - xb[0]))), int(np.argmin(np.abs(yg - yb[0])))
        out[:, j : j + yb.size - 1, i : i + xb.size - 1] = q
    return xg, yg, out


def run_rank_invariance(spec: ConvergenceSpec) -> typing.Tuple[bool, str]:
    """spec.params (2D) on 1 rank and on spec.num_ranks ranks with serial I/O (each rank builds its own grid): the cell
    boundaries and the conserved fields at the last save must agree within spec.tol, relative."""
    params = {**spec.params, "parallel_io": "F"}
    nv = int(params["num_fluids"]) + 4 if int(params["model_eqns"]) == 2 else 4
    res = {}
    with tempfile.TemporaryDirectory() as tmpdir:
        for ranks in (1, spec.num_ranks):
            run_dir = os.path.join(tmpdir, str(ranks))
            os.makedirs(run_dir)
            _run_targets(_write_case(run_dir, spec, params), ["pre_process", "simulation"], ranks)
            res[ranks] = _assemble_2d(run_dir, ranks, int(params["t_step_stop"]), nv)
    lines, worst = [], 0.0
    for name, a, b in zip(("x_cb", "y_cb", "q"), res[1], res[spec.num_ranks]):
        rel = float(np.max(np.abs(a - b)) / max(float(np.max(np.abs(a))), 1e-300)) if a.shape == b.shape else math.inf
        rel = rel if math.isfinite(rel) else math.inf  # a gap between the ranks' grids leaves NaN cells
        worst = max(worst, rel)
        lines.append(f"  {name:<5}: 1 vs {spec.num_ranks} ranks max relative difference {rel:.2e}")
    passed = worst <= spec.tol
    lines.append(f"  worst {worst:.2e} (need <= {spec.tol:.2g})  {'OK' if passed else 'FAIL'}")
    return passed, "\n".join(lines) + "\n"


def run_lag_momentum(spec: ConvergenceSpec) -> typing.Tuple[bool, str]:
    """spec.params (particles across a static block's faces, in a periodic gas): the x momentum of the gas (level 0, which
    holds the restricted blocks) plus the particles' may drift by at most spec.tol of the particles' initial total |m u|."""
    params = spec.params
    nx, ny = int(params["m"]) + 1, int(params["n"]) + 1
    vol = params.get("particle_params%charwidth", 1.0) / (nx * ny)
    mom = int(params["num_fluids"]) + 1
    with tempfile.TemporaryDirectory() as tmpdir:
        _run_case(spec, params, tmpdir)
        # the evolution file holds the step-start state of each step (t = 0 twice): one row per particle and step
        rows = {}
        for path in glob.glob(os.path.join(tmpdir, "D", "lag_particle_evol_*.dat")):
            with open(path) as f:
                for line in f:
                    v = line.split()
                    if v and not v[0][0].isalpha():
                        rows[(round(float(v[0]) / params["dt"]), int(v[1]))] = list(map(float, v))
        rho_p = params["particle_pp%rho0ref_particle"]
        lines, totals, p0 = [], [], None
        for s in _saves(params):
            part = [r for (t, _), r in rows.items() if t == s]
            if not part:
                continue  # the last step's start state is written by the step after it
            mu = [4.0 / 3.0 * math.pi * r[11] ** 3 * rho_p * r[5] for r in part]
            gas = float(np.sum(_read_field(tmpdir, s, mom, spec.num_ranks, nx * ny))) * vol
            p0 = p0 or sum(abs(x) for x in mu)
            totals.append(gas + sum(mu))
            lines.append(f"  step {s:4d}: gas {gas:+.15e}  particles {sum(mu):+.15e}  total {gas + sum(mu):+.15e}")
    drift = max(abs(t - totals[0]) for t in totals) / max(p0, 1e-300)
    passed = drift <= spec.tol
    lines.append(f"  total x momentum drift {drift:.2e} of the particles' initial |m u| (need <= {spec.tol:.2g})  {'OK' if passed else 'FAIL'}")
    return passed, "\n".join(lines) + "\n"


def run_transpose_check(spec: ConvergenceSpec) -> typing.Tuple[bool, str]:
    """Run the 2D case spec.params["x"] and its x/y transpose spec.params["y"] (square grid, 1 rank): the final conserved fields
    must be transposes of each other, the momenta swapped, to a relative spec.tol."""
    q = {}
    with tempfile.TemporaryDirectory() as tmpdir:
        for tag, params in spec.params.items():
            run_dir = os.path.join(tmpdir, tag)
            os.makedirs(run_dir)
            case = os.path.join(run_dir, "case.json")
            common.file_write(case, json.dumps(params))
            run = subprocess.run([MFC, "run", case, "-t", "pre_process", "simulation", "-n", "1"] + spec.extra_args, capture_output=True, text=True, check=False)
            if run.returncode != 0:
                raise common.MFCException(f"./mfc.sh run failed for {tag}\n{run.stdout[-3000:]}\n{run.stderr}")
            mx, my, nf = int(params["m"]) + 1, int(params["n"]) + 1, int(params["num_fluids"])
            q[tag] = np.array([_read_field(run_dir, int(params["t_step_stop"]), i, 1, mx * my).reshape((my, mx)) for i in range(1, nf + 4)])
    mom = [q["y"].shape[0] - 3, q["y"].shape[0] - 2]
    qt = q["y"].transpose(0, 2, 1).copy()
    qt[mom] = qt[mom[::-1]]
    rel = max(float(np.max(np.abs(q["x"][v] - qt[v])) / max(float(np.max(np.abs(q["x"][v]))), 1e-300)) for v in range(q["x"].shape[0]))
    passed = rel <= spec.tol
    return passed, f"  max relative difference of x and transposed y: {rel:.3e} (need <= {spec.tol:.1e})  {'OK' if passed else 'FAIL'}\n"


def run_rest_step(spec: ConvergenceSpec) -> typing.Tuple[bool, str]:
    """Each spec.params[tag] (1 rank, serial I/O, cylindrical, one fluid, first order): uniform density at rest, its pressure
    stepped by 1% across one cell face normal to x, r or theta (written into pre_process's initial state), one forward-Euler
    step. At rest the geometric source of the radial momentum is rho u_n^2 / r of the face states, second order in the jump:
    the momentum change across the r step must be that across the x step, and the theta step must leave the radial momentum
    at rest (rows k >= 2), each within spec.tol of the x step's. Taking the HLLC face flux minus the side pressure, not the star
    pressure, left the acoustic part of the face pressure in that source: 1/(2k) of the step's change on row k."""
    lines, passed = [], True
    with tempfile.TemporaryDirectory() as tmpdir:
        for tag, case_params in spec.params.items():
            params = {**case_params, "parallel_io": "F", "time_stepper": 1, "t_step_start": 0, "t_step_stop": 1, "t_step_save": 1}
            nd = 3 if int(params.get("p", 0)) > 0 else 2
            shape = (int(params.get("p", 0)) + 1, int(params["n"]) + 1, int(params["m"]) + 1)  # (theta, r, x)
            G = 1.0 + 1.0 / params["fluid_pp(1)%gamma"]
            dflux = {}
            for ax in "xyz"[:nd]:
                run_dir = os.path.join(tmpdir, f"{tag}_{ax}")
                os.makedirs(run_dir)
                case = _write_case(run_dir, spec, params)
                for target in ("pre_process", "simulation"):
                    if target == "simulation":
                        # step between the cells below and above the middle of the axis (0 x, 1 r, 2 theta)
                        i = "zyx".index(ax)
                        hi = (np.arange(shape[i]) >= shape[i] // 2).reshape([-1 if d == i else 1 for d in range(3)])
                        pres = 1.0 + 0.01 * hi * np.ones(shape)
                        _write_field(run_dir, 0, nd + 2, (pres / (G - 1.0)).ravel())
                    run = subprocess.run([MFC, "run", case, "-t", target, "-n", "1"] + list(ARG("--") or []), capture_output=True, text=True, check=False)
                    if run.returncode != 0:
                        raise common.MFCException(f"./mfc.sh run -t {target} failed for {tag} {ax}\n{run.stdout[-3000:]}\n{run.stderr}")
                cb = [_record(os.path.join(run_dir, "p_all", "p0", "0", f"{d}_cb.dat")) for d in "xyz"[:nd]]
                h = [np.diff(b) for b in cb]
                rate = [(_read_field(run_dir, 1, 2 + d, 1, int(np.prod(shape))) - _read_field(run_dir, 0, 2 + d, 1, int(np.prod(shape)))).reshape(shape) / params["dt"] for d in range(nd)]
                # momentum change per unit face area: rate times the cell width normal to the face (r dtheta for theta)
                rc = 0.5 * (cb[1][1:] + cb[1][:-1])
                width = {"x": h[0][None, None, :], "y": h[1][None, :, None], "z": (h[2][:, None, None] * rc[None, :, None]) if nd == 3 else None}
                dflux[ax] = {d: rate[i] * width[d] for i, d in enumerate("xyz"[:nd])}
            mid = shape[2] // 2
            ref = np.mean(dflux["x"]["x"][:, 2:, mid - 1 : mid + 1], axis=(0, 1))  # the two cells at the x step
            scale = float(np.max(np.abs(ref)))
            k = shape[1] // 2
            got = np.mean(dflux["y"]["y"][:, k - 1 : k + 1, :], axis=(0, 2))
            err = float(np.max(np.abs(got - ref))) / scale
            ok = err <= spec.tol
            passed = passed and ok
            lines.append(
                f"  {tag:<4} r step: radial momentum change {got[0]:+.6e} {got[1]:+.6e}, x step {ref[0]:+.6e} {ref[1]:+.6e}  rel. diff {err:.2e} (need <= {spec.tol:.2g})  {'OK' if ok else 'FAIL'}"
            )
            if nd == 3:
                err = float(np.max(np.abs(dflux["z"]["y"][:, 2:, :]))) / scale
                ok = err <= spec.tol
                passed = passed and ok
                lines.append(f"  {tag:<4} theta step: largest radial momentum change (k >= 2) / x step's {err:.2e} (need <= {spec.tol:.2g})  {'OK' if ok else 'FAIL'}")
    return passed, "\n".join(lines) + "\n"


def run_capillary_work(spec: ConvergenceSpec) -> typing.Tuple[bool, str]:
    """Each spec.params[tag] (1 rank, serial I/O, two fluids, surface tension): a drop with a sheared velocity field written into
    pre_process's initial state, one forward-Euler step with sigma and with sigma = 0. The capillary force does work only on
    the motion: the energy change it makes must be u.(the momentum change it makes) with the cell velocity, within spec.tol of
    the largest. As a face flux with the Riemann face velocities, the work also heated or cooled interface cells wherever those
    velocities differ from the cell's, at a steady drop's interface without end. With AMR (one static level-1 block) only the
    uncovered level-0 cells are checked: those next to the block take the refluxed capillary momentum, and its work."""
    lines, passed = [], True
    with tempfile.TemporaryDirectory() as tmpdir:
        for tag, case_params in spec.params.items():
            nd = 3 if int(case_params.get("p", 0)) > 0 else 2
            shape = (int(case_params.get("p", 0)) + 1, int(case_params["n"]) + 1, int(case_params["m"]) + 1)
            size = int(np.prod(shape))
            rate = {}
            for sig in (case_params["sigma"], 0.0):
                params = {**case_params, "sigma": sig, "parallel_io": "F", "time_stepper": 1, "t_step_start": 0, "t_step_stop": 1, "t_step_save": 1}
                run_dir = os.path.join(tmpdir, f"{tag}_{sig:g}")
                os.makedirs(run_dir)
                case = _write_case(run_dir, spec, params)
                for target in ("pre_process", "simulation"):
                    if target == "simulation":
                        cb = [_record(os.path.join(run_dir, "p_all", "p0", "0", f"{d}_cb.dat")) for d in "xyz"[:nd]]
                        cc = [0.5 * (b[1:] + b[:-1]) for b in cb] + [np.zeros(1)] * (3 - nd)
                        Z, Y, X = np.meshgrid(cc[2], cc[1], cc[0], indexing="ij")
                        rho = _read_field(run_dir, 0, 1, 1, size).reshape(shape) + _read_field(run_dir, 0, 2, 1, size).reshape(shape)
                        vel = [0.05 * Y, 0.03 * X * Y, 0.02 * Y * np.cos(Z)][:nd]
                        E = _read_field(run_dir, 0, nd + 3, 1, size).reshape(shape) + 0.5 * rho * sum(v**2 for v in vel)
                        for d, v in enumerate(vel):
                            _write_field(run_dir, 0, 3 + d, (rho * v).ravel())
                        _write_field(run_dir, 0, nd + 3, E.ravel())
                    run = subprocess.run([MFC, "run", case, "-t", target, "-n", "1"] + list(ARG("--") or []), capture_output=True, text=True, check=False)
                    if run.returncode != 0:
                        raise common.MFCException(f"./mfc.sh run -t {target} failed for {tag}\n{run.stdout[-3000:]}\n{run.stderr}")
                rate[sig] = [(_read_field(run_dir, 1, i, 1, size) - _read_field(run_dir, 0, i, 1, size)).reshape(shape) / params["dt"] for i in range(3, nd + 4)]
            keep = np.ones(shape, dtype=bool)
            if case_params.get("amr") == "T":
                keep[:, int(case_params["amr_block_beg(2)"]) : int(case_params["amr_block_end(2)"]) + 1, int(case_params["amr_block_beg(1)"]) : int(case_params["amr_block_end(1)"]) + 1] = False
            dE = (rate[case_params["sigma"]][nd] - rate[0.0][nd]) * keep
            work = sum(v * (rate[case_params["sigma"]][d] - rate[0.0][d]) for d, v in enumerate(vel)) * keep
            scale = float(np.max(np.abs(work)))
            err = float(np.max(np.abs(dE - work))) / scale
            ok = err <= spec.tol
            passed = passed and ok
            lines.append(f"  {tag:<8} capillary energy change - u.(capillary momentum change): {err:.2e} of its largest {scale:.3e} (need <= {spec.tol:.2g})  {'OK' if ok else 'FAIL'}")
    return passed, "\n".join(lines) + "\n"


def run_drop_mode2(spec: ConvergenceSpec) -> typing.Tuple[bool, str]:
    """spec.params: a 2D axisymmetric drop of radius 1 centred on the axis at x = 0, started in a mode-2 shape (1 rank, serial
    I/O). D = (<x^2> - <r^2>/2) / (<x^2> + <r^2>/2), moments of the color function over the cell volumes, oscillates about 0
    and, without viscosity, decays only through numerical dissipation: over the last 30% of the run (the second period) |D|
    must stay below spec.tol times its initial value. The side pressure in the HLLC geometric source pumped the mode: |D| grew
    to 3 times its initial value in two periods."""
    params = {**spec.params, "parallel_io": "F"}
    nf = int(params["num_fluids"])
    with tempfile.TemporaryDirectory() as tmpdir:
        _run_case(spec, params, tmpdir)
        p0 = os.path.join(tmpdir, "p_all", "p0")
        xb, yb = (_record(os.path.join(p0, "0", f"{d}_cb.dat")) for d in "xy")
        x, r = 0.5 * (xb[1:] + xb[:-1]), 0.5 * (yb[1:] + yb[:-1])
        W = np.pi * np.outer(np.diff(yb**2), np.diff(xb))
        mx, mr = W * x[None, :] ** 2, 0.5 * W * r[:, None] ** 2
        t, D = [], []
        for step in _saves(params):
            c = _read_field(tmpdir, step, 2 * nf + 4, 1, W.size).reshape(W.shape)
            a, b = float(np.sum(c * mx)), float(np.sum(c * mr))
            t.append(step / int(params["t_step_stop"]))
            D.append((a - b) / (a + b))
    late = max(abs(d) for ti, d in zip(t, D) if ti >= 0.7)
    passed = late <= spec.tol * abs(D[0])
    lines = ["  t/T     D"] + [f"  {ti:5.2f}  {d:+.5f}" for ti, d in zip(t, D)][:: max(1, len(t) // 20)]
    lines.append(f"\n  max |D| over the last 30%: {late:.4f}, {late / abs(D[0]):.2f} of D(0) = {D[0]:+.4f} (need <= {spec.tol:.2f})  {'OK' if passed else 'FAIL'}")
    return passed, "\n".join(lines) + "\n"


def _drop_fields(run_dir: str, params: dict, step: int) -> dict:
    """Cell volumes, coordinates, velocity, pressure and color function of a two-fluid surface tension run's save (serial I/O,
    1 rank): planar 2D, axisymmetric 2D (x, r) or 3D Cartesian, stiffened-gas fluids."""
    nf, nd = int(params["num_fluids"]), 2 + int(int(params.get("p", 0)) > 0)
    p0 = os.path.join(run_dir, "p_all", "p0")
    cb = [_record(os.path.join(p0, "0", f"{d}_cb.dat")) for d in "xyz"[:nd]]
    cc = [0.5 * (b[1:] + b[:-1]) for b in cb]
    grids = np.meshgrid(*cc[::-1], indexing="ij")[::-1]  # x, y(, z) as (z,) y, x arrays
    vol = np.ones(grids[0].shape)
    for d, b in enumerate(cb):
        w = np.pi * np.diff(b**2) if (d == 1 and params.get("cyl_coord", "F") == "T") else np.diff(b)
        vol = vol * w.reshape([-1 if nd - 1 - k == d else 1 for k in range(nd)])
    q = [_read_field(run_dir, step, i, 1, vol.size).reshape(vol.shape) for i in range(1, 2 * nf + nd + 3)]
    rho = sum(q[:nf])
    vel = [q[nf + d] / rho for d in range(nd)]
    alpha = q[nf + nd + 1 : 2 * nf + nd + 1]
    gam = sum(a * params[f"fluid_pp({i + 1})%gamma"] for i, a in enumerate(alpha))
    pinf = sum(a * params.get(f"fluid_pp({i + 1})%pi_inf", 0.0) for i, a in enumerate(alpha))
    pres = (q[nf + nd] - 0.5 * rho * sum(v**2 for v in vel) - pinf) / gam
    return {"x": grids, "vol": vol, "vel": vel, "p": pres, "c": q[2 * nf + nd + 1], "rho": rho}


def run_csf_static_drop(spec: ConvergenceSpec) -> typing.Tuple[bool, str]:
    """Each spec.params[tag]: a drop of radius patch_icpp(2)%radius at rest, started at its Laplace pressure (1 rank, serial I/O).
    The largest speed over the saves must stay below spec.tol times the capillary velocity sqrt(sigma/(rho_drop R)), and the
    pressure jump between the drop's core and the far field must stay within 2% of sigma*kappa (kappa = 1/R planar, 2/R
    axisymmetric or 3D). The capillary stress model drives currents of 0.2 times the capillary velocity in the planar drop; the
    balanced-force model 0.02, and none (1e-7) when its curvature is exact."""
    lines, passed = [], True
    with tempfile.TemporaryDirectory() as tmpdir:
        for tag, case_params in spec.params.items():
            params = {**case_params, "parallel_io": "F"}
            run_dir = os.path.join(tmpdir, tag)
            os.makedirs(run_dir)
            _run_case(spec, params, run_dir)
            R, sigma = params["patch_icpp(2)%radius"], params["sigma"]
            nd = 2 + int(int(params.get("p", 0)) > 0)
            kappa = (1.0 if (nd == 2 and params.get("cyl_coord", "F") != "T") else 2.0) / R
            umax = 0.0
            for step in _saves(params):
                f = _drop_fields(run_dir, params, step)
                umax = max(umax, float(np.max(np.sqrt(sum(v**2 for v in f["vel"])))))
            centre = [params.get(f"patch_icpp(2)%{a}_centroid", 0.0) for a in "xyz"[:nd]]
            dist = np.sqrt(sum((g - c0) ** 2 for g, c0 in zip(f["x"], centre)))
            core, far = dist < 0.4 * R, dist > 1.6 * R
            dp = float(np.sum((f["p"] * f["vol"])[core]) / np.sum(f["vol"][core]) - np.sum((f["p"] * f["vol"])[far]) / np.sum(f["vol"][far]))
            u_cap = math.sqrt(sigma / (float(np.max(f["rho"])) * R))
            ok_u, ok_p = umax <= spec.tol * u_cap, abs(dp / (sigma * kappa) - 1.0) <= 0.02
            passed = passed and ok_u and ok_p
            lines.append(f"  {tag:<10} max speed {umax / u_cap:.2e} of sqrt(sigma/(rho R)) (need <= {spec.tol:.2g})  {'OK' if ok_u else 'FAIL'}")
            lines.append(f"  {tag:<10} core - far pressure {dp / (sigma * kappa):.4f} of sigma kappa (need 1 +- 0.02)  {'OK' if ok_p else 'FAIL'}")
    return passed, "\n".join(lines) + "\n"


def run_csf_drop_period(spec: ConvergenceSpec) -> typing.Tuple[bool, str]:
    """spec.params: a drop of radius R = patch_icpp(2)%radius started in a mode-2 shape (1 rank, serial I/O), planar 2D or
    axisymmetric (x, r). Its deformation D = (<x^2> - <y^2>)/(<x^2> + <y^2>) over the color function (<r^2>/2 for <y^2>
    axisymmetric) oscillates with Rayleigh's period 2 pi/omega, omega^2 = 6 sigma/((rho_in + rho_out) R^3) for a cylinder
    and 24 sigma/((3 rho_in + 2 rho_out) R^3) for a sphere; the period from D's first two zero crossings must be within
    spec.tol of it."""
    params = {**spec.params, "parallel_io": "F"}
    axisym = params.get("cyl_coord", "F") == "T"
    with tempfile.TemporaryDirectory() as tmpdir:
        _run_case(spec, params, tmpdir)
        t, D = [], []
        for step in _saves(params):
            f = _drop_fields(tmpdir, params, step)
            X, Y = f["x"][0] - params.get("patch_icpp(2)%x_centroid", 0.0), f["x"][1] - params.get("patch_icpp(2)%y_centroid", 0.0)
            a, b = float(np.sum(f["c"] * f["vol"] * X**2)), float(np.sum(f["c"] * f["vol"] * Y**2))
            if axisym:
                b = 0.5 * float(np.sum(f["c"] * f["vol"] * f["x"][1] ** 2))
            t.append(step * params["dt"])
            D.append((a - b) / (a + b))
        rho_in, rho_out = float(np.max(f["rho"])), float(np.min(f["rho"]))
    zeros = [t[i] - D[i] * (t[i + 1] - t[i]) / (D[i + 1] - D[i]) for i in range(len(D) - 1) if D[i] * D[i + 1] < 0]
    period = 2.0 * (zeros[1] - zeros[0]) if len(zeros) > 1 else float("nan")
    R3 = params["patch_icpp(2)%radius"] ** 3
    omega2 = 24.0 * params["sigma"] / ((3.0 * rho_in + 2.0 * rho_out) * R3) if axisym else 6.0 * params["sigma"] / ((rho_in + rho_out) * R3)
    exact = 2.0 * np.pi / math.sqrt(omega2)
    err = abs(period / exact - 1.0)
    passed = bool(err <= spec.tol)
    lines = [
        f"  D(0) {D[0]:+.4f}, zero crossings at t = {', '.join(f'{z:.3f}' for z in zeros[:3])}",
        f"  period {period:.4f}, Rayleigh {exact:.4f}: rel. diff {err:.3f} (need <= {spec.tol:.2f})  {'OK' if passed else 'FAIL'}",
    ]
    return passed, "\n".join(lines) + "\n"


def run_curvature_cap(spec: ConvergenceSpec) -> typing.Tuple[bool, str]:
    """spec.params["small"][tag]: a drop of radius below two cells at uniform pressure with curvature_cap = C (1 rank, serial
    I/O). Its core - far pressure, averaged over the saves from the second on, must lie within [0.5, 1 + spec.tol] of the capped
    jump sigma C/h (h the cell width), below the uncapped sigma/R. spec.params["resolved"][tag]: a resolved drop, whose saves
    must be identical with and without curvature_cap = C, which then never acts."""
    lines, passed = [], True
    with tempfile.TemporaryDirectory() as tmpdir:
        for tag, params in spec.params["small"].items():
            run_dir = os.path.join(tmpdir, f"small_{tag}")
            os.makedirs(run_dir)
            _run_case(spec, params, run_dir)
            h = (params["x_domain%end"] - params["x_domain%beg"]) / (params["m"] + 1)
            cap = params["sigma"] * params["curvature_cap"] / h
            dps = []
            for step in _saves(params)[2:]:
                f = _drop_fields(run_dir, params, step)
                dist = np.sqrt(sum(g**2 for g in f["x"]))
                core, far = dist < h, dist > 0.6
                dps.append(float(np.mean(f["p"][core]) - np.mean(f["p"][far])))
            ratio = float(np.mean(dps)) / cap
            ok = 0.5 <= ratio <= 1.0 + spec.tol
            passed = passed and ok
            uncapped = params["sigma"] / params["patch_icpp(2)%radius"]
            lines.append(f"  {tag:<7} small drop: core - far pressure {ratio:.3f} of sigma C/h (uncapped sigma/R: {uncapped / cap:.3f}), need 0.5 to {1 + spec.tol:.2f}  {'OK' if ok else 'FAIL'}")
        for tag, params in spec.params["resolved"].items():
            fields = []
            for capped in (True, False):
                run_dir = os.path.join(tmpdir, f"resolved_{tag}_{capped}")
                os.makedirs(run_dir)
                _run_case(spec, params if capped else {k: v for k, v in params.items() if k != "curvature_cap"}, run_dir)
                fields.append(_drop_fields(run_dir, params, int(params["t_step_stop"])))
            pairs = [(fields[0][k], fields[1][k]) for k in ("p", "rho", "c")] + list(zip(fields[0]["vel"], fields[1]["vel"]))
            diff = max(float(np.max(np.abs(a - b))) for a, b in pairs)
            ok = diff == 0.0
            passed = passed and ok
            lines.append(f"  {tag:<7} resolved drop: largest change from the cap {diff:.1e} (need 0)  {'OK' if ok else 'FAIL'}")
    return passed, "\n".join(lines) + "\n"


def run_capillary_axis(spec: ConvergenceSpec) -> typing.Tuple[bool, str]:
    """2D axisymmetric, spec.params on x in [-1, 1], r in [0, 1] with 2N x N cells for each N in spec.resolutions: a uniform
    mixture at rest at uniform pressure, its color function replaced by a drop c = (1 - tanh((rho - R)/d))/2 centred on the
    axis, one forward-Euler step. The momentum rate must be the continuum capillary force -2 sigma |grad c|/rho e_rho. On the
    axis row (half-width cells) the interface's |grad c| has a radial part growing from zero with r; its largest error in the
    interface band, relative to the largest force, must converge at spec.expected_order within spec.tol."""
    R, d = 0.5, 0.06
    lines = [_table_line(["N", "axis row err", "row 1 err"], [5, 13, 13])]
    errs = []
    with tempfile.TemporaryDirectory() as tmpdir:
        for N in spec.resolutions:
            params = {**spec.params, "m": 2 * N - 1, "n": N - 1, "parallel_io": "F", "time_stepper": 1, "t_step_start": 0, "t_step_stop": 1, "t_step_save": 1}
            run_dir = os.path.join(tmpdir, str(N))
            os.makedirs(run_dir)
            case = _write_case(run_dir, spec, params)
            # MFC's axisymmetric grid (pre_process m_grid): a half-width cell on the axis
            h = 1.0 / (2 * N - 1)
            x = -1.0 + (np.arange(2 * N) + 0.5) / N
            r = np.concatenate(([0.5 * h], 2.0 * h * np.arange(1, N)))
            X, Rr = np.meshgrid(x, r)  # (r, x), as the serial record
            rho = np.hypot(X, Rr)
            for target in ("pre_process", "simulation"):
                if target == "simulation":
                    last = len(glob.glob(os.path.join(run_dir, "p_all", "p0", "0", "q_cons_vf*.dat")))
                    data = (0.5 - 0.5 * np.tanh((rho - R) / d)).astype(np.float64).tobytes()
                    with open(os.path.join(run_dir, "p_all", "p0", "0", f"q_cons_vf{last}.dat"), "wb") as f:
                        f.write(struct.pack("i", len(data)) + data + struct.pack("i", len(data)))
                run = subprocess.run([MFC, "run", case, "-t", target, "-n", "1"] + list(ARG("--") or []), capture_output=True, text=True, check=False)
                if run.returncode != 0:
                    raise common.MFCException(f"./mfc.sh run -t {target} failed for N = {N}\n{run.stdout[-3000:]}\n{run.stderr}")
            mom = int(params["num_fluids"]) + 1
            fx, fr = (_read_field(run_dir, 1, mom + i, 1, rho.size).reshape(rho.shape) / params["dt"] for i in (0, 1))
            g = 0.5 / d / np.cosh((rho - R) / d) ** 2
            ex, er = -2.0 * params["sigma"] * g * X / rho**2, -2.0 * params["sigma"] * g * Rr / rho**2
            err = np.hypot(fx - ex, fr - er) / np.max(np.hypot(ex, er))
            band = np.abs(rho - R) < 4 * d + 2.0 / N
            row = [float(np.max(err[k][band[k]])) for k in (0, 1)]
            errs.append(row[0])
            lines.append(_table_line([str(N), f"{row[0]:.4e}", f"{row[1]:.4e}"], [5, 13, 13]))
    order = _fit_slope(errs, [1.0 / N for N in spec.resolutions])
    passed = order >= spec.expected_order - spec.tol
    lines.append(f"\n  axis row order {order:.2f} (need >= {spec.expected_order - spec.tol:.2f})  {'OK' if passed else 'FAIL'}")
    return passed, "\n".join(lines) + "\n"


def _write_record(path: str, a: np.ndarray) -> None:
    """Write a as one Fortran-unformatted float64 record (the serial-I/O format _read_field reads)."""
    b = np.ascontiguousarray(a, dtype=np.float64).tobytes()
    with open(path, "wb") as f:
        f.write(struct.pack("i", len(b)) + b + struct.pack("i", len(b)))


def _record(path: str, dtype=np.float64) -> np.ndarray:
    with open(path, "rb") as f:
        return np.frombuffer(f.read(struct.unpack("i", f.read(4))[0]), dtype=dtype).copy()


def _record_int(path: str) -> np.ndarray:
    """One Fortran-unformatted default-integer record (the IB markers' serial output)."""
    return _record(path, np.int32)


# Manufactured flows for run_visc_rate, in cylindrical (x, r, theta) or Cartesian (x, y) coordinates: velocity (u_x, u_r, u_theta)
# and the exact viscous rates (rate minus that of the inviscid run) of (x, r, theta momentum, energy) over a cell [rm, rp] of
# viscosity mu (None: not checked). Power-law cases (non_newtonian) pass mu = K gamma_dot^(nn - 1) of the flow's uniform gamma_dot.
_C, _A, _G = 0.1, 0.1, 0.1
_VISC_FLOWS = {
    # Poiseuille u_x = c r^2: div tau = 4 mu c; energy u div tau + mu (du/dr)^2 = 8 mu c^2 r^2, averaged over r dr
    "poiseuille": (lambda X, R, T: (_C * R**2, 0 * X, 0 * X), None, lambda mu, rm, rp: (4 * mu * _C + 0 * rm, 0 * rm, 0 * rm, 4 * mu * _C**2 * (rm**2 + rp**2))),
    # u_x = c r^4: div tau = 16 mu c r^2; energy 32 mu c^2 r^6
    "quartic": (lambda X, R, T: (_C * R**4, 0 * X, 0 * X), None, lambda mu, rm, rp: (8 * mu * _C * (rm**2 + rp**2), 0 * rm, 0 * rm, 8 * mu * _C**2 * (rp**8 - rm**8) / (rp**2 - rm**2))),
    # pure radial expansion u_r = a r: tau_rr = tau_tt, no force; dissipation tau:grad u = 4/3 mu a^2
    "radial": (lambda X, R, T: (0 * X, _A * R, 0 * X), 2 * _A, lambda mu, rm, rp: (0 * rm, 0 * rm, 0 * rm, 4.0 / 3.0 * mu * _A**2 + 0 * rm)),
    # solid-body rotation u_theta = a r: no strain
    "rotation": (lambda X, R, T: (0 * X, 0 * X, _A * R), 0.0, lambda mu, rm, rp: (0 * rm, 0 * rm, 0 * rm, 0 * rm)),
    # Cartesian simple shears seen in cylindrical coordinates (u_y' = G z', u_x = G y'): gamma_dot = G, dissipation mu G^2
    "cross_shear": (lambda X, R, T: (0 * X, _G * R * np.sin(T) * np.cos(T), -_G * R * np.sin(T) ** 2), _G, lambda mu, rm, rp: (0 * rm, 0 * rm, 0 * rm, mu * _G**2 + 0 * rm)),
    "axial_shear": (lambda X, R, T: (_G * R * np.cos(T), 0 * X, 0 * X), _G, lambda mu, rm, rp: (0 * rm, 0 * rm, 0 * rm, mu * _G**2 + 0 * rm)),
    # Cartesian u = G y
    "shear": (lambda X, R, T: (_G * R, 0 * X, 0 * X), _G, lambda mu, rm, rp: (0 * rm, 0 * rm, 0 * rm, mu * _G**2 + 0 * rm)),
}


def _visc_rate(spec: ConvergenceSpec, params: dict, flow: str, run_dir: str) -> typing.Tuple[np.ndarray, np.ndarray]:
    """One forward-Euler step of params from the flow's velocity at uniform density and pressure: (q(dt) - q(0))/dt per
    conserved variable on (theta, r, x), and the y cell boundaries."""
    os.makedirs(run_dir, exist_ok=True)
    case = _write_case(run_dir, spec, {**params, "parallel_io": "F", "t_step_start": 0, "t_step_stop": 1, "t_step_save": 1, "time_stepper": 1})
    p0 = os.path.join(run_dir, "p_all", "p0", "0")
    for target in ("pre_process", "simulation"):
        if target == "simulation":
            cb = [_record(os.path.join(p0, f"{d}_cb.dat")) for d in "xyz"[: 2 + (int(params.get("p", 0)) > 0)]]
            cc = [0.5 * (b[1:] + b[:-1]) for b in cb] + [np.zeros(1)]
            T, R, X = np.meshgrid(cc[2], cc[1], cc[0], indexing="ij")
            vel = _VISC_FLOWS[flow][0](X, R, T)[: len(cb)]
            nf = int(params["num_fluids"])
            rho = sum(float(params[f"patch_icpp(1)%alpha_rho({i})"]) for i in range(1, nf + 1)) + 0 * X
            # 5-equation model: E = Gamma p + Pi_inf + kinetic, Gamma and Pi_inf the alpha-weighted fluid_pp values
            gam = sum(float(params[f"patch_icpp(1)%alpha({i})"]) * float(params[f"fluid_pp({i})%gamma"]) for i in range(1, nf + 1))
            pinf = sum(float(params[f"patch_icpp(1)%alpha({i})"]) * float(params[f"fluid_pp({i})%pi_inf"]) for i in range(1, nf + 1))
            q = [float(params[f"patch_icpp(1)%alpha_rho({i})"]) + 0 * X for i in range(1, nf + 1)] + [rho * v for v in vel]
            q += [gam * float(params["patch_icpp(1)%pres"]) + pinf + 0.5 * rho * sum(v * v for v in vel)]
            q += [float(params[f"patch_icpp(1)%alpha({i})"]) + 0 * X for i in range(1, nf + 1)]
            for i, a in enumerate(q):
                _write_record(os.path.join(p0, f"q_cons_vf{i + 1}.dat"), np.broadcast_to(a, X.shape).ravel())
        run = subprocess.run([MFC, "run", case, "-t", target, "-n", "1"] + list(ARG("--") or []), capture_output=True, text=True, check=False)
        if run.returncode != 0:
            raise common.MFCException(f"./mfc.sh run failed\n{run.stdout[-3000:]}\n{run.stderr}")
    q0, q1 = ([_record(os.path.join(run_dir, "p_all", "p0", str(s), f"q_cons_vf{i + 1}.dat")) for i in range(len(q))] for s in (0, 1))
    return (np.array(q1) - np.array(q0)).reshape((len(q),) + X.shape) / float(params["dt"]), cb[1]


def run_visc_rate(spec: ConvergenceSpec) -> typing.Tuple[bool, str]:
    """For each flow in spec.flows (_VISC_FLOWS), the one-step rates of the viscous case spec.params minus those of its inviscid
    copy, averaged over x and theta, must match the flow's exact viscous momentum and energy rates at every radius off the
    extrapolated y boundaries, to spec.tol of the largest exact rate of each equation (momentum: of the momentum rates and
    mu A / dy, A the flow's amplitude)."""
    params = spec.params
    nf = int(params["num_fluids"])
    non_newtonian = params.get("fluid_pp(1)%non_newtonian", "F") == "T"
    inviscid = {k: v for k, v in params.items() if not k.startswith(("fluid_pp(1)%Re", "weno_Re_flux", "fluid_pp(1)%non_newtonian"))}
    inviscid.update({"viscous": "F", **{f"fluid_pp(1)%{k}": None for k in ("K", "nn", "mu_min", "mu_max", "hb_m", "tau0")}})
    inviscid = {k: v for k, v in inviscid.items() if v is not None}
    lines, passed = [], True
    with tempfile.TemporaryDirectory() as tmpdir:
        for flow in spec.flows:
            gamma_dot = _VISC_FLOWS[flow][1]
            mu = float(params["fluid_pp(1)%K"]) * gamma_dot ** (float(params["fluid_pp(1)%nn"]) - 1) if non_newtonian else 1.0 / float(params["fluid_pp(1)%Re(1)"])
            rv, ycb = _visc_rate(spec, params, flow, os.path.join(tmpdir, f"{flow}_v"))
            ri, _ = _visc_rate(spec, inviscid, flow, os.path.join(tmpdir, f"{flow}_i"))
            # cells off the extrapolated y boundaries (the outer three, and on a Cartesian grid also the lower three)
            lo = 0 if params.get("cyl_coord", "F") == "T" else 3
            d = (rv - ri)[nf : rv.shape[0] - nf][..., lo:-3, :]
            rm, rp = ycb[:-1][lo:-3], ycb[1:][lo:-3]
            exact = _VISC_FLOWS[flow][2](mu, rm, rp)
            neq = d.shape[0] - 1
            mom_scale = max([float(np.max(np.abs(e))) for e in exact[:neq]] + [mu * _A / float(np.min(rp - rm))])
            for e, name in enumerate(["x momentum", "r momentum", "theta momentum"][:neq] + ["energy"]):
                ex = exact[e] if e < neq else exact[3]
                scale = mom_scale if e < neq else max(float(np.max(np.abs(ex))), 1e-300)
                err = np.abs(np.mean(d[e], axis=(0, 2)) - ex) / scale
                k = int(np.argmax(err))
                ok = float(np.max(err)) <= spec.tol
                passed = passed and ok
                lines.append(f"  {flow:<12} {name:<15}: worst |rate - exact| / {scale:.3e} = {err[k]:.2e} at r = {0.5 * (rm[k] + rp[k]):.4f} (need <= {spec.tol:.2g})  {'OK' if ok else 'FAIL'}")
    return passed, "\n".join(lines) + "\n"


def _ib_cell_centres(params: dict, d0: str) -> typing.Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Cartesian (X, Y, Z) of the cell centres of the run whose grid pre_process wrote to d0, arrays of shape (p + 1, n + 1, m + 1):
    3D cylindrical (x, r, theta) as (x, r sin theta, r cos theta), 2D at Z = 0."""
    dims = 3 if int(params.get("p", 0)) > 0 else 2
    cc = [0.5 * (b[1:] + b[:-1]) for b in (_record(os.path.join(d0, f"{c}_cb.dat")) for c in "xyz"[:dims])]
    if dims == 2:
        cc.append(np.zeros(1))
    T, R, X = np.meshgrid(cc[2], cc[1], cc[0], indexing="ij")
    if dims == 3 and params.get("cyl_coord", "F") == "T":
        return X, R * np.sin(T), R * np.cos(T)
    return X, R, T


def _ib_pressure_run(spec: ConvergenceSpec, params: dict, G, run_dir: str) -> typing.Tuple[np.ndarray, int]:
    """Run params (one fluid, gas at rest at rho = 1) from p = patch_icpp(1)%pres + G . X (G a Cartesian vector, or a number for
    G e_x), written into pre_process's initial state. Returns the rows of D/ib_forces.dat (time, force, torque, velocity, ...)
    and the number of cells whose marker disagrees with the analytic body patch_ib(1) (a circle/sphere, cuboid, x-aligned
    cylinder or ellipsoid) at their Cartesian centre."""
    os.makedirs(run_dir, exist_ok=True)
    case = _write_case(run_dir, spec, {**params, "parallel_io": "F", "t_step_start": 0})
    d0 = os.path.join(run_dir, "p_all", "p0", "0")
    G = np.array([G, 0.0, 0.0]) if np.isscalar(G) else np.asarray(G, dtype=float)
    for target in ("pre_process", "simulation"):
        if target == "simulation":
            X, Y, Z = _ib_cell_centres(params, d0)
            pres = float(params["patch_icpp(1)%pres"]) + G[0] * X + G[1] * Y + G[2] * Z
            e_idx = 4 if Z.shape[0] == 1 else 5
            _write_record(os.path.join(d0, f"q_cons_vf{e_idx}.dat"), (pres * float(params["fluid_pp(1)%gamma"])).ravel())
        run = subprocess.run([MFC, "run", case, "-t", target, "-n", "1"] + list(ARG("--") or []), capture_output=True, text=True, check=False)
        if run.returncode != 0:
            raise common.MFCException(f"./mfc.sh run -t {target} failed\n{run.stdout[-3000:]}\n{run.stderr}")
    c = np.array([float(params.get(f"patch_ib(1)%{k}_centroid", 0.0)) for k in "xyz"])
    X, Y, Z = X - c[0], Y - c[1], Z - c[2]
    geometry = int(params["patch_ib(1)%geometry"])
    if geometry in (2, 8, 10):
        inside = (Y**2 + Z**2 + (X**2 if geometry != 10 else 0.0)) <= float(params["patch_ib(1)%radius"]) ** 2
        if geometry == 10:
            inside &= abs(X) <= 0.5 * float(params["patch_ib(1)%length_x"])
    else:
        half = [0.5 * float(params[f"patch_ib(1)%length_{k}"]) for k in "xyz"]
        if geometry == 13:
            inside = (X / half[0]) ** 2 + (Y / half[1]) ** 2 + (Z / half[2]) ** 2 <= 1.0
        else:
            inside = (abs(X) <= half[0]) & (abs(Y) <= half[1]) & (abs(Z) <= half[2])
    markers = _record_int(os.path.join(d0, "ib_data.dat")).reshape(X.shape)
    with open(os.path.join(run_dir, "D", "ib_forces.dat")) as f:
        rows = np.array([[float(v) for v in line.split()[1:]] for line in f if line.strip()])
    return rows, int(np.sum((markers != 0) != inside))


def run_ib_force_at_rest(spec: ConvergenceSpec) -> typing.Tuple[bool, str]:
    """Each spec.params[tag] = (case, V, G): a body (patch_ib(1)) of 3D volume V at rest in gas at rest, p = p0 + G . X, one
    forward-Euler step. Its cells must be marked exactly as the analytic body's, and the recorded force must be the buoyancy
    -G V within spec.tol of |G| V and the torque zero within spec.tol of |G| V R (R the body's bounding radius);
    with G = 0 both zero within 1e-12 of p0 A (A = pi R^2, R) -- in 2D axisymmetric coordinates the force on the body of
    revolution (unweighted face sums gave a radial force of -2 p0 R for a sphere on the axis, #2592), in 3D cylindrical ones
    with the face fluxes rotated to Cartesian components."""
    lines, passed = [], True
    with tempfile.TemporaryDirectory() as tmpdir:
        for idx, (tag, (case, V, g)) in enumerate(spec.params.items()):
            params = {**case, "time_stepper": 1, "t_step_stop": 2, "t_step_save": 2}
            rows, mism = _ib_pressure_run(spec, params, g, os.path.join(tmpdir, str(idx)))
            F, T = rows[0, 1:4], rows[0, 4:7]
            G = np.array([g, 0.0, 0.0]) if np.isscalar(g) else np.asarray(g, dtype=float)
            half = [0.5 * float(params.get(f"patch_ib(1)%length_{k}", 0.0)) for k in "xyz"]
            R = math.sqrt(float(params.get("patch_ib(1)%radius", 0.0)) ** 2 + sum(h**2 for h in half))  # bounding radius
            p0 = float(params["patch_icpp(1)%pres"])
            want = -V * G
            gv = float(np.linalg.norm(G)) * V
            ef = float(np.linalg.norm(F - want)) / (gv if gv else p0 * math.pi * R**2)
            et = float(np.linalg.norm(T)) / ((gv if gv else p0 * math.pi * R**2) * R)
            tol = spec.tol if gv else 1e-12
            ok = mism == 0 and ef <= tol and et <= tol
            passed = passed and ok
            lines.append(
                f"  {tag:<34} markers off {mism}; F = ({F[0]:+.6e}, {F[1]:+.6e}, {F[2]:+.6e}), want ({want[0]:+.6e}, {want[1]:+.6e}, {want[2]:+.6e}):"
                f" rel. err {ef:.2e}, torque {et:.2e} (need <= {tol:.0e})  {'OK' if ok else 'FAIL'}"
            )
    return passed, "\n".join(lines) + "\n"


def run_ib_axisym_added_mass(spec: ConvergenceSpec) -> typing.Tuple[bool, str]:
    """2D axisymmetric or 3D cylindrical: a two-way sphere (spec.params["case"], 3D volume spec.params["V"], mass m) released
    from rest in gas at rest at rho = 1 under the axial body force g_x = G, from the hydrostatic p = p0 + G x. Buoyancy and the
    added mass rho V / 2 give the acceleration a = G (m - V)/(m + V/2) once the acoustic start-up has passed: the slope of the
    body's velocity over spec.params["window"] must be a within spec.tol. With spec.params["perp_tol"] (a sphere off the axis in
    3D cylindrical coordinates) its transverse velocity must also stay below perp_tol times its final axial one."""
    params, V, (t0, t1) = spec.params["case"], spec.params["V"], spec.params["window"]
    G, m = float(params["g_x"]), float(params["patch_ib(1)%mass"])
    with tempfile.TemporaryDirectory() as tmpdir:
        rows = _ib_pressure_run(spec, params, G, tmpdir)[0]
    t, u = rows[:, 0], rows[:, 7]
    sel = (t >= t0) & (t <= t1)
    a = float(np.polyfit(t[sel], u[sel], 1)[0])
    want = G * (m - V) / (m + 0.5 * V)
    rel = abs(a - want) / abs(want)
    passed = rel <= spec.tol
    out = (
        f"  acceleration over t in [{t0}, {t1}]: {a:.6e}; G (m - V)/(m + V/2) = {want:.6e} (no added mass: {G * (m - V) / m:.6e})"
        f"  rel. diff {rel:.2e} (need <= {spec.tol:.0e})  {'OK' if passed else 'FAIL'}\n"
    )
    perp_tol = spec.params.get("perp_tol")
    if perp_tol is not None:
        perp = float(np.max(np.hypot(rows[:, 8], rows[:, 9]))) / abs(float(u[-1]))
        ok = perp <= perp_tol
        passed = passed and ok
        out += f"  max transverse speed / final axial speed {perp:.2e} (need <= {perp_tol:.0e})  {'OK' if ok else 'FAIL'}\n"
    return passed, out


def run_case(spec: ConvergenceSpec) -> typing.Tuple[bool, str]:
    """Run one convergence case. Returns (passed, full output report)."""
    try:
        return spec.runner(spec)
    except Exception as exc:
        return False, f"  ERROR: {exc}\n"
