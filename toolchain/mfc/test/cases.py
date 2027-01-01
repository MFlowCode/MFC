import itertools
import math
import os
import typing

from mfc import common

from ..state import ARG
from .case import (
    BASE_CFG,
    LAG_CLOUD_BLOCK,
    LAG_CLOUD_COUNT,
    PARTICLE_COLLISION_TEST_COUNT,
    PARTICLE_GRADED_TEST_COUNT,
    PARTICLE_LATTICE_TEST_COUNT,
    PARTICLE_TEST_COUNT,
    PARTICLE_WALL_TEST_COUNT,
    CaseGeneratorStack,
    Nt,
    TestCaseBuilder,
    define_case_d,
    define_case_f,
    define_convergence_case,
    lag_cloud_bubbles,
    lag_cloud_particles,
)
from .convergence import (
    ConvergenceSpec,
    run_amp_sweep,
    run_amr_check,
    run_amr_conservation,
    run_amr_cyl_axisym,
    run_amr_cyl_cross_axis,
    run_amr_uniform,
    run_capillary_axis,
    run_capillary_work,
    run_cbc_hoop,
    run_csf_drop_period,
    run_csf_static_drop,
    run_curvature_cap,
    run_cyl_cross_axis,
    run_cyl_wall_swirl,
    run_drop_mode2,
    run_dt_sweep,
    run_h_sweep,
    run_ib_axisym_added_mass,
    run_ib_force_at_rest,
    run_isentropic_release,
    run_lag_axisym,
    run_lag_axisym_beta_dbetadt,
    run_lag_axisym_pinf,
    run_lag_beta_integral,
    run_lag_momentum,
    run_mg_hugoniot,
    run_mg_wave_speed,
    run_patch_bc_cells,
    run_rank_invariance,
    run_rest_step,
    run_sod_l1,
    run_transpose_check,
    run_visc_rate,
)

# Fractions of a cell that move a body off the grid's faces, centre lines and mirror lines: a body placed on one makes
# round-off pick a branch (stencil, upwind side, contact direction), so compilers differ by far more than round-off.
_OFF_X, _OFF_Y = 0.1371, 0.2913


def _ib_off_grid(case: dict) -> None:
    """Shift patch_ib(1) by (_OFF_X, _OFF_Y) cells of the case's uniform grid."""
    for d, frac, cells in (("x", _OFF_X, "m"), ("y", _OFF_Y, "n")):
        width = (case[f"{d}_domain%end"] - case[f"{d}_domain%beg"]) / (case[cells] + 1)
        case[f"patch_ib(1)%{d}_centroid"] += frac * width


# Convergence test specs.
# One TestCase per (problem, scheme) pair. Trace prefix "Convergence ->" is
# the filter handle (`./mfc.sh test --only Convergence`); convergence cases
# are skipped by default.

# Advection convergence cases. Cell-shift mode: T = K*h per resolution, compare
# q(T) to np.roll(q(0), +K) per dim. Cost is O(1) in N (Nt = K*c/CFL independent
# of resolution) — wins ~10-100x vs period mode (full advection period).
# WENO7/TENO7 stay in period mode: at typical N their cell-shift signal sinks
# below machine precision (h^8 < 1e-15 at N=64) before any rate develops.
#
# expected_order is always the scheme's spatial order p. The runner subtracts
# 1 from the displayed rate in cell-shift mode (where raw rate = p+1) so the
# reported "spatial order" matches expected_order in both modes.
_CONS_VARS_1D = [("density", 1), ("x-momentum", 2), ("energy", 3)]
_CONS_VARS_2D = [("density", 1), ("energy", 4)]
_CONS_VARS_3D = [("density", 1), ("energy", 5)]

# (label, extra_args, expected_order, tol, resolutions)
# WENO3-JS at smooth extrema empirically achieves ~1.5 in MFC (Henrick mapping
# enabled). MUSCL2 unlimited central → effective spatial order 2.
_CONVERGENCE_1D_SCHEMES = [
    ("WENO5", ["--order", "5", "--cfl", "0.02"], 5, 0.3, [32, 64, 128]),
    ("WENO3", ["--order", "3", "--cfl", "0.02"], 1.5, 0.3, [64, 128, 256]),
    ("WENO1", ["--order", "1", "--cfl", "0.02"], 1, 0.2, [64, 128, 256]),
    ("MUSCL2", ["--muscl", "--muscl-lim", "0", "--cfl", "0.02"], 2, 0.3, [64, 128, 256]),
    ("TENO5", ["--order", "5", "--teno", "--teno-ct", "1e-6", "--cfl", "0.02"], 5, 0.3, [32, 64, 128]),
    ("WENO5 -> face_bound 2", ["--order", "5", "--cfl", "0.02", "--face-bound", "2"], 5, 0.3, [32, 64, 128]),
]
# WENO7/TENO7 in 1D: period mode (full period T=1.0, see 1D case.py).
_CONVERGENCE_1D_PERIOD_SCHEMES = [
    ("WENO7", ["--order", "7", "--cfl", "0.005"], 7, 0.5, [64, 128]),
    ("TENO7", ["--order", "7", "--teno", "--teno-ct", "1e-9", "--cfl", "0.005"], 7, 0.5, [64, 128]),
]
# AMR, WENO5, one 2:1 block over the central half, period mode on one rank. With the linear ghost fill the coarse/fine
# interface sets the order: its second-order ghost values leave a second-order error in the few cells at the interface,
# so the L2 rate is 2.5 for a static block (lock-step or subcycled) and about 2 with the blocks following the wave. The
# quartic fill keeps the WENO5 rate for a static block and gives about 4 with regridding (fixed regrid interval in steps).
_AMR_ARGS = ["--order", "5", "--cfl", "0.02", "--amr"]
_CONVERGENCE_1D_AMR_SCHEMES = [
    ("AMR -> static linear", _AMR_ARGS, 2.5, 0.2, [32, 64, 128]),
    ("AMR -> static quartic", _AMR_ARGS + ["--amr-prolong", "2"], 5, 0.3, [32, 64, 128]),
    ("AMR -> subcycle linear", _AMR_ARGS + ["--amr-subcycle"], 2.5, 0.2, [32, 64, 128]),
    ("AMR -> subcycle quartic", _AMR_ARGS + ["--amr-prolong", "2", "--amr-subcycle"], 5, 0.3, [32, 64, 128]),
    ("AMR -> regrid linear", _AMR_ARGS + ["--amr-regrid", "10"], 2.0, 0.3, [64, 128, 256]),
    ("AMR -> regrid quartic", _AMR_ARGS + ["--amr-prolong", "2", "--amr-regrid", "10"], 4.0, 0.5, [64, 128, 256]),
    ("AMR -> regrid linear ratio 4", _AMR_ARGS + ["--amr-regrid", "10", "--amr-ratio", "4"], 2.0, 0.3, [64, 128, 256]),
    ("AMR -> regrid quartic ratio 4", _AMR_ARGS + ["--amr-prolong", "2", "--amr-regrid", "10", "--amr-ratio", "4"], 4.0, 0.5, [64, 128, 256]),
]

_CONVERGENCE_2D_SCHEMES = [
    ("WENO5", ["--order", "5", "--cfl", "0.02"], 5, 0.3, [32, 64, 96]),
    ("WENO3", ["--order", "3", "--cfl", "0.02"], 1.5, 0.3, [32, 64, 128]),
    ("WENO1", ["--order", "1", "--cfl", "0.02"], 1, 0.2, [32, 64, 128]),
    ("MUSCL2", ["--muscl", "--muscl-lim", "0", "--cfl", "0.02"], 2, 0.3, [32, 64, 128]),
    ("TENO5", ["--order", "5", "--teno", "--teno-ct", "1e-6", "--cfl", "0.02"], 5, 0.3, [32, 64, 96]),
    ("WENO5 -> face_bound 2", ["--order", "5", "--cfl", "0.02", "--face-bound", "2"], 5, 0.3, [32, 64, 96]),
]
_CONVERGENCE_2D_PERIOD_SCHEMES = [
    ("WENO7", ["--order", "7", "--cfl", "0.005"], 7, 0.5, [80, 96]),
    ("TENO7", ["--order", "7", "--teno", "--teno-ct", "1e-9", "--cfl", "0.005"], 7, 0.5, [80, 96]),
]

# 3D diagonal advection: only cell-shift mode (period T=1/3 with N^3 cells
# would dominate CI even at N=64). WENO7/TENO7 skipped — at N=64 with K=1
# the spatial error signal is below machine precision.
_CONVERGENCE_3D_SCHEMES = [
    ("WENO5", ["--order", "5", "--cfl", "0.02"], 5, 0.3, [32, 64]),
    ("WENO3", ["--order", "3", "--cfl", "0.02"], 1.5, 0.3, [32, 64]),
    ("WENO1", ["--order", "1", "--cfl", "0.02"], 1, 0.2, [32, 64]),
    ("MUSCL2", ["--muscl", "--muscl-lim", "0", "--cfl", "0.02"], 2, 0.3, [32, 64]),
    ("TENO5", ["--order", "5", "--teno", "--teno-ct", "1e-6", "--cfl", "0.02"], 5, 0.3, [32, 64]),
    ("WENO5 -> face_bound 2", ["--order", "5", "--cfl", "0.02", "--face-bound", "2"], 5, 0.3, [32, 64]),
]

# Sod L1 self-convergence: any conservative monotone scheme converges at L1
# rate ~1 (Godunov). SUPERBEE is over-compressive; min_N=128 skips its
# pre-asymptotic point.
_RES_SOD_DEFAULT = [128, 256, 512, 1024]
_CONVERGENCE_SOD_SCHEMES = [
    ("WENO1", ["--order", "1"], 1, 0.5, None),
    ("WENO3", ["--order", "3"], 1, 0.3, None),
    ("WENO5", ["--order", "5"], 1, 0.3, None),
    ("WENO7", ["--order", "7"], 1, 0.3, None),
    ("MUSCL-minmod", ["--muscl", "--muscl-lim", "1"], 1, 0.3, None),
    ("MUSCL-MC", ["--muscl", "--muscl-lim", "2"], 1, 0.3, None),
    ("MUSCL-VanLeer", ["--muscl", "--muscl-lim", "4"], 1, 0.3, None),
    ("MUSCL-SUPERBEE", ["--muscl", "--muscl-lim", "5"], 1, 0.5, 128),
    ("TENO5", ["--order", "5", "--teno", "--teno-ct", "1e-6"], 1, 0.3, None),
    ("TENO7", ["--order", "7", "--teno", "--teno-ct", "1e-9"], 1, 0.3, None),
]

# Temporal order: fixed N=512 / WENO5; vary CFL.
_CONVERGENCE_TEMPORAL_SCHEMES = [
    ("RK1", ["--order", "5", "--time-stepper", "1"], 1, 0.1, [0.10, 0.05]),
    ("RK2", ["--order", "5", "--time-stepper", "2"], 2, 0.2, [0.50, 0.25]),
    ("RK3", ["--order", "5", "--time-stepper", "3"], 3, 0.3, [0.50, 0.25]),
]


def add_convergence_cases(cases):
    num_ranks = 4

    def _h_sweep(case_path, ndim, cons_vars, extra_args, expected, tol, resolutions, cell_shift, ranks):
        return ConvergenceSpec(
            runner=run_h_sweep,
            case_path=case_path,
            extra_args=extra_args,
            expected_order=expected,
            tol=tol,
            cons_vars=cons_vars,
            resolutions=resolutions,
            ndim=ndim,
            cell_shift=cell_shift,
            num_ranks=ranks,  # ignored by run_h_sweep when cell_shift > 0
        )

    advection_groups = [
        (_CONVERGENCE_1D_SCHEMES, "1D", "examples/1D_euler_convergence/case.py", 1, _CONS_VARS_1D, 1, 1),
        (_CONVERGENCE_1D_PERIOD_SCHEMES, "1D", "examples/1D_euler_convergence/case.py", 1, _CONS_VARS_1D, 0, num_ranks),
        (_CONVERGENCE_1D_AMR_SCHEMES, "1D", "examples/1D_euler_convergence/case.py", 1, _CONS_VARS_1D, 0, 1),
        (_CONVERGENCE_2D_SCHEMES, "2D", "examples/2D_advection_convergence/case.py", 2, _CONS_VARS_2D, 1, 1),
        (_CONVERGENCE_2D_PERIOD_SCHEMES, "2D", "examples/2D_advection_convergence/case.py", 2, _CONS_VARS_2D, 0, num_ranks),
        (_CONVERGENCE_3D_SCHEMES, "3D", "examples/3D_advection_convergence/case.py", 3, _CONS_VARS_3D, 1, 1),
    ]
    for schemes, dim_label, case_path, ndim, cons_vars, cell_shift, ppn in advection_groups:
        for label, extra_args, expected, tol, resolutions in schemes:
            cases.append(
                define_convergence_case(
                    f"Convergence -> {dim_label} -> {label}",
                    spec=_h_sweep(case_path, ndim, cons_vars, extra_args, expected, tol, resolutions, cell_shift, ppn),
                    ppn=ppn,
                )
            )

    cases.append(
        define_convergence_case(
            "Convergence -> Mie-Gruneisen -> acoustic speed",
            spec=ConvergenceSpec(runner=run_mg_wave_speed, case_path="examples/1D_mg_acoustic/case.py", extra_args=["--a", "0.5"], expected_order=0.0, tol=1.0e-3, resolutions=[100, 200, 400]),
        )
    )
    cases.append(
        define_convergence_case(
            "Convergence -> JWL -> isentropic release",
            spec=ConvergenceSpec(runner=run_isentropic_release, case_path="examples/1D_isentropic_release/case.py", expected_order=0.0, tol=1.0e-3, resolutions=[200, 400, 800]),
        )
    )
    cases.append(
        define_convergence_case(
            "Convergence -> Vinet -> isentropic release",
            spec=ConvergenceSpec(
                runner=run_isentropic_release, case_path="examples/1D_isentropic_release/case.py", extra_args=["--eos", "vinet"], expected_order=0.0, tol=5.0e-3, resolutions=[200, 400, 800]
            ),
        )
    )
    cases.append(
        define_convergence_case(
            "Convergence -> Mie-Gruneisen -> Hugoniot -> cubic",
            spec=ConvergenceSpec(
                runner=run_mg_hugoniot, case_path="examples/1D_mg_impact/case.py", extra_args=["--s2", "0.3", "--s3", "0.05"], expected_order=0.0, tol=0.005, amps=[0.2, 0.5, 1.0, 1.2]
            ),
        )
    )
    cases.append(
        define_convergence_case(
            "Convergence -> Mie-Gruneisen -> Hugoniot",
            spec=ConvergenceSpec(runner=run_mg_hugoniot, case_path="examples/1D_mg_impact/case.py", expected_order=0.0, tol=0.005, amps=[0.2, 0.5, 1.0, 1.5]),
        )
    )
    for label, extra_args, expected, tol, min_N in _CONVERGENCE_SOD_SCHEMES:
        resolutions = [N for N in _RES_SOD_DEFAULT if min_N is None or N >= min_N]
        cases.append(
            define_convergence_case(
                f"Convergence -> Sod -> {label}",
                spec=ConvergenceSpec(
                    runner=run_sod_l1,
                    case_path="examples/1D_sod_convergence/case.py",
                    extra_args=extra_args,
                    expected_order=expected,
                    tol=tol,
                    resolutions=resolutions,
                    num_ranks=num_ranks,
                ),
                ppn=num_ranks,
            )
        )

    for label, extra_args, expected, tol, cfls in _CONVERGENCE_TEMPORAL_SCHEMES:
        cases.append(
            define_convergence_case(
                f"Convergence -> Temporal -> {label}",
                spec=ConvergenceSpec(
                    runner=run_dt_sweep,
                    case_path="examples/1D_euler_convergence/case.py",
                    extra_args=extra_args,
                    expected_order=expected,
                    tol=tol,
                    cons_vars=_CONS_VARS_1D,
                    cfls=cfls,
                    fixed_N=512,
                    num_ranks=num_ranks,
                ),
                ppn=num_ranks,
            )
        )

    # Hypoelastic shear-contact amplitude order (see examples/2D_hypo_shear_contact):
    # HLLD's paired tangential momentum/energy star fluxes give a quadratic pressure
    # response to a tau_xy jump; HLLC's mismatched weights give linear. The
    # HLLC leg is the control that the case still discriminates (with v0 = 0 both
    # solvers are quadratic, so a drifted case would silently pass HLLD alone).
    for label, solver, expected, tol in [("HLLD", "hlld", 2.0, 0.1), ("HLLC", "hllc", 1.0, 0.2)]:
        cases.append(
            define_convergence_case(
                f"Convergence -> HypoShearContact -> {label}",
                spec=ConvergenceSpec(
                    runner=run_amp_sweep,
                    case_path="examples/2D_hypo_shear_contact/case.py",
                    extra_args=["--solver", solver],
                    expected_order=expected,
                    tol=tol,
                    amps=[1.0e-3, 2.0e-3, 4.0e-3, 8.0e-3, 1.6e-2],
                ),
                ppn=1,
            )
        )
    _visc_rate_cases(cases)


def _visc_rate_cases(cases):
    """One-step viscous rates of manufactured flows (convergence.run_visc_rate) on 16^2 (16^3) cells: axisymmetric and 3D
    cylindrical near the axis, for both weno_Re_flux, and the power-law shear rate in cylindrical and Cartesian coordinates."""
    base = {
        "run_time_info": "F",
        "x_domain%beg": 0.0,
        "x_domain%end": 1.0,
        "y_domain%beg": 0.0,
        "y_domain%end": 1.0,
        "m": 15,
        "n": 15,
        "p": 0,
        "dt": 1.0e-5,
        "num_patches": 1,
        "model_eqns": 2,
        "num_fluids": 1,
        "weno_order": 3,
        "weno_eps": 1.0e-16,
        "riemann_solver": 2,
        "wave_speeds": 1,
        "avg_state": 2,
        "bc_x%beg": -1,
        "bc_x%end": -1,
        "bc_y%beg": -3,
        "bc_y%end": -3,
        "cyl_coord": "F",
        "patch_icpp(1)%geometry": 3,
        "patch_icpp(1)%x_centroid": 0.5,
        "patch_icpp(1)%y_centroid": 0.5,
        "patch_icpp(1)%length_x": 1.0,
        "patch_icpp(1)%length_y": 1.0,
        "patch_icpp(1)%vel(1)": 0.0,
        "patch_icpp(1)%vel(2)": 0.0,
        "patch_icpp(1)%pres": 1.0,
        "patch_icpp(1)%alpha_rho(1)": 1.0,
        "patch_icpp(1)%alpha(1)": 1.0,
        "fluid_pp(1)%gamma": 2.5,
        "fluid_pp(1)%pi_inf": 0.0,
        "precision": 2,
        "viscous": "T",
        "fluid_pp(1)%Re(1)": 100.0,
    }
    axisym = {**base, "cyl_coord": "T", "bc_y%beg": -2}
    cyl3d = {**axisym, "p": 15, "z_domain%beg": 0.0, "z_domain%end": 2.0 * math.pi, "bc_y%beg": -14, "bc_z%beg": -1, "bc_z%end": -1}
    cyl3d.update({"patch_icpp(1)%geometry": 9, "patch_icpp(1)%y_centroid": 0.0, "patch_icpp(1)%length_y": 2.0, "patch_icpp(1)%z_centroid": 0.0})
    cyl3d.update({"patch_icpp(1)%length_z": 2.0, "patch_icpp(1)%vel(3)": 0.0})
    power_law = {"fluid_pp(1)%non_newtonian": "T", "fluid_pp(1)%K": 0.01, "fluid_pp(1)%nn": 0.5, "fluid_pp(1)%mu_min": 1.0e-8, "fluid_pp(1)%mu_max": 10.0}
    # hb_m set: the cylindrical checks isolate the shear rate from the tau0 = 0 yield term the Cartesian one covers
    cyl_power_law = {**power_law, "fluid_pp(1)%hb_m": 1.0}
    checks = []
    for wrf in ("F", "T"):
        rf = {"weno_Re_flux": wrf, "weno_avg": wrf}
        checks.append((f"2D axisymmetric -> weno_Re_flux={wrf}", {**axisym, **rf}, ["poiseuille", "radial"], 2.0e-3))
        # quartic: the axis row's radial gradient (central across the axis) is second order but not exact
        flows3d = ["poiseuille", "rotation"] + (["quartic"] if wrf == "F" else [])
        checks.append((f"3D cylindrical -> weno_Re_flux={wrf}", {**cyl3d, **rf}, flows3d, 3.0e-3 if wrf == "F" else 5.0e-3))
        checks.append((f"2D axisymmetric -> power law -> weno_Re_flux={wrf}", {**axisym, **rf, **cyl_power_law}, ["radial"], 1.0e-3))
        # the Cartesian shears' theta-derivatives carry the 16-cell azimuthal truncation error (about 4 %)
        checks.append((f"3D cylindrical -> power law -> weno_Re_flux={wrf}", {**cyl3d, **rf, **cyl_power_law}, ["radial", "cross_shear", "axial_shear"], 5.0e-2))
    # tau0 = 0 and hb_m unset: the yield term must drop out rather than turn the viscosity into mu_min
    checks.append(("2D Cartesian -> power law", {**base, **power_law}, ["shear"], 1.0e-3))
    for label, params, flows, tol in checks:
        spec = ConvergenceSpec(runner=run_visc_rate, case_path="", expected_order=0.0, tol=tol, params=params, flows=flows)
        cases.append(define_convergence_case(f"Convergence -> Viscous rate -> {label}", spec))

    # Axisymmetric capillary force on the half-width axis row, one step (see run_capillary_axis). The plain central gradient
    # over that row's uneven stencil left a constant 35% error there.
    st_axis = {
        "x_domain%beg": -1.0,
        "x_domain%end": 1.0,
        "y_domain%beg": 0.0,
        "y_domain%end": 1.0,
        "p": 0,
        "cyl_coord": "T",
        "dt": 1.0e-8,
        "model_eqns": 2,
        "num_fluids": 2,
        "num_patches": 1,
        "weno_order": 1,
        "riemann_solver": 2,
        "wave_speeds": 1,
        "avg_state": 2,
        "mpp_lim": "F",
        "mixture_err": "F",
        "bc_x%beg": -3,
        "bc_x%end": -3,
        "bc_y%beg": -2,
        "bc_y%end": -3,
        "surface_tension": "T",
        "sigma": 1.0,
        "format": 1,
        "precision": 2,
        "prim_vars_wrt": "F",
        "fluid_pp(1)%gamma": 1.0 / 0.4,
        "fluid_pp(1)%pi_inf": 0.0,
        "fluid_pp(2)%gamma": 1.0 / 1.5,
        "fluid_pp(2)%pi_inf": 0.0,
        "patch_icpp(1)%geometry": 3,
        "patch_icpp(1)%x_centroid": 0.0,
        "patch_icpp(1)%y_centroid": 0.5,
        "patch_icpp(1)%length_x": 4.0,
        "patch_icpp(1)%length_y": 2.0,
        "patch_icpp(1)%vel(1)": 0.0,
        "patch_icpp(1)%vel(2)": 0.0,
        "patch_icpp(1)%pres": 1.0,
        "patch_icpp(1)%alpha_rho(1)": 0.5,
        "patch_icpp(1)%alpha(1)": 0.5,
        "patch_icpp(1)%alpha_rho(2)": 0.05,
        "patch_icpp(1)%alpha(2)": 0.5,
        "patch_icpp(1)%cf_val": 0.0,
    }
    cases.append(
        define_convergence_case(
            "Convergence -> Surface Tension -> Axisymmetric -> axis row force",
            spec=ConvergenceSpec(runner=run_capillary_axis, case_path="", expected_order=2.0, tol=0.5, params=st_axis, resolutions=[32, 64, 128]),
        )
    )

    _cbc_hoop_check(cases)
    _rest_step_check(cases)
    _drop_mode2_check(cases)
    _capillary_work_check(cases)
    _csf_drop_checks(cases)
    _ib_axisym_force_check(cases)
    _ib_cyl3d_force_check(cases)
    _ib_cyl3d_released(cases)


def _axisym_drop(**mods) -> dict:
    """Capillary drop of radius 1 on the axis, 2D axisymmetric, 5-equation model, HLLC/WENO5, started at the Laplace pressure:
    the setup of #2589 at 13 cells per radius, 50 steps. Its pressure jump makes the HLLC star pressure differ from the side
    pressures at the interface faces, so it guards the radial geometric source as well as the capillary axis and hoop terms."""
    eps = 1.0e-9
    drop = {
        "m": 51,
        "n": 25,
        "p": 0,
        "dt": 3.8e-3,
        "t_step_start": 0,
        "t_step_stop": 50,
        "t_step_save": 50,
        "cyl_coord": "T",
        "x_domain%beg": -2.0,
        "x_domain%end": 2.0,
        "y_domain%beg": 0.0,
        "y_domain%end": 2.0,
        "bc_x%beg": -3,
        "bc_x%end": -3,
        "bc_y%beg": -2,
        "bc_y%end": -3,
        "num_patches": 2,
        "num_fluids": 2,
        "model_eqns": 2,
        "mpp_lim": "F",
        "mixture_err": "T",
        "time_stepper": 3,
        "weno_order": 5,
        "weno_eps": 1.0e-16,
        "mapped_weno": "T",
        "mp_weno": "T",
        "weno_avg": "T",
        "riemann_solver": 2,
        "wave_speeds": 1,
        "avg_state": 2,
        "format": 1,
        "precision": 2,
        "surface_tension": "T",
        "sigma": 0.05,
        "fluid_pp(1)%eos": "stiffened_gas",
        "fluid_pp(1)%gamma": 1.0 / 3.4,
        "fluid_pp(1)%pi_inf": 4.4 / 3.4,
        "fluid_pp(2)%eos": "ideal_gas",
        "fluid_pp(2)%gamma": 2.5,
        "patch_icpp(1)%geometry": 3,
        "patch_icpp(1)%x_centroid": 0.0,
        "patch_icpp(1)%y_centroid": 1.0,
        "patch_icpp(1)%length_x": 8.0,
        "patch_icpp(1)%length_y": 4.0,
        "patch_icpp(1)%pres": 1.0,
        "patch_icpp(1)%alpha_rho(1)": eps,
        "patch_icpp(1)%alpha_rho(2)": 0.1 * (1.0 - eps),
        "patch_icpp(1)%alpha(1)": eps,
        "patch_icpp(1)%alpha(2)": 1.0 - eps,
        "patch_icpp(1)%cf_val": 0,
        "patch_icpp(2)%geometry": 2,
        "patch_icpp(2)%x_centroid": 0.0,
        "patch_icpp(2)%y_centroid": 0.0,
        "patch_icpp(2)%radius": 1.0,
        "patch_icpp(2)%alter_patch(1)": "T",
        "patch_icpp(2)%smoothen": "T",
        "patch_icpp(2)%smooth_patch_id": 1,
        "patch_icpp(2)%smooth_coeff": 0.95,
        "patch_icpp(2)%pres": 1.1,
        "patch_icpp(2)%alpha_rho(1)": 1.0 - eps,
        "patch_icpp(2)%alpha_rho(2)": 0.1 * eps,
        "patch_icpp(2)%alpha(1)": 1.0 - eps,
        "patch_icpp(2)%alpha(2)": eps,
        "patch_icpp(2)%cf_val": 1,
        **{f"patch_icpp({i})%vel({d})": 0.0 for i in (1, 2) for d in (1, 2)},
    }
    return {**drop, **mods}


def _planar_drop(**mods) -> dict:
    """The drop of _axisym_drop in planar 2D: radius 1 at the centre of [-2, 2]^2 (reflective walls), at its Laplace pressure."""
    planar = {"cyl_coord": "F", "n": 51, "y_domain%beg": -2.0, "bc_y%beg": -3, "patch_icpp(1)%y_centroid": 0.0, "patch_icpp(1)%length_y": 8.0, "patch_icpp(2)%pres": 1.05}
    return _axisym_drop(**{**planar, **mods})


def _csf_drop_checks(cases):
    """The balanced-force surface tension model (surface_tension_model = 2): a drop at rest stays near rest at its Laplace pressure
    (see run_csf_static_drop), and a mode-2 drop oscillates with Rayleigh's period (run_csf_drop_period), planar and
    axisymmetric."""
    csf = {"surface_tension_model": 2}
    static = _planar_drop(**csf, t_step_stop=400, t_step_save=40)
    spec = ConvergenceSpec(runner=run_csf_static_drop, case_path="", expected_order=0.0, tol=0.04, params={"planar": static})
    cases.append(define_convergence_case("Convergence -> Surface Tension -> Balanced force -> static drop", spec))
    mode2 = _planar_drop(**csf, **{"patch_icpp(2)%geometry": 13, "patch_icpp(2)%fourier_cos(2)": 0.05, "t_step_stop": 3000, "t_step_save": 30})
    spec = ConvergenceSpec(runner=run_csf_drop_period, case_path="", expected_order=0.0, tol=0.08, params=mode2)
    cases.append(define_convergence_case("Convergence -> Surface Tension -> Balanced force -> planar mode-2 period", spec))
    static = _axisym_drop(**csf, t_step_stop=400, t_step_save=40)
    spec = ConvergenceSpec(runner=run_csf_static_drop, case_path="", expected_order=0.0, tol=0.08, params={"axisym": static})
    cases.append(define_convergence_case("Convergence -> Surface Tension -> Balanced force -> axisymmetric static drop", spec))
    mode2 = _axisym_drop(**csf, **{"patch_icpp(2)%geometry": 13, "patch_icpp(2)%fourier_cos(2)": 0.05, "t_step_stop": 3000, "t_step_save": 30})
    spec = ConvergenceSpec(runner=run_csf_drop_period, case_path="", expected_order=0.0, tol=0.06, params=mode2)
    cases.append(define_convergence_case("Convergence -> Surface Tension -> Balanced force -> axisymmetric mode-2 period", spec))
    # curvature cap: a drop of radius 0.15 (1.95 cells) at uniform pressure, and the static drop of 13 cells per radius
    small = {f"model {i}": _planar_drop(surface_tension_model=i, curvature_cap=0.25, t_step_stop=100, t_step_save=10, **{"patch_icpp(2)%radius": 0.15, "patch_icpp(2)%pres": 1.0}) for i in (1, 2)}
    resolved = {f"model {i}": _planar_drop(surface_tension_model=i, curvature_cap=0.5, t_step_stop=50, t_step_save=50) for i in (1, 2)}
    spec = ConvergenceSpec(runner=run_curvature_cap, case_path="", expected_order=0.0, tol=0.2, params={"small": small, "resolved": resolved})
    cases.append(define_convergence_case("Convergence -> Surface Tension -> curvature cap", spec))


def _drop_mode2_check(cases):
    """The drop of _axisym_drop started in a mode-2 shape r = 1 + 0.05 cos(2 theta), two periods (5 t_c): its deformation must
    not grow (see run_drop_mode2)."""
    params = _axisym_drop(**{"patch_icpp(2)%geometry": 13, "patch_icpp(2)%fourier_cos(2)": 0.05, "t_step_stop": 5916, "t_step_save": 116})
    spec = ConvergenceSpec(runner=run_drop_mode2, case_path="", expected_order=0.0, tol=1.0, params=params)
    cases.append(define_convergence_case("Convergence -> Surface Tension -> Axisymmetric -> mode-2 drop does not grow", spec))


def _capillary_work_check(cases):
    """The drop of _axisym_drop on a coarse first-order grid with a sheared flow written in, one forward-Euler step with and
    without sigma (see run_capillary_work), in 2D planar and axisymmetric and in 3D Cartesian and cylindrical: the capillary
    energy change must be the work u.F of the capillary momentum change."""
    coarse = {"m": 31, "n": 15, "dt": 1.0e-4, "weno_order": 1, "mapped_weno": "F", "mp_weno": "F", "weno_avg": "F"}
    sphere = {"patch_icpp(2)%geometry": 8, "patch_icpp(2)%z_centroid": 0.0, **{f"patch_icpp({i})%vel(3)": 0.0 for i in (1, 2)}}
    geo = {
        "2D": {"cyl_coord": "F"},
        "2D axi": {},
        "3D": {
            "cyl_coord": "F",
            "p": 15,
            "z_domain%beg": -2.0,
            "z_domain%end": 2.0,
            "bc_z%beg": -3,
            "bc_z%end": -3,
            "patch_icpp(1)%geometry": 9,
            "patch_icpp(1)%z_centroid": 0.0,
            "patch_icpp(1)%length_z": 8.0,
            "y_domain%beg": -2.0,
            "n": 31,
            "bc_y%beg": -3,
            "patch_icpp(1)%y_centroid": 0.0,
            **sphere,
        },
        "3D cyl": {
            "p": 15,
            "z_domain%beg": 0.0,
            "z_domain%end": 2.0 * math.pi,
            "bc_y%beg": -14,
            "bc_z%beg": -1,
            "bc_z%end": -1,
            "patch_icpp(1)%geometry": 10,
            "patch_icpp(1)%y_centroid": 0.0,
            "patch_icpp(1)%z_centroid": 0.0,
            "patch_icpp(1)%radius": 8.0,
            "patch_icpp(1)%length_y": -1.0e6,
            "patch_icpp(1)%length_z": -1.0e6,
            **sphere,
        },
    }
    spec = ConvergenceSpec(runner=run_capillary_work, case_path="", expected_order=0.0, tol=1.0e-8, params={d: _axisym_drop(**{**coarse, **g}) for d, g in geo.items()})
    cases.append(define_convergence_case("Convergence -> Surface Tension -> capillary work", spec))


def _rest_step_check(cases):
    """A 1% pressure step at rest, one forward-Euler step (see run_rest_step), 2D axisymmetric and 3D cylindrical: the radial
    momentum change across an r step must match the axial one across an x step, and a theta step must leave the radial
    momentum at rest."""
    base = {
        "run_time_info": "F",
        "x_domain%beg": 0.0,
        "x_domain%end": 1.0,
        "y_domain%beg": 0.0,
        "y_domain%end": 1.0,
        "m": 15,
        "n": 15,
        "cyl_coord": "T",
        "dt": 1.0e-6,
        "num_patches": 1,
        "model_eqns": 2,
        "num_fluids": 1,
        "mpp_lim": "F",
        "mixture_err": "F",
        "weno_order": 1,
        "weno_eps": 1.0e-16,
        "riemann_solver": 2,
        "wave_speeds": 1,
        "avg_state": 2,
        "bc_x%beg": -3,
        "bc_x%end": -3,
        "bc_y%end": -3,
        "format": 1,
        "precision": 2,
        "patch_icpp(1)%x_centroid": 0.5,
        "patch_icpp(1)%length_x": 2.0,
        "patch_icpp(1)%vel(1)": 0.0,
        "patch_icpp(1)%vel(2)": 0.0,
        "patch_icpp(1)%pres": 1.0,
        "patch_icpp(1)%alpha_rho(1)": 1.0,
        "patch_icpp(1)%alpha(1)": 1.0,
        "fluid_pp(1)%gamma": 1.0 / (1.4 - 1.0),
        "fluid_pp(1)%pi_inf": 0.0,
    }
    geo = {
        "2D": {"bc_y%beg": -2, "patch_icpp(1)%geometry": 3, "patch_icpp(1)%y_centroid": 0.5, "patch_icpp(1)%length_y": 2.0},
        "3D": {
            "p": 15,
            "z_domain%beg": 0.0,
            "z_domain%end": 2.0 * math.pi,
            "bc_y%beg": -14,
            "bc_z%beg": -1,
            "bc_z%end": -1,
            "patch_icpp(1)%geometry": 10,
            "patch_icpp(1)%y_centroid": 0.0,
            "patch_icpp(1)%z_centroid": 0.0,
            "patch_icpp(1)%radius": 5.0,
            "patch_icpp(1)%vel(3)": 0.0,
        },
    }
    # the geometric source's rho u_n^2 / r leaves ~2e-4; the side pressure in it left 1/(2k), ~7% on row 7
    spec = ConvergenceSpec(runner=run_rest_step, case_path="", expected_order=0.0, tol=2.0e-3, params={d: {**base, **g} for d, g in geo.items()})
    cases.append(define_convergence_case("Convergence -> Cylindrical -> HLLC geometric source -> pressure step at rest", spec))


def _ib_axisym_force_check(cases):
    """2D axisymmetric immersed bodies at rest in gas at rest (convergence.run_ib_force_at_rest): a sphere on the axis and a torus
    off it, at uniform pressure (zero force) and in p = 1 + G x (the axial buoyancy -G V of the 3D body), one forward-Euler step.
    The sphere is 2.3% low here (1.0% at 20 cells per radius); before the r-weighting it was 50% high with a radial force."""
    N = 40  # cells per unit length: R = 0.25 is 10 cells
    base = {
        "run_time_info": "F",
        "x_domain%beg": -1.0,
        "x_domain%end": 1.0,
        "y_domain%beg": 0.0,
        "y_domain%end": 2.0,
        "m": 2 * N - 1,
        "n": 2 * N - 1,
        "cyl_coord": "T",
        "dt": 1.0e-6,
        "num_patches": 1,
        "model_eqns": 2,
        "num_fluids": 1,
        "mpp_lim": "F",
        "mixture_err": "F",
        "weno_order": 5,
        "weno_eps": 1.0e-16,
        "mapped_weno": "T",
        "riemann_solver": 2,
        "wave_speeds": 1,
        "avg_state": 2,
        "bc_x%beg": -3,
        "bc_x%end": -3,
        "bc_y%beg": -2,
        "bc_y%end": -3,
        "format": 1,
        "precision": 2,
        "patch_icpp(1)%geometry": 3,
        "patch_icpp(1)%x_centroid": 0.0,
        "patch_icpp(1)%y_centroid": 1.0,
        "patch_icpp(1)%length_x": 2.0,
        "patch_icpp(1)%length_y": 2.0,
        "patch_icpp(1)%vel(1)": 0.0,
        "patch_icpp(1)%vel(2)": 0.0,
        "patch_icpp(1)%pres": 1.0,
        "patch_icpp(1)%alpha_rho(1)": 1.0,
        "patch_icpp(1)%alpha(1)": 1.0,
        "fluid_pp(1)%gamma": 1.0 / (1.4 - 1.0),
        "fluid_pp(1)%pi_inf": 0.0,
        "ib": "T",
        "num_ibs": 1,
        "fd_order": 2,
        "ib_force_wrt": "T",
        "patch_ib(1)%geometry": 2,
        "patch_ib(1)%x_centroid": _OFF_X / N,
        "patch_ib(1)%radius": 0.25,
        "patch_ib(1)%slip": "F",
    }
    R, yc = 0.25, 0.6
    bodies = {"sphere on the axis": (0.0, 4.0 / 3.0 * math.pi * R**3), "torus": (yc, 2.0 * math.pi**2 * R**2 * yc)}
    params = {f"{name}, {label}": ({**base, "patch_ib(1)%y_centroid": y}, V, G) for name, (y, V) in bodies.items() for label, G in (("uniform p", 0.0), ("p = 1 + 0.01 x", 0.01))}
    spec = ConvergenceSpec(runner=run_ib_force_at_rest, case_path="", expected_order=0.0, tol=4.0e-2, params=params)
    cases.append(define_convergence_case("Convergence -> IBM -> Axisymmetric -> force on a body at rest", spec))

    # A two-way slip sphere (mass 2 rho V) released on the axis under g_x from the hydrostatic state: buoyancy and the added mass
    # rho V/2 give a = 0.4 g (0.5 g without added mass), 5 cells per radius, over 2.5-7.5 acoustic radius-crossing times.
    # a/g = 0.424 here; refined to 20 cells per radius it nears 0.4 (0.405)
    L, N, g = 2.0, 20, 0.01
    V = 4.0 / 3.0 * math.pi * R**3
    released = {**base, "x_domain%beg": -L, "x_domain%end": L, "y_domain%end": 2 * L, "m": int(2 * L * N) - 1, "n": int(2 * L * N) - 1}
    released.update({"patch_icpp(1)%x_centroid": 0.0, "patch_icpp(1)%y_centroid": L, "patch_icpp(1)%length_x": 2 * L, "patch_icpp(1)%length_y": 2 * L})
    released.update({"patch_ib(1)%x_centroid": _OFF_X / N, "patch_ib(1)%y_centroid": 0.0, "patch_ib(1)%moving_ibm": 2, "patch_ib(1)%mass": 2.0 * V, "patch_ib(1)%slip": "T"})
    released.update({"bf_x": "T", "k_x": 0.0, "w_x": 0.0, "p_x": 0.0, "g_x": g, "time_stepper": 3, "dt": 0.01, "t_step_stop": 200, "t_step_save": 200})
    spec = ConvergenceSpec(runner=run_ib_axisym_added_mass, case_path="", expected_order=0.0, tol=1.0e-1, params={"case": released, "V": V, "window": (0.5, 1.5)})
    cases.append(define_convergence_case("Convergence -> IBM -> Axisymmetric -> released sphere -> buoyancy and added mass", spec))


def _ib_cyl3d_force_check(cases):
    """3D cylindrical immersed bodies at rest in gas at rest (convergence.run_ib_force_at_rest), placed in Cartesian space: a
    sphere on the axis, one across the theta = 0 seam, a cuboid and an ellipsoid off the axis and a cylinder on it. Their marked cells must be those of the analytic
    body, the force zero at uniform pressure and the buoyancy -G V in p = 1 + G . X, one forward-Euler step."""
    N = 40  # cells per unit length in x and r; 128 in theta
    base = {
        "run_time_info": "F",
        "x_domain%beg": -0.5,
        "x_domain%end": 0.5,
        "y_domain%beg": 0.0,
        "y_domain%end": 1.0,
        "z_domain%beg": 0.0,
        "z_domain%end": 2.0 * math.pi,
        "m": N - 1,
        "n": N - 1,
        "p": 127,
        "cyl_coord": "T",
        "dt": 1.0e-6,
        "num_patches": 1,
        "model_eqns": 2,
        "num_fluids": 1,
        "mpp_lim": "F",
        "mixture_err": "F",
        "weno_order": 5,
        "weno_eps": 1.0e-16,
        "mapped_weno": "T",
        "riemann_solver": 2,
        "wave_speeds": 1,
        "avg_state": 2,
        "bc_x%beg": -3,
        "bc_x%end": -3,
        "bc_y%beg": -14,
        "bc_y%end": -3,
        "bc_z%beg": -1,
        "bc_z%end": -1,
        "format": 1,
        "precision": 2,
        "patch_icpp(1)%geometry": 9,
        "patch_icpp(1)%x_centroid": 0.0,
        "patch_icpp(1)%y_centroid": 0.0,
        "patch_icpp(1)%z_centroid": 0.0,
        "patch_icpp(1)%length_x": 1.0,
        "patch_icpp(1)%length_y": 2.0,
        "patch_icpp(1)%length_z": 2.0,
        "patch_icpp(1)%vel(1)": 0.0,
        "patch_icpp(1)%vel(2)": 0.0,
        "patch_icpp(1)%vel(3)": 0.0,
        "patch_icpp(1)%pres": 1.0,
        "patch_icpp(1)%alpha_rho(1)": 1.0,
        "patch_icpp(1)%alpha(1)": 1.0,
        "fluid_pp(1)%gamma": 1.0 / (1.4 - 1.0),
        "fluid_pp(1)%pi_inf": 0.0,
        "ib": "T",
        "num_ibs": 1,
        "fd_order": 2,
        "ib_force_wrt": "T",
        "patch_ib(1)%slip": "F",
    }
    box, ell = (0.3, 0.2, 0.25), (0.3, 0.4, 0.2)
    bodies = {
        "sphere on the axis": (
            {"patch_ib(1)%geometry": 8, "patch_ib(1)%radius": 0.25, "patch_ib(1)%x_centroid": _OFF_X / N, "patch_ib(1)%y_centroid": 0.0, "patch_ib(1)%z_centroid": 0.0},
            4.0 / 3.0 * math.pi * 0.25**3,
        ),
        "sphere across theta = 0": (
            {"patch_ib(1)%geometry": 8, "patch_ib(1)%radius": 0.2, "patch_ib(1)%x_centroid": _OFF_X / N, "patch_ib(1)%y_centroid": 0.03, "patch_ib(1)%z_centroid": 0.6},
            4.0 / 3.0 * math.pi * 0.2**3,
        ),
        "cuboid": (
            {
                "patch_ib(1)%geometry": 9,
                "patch_ib(1)%length_x": box[0],
                "patch_ib(1)%length_y": box[1],
                "patch_ib(1)%length_z": box[2],
                "patch_ib(1)%x_centroid": -0.1,
                "patch_ib(1)%y_centroid": 0.35,
                "patch_ib(1)%z_centroid": -0.3,
            },
            box[0] * box[1] * box[2],
        ),
        "ellipsoid": (
            {
                "patch_ib(1)%geometry": 13,
                "patch_ib(1)%length_x": ell[0],
                "patch_ib(1)%length_y": ell[1],
                "patch_ib(1)%length_z": ell[2],
                "patch_ib(1)%x_centroid": 0.05,
                "patch_ib(1)%y_centroid": -0.4,
                "patch_ib(1)%z_centroid": 0.2,
            },
            math.pi / 6.0 * ell[0] * ell[1] * ell[2],
        ),
        "cylinder on the axis": (
            {"patch_ib(1)%geometry": 10, "patch_ib(1)%radius": 0.15, "patch_ib(1)%length_x": 0.4, "patch_ib(1)%x_centroid": _OFF_X / N, "patch_ib(1)%y_centroid": 0.0, "patch_ib(1)%z_centroid": 0.0},
            math.pi * 0.15**2 * 0.4,
        ),
    }
    G = (0.01, 0.02, -0.015)
    params = {f"{name}, {label}": ({**base, **body}, V, g) for name, (body, V) in bodies.items() for label, g in (("uniform p", (0.0, 0.0, 0.0)), ("p = 1 + G . X", G))}
    spec = ConvergenceSpec(runner=run_ib_force_at_rest, case_path="", expected_order=0.0, tol=2.0e-2, params=params)
    cases.append(define_convergence_case("Convergence -> IBM -> 3D cylindrical -> markers and force on a body at rest", spec))


def _ib_cyl3d_released(cases):
    """3D cylindrical: a two-way slip sphere (mass 2 rho V) released under g_x from the hydrostatic state, as the 2D axisymmetric
    case: buoyancy and the added mass rho V/2 give a = 0.4 g (0.5 g without added mass). On the axis and off it, where the body
    must also keep moving along x, 5 cells per radius: a/g = 0.388 on the axis and 0.397 off it (0.396 in 3D Cartesian), and the
    transverse speed off the axis stays below 1e-3 of the axial one (roundoff in Cartesian coordinates)."""
    L, N, g, R = 2.0, 20, 0.01, 0.25
    V = 4.0 / 3.0 * math.pi * R**3
    base = {
        "run_time_info": "F",
        "x_domain%beg": -L,
        "x_domain%end": L,
        "y_domain%beg": 0.0,
        "y_domain%end": L,
        "z_domain%beg": 0.0,
        "z_domain%end": 2.0 * math.pi,
        "m": int(2 * L * N) - 1,
        "n": int(L * N) - 1,
        "cyl_coord": "T",
        "num_patches": 1,
        "model_eqns": 2,
        "num_fluids": 1,
        "mpp_lim": "F",
        "mixture_err": "F",
        "weno_order": 5,
        "weno_eps": 1.0e-16,
        "mapped_weno": "T",
        "riemann_solver": 2,
        "wave_speeds": 1,
        "avg_state": 2,
        "bc_x%beg": -3,
        "bc_x%end": -3,
        "bc_y%beg": -14,
        "bc_y%end": -3,
        "bc_z%beg": -1,
        "bc_z%end": -1,
        "format": 1,
        "precision": 2,
        "patch_icpp(1)%geometry": 9,
        "patch_icpp(1)%x_centroid": 0.0,
        "patch_icpp(1)%y_centroid": 0.0,
        "patch_icpp(1)%z_centroid": 0.0,
        "patch_icpp(1)%length_x": 2 * L,
        "patch_icpp(1)%length_y": 2 * L,
        "patch_icpp(1)%length_z": 2 * L,
        "patch_icpp(1)%vel(1)": 0.0,
        "patch_icpp(1)%vel(2)": 0.0,
        "patch_icpp(1)%vel(3)": 0.0,
        "patch_icpp(1)%pres": 1.0,
        "patch_icpp(1)%alpha_rho(1)": 1.0,
        "patch_icpp(1)%alpha(1)": 1.0,
        "fluid_pp(1)%gamma": 1.0 / (1.4 - 1.0),
        "fluid_pp(1)%pi_inf": 0.0,
        "ib": "T",
        "num_ibs": 1,
        "fd_order": 2,
        "ib_force_wrt": "T",
        "patch_ib(1)%geometry": 8,
        "patch_ib(1)%radius": R,
        "patch_ib(1)%x_centroid": _OFF_X / N,
        "patch_ib(1)%moving_ibm": 2,
        "patch_ib(1)%mass": 2.0 * V,
        "patch_ib(1)%slip": "T",
        "bf_x": "T",
        "k_x": 0.0,
        "w_x": 0.0,
        "p_x": 0.0,
        "g_x": g,
        "time_stepper": 3,
        "dt": 0.01,
        "t_step_stop": 200,
        "t_step_save": 200,
    }
    on_axis = {**base, "p": 31, "patch_ib(1)%y_centroid": 0.0, "patch_ib(1)%z_centroid": 0.0}
    off_axis = {**base, "p": 63, "patch_ib(1)%y_centroid": -0.35, "patch_ib(1)%z_centroid": 0.45}
    for label, case, extra in (("on the axis", on_axis, {}), ("off the axis", off_axis, {"perp_tol": 1.0e-2})):
        spec = ConvergenceSpec(runner=run_ib_axisym_added_mass, case_path="", expected_order=0.0, tol=5.0e-2, params={"case": case, "V": V, "window": (0.5, 1.5), **extra})
        cases.append(define_convergence_case(f"Convergence -> IBM -> 3D cylindrical -> released sphere {label} -> buoyancy and added mass", spec))


def _cbc_hoop_check(cases):
    """One forward-Euler step with a characteristic BC at r = R and u_r = 0.01 r (written into the initial state by
    run_cbc_hoop), 2D axisymmetric (r in [1, 2]) and 3D cylindrical (r in [0, 2], 8 theta cells): the boundary cell's dp/dt
    and drho/dt must be the 1D LODI rate plus one hoop term."""
    base = {
        "run_time_info": "F",
        "x_domain%beg": 0.0,
        "x_domain%end": 0.2,
        "y_domain%end": 2.0,
        "m": 5,
        "cyl_coord": "T",
        "dt": 1.0e-6,
        "num_patches": 1,
        "model_eqns": 2,
        "num_fluids": 1,
        "mpp_lim": "F",
        "mixture_err": "F",
        "weno_order": 1,
        "weno_eps": 1.0e-16,
        "riemann_solver": 2,
        "wave_speeds": 1,
        "avg_state": 2,
        "bc_x%beg": -1,
        "bc_x%end": -1,
        "format": 1,
        "precision": 2,
        "patch_icpp(1)%x_centroid": 0.1,
        "patch_icpp(1)%length_x": 1.0,
        "patch_icpp(1)%vel(1)": 0.0,
        "patch_icpp(1)%vel(2)": 0.0,
        "patch_icpp(1)%pres": 1.0,
        "patch_icpp(1)%alpha_rho(1)": 1.0,
        "patch_icpp(1)%alpha(1)": 1.0,
        "fluid_pp(1)%gamma": 1.0 / (1.4 - 1.0),
        "fluid_pp(1)%pi_inf": 0.0,
    }
    geo = {
        "2D": {"y_domain%beg": 1.0, "n": 19, "bc_y%beg": -2, "patch_icpp(1)%geometry": 3, "patch_icpp(1)%y_centroid": 1.5, "patch_icpp(1)%length_y": 2.0},
        "3D": {
            "y_domain%beg": 0.0,
            "n": 39,
            "p": 7,
            "z_domain%beg": 0.0,
            "z_domain%end": 2.0 * math.pi,
            "bc_y%beg": -14,
            "bc_z%beg": -1,
            "bc_z%end": -1,
            "patch_icpp(1)%geometry": 10,
            "patch_icpp(1)%y_centroid": 0.0,
            "patch_icpp(1)%z_centroid": 0.0,
            "patch_icpp(1)%radius": 5.0,
            "patch_icpp(1)%vel(3)": 0.0,
        },
    }
    params = {f"{d} bc_y%end={bc}": {**base, **g, "bc_y%end": bc} for d, g in geo.items() for bc in (-6, -12)}
    # the CBC cell sees the one-sided first-order stencil of the reshaped flux: 0.3-0.5% from LODI + hoop; doubling the hoop
    # term moves it 50-70%
    spec = ConvergenceSpec(runner=run_cbc_hoop, case_path="", expected_order=0.0, tol=1.0e-2, params=params)
    cases.append(define_convergence_case("Convergence -> Cylindrical -> CBC at r = R -> one hoop term", spec))

    _cyl_wall_checks(cases)


def _cyl_wall_checks(cases):
    """3D cylindrical walls at r = R and patch_bc circles on cylindrical faces, and the 2D axisymmetric serial-I/O grid on
    several ranks (exact checks, see the runners in convergence.py)."""
    one_fluid = {"model_eqns": 2, "num_fluids": 1, "fluid_pp(1)%gamma": 2.5, "fluid_pp(1)%pi_inf": 0.0, "num_patches": 1}
    one_fluid.update({"time_stepper": 3, "weno_order": 5, "weno_eps": 1.0e-16, "mapped_weno": "T", "riemann_solver": 2, "wave_speeds": 1, "avg_state": 2})
    one_fluid.update({"patch_icpp(1)%pres": 1.0, "patch_icpp(1)%alpha_rho(1)": 1.0, "patch_icpp(1)%alpha(1)": 1.0, "dt": 1.0e-8})
    one_fluid.update({"t_step_start": 0, "t_step_stop": 1, "t_step_save": 1, "format": 1, "precision": 2, "x_domain%beg": 0.0, "x_domain%end": 1.0})
    cyl = {**one_fluid, "cyl_coord": "T", "m": 25, "n": 25, "p": 25, "y_domain%beg": 0.0, "y_domain%end": 1.0, "z_domain%beg": 0.0}
    cyl.update({"z_domain%end": 2.0 * math.pi, "bc_x%beg": -1, "bc_x%end": -1, "bc_y%beg": -14, "bc_z%beg": -1, "bc_z%end": -1})
    cyl.update({"patch_icpp(1)%geometry": 10, "patch_icpp(1)%x_centroid": 0.5, "patch_icpp(1)%y_centroid": 0.0, "patch_icpp(1)%z_centroid": 0.0})
    cyl.update({"patch_icpp(1)%length_x": 1.0, "patch_icpp(1)%radius": 5.0, **{f"patch_icpp(1)%vel({d})": 0.0 for d in (1, 2, 3)}})
    cyl.update({"fluid_pp(1)%Re(1)": 1.0, "weno_Re_flux": "F"})
    # Solid-body rotation is steady with or without viscosity: no shear stress on a free-slip wall, radial equilibrium at every wall
    for label, wall in (("slip", {"bc_y%end": -15}), ("reflective", {"bc_y%end": -2}), ("no-slip", {"bc_y%end": -16, "bc_y%ve3": 0.1})):
        spec = ConvergenceSpec(runner=run_cyl_wall_swirl, case_path="", expected_order=0.0, tol=1.0e-10, params={**cyl, **wall})
        cases.append(define_convergence_case(f"Convergence -> 3D Cylindrical -> {label} wall at r = R -> solid-body rotation", spec))
    # A uniform flow across the axis is steady: the wedge cells keep it to round-off (exact azimuthal face projection, Cartesian
    # velocity components in the azimuthal reconstruction and in the axis filter)
    cross = {k: v for k, v in cyl.items() if not k.startswith("fluid_pp(1)%Re") and k != "weno_Re_flux"}
    cross.update({"bc_y%end": -3, "dt": 1.0e-3, "t_step_stop": 20, "t_step_save": 20})
    for label, rs in (("HLL", {"riemann_solver": 1}), ("HLLC", {"riemann_solver": 2})):
        spec = ConvergenceSpec(runner=run_cyl_cross_axis, case_path="", expected_order=0.0, tol=1.0e-10, params={**cross, **rs})
        cases.append(define_convergence_case(f"Convergence -> Cylindrical -> uniform flow across the axis -> {label}", spec))
    # Off-axis disk on an x face (Cartesian y, z) and a circle on r = R across theta = 0 (arc length R dtheta, wrapped)
    patches = {"num_bc_patches": 2, "bc_x%beg": -3, "bc_x%end": -3, "bc_y%end": -3}
    for i, (d, loc, typ, c, rad) in enumerate([(1, -1, -16, {2: 0.35, 3: -0.2}, 0.3), (2, 1, -15, {1: 0.5, 3: 0.1}, 0.4)], 1):
        patches.update({f"patch_bc({i})%geometry": 2, f"patch_bc({i})%dir": d, f"patch_bc({i})%loc": loc, f"patch_bc({i})%type": typ, f"patch_bc({i})%radius": rad})
        patches.update({f"patch_bc({i})%centroid({k})": v for k, v in c.items()})
    spec = ConvergenceSpec(runner=run_patch_bc_cells, case_path="", expected_order=0.0, tol=0.0, params={**cyl, **patches})
    cases.append(define_convergence_case("Convergence -> 3D Cylindrical -> patch_bc circles", spec))
    # Serial I/O builds each rank's grid itself: the half-cell axis layout must be the global one
    axi = {**one_fluid, "cyl_coord": "T", "m": 25, "n": 103, "p": 0, "y_domain%beg": 0.0, "y_domain%end": 1.0, "t_step_stop": 4, "t_step_save": 4}
    axi.update({"bc_x%beg": -3, "bc_x%end": -3, "bc_y%beg": -2, "bc_y%end": -3, "dt": 1.0e-3, "patch_icpp(1)%geometry": 3})
    axi.update({"patch_icpp(1)%x_centroid": 0.5, "patch_icpp(1)%y_centroid": 0.5, "patch_icpp(1)%length_x": 1.0, "patch_icpp(1)%length_y": 1.0})
    axi.update({"patch_icpp(1)%vel(1)": 0.0, "patch_icpp(1)%vel(2)": 0.0, "num_patches": 2, "patch_icpp(2)%geometry": 2, "patch_icpp(2)%radius": 0.25})
    axi.update({"patch_icpp(2)%x_centroid": 0.5, "patch_icpp(2)%y_centroid": 0.0, "patch_icpp(2)%alter_patch(1)": "T", "patch_icpp(2)%pres": 2.0})
    axi.update({"patch_icpp(2)%alpha_rho(1)": 1.5, "patch_icpp(2)%alpha(1)": 1.0, "patch_icpp(2)%vel(1)": 0.0, "patch_icpp(2)%vel(2)": 0.0})
    spec = ConvergenceSpec(runner=run_rank_invariance, case_path="", expected_order=0.0, tol=1.0e-12, params=axi, num_ranks=4)
    cases.append(define_convergence_case("Convergence -> 2D Axisymmetric -> serial I/O grid -> 4 MPI Ranks", spec, ppn=4))


def _lag_amr_checks(cases, mods: dict, kind: str):
    """A Lagrangian cloud (kind: bubbles or particles, mods: its 2D test stack) under a static block in a quiescent liquid.
    amr_check: the cloud inside the core of a 64^2 grid's block must match the uniform fine grid. Across the faces of the test
    grid's block: the bubbles' integral of beta dV must match the uniform grid's within quadrature error, and the particles'
    momentum exchange must conserve the total (gas and particles) to round-off."""
    base = {k: v for k, v in {**BASE_CFG, **mods}.items() if not k.startswith(("amr", "patch_icpp(2)", "patch_icpp(3)", "acoustic"))}
    base.update({"num_patches": 1, "acoustic_source": "F", "patch_icpp(1)%geometry": 3, "patch_icpp(1)%vel(1)": 0.0, "patch_icpp(1)%vel(2)": 0.0})
    base.update({f"patch_icpp(1)%{k}": v for k, v in (("x_centroid", 0.5), ("y_centroid", 0.5), ("length_x", 1.0), ("length_y", 1.0))})
    core = [(x, y) for x in (0.4705, 0.5305) for y in (0.4705, 0.5305)]
    if kind == "bubbles":
        # dt and the bubbles large enough that their source rises well above the round-off of the momentum
        rows = "".join(lag_cloud_bubbles([x], y, rdot=0.5, r0=1.0e-2) for x, y in core)
        base["dt"] = 2.0e-5
        files, count, n_key = {"input/lag_bubbles.dat": rows}, len(core), "lag_params%nBubs_glb"
        base["lag_params%input_path"] = "input/lag_bubbles.dat"  # named, so amr_check passes it to both runs
    else:
        rows = "".join(lag_cloud_particles([x], y) for x, y in core)
        files, count, n_key = {"input/particles.dat": rows}, len(core), "particle_params%nparticles_glb"
        base["particle_params%added_mass_force"] = 0
    chk = {**base, n_key: count, "m": 63, "n": 63, "t_step_stop": 1, "t_step_save": 1}
    chk.update({f"amr_block_{e}({d})": v for d in (1, 2) for e, v in (("beg", 16), ("end", 47))})
    # amr_check scales each variable by its largest value: the cloud's one-step momentum is ~1e-7 (bubbles) or ~1e-4
    # (particles), so the 1e-14 round-off the O(1) pressure fluxes leave reads 2e-8 or 1e-10
    chk_tol = 1.0e-7 if kind == "bubbles" else 1.0e-9
    spec = ConvergenceSpec(runner=run_amr_check, case_path="", expected_order=0.0, tol=chk_tol, params=chk, files=files)
    cases.append(define_convergence_case(f"Convergence -> amr_check -> 2D -> Lagrange {kind}", spec))
    blk = {"amr": "T", "amr_regrid_int": 0, "amr_max_grid_size": 64, **LAG_CLOUD_BLOCK, n_key: LAG_CLOUD_COUNT}
    if kind == "bubbles":
        # a virtual depth well past both levels' kernels, resolved by charNz cells
        ex = {**base, **blk, "t_step_save": 10, "lag_params%charwidth": 0.2, "lag_params%charNz": 200}
        # bubbles at rest at equilibrium, so both runs keep the same radii and only the quadrature differs
        files, runner, tol = {"input/lag_bubbles.dat": lag_cloud_bubbles(r0=2.0e-3)}, run_lag_beta_integral, 1.0e-3
    else:
        # tiny heavy particles: a volume fraction of 4e-13, so the 1/alpha_f in the source is 1 to round-off
        ex = {**base, **blk, "t_step_save": 10, "particle_pp%rho0ref_particle": 4.5e7}
        ex.update({f"bc_{d}%{e}": -1 for d in "xy" for e in ("beg", "end")})
        files, runner, tol = {"input/particles.dat": lag_cloud_particles(rp=1.0e-6)}, run_lag_momentum, 1.0e-10
    for ppn in (1, 2):
        spec = ConvergenceSpec(runner=runner, case_path="", expected_order=0.0, tol=tol, params=ex, files=files, num_ranks=ppn)
        name = "beta integral" if kind == "bubbles" else "momentum exchange"
        cases.append(define_convergence_case(f"Convergence -> AMR -> Lagrange {kind} under block -> {name}" + (" -> 2 MPI Ranks" if ppn == 2 else ""), spec, ppn=ppn))


def _lag_axisym_check(cases, mods: dict):
    """The 2D Lagrange bubbles test stack (mods) made axisymmetric: one bubble off the axis and three next to it (issue #2598)."""
    base = {k: v for k, v in {**BASE_CFG, **mods}.items() if not k.startswith(("amr", "patch_icpp(2)", "patch_icpp(3)", "acoustic"))}
    base.update({"num_patches": 1, "acoustic_source": "F", "cyl_coord": "T", "m": 39, "n": 39, "x_domain%beg": -1.0, "x_domain%end": 1.0})
    base.update({"y_domain%beg": 0.0, "y_domain%end": 2.0, "bc_x%beg": -3, "bc_x%end": -3, "bc_y%beg": -2, "bc_y%end": -3, "dt": 1.0e-4})
    base.update({"lag_params%smooth_type": 1, "lag_params%cluster_type": 1, "lag_params%pressure_corrector": "F", "fd_order": 2})
    base.update({f"patch_icpp(1)%{k}": v for k, v in (("geometry", 3), ("x_centroid", 0.0), ("y_centroid", 0.0), ("length_x", 10.0), ("length_y", 10.0))})
    base.update({f"patch_icpp(1)%{k}": v for k, v in (("vel(1)", 0.0), ("vel(2)", 1.0e-3), ("alpha_rho(1)", 1.0), ("alpha(1)", 1.0))})
    rows = "".join(lag_cloud_bubbles([x], r, r0=2.0e-2) for x, r in ((-0.74, 0.5), (-0.24, 0.1), (0.26, 0.05), (0.76, 0.02)))
    base["lag_params%nBubs_glb"] = 4
    # the ring kernel's quadrature leaves ~1e-3; folding its negative ghost rows back in left 6e-2 at r = 0.02
    spec = ConvergenceSpec(runner=run_lag_axisym, case_path="", expected_order=0.0, tol=3.0e-3, params=base, files={"input/lag_bubbles.dat": rows})
    cases.append(define_convergence_case("Convergence -> 2D -> Axisymmetric -> Lagrange bubbles -> smeared volume and energy source", spec))
    # cluster_type 2: a bubble at rest in the axis cell (centred on r = 0) under rows 1-2 at p + 0.1 and row 3 at p - 0.1, which
    # the stencil's r-weights 1, 2, 3 average to the bubble cell's p
    one = {**base, "lag_params%cluster_type": 2, "lag_params%coupling": "one_way", "lag_params%nBubs_glb": 1, "num_patches": 3}
    dy = base["y_domain%end"] / (base["n"] + 0.5)
    for j, (rows, pres) in ((2, ((1, 2), 1.1)), (3, ((3, 3), 0.9))):
        one.update({k.replace("(1)", f"({j})", 1): v for k, v in base.items() if k.startswith("patch_icpp(1)%")})
        one.update({f"patch_icpp({j})%y_centroid": dy * sum(rows) / 2, f"patch_icpp({j})%length_y": dy * (rows[1] - rows[0] + 0.6)})
        one.update({f"patch_icpp({j})%vel(2)": 0.0, f"patch_icpp({j})%pres": pres, f"patch_icpp({j})%alter_patch(1)": "T"})
    one["patch_icpp(1)%vel(2)"] = 0.0
    spec = ConvergenceSpec(runner=run_lag_axisym_pinf, case_path="", expected_order=0.0, tol=1.0e-4, params=one, files={"input/lag_bubbles.dat": lag_cloud_bubbles([0.01], 0.02, r0=2.0e-3)})
    cases.append(define_convergence_case("Convergence -> 2D -> Axisymmetric -> Lagrange bubbles -> cluster_type 2 p_inf at the axis", spec))
    # cluster_type 4: a growing bubble off the axis in a liquid at rest
    four = {**base, "lag_params%cluster_type": 4, "lag_params%nBubs_glb": 1, "patch_icpp(1)%vel(2)": 0.0}
    spec = ConvergenceSpec(
        runner=run_lag_axisym_beta_dbetadt, case_path="", expected_order=0.0, tol=1.0e-2, params=four, files={"input/lag_bubbles.dat": lag_cloud_bubbles([0.01], 0.5, rdot=0.1, r0=4.0e-2)}
    )
    cases.append(define_convergence_case("Convergence -> 2D -> Axisymmetric -> Lagrange bubbles -> cluster_type 4 smeared V dV/dt", spec))


def make_3d_box_patches(
    z_centroids=(0.05, 0.45, 0.9),
    z_lengths=(0.1, 0.7, 0.2),
    geometry=9,
) -> dict:
    """3-patch 3D box IC: uniform xy plane (centroid=0.5, length=1), z spacing given."""
    d = {}
    for pid in range(1, 4):
        d[f"patch_icpp({pid})%geometry"] = geometry
        for vel in (1, 2, 3):
            d[f"patch_icpp({pid})%vel({vel})"] = 0.0
        d[f"patch_icpp({pid})%x_centroid"] = 0.5
        d[f"patch_icpp({pid})%length_x"] = 1
        d[f"patch_icpp({pid})%y_centroid"] = 0.5
        d[f"patch_icpp({pid})%length_y"] = 1
        d[f"patch_icpp({pid})%z_centroid"] = z_centroids[pid - 1]
        d[f"patch_icpp({pid})%length_z"] = z_lengths[pid - 1]
    return d


# Water-like liquid with 4 % air bubbles at equilibrium (R0 = 1, p0 = 1) in each of BASE_CFG's three patches
# Fluid 2, an ideal gas, mixed into every patch; shared by the two-fluid tests
TWO_FLUID_MODS = {
    "fluid_pp(2)%gamma": 2.5,
    "fluid_pp(2)%eos": "ideal_gas",
    "patch_icpp(1)%alpha_rho(1)": 0.81,
    "patch_icpp(1)%alpha(1)": 0.9,
    "patch_icpp(1)%alpha_rho(2)": 0.19,
    "patch_icpp(1)%alpha(2)": 0.1,
    "patch_icpp(2)%alpha_rho(1)": 0.25,
    "patch_icpp(2)%alpha(1)": 0.5,
    "patch_icpp(2)%alpha_rho(2)": 0.25,
    "patch_icpp(2)%alpha(2)": 0.5,
    "patch_icpp(3)%alpha_rho(1)": 0.08,
    "patch_icpp(3)%alpha(1)": 0.2,
    "patch_icpp(3)%alpha_rho(2)": 0.0225,
    "patch_icpp(3)%alpha(2)": 0.8,
}

BUBBLE_EE_MODS = {
    "fluid_pp(1)%gamma": 0.16,
    "fluid_pp(1)%eos": "stiffened_gas",
    "fluid_pp(1)%pi_inf": 3515.0,
    "bub_pp%R0ref": 1.0,
    "bub_pp%p0ref": 1.0,
    "bub_pp%rho0ref": 1.0,
    "bub_pp%T0ref": 1.0,
    "bub_pp%ss": 0.07179866765358993,
    "bub_pp%pv": 0.02308216136195411,
    "bub_pp%vd": 0.2404125083932959,
    "bub_pp%mu_l": 0.009954269975623244,
    "bub_pp%mu_v": 8.758168074360729e-05,
    "bub_pp%mu_g": 0.00017881922111898042,
    "bub_pp%gam_v": 1.33,
    "bub_pp%gam_g": 1.4,
    "bub_pp%M_v": 18.02,
    "bub_pp%M_g": 28.97,
    "bub_pp%k_v": 0.5583395141263873,
    "bub_pp%k_g": 0.7346421281308791,
    "bub_pp%R_v": 1334.8378710170155,
    "bub_pp%R_g": 830.2995663005393,
    **{f"patch_icpp({i})%{k}": v for i in (1, 2, 3) for k, v in (("alpha_rho(1)", 0.96), ("alpha(1)", 4e-02))},
}


def qbmm_mods(dim_info):
    """QBMM on: 3D runs 5 steps (25^3 x 50 steps took 5 min on CI); 1D and 2D keep the full 50 and cover the bubble physics."""
    return {"qbmm": "T", **({"t_step_stop": 5, "t_step_save": 5} if len(dim_info[0]) == 3 else {})}


def get_bc_mods(bc: int, dim_info):
    params = {}
    for dim_cmp in dim_info[0]:
        params.update({f"bc_{dim_cmp}%beg": bc, f"bc_{dim_cmp}%end": bc})

    return params


# Nearly pure phases on each side of the interface (patches 1-2 fluid 1, patch 3 fluid 2), outside interface compression's
# [ic_eps, 1 - ic_eps] band, so THINC/MTHINC act only at the interface and not on round-off gradients in the bulk
SHARP_IC_EPS = 1e-6
SHARP_IC = {
    **{f"patch_icpp({i})%{v}(1)": 1.0 - SHARP_IC_EPS for i in (1, 2) for v in ("alpha_rho", "alpha")},
    **{f"patch_icpp({i})%{v}(2)": SHARP_IC_EPS for i in (1, 2) for v in ("alpha_rho", "alpha")},
    **{f"patch_icpp(3)%{v}(1)": SHARP_IC_EPS for v in ("alpha_rho", "alpha")},
    **{f"patch_icpp(3)%{v}(2)": 1.0 - SHARP_IC_EPS for v in ("alpha_rho", "alpha")},
}
_PATCH_LAYOUT = ((0.05, 0.1), (0.45, 0.7), (0.9, 0.2))


def get_dimensions():
    r = []

    for dim_info in [(["x"], {"m": 299, "n": 0, "p": 0}, {"geometry": 1}), (["x", "y"], {"m": 49, "n": 39, "p": 0}, {"geometry": 3}), (["x", "y", "z"], {"m": 24, "n": 24, "p": 24}, {"geometry": 9})]:
        dim_params = {**dim_info[1]}

        for dim_cmp in dim_info[0]:
            dim_params.update({f"{dim_cmp}_domain%beg": 0.0e00, f"{dim_cmp}_domain%end": 1.0e00})

        dim_params.update(get_bc_mods(-3, dim_info))

        for patch_id in range(1, 3 + 1):
            dim_params[f"patch_icpp({patch_id})%geometry"] = dim_info[2].get("geometry")

            axes = dim_info[0]
            top = axes[-1]
            for i, (centroid, length) in enumerate(_PATCH_LAYOUT, start=1):
                dim_params[f"patch_icpp({i})%{top}_centroid"] = centroid
                dim_params[f"patch_icpp({i})%length_{top}"] = length

            for other in axes[:-1]:
                dim_params[f"patch_icpp({patch_id})%{other}_centroid"] = 0.5
                dim_params[f"patch_icpp({patch_id})%length_{other}"] = 1

            if "x" in dim_info[0]:
                dim_params[f"patch_icpp({patch_id})%vel(1)"] = 0.0

            if "y" in dim_info[0]:
                dim_params[f"patch_icpp({patch_id})%vel(2)"] = 0.0

            if "z" in dim_info[0]:
                dim_params[f"patch_icpp({patch_id})%vel(3)"] = 0.0

        r.append((dim_info, dim_params))

    return r


# Always-run "canary" smoke set: one cheap, feature-dominant regression case per major
# physics module. Tagged canary=True in list_cases() so coverage-based selection
# (toolchain/mfc/test/coverage.py:select_tests) can never skip them on any lane -- a silent
# regression that disables a feature then trips on every PR. Validated in list_cases(), so a
# renamed/removed trace fails loudly instead of silently un-tagging the canary.
_CANARY_TRACES = frozenset(
    {
        "1D -> 1 Fluid(s) -> Viscous",  # m_viscous (Newtonian, Re=1e-4)
        "1D -> 1 Fluid(s) -> Non-Newtonian -> nn=0.5",  # m_hb_function (Herschel-Bulkley)
        "2D -> 2 Fluid(s) -> capillary=T -> model_eqns=3",  # m_surface_tension
        "1D -> Bubbles -> QBMM",  # m_qbmm / m_bubbles_EE
        "2D -> Lagrange Bubbles -> One-way Coupling",  # m_bubbles_EL
        "1D -> MHD -> HLLD",  # m_mhd / m_riemann_solver_hlld
        "1D -> Hypoelasticity -> 1 Fluid(s)",  # m_hypoelastic
        "1D -> Chemistry -> Perfect Reactor",  # chemistry
        "2D -> 1 Fluid(s) -> IBM -> Circle -> slip",  # m_ibm
        "1D -> Phase Change model 5 -> 2 Fluid(s) -> model equation -> 3",  # m_pressure_relaxation (6-eq)
        "1D -> Acoustic Source -> Sine -> Frequency",  # m_acoustic_src
        "1D -> Bodyforces",  # m_body_forces
    }
)


def list_cases() -> typing.List[TestCaseBuilder]:
    stack, cases = CaseGeneratorStack(), []

    def alter_bcs(dim_info):
        for bc in [-1, -2, -4, -5, -6, -7, -8, -9, -10, -11, -12, -3, -15, -16, -17]:
            cases.append(define_case_d(stack, f"bc={bc}", get_bc_mods(bc, dim_info)))
        # a block resting on reflective / extrapolation faces (low x, high in the patches' layering axis): those faces take the
        # solver's fill on the fine grid, and the coarse conserved ghosts past them feed the other faces' ghost fill
        if len(dim_info[0]) >= 2:
            ext = [dim_info[1][k] for k in ("m", "n", "p")][: len(dim_info[0])]
            box = {}
            for d, e in enumerate(ext, start=1):
                half = (e + 1) // 2  # cells; a block's fine extent must fit the base grid
                lo, hi = (0, half - 1) if d < len(ext) else (e + 1 - half, e)
                box.update({f"amr_block_beg({d})": lo, f"amr_block_end({d})": hi})
            blk = {"amr": "T", "amr_max_grid_size": 64, "amr_regrid_int": 0, **box}
            # reflective, extrapolation, Riemann extrapolation, characteristic, walls (moving) and Dirichlet faces
            face_bcs = [-2, -3, -4, -6, -8, -12, -15, -16, -17] if len(dim_info[0]) == 2 else [-2, -3, -8, -16, -17]
            # walls and Dirichlet faces (with 2 levels, tiles and regridding below) also run a restart roundtrip against the same golden
            for bc in face_bcs:
                mods = {**get_bc_mods(bc, dim_info), **blk}
                if bc in (-15, -16):
                    mods.update({"bc_x%vb2": 0.1, "bc_y%ve1": -0.1})
                cases.append(define_case_d(stack, [f"bc={bc}", "AMR", "block on the domain faces"], mods, restart_check=bc in (-16, -17)))
            if len(dim_info[0]) == 2:
                # null_weights edits the WENO weights at the -4 face, in the fine frame as on the coarse grid
                cases.append(define_case_d(stack, ["bc=-4", "AMR", "block on the domain faces", "null_weights"], {**get_bc_mods(-4, dim_info), **blk, "null_weights": "T"}))
                # viscous, no-slip, the block tiled across two ranks: seam corners and the face fill over the seam ghosts
                visc = {**get_bc_mods(-16, dim_info), **blk, "viscous": "T", "fluid_pp(1)%Re(1)": 1.0e3, "amr_max_grid_size": 8}
                cases.append(define_case_d(stack, ["bc=-16", "AMR", "block on the domain faces", "viscous tiled"], visc, ppn=2, restart_check=True))
                # a smaller corner block: the static builder nests the level-2 block untiled, on the same faces
                two = {**blk, "amr_max_level": 2, "amr_max_blocks": 4, "amr_block_beg(1)": 0, "amr_block_end(1)": 11}
                two.update({"amr_block_beg(2)": ext[1] - 11, "amr_block_end(2)": ext[1]})
                cases.append(define_case_d(stack, ["bc=-2", "AMR", "block on the domain faces", "2 levels"], {**get_bc_mods(-2, dim_info), **two}))
                for bc in (-16, -17):
                    cases.append(define_case_d(stack, [f"bc={bc}", "AMR", "block on the domain faces", "2 levels"], {**get_bc_mods(bc, dim_info), **two}, restart_check=True))
                regrid = {**blk, "amr_regrid_int": 5, "amr_tag_eps": 1.0e-2, "amr_buf": 2}
                cases.append(define_case_d(stack, ["bc=-2", "AMR", "block on the domain faces", "dynamic regrid"], {**get_bc_mods(-2, dim_info), **regrid}, restart_check=True))
                # quartic prolongation with WENO3: the coarse patch reaches past the buff_size (3) ghost layers, so blocks, the initial
                # one included, stay buff_size cells off the faces instead of resting on them (this used to abort at startup)
                off = {"amr_block_beg(1)": 3, "amr_block_end(1)": ext[0] // 2, "amr_block_beg(2)": ext[1] // 2, "amr_block_end(2)": ext[1] - 3}
                quart = {**get_bc_mods(-2, dim_info), **regrid, **off, "amr_prolong": 2, "weno_order": 3}
                cases.append(define_case_d(stack, ["bc=-2", "AMR", "block on the domain faces", "dynamic regrid", "quartic"], quart))

    def alter_grcbc(dim_info):
        if len(dim_info[0]) == 1:
            stack.push(
                "",
                {
                    "patch_icpp(1)%vel(1)": 1.0,
                    "patch_icpp(2)%vel(1)": 1.0,
                    "patch_icpp(3)%vel(1)": 1.0,
                    "bc_x%beg": -7,
                    "bc_x%end": -8,
                    "bc_x%grcbc_in": "T",
                    "bc_x%grcbc_out": "T",
                    "bc_x%grcbc_vel_out": "T",
                    "bc_x%vel_in(1)": 1.0,
                    "bc_x%vel_in(2)": 0.0,
                    "bc_x%vel_in(3)": 0.0,
                    "bc_x%vel_out(1)": 1.0,
                    "bc_x%vel_out(2)": 0.0,
                    "bc_x%vel_out(3)": 0.0,
                    "bc_x%pres_in": 1.0,
                    "bc_x%pres_out": 1.0,
                    "bc_x%alpha_in(1)": 1.0,
                    "bc_x%alpha_rho_in(1)": 1.0,
                },
            )
            cases.append(define_case_d(stack, ["grcbc x"], {}))
            stack.pop()
        elif len(dim_info[0]) == 2:
            stack.push(
                "",
                {
                    "patch_icpp(1)%vel(1)": 1.0,
                    "patch_icpp(2)%vel(1)": 1.0,
                    "patch_icpp(3)%vel(1)": 1.0,
                    "bc_x%beg": -7,
                    "bc_x%end": -8,
                    "bc_x%grcbc_in": "T",
                    "bc_x%grcbc_out": "T",
                    "bc_x%grcbc_vel_out": "T",
                    "bc_x%vel_in(1)": 1.0,
                    "bc_x%vel_in(2)": 0.0,
                    "bc_x%vel_in(3)": 0.0,
                    "bc_x%vel_out(1)": 1.0,
                    "bc_x%vel_out(2)": 0.0,
                    "bc_x%vel_out(3)": 0.0,
                    "bc_x%pres_in": 1.0,
                    "bc_x%pres_out": 1.0,
                    "bc_x%alpha_in(1)": 1.0,
                    "bc_x%alpha_rho_in(1)": 1.0,
                },
            )
            cases.append(define_case_d(stack, ["grcbc x"], {}))
            stack.pop()

            stack.push(
                "",
                {
                    "patch_icpp(1)%vel(2)": 1.0,
                    "patch_icpp(2)%vel(2)": 1.0,
                    "patch_icpp(3)%vel(2)": 1.0,
                    "bc_y%beg": -7,
                    "bc_y%end": -8,
                    "bc_y%grcbc_in": "T",
                    "bc_y%grcbc_out": "T",
                    "bc_y%grcbc_vel_out": "T",
                    "bc_y%vel_in(1)": 0.0,
                    "bc_y%vel_in(2)": 1.0,
                    "bc_y%vel_in(3)": 0.0,
                    "bc_y%vel_out(1)": 0.0,
                    "bc_y%vel_out(2)": 1.0,
                    "bc_y%vel_out(3)": 0.0,
                    "bc_y%pres_in": 1.0,
                    "bc_y%pres_out": 1.0,
                    "bc_y%alpha_in(1)": 1.0,
                    "bc_y%alpha_rho_in(1)": 1.0,
                },
            )
            cases.append(define_case_d(stack, ["grcbc y"], {}))
            stack.pop()
        elif len(dim_info[0]) == 3:
            stack.push(
                "",
                {
                    "patch_icpp(1)%vel(1)": 1.0,
                    "patch_icpp(2)%vel(1)": 1.0,
                    "patch_icpp(3)%vel(1)": 1.0,
                    "bc_x%beg": -7,
                    "bc_x%end": -8,
                    "bc_x%grcbc_in": "T",
                    "bc_x%grcbc_out": "T",
                    "bc_x%grcbc_vel_out": "T",
                    "bc_x%vel_in(1)": 1.0,
                    "bc_x%vel_in(2)": 0.0,
                    "bc_x%vel_in(3)": 0.0,
                    "bc_x%vel_out(1)": 1.0,
                    "bc_x%vel_out(2)": 0.0,
                    "bc_x%vel_out(3)": 0.0,
                    "bc_x%pres_in": 1.0,
                    "bc_x%pres_out": 1.0,
                    "bc_x%alpha_in(1)": 1.0,
                    "bc_x%alpha_rho_in(1)": 1.0,
                },
            )
            cases.append(define_case_d(stack, ["grcbc x"], {}))
            stack.pop()

            stack.push(
                "",
                {
                    "patch_icpp(1)%vel(2)": 1.0,
                    "patch_icpp(2)%vel(2)": 1.0,
                    "patch_icpp(3)%vel(2)": 1.0,
                    "bc_y%beg": -7,
                    "bc_y%end": -8,
                    "bc_y%grcbc_in": "T",
                    "bc_y%grcbc_out": "T",
                    "bc_y%grcbc_vel_out": "T",
                    "bc_y%vel_in(1)": 0.0,
                    "bc_y%vel_in(2)": 1.0,
                    "bc_y%vel_in(3)": 0.0,
                    "bc_y%vel_out(1)": 0.0,
                    "bc_y%vel_out(2)": 1.0,
                    "bc_y%vel_out(3)": 0.0,
                    "bc_y%pres_in": 1.0,
                    "bc_y%pres_out": 1.0,
                    "bc_y%alpha_in(1)": 1.0,
                    "bc_y%alpha_rho_in(1)": 1.0,
                },
            )
            cases.append(define_case_d(stack, ["grcbc y"], {}))
            stack.pop()

            stack.push(
                "",
                {
                    "patch_icpp(1)%vel(3)": 1.0,
                    "patch_icpp(2)%vel(3)": 1.0,
                    "patch_icpp(3)%vel(3)": 1.0,
                    "bc_z%beg": -7,
                    "bc_z%end": -8,
                    "bc_z%grcbc_in": "T",
                    "bc_z%grcbc_out": "T",
                    "bc_z%grcbc_vel_out": "T",
                    "bc_z%vel_in(1)": 0.0,
                    "bc_z%vel_in(2)": 0.0,
                    "bc_z%vel_in(3)": 1.0,
                    "bc_z%vel_out(1)": 0.0,
                    "bc_z%vel_out(2)": 0.0,
                    "bc_z%vel_out(3)": 1.0,
                    "bc_z%pres_in": 1.0,
                    "bc_z%pres_out": 1.0,
                    "bc_z%alpha_in(1)": 1.0,
                    "bc_z%alpha_rho_in(1)": 1.0,
                },
            )
            cases.append(define_case_d(stack, ["grcbc z"], {}))
            stack.pop()

    def alter_capillary(dim_info):
        stack.push("", {"patch_icpp(1)%cf_val": 1, "patch_icpp(2)%cf_val": 0, "patch_icpp(3)%cf_val": 1, "sigma": 1, "model_eqns": 3, "surface_tension": "T"})
        cases.append(define_case_d(stack, ["capillary=T", "model_eqns=3"], {}))
        for bc in [-5, -16]:
            mods = {"bc_x%beg": bc, "bc_x%end": bc}
            # sigma = 1 puts dt at 0.5-0.8 of the capillary limit sqrt(rho dx^3/(2 pi sigma)) here: grid-scale capillary modes grew
            # roundoff by 1e6 over the 50 steps, past the golden tolerance across compilers
            if bc == -5 and len(dim_info[0]) == 2:
                mods["sigma"] = 0.1
            cases.append(define_case_d(stack, ["capillary=T", "model_eqns=3", f"bc={bc}"], mods))
        # the flat layers above carry no net capillary force; patch 3 as a circle (sphere) inside patch 2, which then fills the
        # top layer too, does (sigma/R ~ 0.1 p)
        axes = dim_info[0]
        # radius and centre keep every cell centre >= 2.7% of a cell off the circle (sphere): an exact hit flips inside/outside with roundoff
        curved = {"patch_icpp(3)%geometry": 2 if len(axes) == 2 else 8, "patch_icpp(3)%radius": 0.265, "patch_icpp(3)%alter_patch(2)": "T", "sigma": 0.01}
        curved.update({f"patch_icpp(2)%{axes[-1]}_centroid": 0.55, f"patch_icpp(2)%length_{axes[-1]}": 0.9})
        curved.update({f"patch_icpp(3)%length_{a}": None for a in axes})
        curved.update({f"patch_icpp(3)%{a}_centroid": 0.44 if a == axes[-1] else 0.5 for a in axes})
        for model_eqns in [2, 3]:
            cases.append(define_case_d(stack, ["capillary=T", f"model_eqns={model_eqns}", "curved"], {**curved, "model_eqns": model_eqns}))
        stack.pop()

    def alter_weno(dim_info):
        for weno_order in [3, 5, 7]:
            stack.push(f"weno_order={weno_order}", {"weno_order": weno_order})
            for mapped_weno, wenoz, teno, mp_weno in itertools.product("FT", repeat=4):
                if sum(var == "T" for var in [mapped_weno, wenoz, teno, mp_weno]) > 1:
                    continue
                if mp_weno == "T" and weno_order != 5:
                    continue
                if teno == "T" and weno_order == 3:
                    continue

                trace = [f"{var}={val}" for var, val in zip(["mapped_weno", "wenoz", "teno", "mp_weno"], [mapped_weno, wenoz, teno, mp_weno]) if val == "T"]
                data = {var: "T" for var, val in zip(["mapped_weno", "wenoz", "teno", "mp_weno"], [mapped_weno, wenoz, teno, mp_weno]) if val == "T"}

                if "teno" in data:
                    data["teno_CT"] = 1e-6
                if "wenoz" in data and weno_order == 7:
                    data["wenoz_q"] = 3.0

                if weno_order == 7:
                    data = {**data, "weno_eps": 1e-6}  # increase damping for stability

                    if "z" in dim_info[0]:
                        data = {**data, "m": 35, "n": 35, "p": 35}

                cases.append(define_case_d(stack, trace, data))

            stack.pop()

    def alter_projection(dim_info):
        # The goldens hold the pressure solve the tests were made with: tight, without the coarse-correction scale or truncation
        stack.push("Projection", {"proj_method": "T", "proj_tol": 1e-10, "proj_mg_omega": 1.0, "proj_mg_trunc": 0.0})
        cases.append(define_case_d(stack, "", {}))
        cases.append(define_case_d(stack, "Walls", get_bc_mods(-2, dim_info)))
        gravity = {**get_bc_mods(-2, dim_info), "bf_x": "T", "g_x": -10.0, "k_x": 0.0, "w_x": 0.0, "p_x": 0.0}
        cases.append(define_case_d(stack, "Gravity", gravity))
        adap = {"cfl_adap_dt": "T", "cfl_target": 0.5, "n_start": 0, "t_save": 0.1, "t_stop": 0.1}
        cases.append(define_case_d(stack, "cfl_adap_dt=T", {**adap, "proj_max_acfl": 5.0}, override_tol=1e-11))
        cases.append(define_case_d(stack, ["Gravity", "cfl_adap_dt=T"], {**gravity, **adap}))
        for ic in [1, 2] if len(dim_info[0]) > 1 else [1]:
            cases.append(define_case_d(stack, f"int_comp={ic}", {**SHARP_IC, "int_comp": ic}))
        viscous_mods = {**get_bc_mods(-16, dim_info), "viscous": "T", "fluid_pp(1)%Re(1)": 1.0e4, "fluid_pp(2)%Re(1)": 5.0e3}
        cases.append(define_case_d(stack, "Viscous", viscous_mods))
        # Fluid 2 stiffened (gamma 4.4, pi_inf 1) so the phase moduli differ and Wood's and the frozen modulus do too
        six = {
            "model_eqns": 3,
            "riemann_solver": 2,
            "fluid_pp(2)%eos": "stiffened_gas",
            "fluid_pp(2)%gamma": 1.0 / (4.4 - 1.0),
            "fluid_pp(2)%pi_inf": 4.4 * 1.0 / (4.4 - 1.0),
        }
        cases.append(define_case_d(stack, "model_eqns=3", six, override_tol=1e-12, override_tol_single=3e-3))
        cases.append(define_case_d(stack, ["model_eqns=3", "proj_woods_modulus=T"], {**six, "proj_woods_modulus": "T"}))
        # Small enough for the explicit diffusion limit at the base dt
        conduction = {"fluid_pp(1)%k_therm": 1.0e-4, "fluid_pp(1)%cv": 1.0, "fluid_pp(2)%k_therm": 4.0e-4, "fluid_pp(2)%cv": 1.0}
        cases.append(define_case_d(stack, "Conduction", conduction))
        if len(dim_info[0]) == 2:
            # A ramped Dirichlet inflow at x = 0 and a pressure outlet at x = 1, between no-slip walls
            inflow = {"bc_x%beg": -17, "bc_x%end": -3, "bc_y%beg": -16, "bc_y%end": -16, "bc_x%pres_out": 0.1, "bc_x%vel_in_ramp": 1e-3, "patch_icpp(1)%vel(1)": 0.5}
            cases.append(define_case_d(stack, "Dirichlet inflow", inflow))
        if len(dim_info[0]) > 1:
            # A stationary body at mid-domain, on the rank seam of the two-rank case, with its force written
            body = {"ib": "T", "num_ibs": 1, "fd_order": 2, "ib_force_wrt": "T", "patch_ib(1)%x_centroid": 0.5, "patch_ib(1)%y_centroid": 0.5, "patch_ib(1)%radius": 0.1}
            body.update({"patch_ib(1)%geometry": 2} if len(dim_info[0]) == 2 else {"patch_ib(1)%geometry": 8, "patch_ib(1)%z_centroid": 0.5, "m": 29, "n": 29, "p": 49})
            for d in range(len(dim_info[0])):
                body.update({f"patch_icpp({i})%vel({d + 1})": 0.1 for i in range(1, 4)})
            cases.append(define_case_d(stack, "IBM", {**body, **viscous_mods}))
            cases.append(define_case_d(stack, ["IBM", "2 MPI Ranks"], {**body, **get_bc_mods(-2, dim_info)}, ppn=2))
        if len(dim_info[0]) == 2:
            # A body of many concave and convex steps: the letters of Character_IBM.stl, 0.66 wide, about mid-domain. The grid is
            # stretched in y outside the body: NVHPC's inlined force kernel summed a wrong pressure force on stretched grids only
            stl = {
                **body,
                "m": 99,
                "n": 79,
                "stretch_y": "T",
                "a_y": 2.0,
                "y_a": 0.3,
                "y_b": 0.7,
                "loops_y": 1,
                **{f"patch_icpp({i})%length_y": 10.0 for i in range(1, 4)},
                "patch_ib(1)%geometry": 5,
                "patch_ib(1)%model_id": 1,
                "num_stl_models": 1,
                "stl_models(1)%model_threshold": 0.95,
            }
            stl["stl_models(1)%model_filepath"] = os.path.join(common.MFC_EXAMPLE_DIRPATH, "2D_ibm_stl_MFCCharacter", "Character_IBM.stl")
            stl.update({f"stl_models(1)%model_scale({i})": 7.0 for i in (1, 2, 3)})
            stl.update({"stl_models(1)%model_translate(1)": 0.4530171265, "stl_models(1)%model_translate(2)": 0.49051074})
            cases.append(define_case_d(stack, ["IBM", "STL"], {**stl, **viscous_mods}))
        if len(dim_info[0]) > 1:
            capillary = {"patch_icpp(1)%cf_val": 1, "patch_icpp(2)%cf_val": 0, "patch_icpp(3)%cf_val": 1, "sigma": 0.1, "surface_tension": "T"}
            cases.append(define_case_d(stack, "capillary=T", capillary))
            cases.append(define_case_d(stack, ["capillary=T", "surface_tension_model=2"], {**capillary, "surface_tension_model": 2}))
            cases.append(define_case_d(stack, "2 MPI Ranks", {"m": 29, "n": 29, "p": 49} if len(dim_info[0]) == 3 else {}, ppn=2))
        if len(dim_info[0]) == 2:
            # The six-equation model with every coupling the projection allows, stacked into two cases: viscous no-slip walls,
            # gravity, conduction, conservative surface tension, MTHINC and adaptive dt; then well-balanced surface tension
            # with the Dirichlet inflow and pressure outlet on 2 ranks
            physics = {**gravity, **viscous_mods, **conduction, **capillary, **SHARP_IC, "int_comp": 2, **adap}
            cases.append(define_case_d(stack, ["model_eqns=3", "Viscous", "Gravity", "Conduction", "capillary=T", "int_comp=2", "cfl_adap_dt=T"], {**six, **physics}))
            boundaries = {**inflow, **capillary, **SHARP_IC, "surface_tension_model": 2}
            cases.append(define_case_d(stack, ["model_eqns=3", "Dirichlet inflow", "capillary=T", "surface_tension_model=2", "2 MPI Ranks"], {**six, **boundaries}, ppn=2))
        stack.pop()

    def alter_igr(amr_variant=False):
        stack.push("IGR", {"igr": "T", "alf_factor": 10, "num_igr_iters": 10, "elliptic_smoothing": "T", "elliptic_smoothing_iters": 10, "num_igr_warm_start_iters": 10})

        for order in [3, 5]:
            stack.push(f"igr_order={order}", {"igr_order": order})

            cases.append(define_case_d(stack, "Jacobi", {"igr_iter_solver": 1}))
            if order == 5:
                cases.append(define_case_d(stack, "Gauss Seidel", {"igr_iter_solver": 2}))
            # AMR: the fine block runs its own fixed-iteration sigma solve, bounded by the converged coarse sigma
            # (frozen ghost ring).
            if order == 3 and amr_variant:
                stack.push(
                    "AMR",
                    {"amr": "T", "amr_block_beg(1)": 14, "amr_block_beg(2)": 12, "amr_block_end(1)": 33, "amr_block_end(2)": 27, "amr_regrid_int": 0, "igr_iter_solver": 1, "amr_max_grid_size": 64},
                )
                cases.append(define_case_d(stack, "", {}))
                cases.append(define_case_d(stack, "dynamic regrid", {"amr_regrid_int": 5, "amr_tag_eps": 1.0e-2, "amr_buf": 2}))
                cases.append(define_case_d(stack, "igr_pres_lim", {"igr_pres_lim": "T"}))
                # subcycled: the fine substeps seed from the coarse sigma blended between stage times 0 and 1
                cases.append(define_case_d(stack, "subcycle", {"amr_subcycle": "T"}))
                stack.pop()

            stack.pop()

        stack.pop()

    def alter_muscl(dim_info):
        # a static block across the initial discontinuities; 1D also regrids
        amr_box = {1: {1: (25, 174)}, 2: {1: (6, 30), 2: (6, 25)}, 3: {1: (6, 17), 2: (6, 17), 3: (6, 17)}}[len(dim_info[0])]
        amr_blk = {"amr": "T", "amr_max_grid_size": 64, **{f"amr_block_{e}({d})": v[i] for d, v in amr_box.items() for i, e in enumerate(("beg", "end"))}}
        for muscl_order in [1, 2]:
            stack.push(f"muscl_order={muscl_order}", {"muscl_order": muscl_order, "recon_type": 2, "weno_order": 0, "weno_eps": None, "wenoz_q": None, "teno_CT": None})

            if muscl_order == 2:
                for muscl_lim in [2, 3, 4, 5]:
                    cases.append(define_case_d(stack, f"muscl_lim={muscl_lim}", {"muscl_lim": muscl_lim}))
                # characteristic BCs: s_cbc's boundary stencils follow the MUSCL order
                for bc in [-6, -7, -8]:
                    cases.append(define_case_d(stack, ["muscl_lim=1", f"bc={bc}"], {"muscl_lim": 1, **get_bc_mods(bc, dim_info)}))
                # characteristic-variable limiting, alone and at a characteristic boundary
                for muscl_lim in [2, 4]:
                    cases.append(define_case_d(stack, [f"muscl_lim={muscl_lim}", "muscl_char"], {"muscl_lim": muscl_lim, "muscl_char": "T"}))
                cases.append(define_case_d(stack, ["muscl_lim=3", "muscl_char", "bc=-6"], {"muscl_lim": 3, "muscl_char": "T", **get_bc_mods(-6, dim_info)}))
                # two fluids, the second a stiffened gas: the mixture sums and per-fluid entropy waves
                two_sg = {"num_fluids": 2, **TWO_FLUID_MODS, "fluid_pp(2)%eos": "stiffened_gas", "fluid_pp(2)%gamma": 0.3, "fluid_pp(2)%pi_inf": 0.6}
                cases.append(define_case_d(stack, ["muscl_lim=4", "muscl_char", "2 Fluids"], {"muscl_lim": 4, "muscl_char": "T", **two_sg}))
                cases.append(define_case_d(stack, "muscl_lim=1 -> AMR", {"muscl_lim": 1, **amr_blk, "amr_regrid_int": 0}))
                if len(dim_info[0]) == 1:
                    cases.append(define_case_d(stack, "muscl_lim=4 -> AMR -> dynamic regrid", {"muscl_lim": 4, **amr_blk, "amr_regrid_int": 5, "amr_tag_eps": 1.0e-2, "amr_buf": 2}))
            else:
                cases.append(define_case_d(stack, "bc=-6", get_bc_mods(-6, dim_info)))
                if len(dim_info[0]) == 1:
                    cases.append(define_case_d(stack, "AMR", {**amr_blk, "amr_regrid_int": 0}))
            stack.pop()

    def alter_eos():
        # BASE_CFG's fluid is already an ideal gas, so this re-selection must not change a single digit.
        cases.append(define_case_d(stack, "eos=ideal_gas", {"fluid_pp(1)%eos": "ideal_gas"}))

    def alter_riemann_solvers(num_fluids):
        for riemann_solver in [1, 5, 2]:
            stack.push(f"riemann_solver={riemann_solver}", {"riemann_solver": riemann_solver})

            cases.append(define_case_d(stack, "mixture_err", {"mixture_err": "T"}))

            if riemann_solver in (1, 2):
                cases.append(define_case_d(stack, "avg_state=1", {"avg_state": 1}))
                cases.append(define_case_d(stack, "wave_speeds=2", {"wave_speeds": 2}))

                # The averaged state is only read by the pressure-based wave speeds, so neither
                # case above reaches the Roe average: one computes it and discards it, the other
                # takes the arithmetic branch. Combining them is the only coverage it gets.
                if num_fluids == 1:
                    stack.push("avg_state=1", {"avg_state": 1})
                    cases.append(define_case_d(stack, "wave_speeds=2", {"wave_speeds": 2}))
                    stack.pop()

                if riemann_solver == 2:
                    cases.append(define_case_d(stack, "model_eqns=3", {"model_eqns": 3}))

                if num_fluids == 2:
                    if riemann_solver == 2:
                        cases.append(define_case_d(stack, "alt_soundspeed", {"alt_soundspeed": "T"}))

                    cases.append(define_case_d(stack, "mpp_lim", {"mpp_lim": "T"}))

            stack.pop()

    def add_hll_u_interface_cases(trace_prefix: str, u_interface_mods: typing.Optional[dict] = None):
        cases.append(
            define_case_d(
                stack,
                f"{trace_prefix} -> u-interface",
                {"riemann_solver": 1, "hll_u_interface": "T", **(u_interface_mods or {})},
            )
        )
        cases.append(define_case_d(stack, f"{trace_prefix} -> u-interface -> alt_soundspeed", {"riemann_solver": 1, "hll_u_interface": "T", "alt_soundspeed": "T", **(u_interface_mods or {})}))

    def alter_low_Mach_correction(num_fluids, ndim):
        stack.push("", {"fluid_pp(1)%gamma": 0.16, "fluid_pp(1)%eos": "stiffened_gas", "fluid_pp(1)%pi_inf": 3515.0, "dt": 1e-7})

        stack.push("riemann_solver=1", {"riemann_solver": 1})
        cases.append(define_case_d(stack, "low_Mach=1", {"low_Mach": 1}))
        stack.pop()
        stack.push("riemann_solver=2", {"riemann_solver": 2})
        cases.append(define_case_d(stack, "low_Mach=1", {"low_Mach": 1}))
        cases.append(define_case_d(stack, "low_Mach=2", {"low_Mach": 2}))
        if num_fluids == 1:
            # The cases above start at rest, so over their 50 steps the normal-velocity jumps stay too small for the side energy
            # and enthalpy correction of the low_Mach = 2 blend to reach the tolerance. The patches are stacked along the last
            # dimension; opposing velocities along it (Mach about 0.03) give the faces between them a finite normal jump, so the
            # correction and the blend's place before the averaged state are both tested, with direct wave speeds and with the
            # pressure-based estimate on the Roe average. Without the correction these goldens change by up to about 1e-3.
            jump = {"low_Mach": 2, **{f"patch_icpp({i})%vel({ndim})": v for i, v in ((1, 5.0), (2, -5.0), (3, 5.0))}}
            cases.append(define_case_d(stack, ["low_Mach=2", "Velocity Jump"], jump))
            cases.append(define_case_d(stack, ["low_Mach=2", "Velocity Jump", "Roe Average"], {**jump, "avg_state": 1, "wave_speeds": 2}))
        stack.pop()

        stack.pop()

    def alter_int_comp(dim_info):
        stack.push("", SHARP_IC)

        stack.push("weno_order=5", {"weno_order": 5})
        cases.append(define_case_d(stack, "int_comp=1", {"int_comp": 1}))
        if "y" in dim_info[0]:  # Only test MTHINC in 2D and 3D
            cases.append(define_case_d(stack, "int_comp=2", {"int_comp": 2}))
            stack.push(
                "surface_tension=T",
                {
                    "surface_tension": "T",
                    "sigma": 1,
                    "patch_icpp(1)%cf_val": 1,
                    "patch_icpp(2)%cf_val": 0,
                    "patch_icpp(3)%cf_val": 1,
                },
            )
            cases.append(define_case_d(stack, "int_comp=1", {"int_comp": 1}))
            stack.pop()
        stack.pop()

        stack.push("muscl_order=2", {"muscl_order": 2, "recon_type": 2, "weno_order": 0, "weno_eps": None, "wenoz_q": None, "teno_CT": None})
        stack.push("int_comp=1", {"int_comp": 1})
        cases.append(define_case_d(stack, "muscl_lim=1", {"muscl_lim": 1}))
        stack.pop()
        if "y" in dim_info[0]:  # Only test MTHINC in 2D and 3D
            stack.push("int_comp=2", {"int_comp": 2})
            cases.append(define_case_d(stack, "muscl_lim=1", {"muscl_lim": 1}))
            stack.pop()
        stack.pop()

        stack.pop()  # sharp IC

    def alter_num_fluids(dim_info):
        for num_fluids in [1, 2]:
            stack.push(f"{num_fluids} Fluid(s)", {"num_fluids": num_fluids})

            if num_fluids == 2:
                stack.push("", TWO_FLUID_MODS)
                cases.append(define_case_d(stack, ["model_eqns=3", "bc=-8"], {"model_eqns": 3, **get_bc_mods(-8, dim_info)}))
                if dim_info[0] == ["x"]:
                    # Fluid 1 on its own reference curve beside an ideal gas, so one kernel carries both EOS paths.
                    cases.append(
                        define_case_d(
                            stack,
                            "eos=mie_gruneisen",
                            {
                                "fluid_pp(1)%eos": "mie_gruneisen",
                                "fluid_pp(1)%gamma": None,
                                "fluid_pp(1)%qv": None,
                                "fluid_pp(1)%mg_rho0": 0.9,
                                "fluid_pp(1)%mg_c0": 1.0,
                                "fluid_pp(1)%mg_s": 1.5,
                                "fluid_pp(1)%mg_gruneisen": 0.4,
                            },
                        )
                    )
                    cases.append(
                        define_case_d(
                            stack,
                            "eos=jwl",
                            {
                                "fluid_pp(1)%eos": "jwl",
                                "fluid_pp(1)%gamma": None,
                                "fluid_pp(1)%qv": None,
                                "fluid_pp(1)%jwl_a": 6.0,
                                "fluid_pp(1)%jwl_b": 0.15,
                                "fluid_pp(1)%jwl_r1": 4.0,
                                "fluid_pp(1)%jwl_r2": 1.0,
                                "fluid_pp(1)%jwl_omega": 0.3,
                                "fluid_pp(1)%jwl_rho0": 0.9,
                            },
                        )
                    )
                    cases.append(
                        define_case_d(
                            stack,
                            "eos=mie_gruneisen -> alt_soundspeed=T",
                            {
                                "fluid_pp(1)%eos": "mie_gruneisen",
                                "fluid_pp(1)%gamma": None,
                                "fluid_pp(1)%qv": None,
                                "fluid_pp(1)%mg_rho0": 0.9,
                                "fluid_pp(1)%mg_c0": 1.0,
                                "fluid_pp(1)%mg_s": 1.5,
                                "fluid_pp(1)%mg_gruneisen": 0.4,
                                "alt_soundspeed": "T",
                            },
                        )
                    )
                    cases.append(
                        define_case_d(
                            stack,
                            "eos=vinet",
                            {
                                "fluid_pp(1)%eos": "vinet",
                                "fluid_pp(1)%gamma": None,
                                "fluid_pp(1)%qv": None,
                                "fluid_pp(1)%vinet_k0": 2.0,
                                "fluid_pp(1)%vinet_k0p": 4.0,
                                "fluid_pp(1)%vinet_rho0": 0.9,
                                "fluid_pp(1)%vinet_gruneisen": 0.3,
                            },
                        )
                    )
                    cases.append(
                        define_case_d(
                            stack,
                            "eos=mie_gruneisen -> cubic Hugoniot",
                            {
                                "patch_icpp(1)%alpha_rho(1)": 0.891,
                                "fluid_pp(1)%eos": "mie_gruneisen",
                                "fluid_pp(1)%gamma": None,
                                "fluid_pp(1)%qv": None,
                                "fluid_pp(1)%mg_rho0": 0.9,
                                "fluid_pp(1)%mg_c0": 1.0,
                                "fluid_pp(1)%mg_s": 1.5,
                                "fluid_pp(1)%mg_gruneisen": 0.4,
                                "fluid_pp(1)%mg_s2": 0.2,
                                "fluid_pp(1)%mg_s3": 0.05,
                            },
                        )
                    )
                    cases.append(
                        define_case_d(
                            stack,
                            "eos=mie_gruneisen -> model_eqns=3",
                            {
                                "fluid_pp(1)%eos": "mie_gruneisen",
                                "fluid_pp(1)%gamma": None,
                                "fluid_pp(1)%qv": None,
                                "fluid_pp(1)%mg_rho0": 0.9,
                                "fluid_pp(1)%mg_c0": 1.0,
                                "fluid_pp(1)%mg_s": 1.5,
                                "fluid_pp(1)%mg_gruneisen": 0.4,
                                "fluid_pp(1)%mg_gruneisen_a": 0.5,
                                "model_eqns": 3,
                            },
                        )
                    )
                    cases.append(
                        define_case_d(
                            stack,
                            "eos=jwl -> model_eqns=3",
                            {
                                "fluid_pp(1)%eos": "jwl",
                                "fluid_pp(1)%gamma": None,
                                "fluid_pp(1)%qv": None,
                                "fluid_pp(1)%jwl_a": 6.0,
                                "fluid_pp(1)%jwl_b": 0.15,
                                "fluid_pp(1)%jwl_r1": 4.0,
                                "fluid_pp(1)%jwl_r2": 1.0,
                                "fluid_pp(1)%jwl_omega": 0.3,
                                "fluid_pp(1)%jwl_rho0": 0.9,
                                "model_eqns": 3,
                            },
                        )
                    )
                    cases.append(
                        define_case_d(
                            stack,
                            "eos=mie_gruneisen -> bc=-5",
                            {
                                "fluid_pp(1)%eos": "mie_gruneisen",
                                "fluid_pp(1)%gamma": None,
                                "fluid_pp(1)%qv": None,
                                "fluid_pp(1)%mg_rho0": 0.9,
                                "fluid_pp(1)%mg_c0": 1.0,
                                "fluid_pp(1)%mg_s": 1.5,
                                "fluid_pp(1)%mg_gruneisen": 0.4,
                                "bc_x%beg": -5,
                                "bc_x%end": -5,
                                "probe_wrt": "T",
                                "fd_order": 1,
                                "num_probes": 1,
                                "probe(1)%x": 0.5,
                            },
                        )
                    )

                if len(dim_info[0]) > 1:
                    alter_capillary(dim_info)

            alter_riemann_solvers(num_fluids)
            if num_fluids == 2 and len(dim_info[0]) > 1:
                # The existing 2D fluid-only HLL Method-2 row also guards the characteristic-CBC shared-velocity representation.
                cbc_mods = {"bc_y%end": -6} if len(dim_info[0]) == 2 else None
                add_hll_u_interface_cases("riemann_solver=1", cbc_mods)
            alter_low_Mach_correction(num_fluids, len(dim_info[0]))
            if num_fluids == 1:
                alter_eos()
            alter_ib(dim_info, num_fluids=num_fluids)
            if len(dim_info[0]) > 1:
                # AMR variants only on the 2D 1-fluid inviscid base (block indices are 2D).
                alter_igr(amr_variant=(len(dim_info[0]) == 2 and num_fluids == 1))

            if num_fluids == 2:
                alter_int_comp(dim_info)
                alter_projection(dim_info)

            if len(dim_info[0]) == 1 or (len(dim_info[0]) > 1 and num_fluids == 2):
                # Fourier conduction. The 2-fluid row covers the volume-fraction-weighted face
                # conductivity, which a single-fluid case leaves untested. cv must be set: it
                # defaults to zero, which a conducting fluid is not allowed to have. 2D/3D run on
                # the base Cartesian grid (patches vary along y/z per get_dimensions), covering the
                # Cartesian y-/z-direction flux-divergence branches in m_rhs.fpp that the
                # axisymmetric/cylindrical Conduction cases below never reach.
                conduction = {"dt": 1e-11}
                for fluid, k_therm in zip(range(1, num_fluids + 1), [1.0e-3, 4.0e-3]):
                    conduction[f"fluid_pp({fluid})%k_therm"] = k_therm
                    conduction[f"fluid_pp({fluid})%cv"] = 1.0
                stack.push("Conduction", conduction)
                cases.append(define_case_d(stack, "", {}))
                if len(dim_info[0]) == 1 and num_fluids == 1:
                    # Dirichlet (-17) ghost cells read the boundary temperature that pre_process writes with the BC buffers; without
                    # chemistry that slot was never filled (issue #2086), so the conduction flux at the wall used garbage.
                    cases.append(define_case_d(stack, "bc=-17", get_bc_mods(-17, dim_info)))
                stack.pop()

            if num_fluids == 1:
                stack.push("Viscous", {"fluid_pp(1)%Re(1)": 0.0001, "dt": 1e-11, "patch_icpp(1)%vel(1)": 1.0, "viscous": "T"})

                alter_ib(dim_info, six_eqn_model=True, viscous=True)

                if len(dim_info[0]) > 1:
                    alter_igr()

                cases.append(define_case_d(stack, "", {"weno_Re_flux": "F"}))
                cases.append(define_case_d(stack, "riemann_solver=5", {"riemann_solver": 5}))

                for weno_Re_flux in ["T"]:
                    stack.push("weno_Re_flux" if weno_Re_flux == "T" else "", {"weno_Re_flux": "T"})
                    cases.append(define_case_d(stack, "weno_avg", {"weno_avg": "T"}))
                    stack.pop()

                stack.pop()

                if len(dim_info[0]) <= 2:
                    stack.push(
                        "Non-Newtonian",
                        {
                            "dt": 1e-11,
                            "patch_icpp(1)%vel(1)": 1.0,
                            "viscous": "T",
                            "riemann_solver": 2,
                            "model_eqns": 2,
                            "fluid_pp(1)%Re(1)": 1.0e4,
                            "fluid_pp(1)%non_newtonian": "T",
                            "fluid_pp(1)%tau0": 0.0,
                            "fluid_pp(1)%K": 1e-4,
                            "fluid_pp(1)%mu_max": 0.1,
                            "fluid_pp(1)%mu_min": 1e-6,
                            "fluid_pp(1)%hb_m": 1000.0,
                        },
                    )
                    cases.append(define_case_d(stack, "nn=0.5", {"fluid_pp(1)%nn": 0.5}))
                    cases.append(define_case_d(stack, "nn=1.5", {"fluid_pp(1)%nn": 1.5}))
                    cases.append(define_case_d(stack, "tau0=0.001", {"fluid_pp(1)%nn": 0.5, "fluid_pp(1)%tau0": 1.0e-3, "fluid_pp(1)%hb_m": 1.0e3}))
                    if len(dim_info[0]) == 2:
                        # IBM + non-Newtonian: ib_state_wrt also exercises the
                        # HB viscous face flux in the IB force
                        cases.append(
                            define_case_d(
                                stack,
                                "IBM -> nn=0.5",
                                {
                                    "fluid_pp(1)%nn": 0.5,
                                    "ib": "T",
                                    "num_ibs": 1,
                                    "fd_order": 2,
                                    "ib_state_wrt": "T",
                                    "ib_force_wrt": "T",
                                    "patch_ib(1)%geometry": 3,
                                    "patch_ib(1)%x_centroid": 0.5,
                                    "patch_ib(1)%y_centroid": 0.5,
                                    "patch_ib(1)%length_x": 0.05,
                                    "patch_ib(1)%length_y": 0.05,
                                    "patch_ib(1)%slip": "F",
                                },
                            )
                        )
                    stack.pop()

            if num_fluids == 2:
                stack.push(
                    "Viscous",
                    {"fluid_pp(1)%Re(1)": 0.001, "fluid_pp(1)%Re(2)": 0.001, "fluid_pp(2)%Re(1)": 0.001, "fluid_pp(2)%Re(2)": 0.001, "dt": 1e-11, "patch_icpp(1)%vel(1)": 1.0, "viscous": "T"},
                )

                alter_ib(dim_info, six_eqn_model=True, viscous=True)

                if len(dim_info[0]) > 1:
                    alter_igr()

                cases.append(define_case_d(stack, "", {"weno_Re_flux": "F"}))
                cases.append(define_case_d(stack, "riemann_solver=5", {"riemann_solver": 5}))
                for weno_Re_flux in ["T"]:
                    stack.push("weno_Re_flux" if weno_Re_flux == "T" else "", {"weno_Re_flux": "T"})
                    cases.append(define_case_d(stack, "weno_avg", {"weno_avg": "T"}))
                    stack.pop()

                stack.pop()

                if len(dim_info[0]) == 2:
                    # Mixed non-Newtonian (fluid 1) / Newtonian (fluid 2) case
                    cases.append(
                        define_case_d(
                            stack,
                            "Non-Newtonian",
                            {
                                "dt": 1e-11,
                                "patch_icpp(1)%vel(1)": 1.0,
                                "viscous": "T",
                                "riemann_solver": 2,
                                "model_eqns": 2,
                                "fluid_pp(1)%Re(1)": 1.0e4,
                                "fluid_pp(1)%non_newtonian": "T",
                                "fluid_pp(1)%tau0": 0.0,
                                "fluid_pp(1)%K": 1e-4,
                                "fluid_pp(1)%nn": 0.5,
                                "fluid_pp(1)%mu_max": 0.1,
                                "fluid_pp(1)%mu_min": 1e-6,
                                "fluid_pp(1)%hb_m": 1000.0,
                                "fluid_pp(2)%Re(1)": 1.0e4,
                            },
                        )
                    )

                stack.pop()

            stack.pop()

    def alter_2d():
        stack.push(
            "Axisymmetric",
            {
                "num_fluids": 2,
                "bc_y%beg": -2,
                "cyl_coord": "T",
                "fluid_pp(2)%gamma": 2.5,
                "fluid_pp(2)%eos": "ideal_gas",
                "patch_icpp(1)%alpha_rho(1)": 0.81,
                "patch_icpp(1)%alpha(1)": 0.9,
                "patch_icpp(1)%alpha_rho(2)": 0.19,
                "patch_icpp(1)%alpha(2)": 0.1,
                "patch_icpp(2)%alpha_rho(1)": 0.25,
                "patch_icpp(2)%alpha(1)": 0.5,
                "patch_icpp(2)%alpha_rho(2)": 0.25,
                "patch_icpp(2)%alpha(2)": 0.5,
                "patch_icpp(3)%alpha_rho(1)": 0.08,
                "patch_icpp(3)%alpha(1)": 0.2,
                "patch_icpp(3)%alpha_rho(2)": 0.0225,
                "patch_icpp(3)%alpha(2)": 0.8,
                "patch_icpp(1)%vel(1)": 0.0,
            },
        )

        cases.append(define_case_d(stack, "model_eqns=2", {"model_eqns": 2}))
        cases.append(define_case_d(stack, "model_eqns=3", {"model_eqns": 3}))
        cases.append(define_case_d(stack, "HLL", {"riemann_solver": 1}))
        add_hll_u_interface_cases("HLL")
        cases.append(define_case_d(stack, "LF", {"riemann_solver": 5}))
        # Characteristic BC at r = R with u_r != 0 there: the hoop term comes only from the geometric source
        cases.append(define_case_d(stack, "bc_y%end=-6", {"bc_y%end": -6, "patch_icpp(3)%vel(2)": 0.5}))

        # Fourier conduction on the cylindrical axis: covers s_compute_conduction_axis_source,
        # which is the only cell the generic geometric source loop skips.
        stack.push(
            "Conduction",
            {"fluid_pp(1)%k_therm": 1.0e-3, "fluid_pp(1)%cv": 1.0, "fluid_pp(2)%k_therm": 4.0e-3, "fluid_pp(2)%cv": 1.0, "dt": 1e-11},
        )
        cases.append(define_case_d(stack, "", {}))
        stack.pop()

        # Surface tension with an x = 0.5 interface crossing the axis (s_compute_capillary_axis_source)
        # and an r = 0.8 interface carrying the hoop stress (s_compute_capillary_hoop_source).
        # alter_capillary's sigma = 1 blows up this layout in Cartesian coordinates too.
        cases.append(
            define_case_d(
                stack,
                ["capillary=T", "model_eqns=3"],
                {
                    "patch_icpp(1)%x_centroid": 0.25,
                    "patch_icpp(1)%length_x": 0.5,
                    "patch_icpp(1)%y_centroid": 0.4,
                    "patch_icpp(1)%length_y": 0.8,
                    "patch_icpp(2)%x_centroid": 0.75,
                    "patch_icpp(2)%length_x": 0.5,
                    "patch_icpp(2)%y_centroid": 0.4,
                    "patch_icpp(2)%length_y": 0.8,
                    "patch_icpp(1)%cf_val": 1,
                    "patch_icpp(2)%cf_val": 0,
                    "patch_icpp(3)%cf_val": 1,
                    "sigma": 0.01,
                    "model_eqns": 3,
                    "surface_tension": "T",
                },
            )
        )

        stack.push("Viscous", {"fluid_pp(1)%Re(1)": 0.0001, "fluid_pp(1)%Re(2)": 0.0001, "fluid_pp(2)%Re(1)": 0.0001, "fluid_pp(2)%Re(2)": 0.0001, "dt": 1e-11, "viscous": "T"})

        cases.append(define_case_d(stack, "", {"weno_Re_flux": "F"}))
        # Axial and radial flow: u_r/r in div u and the hoop stress -tau_thth/r (#1910)
        radial = {f"patch_icpp({i})%vel({d})": v for i, uv in enumerate([(0.03, 0.05), (-0.02, 0.1), (0.04, 0.08)], 1) for d, v in enumerate(uv, 1)}
        cases.append(define_case_d(stack, "Radial", {**radial, "weno_Re_flux": "F"}))
        for weno_Re_flux in ["T"]:
            stack.push("weno_Re_flux" if weno_Re_flux == "T" else "", {"weno_Re_flux": "T"})
            cases.append(define_case_d(stack, "weno_avg", {"weno_avg": "T"}))
            stack.pop()

        stack.pop()
        stack.pop()

    def alter_icpp_airfoil():
        # NACA airfoil initial-condition patch (geometry 22) laid over the three base patches; its leading edge is off the cell
        # centres and its camber breaks the mirror symmetry about the chord
        airfoil = {"num_patches": 4, "patch_icpp(4)%geometry": 22, "patch_icpp(4)%airfoil_id": 1, "patch_icpp(4)%x_centroid": 0.2137}
        airfoil.update({"patch_icpp(4)%y_centroid": 0.4912, "patch_icpp(4)%pres": 0.8, "patch_icpp(4)%alpha_rho(1)": 0.3, "patch_icpp(4)%alpha(1)": 1.0})
        airfoil.update({"patch_icpp(4)%vel(1)": 0.05, "patch_icpp(4)%vel(2)": 0.0})
        airfoil.update({"ib_airfoil(1)%c": 0.6, "ib_airfoil(1)%t": 0.15, "ib_airfoil(1)%p": 0.4, "ib_airfoil(1)%m": 0.02})
        airfoil.update({f"patch_icpp(4)%alter_patch({i})": "T" for i in (1, 2, 3)})
        cases.append(define_case_d(stack, "ICPP Airfoil", airfoil))

    def alter_3d():
        stack.push(
            "Cylindrical",
            {
                "bc_y%beg": -14,
                "bc_z%beg": -1,
                "bc_z%end": -1,
                "cyl_coord": "T",
                "x_domain%beg": 0.0e00,
                "x_domain%end": 5.0e00,
                "y_domain%beg": 0.0e00,
                "y_domain%end": 1.0e00,
                "z_domain%beg": 0.0e00,
                "z_domain%end": 2.0 * 3.141592653589793e00,
                "m": 29,
                "n": 29,
                "p": 29,
                "patch_icpp(1)%geometry": 10,
                "patch_icpp(1)%x_centroid": 0.5,
                "patch_icpp(1)%y_centroid": 0.0e00,
                "patch_icpp(1)%z_centroid": 0.0e00,
                "patch_icpp(1)%radius": 1.0,
                "patch_icpp(1)%length_x": 1.0,
                "patch_icpp(1)%length_y": -1e6,
                "patch_icpp(1)%length_z": -1e6,
                "patch_icpp(2)%geometry": 10,
                "patch_icpp(2)%x_centroid": 2.5,
                "patch_icpp(2)%y_centroid": 0.0e00,
                "patch_icpp(2)%z_centroid": 0.0e00,
                "patch_icpp(2)%radius": 1.0,
                "patch_icpp(2)%length_x": 3.0,
                "patch_icpp(2)%length_y": -1e6,
                "patch_icpp(2)%length_z": -1e6,
                "patch_icpp(3)%geometry": 10,
                "patch_icpp(3)%x_centroid": 4.5,
                "patch_icpp(3)%y_centroid": 0.0e00,
                "patch_icpp(3)%z_centroid": 0.0e00,
                "patch_icpp(3)%radius": 1.0,
                "patch_icpp(3)%length_x": 1.0,
                "patch_icpp(3)%length_y": -1e6,
                "patch_icpp(3)%length_z": -1e6,
                "patch_icpp(1)%vel(1)": 0.0,
                "num_fluids": 2,
                "fluid_pp(2)%gamma": 2.5,
                "fluid_pp(2)%eos": "ideal_gas",
                "patch_icpp(1)%alpha_rho(1)": 0.81,
                "patch_icpp(1)%alpha(1)": 0.9,
                "patch_icpp(1)%alpha_rho(2)": 0.19,
                "patch_icpp(1)%alpha(2)": 0.1,
                "patch_icpp(2)%alpha_rho(1)": 0.25,
                "patch_icpp(2)%alpha(1)": 0.5,
                "patch_icpp(2)%alpha_rho(2)": 0.25,
                "patch_icpp(2)%alpha(2)": 0.5,
                "patch_icpp(3)%alpha_rho(1)": 0.08,
                "patch_icpp(3)%alpha(1)": 0.2,
                "patch_icpp(3)%alpha_rho(2)": 0.0225,
                "patch_icpp(3)%alpha(2)": 0.8,
            },
        )

        cases.append(define_case_d(stack, "model_eqns=2", {"model_eqns": 2}))

        # Fixed immersed spheres in an axial stream (#2592). The body is placed in Cartesian (x, r sin(theta), r cos(theta));
        # image points and the force sum work in Cartesian and map back to (x, r, theta). One sphere sits on the axis, so its
        # image points cross the axis to the theta + pi partner; the other straddles the theta = 0 seam.
        cyl_ib = {"ib": "T", "num_ibs": 1, "fd_order": 2, "ib_force_wrt": "T", "patch_ib(1)%slip": "F", "patch_ib(1)%geometry": 8}
        cyl_ib.update({f"patch_icpp({i})%vel(1)": 0.5 for i in (1, 2, 3)})
        on_axis = {"patch_ib(1)%x_centroid": 2.5 + _OFF_X / 6, "patch_ib(1)%y_centroid": 0.0, "patch_ib(1)%z_centroid": 0.0, "patch_ib(1)%radius": 0.3}
        seam = {"patch_ib(1)%x_centroid": 2.5 + _OFF_X / 6, "patch_ib(1)%y_centroid": 0.05, "patch_ib(1)%z_centroid": 0.6, "patch_ib(1)%radius": 0.25}
        cases.append(define_case_d(stack, "IBM -> Fixed Sphere on the Axis", {**cyl_ib, **on_axis}))
        cases.append(define_case_d(stack, "IBM -> Fixed Sphere across theta = 0", {**cyl_ib, **seam}))
        # Moving bodies: velocities are Cartesian. The sphere crosses theta = 0 spinning, the two-way sphere moves along the axis, and
        # the cuboid spins about x off the axis (its inertia tensor from the cells' volumes r dr dtheta dx)
        moving = {"patch_ib(1)%moving_ibm": 1, "patch_ib(1)%vel(2)": -0.5, "patch_ib(1)%angular_vel(1)": 2.0}
        cases.append(define_case_d(stack, "IBM -> Moving Sphere across theta = 0", {**cyl_ib, **seam, **moving}))
        cases.append(define_case_d(stack, "IBM -> Two-Way Sphere on the Axis", {**cyl_ib, **on_axis, "patch_ib(1)%moving_ibm": 2, "patch_ib(1)%mass": 0.05}))
        cuboid = {"patch_ib(1)%geometry": 9, "patch_ib(1)%length_x": 0.5, "patch_ib(1)%length_y": 0.3, "patch_ib(1)%length_z": 0.2}
        cuboid.update({"patch_ib(1)%x_centroid": 2.5 + _OFF_X / 6, "patch_ib(1)%y_centroid": 0.3, "patch_ib(1)%z_centroid": 0.45})
        cases.append(define_case_d(stack, "IBM -> Two-Way Spinning Cuboid", {**cyl_ib, **cuboid, "patch_ib(1)%moving_ibm": 2, "patch_ib(1)%mass": 0.02, "patch_ib(1)%angular_vel(1)": 3.0}))

        # Base patches vary in x only, leaving the azimuthal flux zero. Patch 4 adds theta dependence geometrically:
        # with grid_geometry == 3 a cuboid tests Cartesian coordinates, so one offset from the axis covers an (r, theta)
        # wedge. An analytic patch would instead force a per-case MFC compile. It overlays patches 1-3 (re-cutting one
        # leaves unassigned cells that trip ICFL), hence the alter_patch permissions.
        theta_wedge = {
            "num_patches": 4,
            "patch_icpp(4)%geometry": 9,
            "patch_icpp(4)%x_centroid": 2.5,
            "patch_icpp(4)%length_x": 3.0,
            "patch_icpp(4)%y_centroid": 0.5,
            "patch_icpp(4)%length_y": 1.0,
            "patch_icpp(4)%z_centroid": 0.0,
            "patch_icpp(4)%length_z": 1.0,
            "patch_icpp(4)%alter_patch(1)": "T",
            "patch_icpp(4)%alter_patch(2)": "T",
            "patch_icpp(4)%alter_patch(3)": "T",
            "patch_icpp(4)%pres": 0.5,
            "patch_icpp(4)%alpha_rho(1)": 0.4,
            "patch_icpp(4)%alpha(1)": 0.8,
            "patch_icpp(4)%alpha_rho(2)": 0.05,
            "patch_icpp(4)%alpha(2)": 0.2,
            "patch_icpp(4)%vel(1)": 0.0,
            "patch_icpp(4)%vel(2)": 0.0,
            "patch_icpp(4)%vel(3)": 0.0,
            "patch_icpp(4)%r0": 1,
            "patch_icpp(4)%v0": 0,
        }

        # Uniform volume fractions isolate the azimuthal terms from each solver's mixture handling.
        uniform_mixture = {f"patch_icpp({i})%{q}({f})": v for i in range(1, 5) for f in (1, 2) for q, v in (("alpha", 0.5), ("alpha_rho", 0.25))}
        # Capillary stress (#2513): the wedge's interface has theta faces and crosses the axis ring
        capillary = {"model_eqns": 2, "riemann_solver": 2, "surface_tension": "T", "sigma": 1.0e-3, **{f"patch_icpp({i})%cf_val": int(i == 4) for i in range(1, 5)}}
        cases.append(define_case_d(stack, "capillary=T", {**theta_wedge, **uniform_mixture, **capillary}))
        stack.push("Azimuthal", {**theta_wedge, **uniform_mixture, "patch_icpp(4)%pres": 1.0, **{f"patch_icpp({i})%vel(3)": 0.1 for i in range(1, 5)}})
        cases.append(define_case_d(stack, "HLL", {"riemann_solver": 1}))
        cases.append(define_case_d(stack, "HLLC", {"riemann_solver": 2}))
        # Probe acceleration with swirl: the centrifugal term -u_theta^2/r enters once, not once per stencil point
        swirl_probes = {"probe_wrt": "T", "fd_order": 2, "num_probes": 2, **{f"probe({i})%{d}": v for i, pt in enumerate([(2.5, 0.45, 1.0), (1.2, 0.75, 3.5)], 1) for d, v in zip("xyz", pt)}}
        cases.append(define_case_d(stack, "HLLC -> probe", {"riemann_solver": 2, **swirl_probes}))
        cases.append(define_case_d(stack, "LF", {"riemann_solver": 5}))
        stack.pop()

        # 3D cylindrical axis (bc_y%beg = -14) routes the ghost fill through s_axis, which crosses the
        # axis with a half-turn azimuthal shift rather than a plain mirror. This is the only trace that
        # covers the temperature halo on that path.
        stack.push(
            "Conduction",
            {
                "fluid_pp(1)%k_therm": 1.0e-3,
                "fluid_pp(1)%cv": 1.0,
                "fluid_pp(2)%k_therm": 4.0e-3,
                "fluid_pp(2)%cv": 1.0,
                "dt": 1e-11,
                **theta_wedge,
            },
        )
        cases.append(define_case_d(stack, "", {}))
        stack.pop()

        stack.push("cfl_adap_dt=T", {"cfl_adap_dt": "T", "cfl_target": 0.08, "t_save": 0.1, "n_start": 0, "t_stop": 0.1})
        cases.append(define_case_d(stack, "", {}))
        # Swirl band 0.5 < r < 0.75 starting at the 2-rank seam: the off-axis rank must not widen its first rings' dtheta (#2593)
        band = {"num_patches": 5, "n": 63, "t_save": 0.005, "t_stop": 0.005}
        for i, radius, swirl in ((4, 0.75, 10.0), (5, 0.5, 0.0)):
            shape = {"geometry": 10, "x_centroid": 2.5, "y_centroid": 0.0, "z_centroid": 0.0, "length_x": 5.0, "length_y": -1e6, "length_z": -1e6}
            state = {"radius": radius, "pres": 1.0, "vel(1)": 0.0, "vel(2)": 0.0, "vel(3)": swirl, "alpha(1)": 0.5, "alpha(2)": 0.5, "alpha_rho(1)": 0.25, "alpha_rho(2)": 0.25}
            band.update({f"patch_icpp({i})%{k}": v for k, v in {**shape, **state}.items()})
            band.update({f"patch_icpp({i})%alter_patch({j})": "T" for j in range(1, i)})
        cases.append(define_case_d(stack, "swirl band at rank seam", band, ppn=2))

        stack.pop()

        stack.push("Viscous", {"fluid_pp(1)%Re(1)": 0.0001, "fluid_pp(1)%Re(2)": 0.0001, "fluid_pp(2)%Re(1)": 0.0001, "fluid_pp(2)%Re(2)": 0.0001, "dt": 1e-10, "viscous": "T"})

        cases.append(define_case_d(stack, "", {"weno_Re_flux": "F"}))
        # Swirl with an off-centre theta wedge: covers the (1/r) theta divergence and the hoop stresses (#1910)
        swirl = {f"patch_icpp({i})%vel(3)": 0.1 for i in range(1, 4)}
        wedge = {**theta_wedge, **swirl, "patch_icpp(4)%z_centroid": 0.13, "patch_icpp(4)%vel(2)": 0.05}
        cases.append(define_case_d(stack, "Azimuthal", {**wedge, "weno_Re_flux": "F"}))
        # The swirling flow against a wall at r = R: the u_theta/r ghost (slip, reflective) and the radial-equilibrium pressure ghost
        for code, extra in ((-15, {}), (-2, {}), (-16, {"bc_y%ve3": 0.1})):
            cases.append(define_case_d(stack, f"Azimuthal -> bc_y%end={code}", {**wedge, "weno_Re_flux": "F", "bc_y%end": code, **extra}))
        for weno_Re_flux in ["T"]:
            stack.push("weno_Re_flux" if weno_Re_flux == "T" else "", {"weno_Re_flux": "T"})
            cases.append(define_case_d(stack, "weno_avg", {"weno_avg": "T"}))
            stack.pop()

        stack.pop()
        stack.pop()

    def alter_ppn(dim_info):
        if len(dim_info[0]) == 3:
            cases.append(define_case_d(stack, "2 MPI Ranks", {"m": 29, "n": 29, "p": 49}, ppn=2))
            if ARG("rdma_mpi"):
                cases.append(define_case_d(stack, "2 MPI Ranks -> RDMA MPI", {"m": 29, "n": 29, "p": 49, "rdma_mpi": "T"}, ppn=2))
            cases.append(
                define_case_d(
                    stack,
                    "2 MPI Ranks -> IBM Sphere",
                    {
                        "m": 29,
                        "n": 29,
                        "p": 49,
                        "ib": "T",
                        "num_ibs": 1,
                        "fd_order": 2,
                        "patch_ib(1)%geometry": 8,
                        "patch_ib(1)%x_centroid": 0.5,
                        "patch_ib(1)%y_centroid": 0.5,
                        "patch_ib(1)%z_centroid": 0.5,
                        "patch_ib(1)%radius": 0.1,
                        "patch_icpp(1)%vel(1)": 0.001,
                        "patch_icpp(2)%vel(1)": 0.001,
                        "patch_icpp(3)%vel(1)": 0.001,
                        "patch_ib(1)%slip": "F",
                    },
                    ppn=2,
                )
            )
            # Moving IB with ib_neighborhood_radius = 2: the ownership hand-off loops over all 124 offsets, so even 2 ranks
            # exercise the radius-sized neighbor arrays. The sphere moves < 1% of a cell, so no cell crosses its surface.
            cases.append(
                define_case_d(
                    stack,
                    "2 MPI Ranks -> IBM Moving Sphere -> ib_neighborhood_radius=2",
                    {
                        "m": 29,
                        "n": 29,
                        "p": 49,
                        "ib": "T",
                        "num_ibs": 1,
                        "fd_order": 2,
                        "ib_neighborhood_radius": 2,
                        "patch_ib(1)%geometry": 8,
                        "patch_ib(1)%x_centroid": 0.5,
                        "patch_ib(1)%y_centroid": 0.5,
                        "patch_ib(1)%z_centroid": 0.5,
                        "patch_ib(1)%radius": 0.1,
                        "patch_ib(1)%moving_ibm": 1,
                        "patch_ib(1)%vel(1)": 0.01,
                        "patch_icpp(1)%vel(1)": 0.001,
                        "patch_icpp(2)%vel(1)": 0.001,
                        "patch_icpp(3)%vel(1)": 0.001,
                        "patch_ib(1)%slip": "F",
                    },
                    ppn=2,
                )
            )
        else:
            cases.append(define_case_d(stack, "2 MPI Ranks", {}, ppn=2))
            if ARG("rdma_mpi"):
                cases.append(define_case_d(stack, "2 MPI Ranks -> RDMA MPI", {"rdma_mpi": "T"}, ppn=2))
            if len(dim_info[0]) == 1:
                # 32 cells split 16/16, so the rank face is exactly x = 0.5: a probe there must be sampled by one rank, not summed
                cases.append(define_case_d(stack, "2 MPI Ranks -> Probe on rank face", {"m": 31, "probe_wrt": "T", "fd_order": 1, "num_probes": 1, "probe(1)%x": 0.5}, ppn=2))

    def alter_ib(dim_info, six_eqn_model=False, viscous=False, num_fluids=1):
        for slip in [True, False]:
            stack.push(
                "IBM",
                {
                    "ib": "T",
                    "num_ibs": 1,
                    "fd_order": 2,
                    "patch_ib(1)%x_centroid": 0.5,
                    "patch_ib(1)%y_centroid": 0.5,
                    "patch_ib(1)%radius": 0.1,
                    "patch_icpp(1)%vel(1)": 0.001,
                    "patch_icpp(2)%vel(1)": 0.001,
                    "patch_icpp(3)%vel(1)": 0.001,
                    "patch_ib(1)%slip": "T" if slip else "F",
                },
            )

            suffix = " -> slip" if slip else ""

            if len(dim_info[0]) == 3:
                cases.append(
                    define_case_d(
                        stack,
                        f"Sphere{suffix}",
                        {
                            "patch_ib(1)%z_centroid": 0.5,
                            "patch_ib(1)%geometry": 8,
                        },
                    )
                )

                cases.append(
                    define_case_d(
                        stack,
                        f"Cuboid{suffix}",
                        {
                            "patch_ib(1)%z_centroid": 0.5,
                            "patch_ib(1)%length_x": 0.1,
                            "patch_ib(1)%length_y": 0.1,
                            "patch_ib(1)%length_z": 0.1,
                            "patch_ib(1)%geometry": 9,
                        },
                    )
                )

                cases.append(
                    define_case_d(
                        stack,
                        f"Cylinder{suffix}",
                        {
                            "patch_ib(1)%z_centroid": 0.5,
                            "patch_ib(1)%length_x": 0.1,
                            "patch_ib(1)%geometry": 10,
                        },
                    )
                )

                if viscous and not slip:
                    # an x-axis cylinder turned 90 degrees about y: the way to get a z-axis cylinder
                    cases.append(
                        define_case_d(
                            stack,
                            f"Cylinder along z via angles{suffix}",
                            {
                                "patch_ib(1)%z_centroid": 0.5,
                                "patch_ib(1)%length_x": 0.1,
                                "patch_ib(1)%angles(2)": math.pi / 2,
                                "patch_ib(1)%geometry": 10,
                            },
                        )
                    )

            elif len(dim_info[0]) == 2:
                cases.append(
                    define_case_d(
                        stack,
                        f"Rectangle{suffix}",
                        {
                            "patch_ib(1)%length_x": 0.05,
                            "patch_ib(1)%length_y": 0.05,
                            "patch_ib(1)%geometry": 3,
                        },
                    )
                )
                cases.append(define_case_d(stack, f"Circle{suffix}", {"patch_ib(1)%geometry": 2, "n": 49}))
                if viscous and not slip:
                    cases.append(
                        define_case_d(
                            stack,
                            "Circle -> second order vel",
                            {"patch_ib(1)%geometry": 2, "n": 49, "ib_second_order_vel": "T", "ib_ip_min_dist": 1.5},
                        )
                    )
                if six_eqn_model:
                    cases.append(
                        define_case_d(
                            stack,
                            f"model_eqns=3{suffix}",
                            {
                                "patch_ib(1)%geometry": 2,
                                "model_eqns": 3,
                                "n": 49,  # there is a machine-level precision sensitivity to circles with n=39
                            },
                        )
                    )

            if not slip and not viscous and num_fluids == 1 and len(dim_info[0]) == 3:
                # Ellipsoid (geometry 13): unequal axes, tilted about all three axes, centroid off the grid's symmetry planes
                ellipsoid = {"patch_ib(1)%geometry": 13, "patch_ib(1)%x_centroid": 0.4987, "patch_ib(1)%y_centroid": 0.5031, "patch_ib(1)%z_centroid": 0.5012}
                ellipsoid.update({"patch_ib(1)%length_x": 0.26, "patch_ib(1)%length_y": 0.18, "patch_ib(1)%length_z": 0.14})
                ellipsoid.update({"patch_ib(1)%angles(1)": 0.31, "patch_ib(1)%angles(2)": -0.22, "patch_ib(1)%angles(3)": 0.47})
                cases.append(define_case_d(stack, "Ellipsoid", ellipsoid))

            if not slip and not viscous and num_fluids == 1 and len(dim_info[0]) >= 2:
                # The default TSC image points read ghost cells, which the inverse-distance weights (ib_ip_interp = 1, the opt-out)
                # mask out. The quiescent cases hold a uniform state at a realistic pressure, so the exact solution is the initial
                # state and any change is an error; the other cases run at p = 1, where a solid cell reset to 1 Pa is invisible.
                shape, geom = ("Sphere", {"patch_ib(1)%z_centroid": 0.5, "patch_ib(1)%geometry": 8}) if len(dim_info[0]) == 3 else ("Circle", {"patch_ib(1)%geometry": 2, "n": 49})
                quiescent = {"dt": 1.0e-6}  # the fixed step of the other cases would be a CFL of about 9 at this sound speed
                for i in (1, 2, 3):
                    quiescent.update({f"patch_icpp({i})%pres": 1.0e5, f"patch_icpp({i})%alpha_rho(1)": 1.2, f"patch_icpp({i})%vel(1)": 0.0})
                cases.append(define_case_d(stack, f"{shape} -> ib_ip_interp=1", {**geom, "ib_ip_interp": 1}))
                cases.append(define_case_d(stack, f"{shape} -> quiescent", {**geom, **quiescent}))
                cases.append(define_case_d(stack, f"{shape} -> ib_ip_interp=1 quiescent", {**geom, "ib_ip_interp": 1, **quiescent}))

            if not slip and num_fluids == 1 and len(dim_info[0]) >= 2:
                # The wall-value ghost velocity (ib_wall_order = 1, the opt-out of the default quadratic fill) at a no-slip wall,
                # inviscid and viscous
                shape, geom = ("Sphere", {"patch_ib(1)%z_centroid": 0.5, "patch_ib(1)%geometry": 8}) if len(dim_info[0]) == 3 else ("Circle", {"patch_ib(1)%geometry": 2, "n": 49})
                cases.append(define_case_d(stack, f"{shape} -> ib_wall_order=1", {**geom, "ib_wall_order": 1}))

            if not six_eqn_model and len(dim_info[0]) == 2:
                # A fluid (inj_fluid, inj_rho) blown out of a port (inj_radius, inj_center) that turns with the body (angles)
                inj = {"patch_ib(1)%geometry": 2, "n": 49, "patch_ib(1)%v_blow": 0.05, "patch_ib(1)%inj_fluid": 1, "patch_ib(1)%inj_rho": 1.5 if num_fluids == 1 else 1.0}
                inj.update({"patch_ib(1)%inj_radius": 0.06, "patch_ib(1)%inj_center(1)": 0.1, "patch_ib(1)%angles(3)": 0.3})
                cases.append(define_case_d(stack, f"Circle -> inj_fluid port{suffix}", inj))
                if num_fluids == 2:
                    cases.append(define_case_d(stack, f"Circle -> inj_fluid port -> model_eqns=3{suffix}", {**inj, "model_eqns": 3}))
                    cases.append(define_case_d(stack, f"Circle -> inj_fluid port -> inj_profile=1{suffix}", {**inj, "patch_ib(1)%inj_profile": 1}))
                    # The port's faces carry the injected fluid at their HLLC velocity; the rest of a no-slip body is impermeable
                    cases.append(define_case_d(stack, f"Circle -> inj_fluid port -> ib_flux_wall{suffix}", {**inj, "ib_flux_wall": "T", "riemann_solver": 2}))
                    # inj_tau scales the port's blowing speed to hold its mass flow (tau of 5 steps, so it acts within the test).
                    # No restart check: the flux wall's first stage after a restart is impermeable (its rates are not saved)
                    cases.append(
                        define_case_d(
                            stack,
                            f"Circle -> inj_fluid port -> ib_flux_wall -> inj_tau{suffix}",
                            {**inj, "ib_flux_wall": "T", "riemann_solver": 2, "patch_ib(1)%inj_tau": 5 * BASE_CFG["dt"]},
                        )
                    )
                    if slip:
                        cases.append(define_case_d(stack, f"Circle -> inj_fluid port -> ib_slip_ccst{suffix}", {**inj, "ib_slip_ccst": "T"}))

            if not six_eqn_model and num_fluids == 1 and len(dim_info[0]) == 3:
                # A swirling one-seventh-power-law port on a sphere turned about all three axes
                inj = {"patch_ib(1)%geometry": 8, "patch_ib(1)%z_centroid": 0.5, "patch_ib(1)%v_blow": 0.05, "patch_ib(1)%inj_fluid": 1, "patch_ib(1)%inj_rho": 1.5}
                inj.update({"patch_ib(1)%inj_radius": 0.06, "patch_ib(1)%inj_center(1)": 0.1, "patch_ib(1)%inj_profile": 2, "patch_ib(1)%inj_swirl": 0.03})
                inj.update({"patch_ib(1)%angles(1)": 0.2, "patch_ib(1)%angles(2)": -0.4, "patch_ib(1)%angles(3)": 0.3})
                cases.append(define_case_d(stack, f"Sphere -> inj_fluid swirl port{suffix}", inj))

            if viscous and not slip and len(dim_info[0]) >= 2:
                shape, geom = ("Sphere", {"patch_ib(1)%z_centroid": 0.5, "patch_ib(1)%geometry": 8}) if len(dim_info[0]) == 3 else ("Circle", {"patch_ib(1)%geometry": 2, "n": 49})
                cases.append(define_case_d(stack, f"{shape} -> weno_Re_flux -> ib_visc_compact", {**geom, "weno_Re_flux": "T", "weno_avg": "T", "ib_visc_compact": "T"}))
                # the opt-out: the WENO viscous gradient next to the body, the path every weno_Re_flux IB run took before the default
                cases.append(define_case_d(stack, f"{shape} -> weno_Re_flux -> ib_visc_compact=F", {**geom, "weno_Re_flux": "T", "weno_avg": "T", "ib_visc_compact": "F"}))
                if len(dim_info[0]) == 2:
                    # without either compact gradient the WENO chain reads 2*weno_polyn + 2 solid layers, all filled (#2041):
                    # both opted out, and axisymmetric (where neither applies), the body off the axis
                    wide = {**geom, "weno_Re_flux": "T", "weno_avg": "T"}
                    cases.append(define_case_d(stack, f"{shape} -> weno_Re_flux -> ib_visc_compact=F weno_Re_flux_compact=F", {**wide, "ib_visc_compact": "F", "weno_Re_flux_compact": "F"}))
                    cases.append(define_case_d(stack, f"{shape} -> weno_Re_flux -> axisymmetric", {**wide, "cyl_coord": "T", "y_domain%beg": 0.0, "bc_y%beg": -2}))

            stack.pop()

        if len(dim_info[0]) == 2 and not viscous and num_fluids == 1:
            # Isothermal IB without chemistry; gas T = 2.5, Twall = 1.5, so the mirror is not limited.
            cases.append(
                define_case_d(
                    stack,
                    "IBM -> Isothermal",
                    {
                        "ib": "T",
                        "num_ibs": 1,
                        "fd_order": 2,
                        "n": 49,
                        "patch_ib(1)%geometry": 2,
                        "patch_ib(1)%x_centroid": 0.5,
                        "patch_ib(1)%y_centroid": 0.5,
                        "patch_ib(1)%radius": 0.1,
                        "patch_ib(1)%slip": "F",
                        "patch_ib(1)%thermal_bc": 1,
                        "patch_ib(1)%Twall": 1.5,
                        "fluid_pp(1)%k_therm": 1.0e-3,
                        "fluid_pp(1)%cv": 1.0,
                    },
                )
            )

        if len(dim_info[0]) == 3 and not viscous:
            # Prescribed immersed-boundary kinematics (patch_ib%kin_model = 2, the Eldredge pitch ramp). The body
            # state is evaluated from the closed form at every Runge-Kutta stage, so this is sensitive to the
            # kinematics, to the ghost-cell reconstruction that follows the moving body, and to the force path.
            # The plate is four cells thick here, the minimum at which the body has an interior.
            # theta0 and the pitch rate are a hundredth of the physical case's, keeping t_p = theta0/rate = 0.025
            # and so the same ramp shape and the same a*t_p = 5 smoothing. At the physical amplitude the tip
            # sweeps 1.5 cells over the 50 steps, cells cross the surface, and the step one crosses on is decided
            # by a comparison that a sub-ulp shift flips: perturbing kin_smooth by 5e-13 then moves the step-50
            # field by 5e-3 absolute, which is why no golden was portable. At this amplitude the same perturbation
            # moves it by 2e-15. The test keeps its teeth through the no-slip wall velocity, which the kinematics
            # set directly and which is an order above the free stream.
            cases.append(
                define_case_d(
                    stack,
                    "IBM -> Prescribed Kinematics -> Pitch Ramp",
                    {
                        "ib": "T",
                        "num_ibs": 1,
                        "fd_order": 2,
                        "patch_ib(1)%geometry": 9,
                        "patch_ib(1)%x_centroid": 0.51,
                        "patch_ib(1)%y_centroid": 0.51,
                        "patch_ib(1)%z_centroid": 0.51,
                        "patch_ib(1)%length_x": 0.4,
                        "patch_ib(1)%length_y": 0.4,
                        "patch_ib(1)%length_z": 0.16,
                        "patch_ib(1)%slip": "F",
                        "patch_ib(1)%moving_ibm": 1,
                        "patch_ib(1)%kin_model": 2,
                        "patch_ib(1)%kin_hinge(1)": 0.31,
                        "patch_ib(1)%kin_hinge(2)": 0.51,
                        "patch_ib(1)%kin_hinge(3)": 0.51,
                        "patch_ib(1)%kin_offset(1)": 0.2,
                        "patch_ib(1)%kin_offset(2)": 0.0,
                        "patch_ib(1)%kin_offset(3)": 0.0,
                        "patch_ib(1)%kin_theta0": 0.003,
                        "patch_ib(1)%kin_theta_mean": 0.0,
                        "patch_ib(1)%kin_pitch_rate": 0.12,
                        "patch_ib(1)%kin_smooth": 200.0,
                        "patch_ib(1)%kin_t0": 0.0,
                        "patch_icpp(1)%vel(1)": 0.001,
                        "patch_icpp(2)%vel(1)": 0.001,
                        "patch_icpp(3)%vel(1)": 0.001,
                    },
                )
            )

        if len(dim_info[0]) == 3 and not viscous and num_fluids == 1:
            # A two-way spinning cuboid split across the rank seam: its moment of inertia is summed over its cells, and every rank
            # holding it must get the same whole-body value (#1994)
            cases.append(
                define_case_d(
                    stack,
                    "IBM -> Two-way Spinning Cuboid -> 2 MPI Ranks",
                    {
                        "m": 29,
                        "n": 29,
                        "p": 49,
                        "ib": "T",
                        "num_ibs": 1,
                        "fd_order": 2,
                        "ib_state_wrt": "T",
                        "patch_ib(1)%geometry": 9,
                        "patch_ib(1)%x_centroid": 0.5123,
                        "patch_ib(1)%y_centroid": 0.4871,
                        "patch_ib(1)%z_centroid": 0.5037,
                        "patch_ib(1)%length_x": 0.3,
                        "patch_ib(1)%length_y": 0.2,
                        "patch_ib(1)%length_z": 0.25,
                        "patch_ib(1)%slip": "F",
                        "patch_ib(1)%moving_ibm": 2,
                        "patch_ib(1)%mass": 1.0,
                        "patch_ib(1)%angular_vel(1)": 0.3,
                        "patch_ib(1)%angular_vel(2)": -0.2,
                        "patch_ib(1)%angular_vel(3)": 1.0,
                        "patch_icpp(1)%vel(1)": 0.001,
                        "patch_icpp(2)%vel(1)": 0.001,
                        "patch_icpp(3)%vel(1)": 0.001,
                    },
                    ppn=2,
                )
            )

        if len(dim_info[0]) == 2 and not viscous and num_fluids == 1:
            # IB-interior cells must not set the adaptive dt. A body moving through gas at rest carries its velocity into
            # its interior, so there |u| + c exceeds anywhere in the fluid and dt shrinks ~8% if those cells are counted.
            # The edges sit 0.137 dx (x) and 0.213 dx (y) past cell faces, not on them (a face-aligned body made the result
            # round-off sensitive), and the body moves 0.2 dx, so no cell centre crosses the surface.
            cases.append(
                define_case_d(
                    stack,
                    "IBM -> Adaptive dt",
                    {
                        "ib": "T",
                        "num_ibs": 1,
                        "fd_order": 2,
                        "n": 49,
                        "cfl_adap_dt": "T",
                        "cfl_target": 0.5,
                        "n_start": 0,
                        "t_save": 0.04,
                        "t_stop": 0.04,
                        **{f"patch_icpp({i})%{k}": v for i in range(1, 4) for k, v in [("pres", 1.0), ("alpha_rho(1)", 1.0), ("vel(1)", 0.0)]},
                        "patch_ib(1)%geometry": 3,
                        "patch_ib(1)%x_centroid": 0.50274,
                        "patch_ib(1)%y_centroid": 0.50426,
                        "patch_ib(1)%length_x": 0.2,
                        "patch_ib(1)%length_y": 0.2,
                        "patch_ib(1)%slip": "F",
                        "patch_ib(1)%moving_ibm": 2,
                        "patch_ib(1)%mass": 1.0e6,  # heavy: the body keeps its speed
                        "patch_ib(1)%vel(1)": 0.1,
                    },
                    # Double keeps the IBM default; single and double differ by 1e-2 after these 5 steps (measured, #2514)
                    override_tol=1e-10,
                    override_tol_single=1e-1,
                )
            )
            # A CFL-mode restart of a two-way-coupled body must continue the straight run: it resumes at the saved time (from the IB
            # state), not at n_start*t_save.
            cases.append(
                define_case_d(
                    stack,
                    "IBM -> Moving Circle -> Two-way CFL restart",
                    {
                        "ib": "T",
                        "num_ibs": 1,
                        "fd_order": 2,
                        "n": 49,
                        "cfl_adap_dt": "T",
                        "cfl_target": 0.5,
                        "n_start": 0,
                        "t_save": 0.02,
                        "t_stop": 0.06,
                        "patch_ib(1)%geometry": 2,
                        "patch_ib(1)%x_centroid": 0.508,
                        "patch_ib(1)%y_centroid": 0.51,
                        "patch_ib(1)%radius": 0.175,
                        "patch_ib(1)%slip": "F",
                        "patch_ib(1)%moving_ibm": 2,
                        "patch_ib(1)%mass": 1.0,
                    },
                    restart_check=True,
                )
            )
            # ib_mass_relax: the gas a moving body creates through its faces and swept cells is banked and taken out of the cells
            # within two cells of it. The slow circle moves 0.125 dx and every cell centre stays 0.066 dx or more from its surface,
            # so only the face-flux part of the account is exercised; the fast one crosses cells, so the swept-cell booking is too.
            for label, vel in (("", 0.1), (" swept cells", 1.0)):
                cases.append(
                    define_case_d(
                        stack,
                        f"IBM -> Moving Circle -> ib_mass_relax{label}",
                        {
                            "ib": "T",
                            "num_ibs": 1,
                            "fd_order": 2,
                            "n": 49,
                            "ib_mass_relax": 5,
                            "patch_ib(1)%geometry": 2,
                            "patch_ib(1)%x_centroid": 0.508,
                            "patch_ib(1)%y_centroid": 0.51,
                            "patch_ib(1)%radius": 0.175,
                            "patch_ib(1)%slip": "F",
                            "patch_ib(1)%moving_ibm": 1,
                            "patch_ib(1)%vel(1)": vel,
                        },
                        # The bank (unreturned gas mass, relaxed over ib_mass_relax steps) is restarted from the IB state record
                        restart_check=True,
                    )
                )
            # ib_uncover_fill: a cell the fast circle uncovers takes the mean state of its fluid neighbours
            cases.append(
                define_case_d(
                    stack,
                    "IBM -> Moving Circle -> ib_uncover_fill",
                    {
                        "ib": "T",
                        "num_ibs": 1,
                        "fd_order": 2,
                        "n": 49,
                        "ib_uncover_fill": "T",
                        "patch_ib(1)%geometry": 2,
                        "patch_ib(1)%x_centroid": 0.508,
                        "patch_ib(1)%y_centroid": 0.51,
                        "patch_ib(1)%radius": 0.175,
                        "patch_ib(1)%slip": "F",
                        "patch_ib(1)%moving_ibm": 1,
                        "patch_ib(1)%vel(1)": 1.0,
                    },
                )
            )
            # ib_mass_relax = 1 returns a fixed slip wall's ghost-layer intake in the step it occurs. A uniform stream past the
            # body makes the intake large enough that the golden differs with the option off.
            cases.append(
                define_case_d(
                    stack,
                    "IBM -> Fixed Circle -> Slip -> ib_mass_relax",
                    {
                        "ib": "T",
                        "num_ibs": 1,
                        "fd_order": 2,
                        "n": 49,
                        "ib_mass_relax": 1,
                        **{f"patch_icpp({i})%{k}": v for i in range(1, 4) for k, v in [("pres", 1.0), ("alpha_rho(1)", 1.0), ("vel(1)", 0.5)]},
                        "patch_ib(1)%geometry": 2,
                        "patch_ib(1)%x_centroid": 0.5,
                        "patch_ib(1)%y_centroid": 0.5,
                        "patch_ib(1)%radius": 0.15,
                        "patch_ib(1)%slip": "T",
                        "patch_ib(1)%moving_ibm": 0,
                    },
                    # the shell mass is summed in 32 partial sums: round-off moves the result by about 1e-10 between platforms
                    override_tol=1e-8,
                )
            )

        if len(dim_info[0]) == 2 and not viscous:
            # A body force acts on a two-way body only: the force recorded for a fixed body is the fluid's, whether or not it
            # has a mass (an unset mass is -1e6).
            for label, mass in (("no mass", {}), ("mass", {"patch_ib(1)%mass": 1.0})):
                cases.append(
                    define_case_d(
                        stack,
                        f"IBM -> Fixed Circle -> Body Force -> {label}",
                        {
                            "ib": "T",
                            "num_ibs": 1,
                            "fd_order": 2,
                            "n": 49,
                            "ib_state_wrt": "T",
                            "ib_force_wrt": "T",
                            "bf_x": "T",
                            "k_x": 1,
                            "w_x": 1,
                            "p_x": 1,
                            "g_x": 10,
                            "patch_ib(1)%geometry": 2,
                            "patch_ib(1)%x_centroid": 0.5,
                            "patch_ib(1)%y_centroid": 0.5,
                            "patch_ib(1)%radius": 0.15,
                            "patch_ib(1)%slip": "F",
                            "patch_ib(1)%moving_ibm": 0,
                            **mass,
                        },
                    )
                )

        if len(dim_info[0]) == 2 and not viscous and num_fluids == 1:
            # 2D axisymmetric: a sphere on the axis in a uniform axial stream, fixed and two-way. The force is summed over the
            # rings the faces sweep, with no radial force or torque (#2592); the two-way body moves along the axis only.
            axisym = {
                "ib": "T",
                "num_ibs": 1,
                "fd_order": 2,
                "n": 49,
                "cyl_coord": "T",
                "bc_y%beg": -2,
                "ib_force_wrt": "T",
                **{f"patch_icpp({i})%{k}": v for i in range(1, 4) for k, v in [("pres", 1.0), ("alpha_rho(1)", 1.0), ("vel(1)", 0.5)]},
                "patch_ib(1)%geometry": 2,
                "patch_ib(1)%x_centroid": 0.5 + _OFF_X / 50,
                "patch_ib(1)%y_centroid": 0.0,
                "patch_ib(1)%radius": 0.15,
                "patch_ib(1)%slip": "F",
            }
            cases.append(define_case_d(stack, "IBM -> Axisymmetric -> Fixed Sphere on the Axis -> Force", axisym))
            cases.append(define_case_d(stack, "IBM -> Axisymmetric -> Two-way Sphere on the Axis", {**axisym, "patch_ib(1)%moving_ibm": 2, "patch_ib(1)%mass": 0.05}))
            # A cell the fast sphere uncovers takes the mean state of its fluid neighbours (an unweighted mean of intensive states)
            uncover = {**axisym, "patch_ib(1)%moving_ibm": 1, "patch_ib(1)%vel(1)": 1.0, "ib_uncover_fill": "T"}
            cases.append(define_case_d(stack, "IBM -> Axisymmetric -> Moving Sphere on the Axis -> ib_uncover_fill", uncover))

        if len(dim_info[0]) == 2 and not viscous and num_fluids == 1:
            # A circle turning at a prescribed rate in gas at rest. The ghost pressure carries the centripetal term
            # omega x (omega x r) of the wall point; without it the wall layer is unbalanced. The gas is at 1e5 Pa so the
            # correction is not hidden by the p = 1 of the other cases, and dt is the fixed step of a CFL of about 0.3 there.
            quiescent = {"dt": 1.0e-6}
            for i in (1, 2, 3):
                quiescent.update({f"patch_icpp({i})%pres": 1.0e5, f"patch_icpp({i})%alpha_rho(1)": 1.2, f"patch_icpp({i})%vel(1)": 0.0})
            cases.append(
                define_case_d(
                    stack,
                    "IBM -> Rotating Circle",
                    {
                        "ib": "T",
                        "num_ibs": 1,
                        "fd_order": 2,
                        "n": 49,
                        "patch_ib(1)%geometry": 2,
                        "patch_ib(1)%x_centroid": 0.5,
                        "patch_ib(1)%y_centroid": 0.5,
                        "patch_ib(1)%radius": 0.2,
                        "patch_ib(1)%slip": "F",
                        "patch_ib(1)%moving_ibm": 1,
                        "patch_ib(1)%angular_vel(3)": 300.0,
                        **quiescent,
                    },
                )
            )
            # A static body keeps a stationary wall whatever its angular_vel, so its ghost pressure takes no centripetal term
            cases.append(
                define_case_d(
                    stack,
                    "IBM -> Static Circle With Angular Velocity",
                    {
                        "ib": "T",
                        "num_ibs": 1,
                        "fd_order": 2,
                        "n": 49,
                        "patch_ib(1)%geometry": 2,
                        "patch_ib(1)%x_centroid": 0.5,
                        "patch_ib(1)%y_centroid": 0.5,
                        "patch_ib(1)%radius": 0.2,
                        "patch_ib(1)%slip": "F",
                        "patch_ib(1)%moving_ibm": 0,
                        "patch_ib(1)%angular_vel(3)": 300.0,
                        **quiescent,
                    },
                )
            )
            # A prescribed body's force is the body-frame one: the momentum the gas carries across a face at the wall velocity
            # V + omega x r is not a stress on the body. Gas at rest, a translating (and turning) circle, and ib_force_wrt so the
            # golden holds the force and torque history.
            uniform = {f"patch_icpp({i})%{k}": v for i in (1, 2, 3) for k, v in (("pres", 1.0), ("alpha_rho(1)", 1.0), ("vel(1)", 0.0))}
            # The 2-rank variant puts the body on a rank seam and moves it across the seam in both directions: the moving-wall term
            # (proportional to the wall's normal velocity) reads the body cell's momentum from the neighbouring rank there.
            # The periodic-edge variant (1 rank) straddles x = 1: its halo cells are filled by the periodic BC of the primitives only.
            # Its centre is off the grid lines, so no stage puts it on a cell-centre line (at x = 0.9 it reached x = 0.91 at step 20).
            periodic_x = {"bc_x%beg": -1, "bc_x%end": -1, "patch_ib(1)%x_centroid": 0.9 + 0.02 * _OFF_X, "patch_ib(1)%y_centroid": 0.5 + 0.02 * _OFF_Y}
            for label, spin, ranks, vy, extra in (
                ("Translating Circle", 0.0, 1, 0.0, {}),
                ("Translating Spinning Circle", 3.0, 1, 0.0, {}),
                ("Translating Circle -> 2 MPI Ranks", 0.0, 2, 0.6, {}),
                ("Translating Circle -> Periodic Edge", 0.0, 1, 0.6, periodic_x),
            ):
                cases.append(
                    define_case_d(
                        stack,
                        f"IBM -> {label} -> Body-Frame Force",
                        {
                            "ib": "T",
                            "num_ibs": 1,
                            "fd_order": 2,
                            "n": 49,
                            "ib_state_wrt": "T",
                            "ib_force_wrt": "T",
                            "patch_ib(1)%geometry": 2,
                            "patch_ib(1)%x_centroid": 0.5,
                            "patch_ib(1)%y_centroid": 0.5,
                            "patch_ib(1)%radius": 0.2,
                            "patch_ib(1)%slip": "F",
                            "patch_ib(1)%moving_ibm": 1,
                            "patch_ib(1)%vel(1)": 1.0,
                            "patch_ib(1)%vel(2)": vy,
                            "patch_ib(1)%angular_vel(3)": spin,
                            **uniform,
                            **extra,
                        },
                        ppn=ranks,
                        override_tol=1e-9 if extra else None,  # periodic edge: 1e-14 spread, 1e-10 nudge sensitivity
                    )
                )
            # A centroid exactly on the periodic domain end is owned by no rank until it is wrapped, so with 2 ranks the body lost its
            # force record for that step. dt is a power of two, so the circle reaches x = 1 exactly after 3 steps.
            cases.append(
                define_case_d(
                    stack,
                    "IBM -> Centroid On Periodic Domain End -> 2 MPI Ranks",
                    {
                        "ib": "T",
                        "num_ibs": 1,
                        "fd_order": 2,
                        "n": 49,
                        "dt": 2.0**-11,
                        "bc_x%beg": -1,
                        "bc_x%end": -1,
                        "bc_y%beg": -1,
                        "bc_y%end": -1,
                        "ib_state_wrt": "T",
                        "ib_force_wrt": "T",
                        "patch_ib(1)%geometry": 2,
                        "patch_ib(1)%x_centroid": 1.0 - 3.0 * 2.0**-11,
                        "patch_ib(1)%y_centroid": 0.5,
                        "patch_ib(1)%radius": 0.2,
                        "patch_ib(1)%slip": "F",
                        "patch_ib(1)%moving_ibm": 1,
                        "patch_ib(1)%vel(1)": 1.0,
                        **uniform,
                    },
                    ppn=2,
                )
            )
            # Fluid at 100 m/s sliding round a slip circle: the ghost pressure carries the centripetal term rho u_t^2 / R. The ccst
            # variants add ib_slip_ccst (isentropic ghost density, total-enthalpy tangential speed) with the TSC image points it needs
            # for its accuracy, on a fixed circle and on one moving at a prescribed 40 m/s
            slip_cross = {
                "ib": "T",
                "num_ibs": 1,
                "fd_order": 2,
                "n": 49,
                "patch_ib(1)%geometry": 2,
                "patch_ib(1)%x_centroid": 0.5,
                "patch_ib(1)%y_centroid": 0.5,
                "patch_ib(1)%radius": 0.2,
                "patch_ib(1)%slip": "T",
                "patch_ib(1)%moving_ibm": 0,
                **{**quiescent, **{f"patch_icpp({i})%vel(1)": 100.0 for i in (1, 2, 3)}},
            }
            ccst = {"ib_ip_interp": 2, "ib_slip_ccst": "T"}
            moving = {"patch_ib(1)%moving_ibm": 1, "patch_ib(1)%vel(1)": 40.0}
            for name, extra in (("Cross Flow", {}), ("Cross Flow -> ib_slip_ccst", ccst), ("Moving -> ib_slip_ccst", {**moving, **ccst})):
                cases.append(define_case_d(stack, f"IBM -> Slip Circle -> {name}", {**slip_cross, **extra}))

        # many_ib_patch_parallelism marks one thread per (patch, bounding-box cell): bodies of different size, one straddling
        # each periodic face and moving across it
        if not viscous and len(dim_info[0]) in (2, 3):
            ibs = {
                "ib": "T",
                "fd_order": 2,
                "many_ib_patch_parallelism": "T",
                "bc_x%beg": -1,
                "bc_x%end": -1,
                "bc_y%beg": -1,
                "bc_y%end": -1,
                "patch_icpp(1)%vel(1)": 0.001,
                "patch_icpp(2)%vel(1)": 0.001,
                "patch_icpp(3)%vel(1)": 0.001,
            }
            if len(dim_info[0]) == 2:
                bodies = [(2, 0.0, 0.0, 0.0, {"radius": 0.1}), (3, 0.5, 0.5, 0.0, {"length_x": 0.3, "length_y": 0.2}), (6, 0.2, 0.8, 0.0, {"length_x": 0.08, "length_y": 0.04})]
                ibs["n"] = 49
            else:
                bodies = [(8, 0.0, 0.0, 0.0, {"radius": 0.1}), (9, 0.5, 0.5, 0.5, {"length_x": 0.3, "length_y": 0.2, "length_z": 0.2}), (10, 0.8, 0.2, 0.5, {"radius": 0.05, "length_x": 0.2})]
                ibs.update({"bc_z%beg": -1, "bc_z%end": -1})
            ibs["num_ibs"] = len(bodies)
            for q, (geom, x, y, z, size) in enumerate(bodies, 1):
                ibs.update({f"patch_ib({q})%geometry": geom, f"patch_ib({q})%x_centroid": x, f"patch_ib({q})%y_centroid": y, f"patch_ib({q})%slip": "F"})
                ibs.update({f"patch_ib({q})%{k}": v for k, v in size.items()})
                if len(dim_info[0]) == 3:
                    ibs[f"patch_ib({q})%z_centroid"] = z
            ibs.update({"patch_ib(1)%moving_ibm": 1, "patch_ib(1)%vel(1)": 0.01, "patch_ib(1)%vel(2)": 0.005})
            cases.append(define_case_d(stack, "IBM -> Periodic Bodies -> many_ib_patch_parallelism", ibs))

        if len(dim_info[0]) == 2 and not viscous:
            # Soft-sphere friction across the x = 10 rank seam: two circles close nearly head-on, so the slip is far below
            # ib_friction_slip_eps. Without the regularisation a slip that small sets a full mu*|F_n| force whose direction depends on
            # round-off and the rank layout (the y force of 1 and 2 ranks had opposite sign from step 80, 0.13 apart). The pair was
            # mirrored about the seam with a slip of pure round-off; it is now generic (below). GNU 12.3, Intel 2024.2 (CPU), NVHPC
            # 25.11 (CPU) and an A100 agree to 8.5e-12 and a 1e-12 nudge of a centroid moves the result by 5e-12, so override_tol =
            # 1e-10. Single precision differs from the double golden by up to 1.1e-4 (GNU CI lane; 3.6e-5 with GNU 12.3), so
            # override_tol_single = 1e-3. Golden: GNU 12.3.
            fric_single = 1e-3

            def friction_box(box, bodies, steps, eps, mu, **extra):
                # still uniform gas in a periodic box of side box (0.25 cells), soft-sphere circles (x, y, vx, vy), mass 1
                cells = round(box / 0.25) - 1
                return {
                    "ib": "T",
                    "num_ibs": len(bodies),
                    "fd_order": 2,
                    "x_domain%end": box,
                    "y_domain%end": box,
                    "m": cells,
                    "n": cells,
                    "dt": 0.04,
                    "t_step_stop": steps,
                    "t_step_save": steps,
                    "mapped_weno": "T",
                    "mp_weno": "T",
                    **{f"bc_{d}%{e}": -1 for d in "xy" for e in ("beg", "end")},
                    **{
                        f"patch_icpp({i})%{k}": v
                        for i in range(1, 4)
                        for k, v in [("x_centroid", box / 2), ("y_centroid", box / 2), ("length_x", box), ("length_y", box), ("vel(1)", 0.0), ("pres", 1.0), ("alpha_rho(1)", 1.0)]
                    },
                    "collision_model": 1,
                    "coefficient_of_restitution": 0.9,
                    "collision_time": 0.8,
                    "coefficient_of_friction": mu,
                    "ib_friction_slip_eps": eps,
                    **{
                        f"patch_ib({i})%{k}": v
                        for i, (x, y, ux, uy) in enumerate(bodies, 1)
                        for k, v in [("geometry", 2), ("x_centroid", x), ("y_centroid", y), ("radius", 0.5), ("slip", "F"), ("moving_ibm", 2), ("mass", 1.0), ("vel(1)", ux), ("vel(2)", uy)]
                    },
                    **extra,
                }

            # The pair is off the grid and the seam by (_OFF_X, _OFF_Y) cells, closes at unequal speeds, and slides by 1.37e-4 (well
            # under ib_friction_slip_eps): a pair mirrored about the seam made the slip pure round-off.
            ox, oy = 0.25 * _OFF_X, 0.25 * _OFF_Y
            seam_bodies = [(9.35 + ox, 15.0 + oy, 0.3, 0.0), (10.65 + ox, 15.0 + oy, -0.2739, 1.37e-4)]
            seam_pair = friction_box(20.0, seam_bodies, 100, 0.003, 0.1)
            cases.append(define_case_d(stack, "IBM -> Collision -> Friction slip regularisation across a rank seam", seam_pair, ppn=2, override_tol=1e-10, override_tol_single=fric_single))
            # Two bodies overlapping in the first cell of a rank (#2433): that cell took the last body in the rank's slot order, so 1
            # and 2 ranks differed by O(1) from step 37. Generic placement: shifted by 0.37 cells, body 2 larger and slower.
            if num_fluids == 1:
                overlap = friction_box(20.0, [(9.4425, 15.0925, 0.3, 0.0), (10.7425, 15.0925, -0.2739, 0.0)], 100, 0.003, 0.1, **{"patch_ib(2)%radius": 0.52185})
                cases.append(define_case_d(stack, "IBM -> Collision -> Overlap cell on a rank seam", overlap, ppn=2, override_tol=3e-4))
            # Wall site: a circle pressed into the slip wall y = 0 at 0.1 with a 1e-4 slide. Without ib_friction_slip_eps the friction
            # force flips sign every step with magnitude mu*|F_n|; with it the slide dies out.
            wall_slide = friction_box(10.0, [(5.0 + ox, 0.45, 1.0e-4, -0.1)], 60, 3.0e-4, 0.3, **{"bc_y%beg": -15, "bc_y%end": -15})
            cases.append(define_case_d(stack, "IBM -> Collision -> Friction slip regularisation at a wall", wall_slide, override_tol=1e-10, override_tol_single=fric_single))
            if num_fluids == 1:
                # A circle hitting the reflective face y = 0 at an angle meets its mirror image: a frictionless wall, so mu = 0.3 must
                # not slow the slide. On 2 ranks the 7 x 14 box splits along y and only the lower rank holds the face.
                mirror = friction_box(14.0, [(3.5 + ox, 0.6237, 0.05, -0.1)], 80, 0.0, 0.3, **{"x_domain%end": 7.0, "m": 27, "bc_y%beg": -2, "bc_y%end": -2, "ib_force_wrt": "T"})
                for ppn in (1, 2):
                    cases.append(define_case_d(stack, ["IBM -> Collision -> Reflective boundary", f"{ppn} MPI Ranks"], mirror, ppn=ppn))
            if num_fluids == 1:
                # The seam pair on 1 rank and transposed along y (#2432): ib_mass_relax gave a cell within reach of both shells to the
                # first marker of the x-inner scan, so the two differed by 7.6e-3. The Convergence check asserts the transpose.
                pair_y = friction_box(20.0, [(y, x, uy, ux) for x, y, ux, uy in seam_bodies], 100, 0.003, 0.1)
                pairs = {
                    a: define_case_d(stack, f"IBM -> Collision -> Contact pair along {a}", mods, override_tol=1e-10, override_tol_single=fric_single) for a, mods in (("x", seam_pair), ("y", pair_y))
                }
                cases.extend(pairs.values())
                spec = ConvergenceSpec(runner=run_transpose_check, case_path="", expected_order=0.0, tol=1e-9, params={a: {**BASE_CFG, **c.mods} for a, c in pairs.items()})
                cases.append(define_convergence_case("Convergence -> IBM -> contact pair transposition", spec=spec))
            cases.append(
                define_case_d(
                    stack,
                    "IBM -> Periodic Circle",
                    {
                        "ib": "T",
                        "num_ibs": 1,
                        "fd_order": 2,
                        "bc_x%beg": -1,
                        "bc_x%end": -1,
                        "bc_y%beg": -1,
                        "bc_y%end": -1,
                        "patch_ib(1)%geometry": 2,
                        "patch_ib(1)%x_centroid": 0.0,
                        "patch_ib(1)%y_centroid": 0.0,
                        "patch_ib(1)%radius": 0.1,
                        "patch_icpp(1)%vel(1)": 0.001,
                        "patch_icpp(2)%vel(1)": 0.001,
                        "patch_icpp(3)%vel(1)": 0.001,
                        "patch_ib(1)%slip": "F",
                        "n": 49,
                    },
                )
            )
            # The mean-flux controller sums over fluid cells and leaves the body alone.
            cases.append(
                define_case_d(
                    stack,
                    "IBM -> Periodic Circle -> Mean Pressure Gradient",
                    {
                        "ib": "T",
                        "num_ibs": 1,
                        "fd_order": 2,
                        "bc_x%beg": -1,
                        "bc_x%end": -1,
                        "bc_y%beg": -1,
                        "bc_y%end": -1,
                        "patch_ib(1)%geometry": 2,
                        "patch_ib(1)%x_centroid": 0.0,
                        "patch_ib(1)%y_centroid": 0.0,
                        "patch_ib(1)%radius": 0.1,
                        "patch_icpp(1)%vel(1)": 0.001,
                        "patch_icpp(2)%vel(1)": 0.001,
                        "patch_icpp(3)%vel(1)": 0.001,
                        "patch_ib(1)%slip": "F",
                        "n": 49,
                        "mean_dpdx(1)": -0.5,
                        "mean_mflux(1)": 0.05,
                        "mean_dpdx_gain": 0.5,
                    },
                )
            )
            cases.append(
                define_case_d(
                    stack,
                    "IBM -> Particle Cloud -> Hemisphere Shell",
                    {
                        "ib": "T",
                        "num_ibs": 0,
                        "num_particle_clouds": 1,
                        "fd_order": 2,
                        "ib_state_wrt": "T",
                        "ib_force_wrt": "T",
                        "n": 49,
                        "particle_cloud(1)%cloud_geometry": 20,
                        "particle_cloud(1)%packing_method": 1,
                        "particle_cloud(1)%x_centroid": 0.5,
                        "particle_cloud(1)%y_centroid": 0.1,
                        "particle_cloud(1)%num_particles": 4,
                        "particle_cloud(1)%radius": 0.02,
                        "particle_cloud(1)%mass": 1.0,
                        "particle_cloud(1)%min_spacing": 0.005,
                        "particle_cloud(1)%shell_inner_radius": 0.1,
                        "particle_cloud(1)%shell_outer_radius": 0.3,
                        "particle_cloud(1)%moving_ibm": 0,
                        "particle_cloud(1)%seed": 12345,
                        "patch_icpp(1)%vel(1)": 0.001,
                        "patch_icpp(2)%vel(1)": 0.001,
                        "patch_icpp(3)%vel(1)": 0.001,
                    },
                )
            )
            cases.append(
                define_case_d(
                    stack,
                    "IBM -> Particle Cloud -> Box",
                    {
                        "ib": "T",
                        "num_ibs": 0,
                        "num_particle_clouds": 1,
                        "fd_order": 2,
                        "ib_state_wrt": "T",
                        "ib_force_wrt": "T",
                        "n": 49,
                        "particle_cloud(1)%cloud_geometry": 1,
                        "particle_cloud(1)%packing_method": 1,
                        "particle_cloud(1)%x_centroid": 0.5,
                        "particle_cloud(1)%y_centroid": 0.5,
                        "particle_cloud(1)%length_x": 0.6,
                        "particle_cloud(1)%length_y": 0.6,
                        "particle_cloud(1)%num_particles": 50,
                        "particle_cloud(1)%radius": 0.02,
                        "particle_cloud(1)%mass": 1.0,
                        "particle_cloud(1)%min_spacing": 0.005,
                        "particle_cloud(1)%moving_ibm": 0,
                        "particle_cloud(1)%seed": 12345,
                        "patch_icpp(1)%vel(1)": 0.001,
                        "patch_icpp(2)%vel(1)": 0.001,
                        "patch_icpp(3)%vel(1)": 0.001,
                    },
                )
            )

            # length/min_dist = 9.09: pairs across a periodic face must still be checked when the ratio is not an integer (#1884)
            if num_fluids == 1:
                cases.append(
                    define_case_d(
                        stack,
                        "IBM -> Particle Cloud -> Box -> Periodic",
                        {
                            "ib": "T",
                            "num_ibs": 0,
                            "num_particle_clouds": 1,
                            "fd_order": 2,
                            "ib_state_wrt": "T",
                            "ib_force_wrt": "T",
                            "n": 49,
                            "bc_x%beg": -1,
                            "bc_x%end": -1,
                            "bc_y%beg": -1,
                            "bc_y%end": -1,
                            "particle_cloud(1)%cloud_geometry": 1,
                            "particle_cloud(1)%packing_method": 1,
                            "particle_cloud(1)%periodic": 1,
                            "particle_cloud(1)%x_centroid": 0.5,
                            "particle_cloud(1)%y_centroid": 0.5,
                            "particle_cloud(1)%length_x": 1.0,
                            "particle_cloud(1)%length_y": 1.0,
                            "particle_cloud(1)%num_particles": 40,
                            "particle_cloud(1)%radius": 0.04,
                            "particle_cloud(1)%mass": 1.0,
                            "particle_cloud(1)%min_spacing": 0.03,
                            "particle_cloud(1)%moving_ibm": 0,
                            "particle_cloud(1)%seed": 12345,
                            "patch_icpp(1)%vel(1)": 0.001,
                            "patch_icpp(2)%vel(1)": 0.001,
                            "patch_icpp(3)%vel(1)": 0.001,
                        },
                    )
                )

            # Restart roundtrip regression: particle-cloud beds must survive a restart, not just namelist patch_ib patches -
            # pre_process now generates them once and simulation reads that layout back on every start (fresh or restart).
            cases.append(
                define_case_d(
                    stack,
                    "IBM -> Particle Cloud -> Box -> Restart",
                    {
                        "ib": "T",
                        "num_ibs": 0,
                        "num_particle_clouds": 1,
                        "fd_order": 2,
                        "ib_state_wrt": "T",
                        "ib_force_wrt": "T",
                        "n": 49,
                        "particle_cloud(1)%cloud_geometry": 1,
                        "particle_cloud(1)%packing_method": 1,
                        "particle_cloud(1)%x_centroid": 0.5,
                        "particle_cloud(1)%y_centroid": 0.5,
                        "particle_cloud(1)%length_x": 0.6,
                        "particle_cloud(1)%length_y": 0.6,
                        "particle_cloud(1)%num_particles": 4,
                        "particle_cloud(1)%radius": 0.02,
                        "particle_cloud(1)%mass": 1.0,
                        "particle_cloud(1)%min_spacing": 0.005,
                        "particle_cloud(1)%moving_ibm": 0,
                        "particle_cloud(1)%seed": 12345,
                        "patch_icpp(1)%vel(1)": 0.001,
                        "patch_icpp(2)%vel(1)": 0.001,
                        "patch_icpp(3)%vel(1)": 0.001,
                    },
                    restart_check=True,
                )
            )

        if len(dim_info[0]) == 3 and not viscous:
            cases.append(
                define_case_d(
                    stack,
                    "IBM -> Particle Cloud -> Hemisphere Shell",
                    {
                        "ib": "T",
                        "num_ibs": 0,
                        "num_particle_clouds": 1,
                        "fd_order": 2,
                        "ib_state_wrt": "T",
                        "ib_force_wrt": "T",
                        "m": 29,
                        "n": 29,
                        "p": 29,
                        "particle_cloud(1)%cloud_geometry": 20,
                        "particle_cloud(1)%packing_method": 1,
                        "particle_cloud(1)%x_centroid": 0.5,
                        "particle_cloud(1)%y_centroid": 0.5,
                        "particle_cloud(1)%z_centroid": 0.1,
                        "particle_cloud(1)%num_particles": 4,
                        "particle_cloud(1)%radius": 0.06,
                        "particle_cloud(1)%mass": 1.0,
                        "particle_cloud(1)%min_spacing": 0.005,
                        "particle_cloud(1)%shell_inner_radius": 0.1,
                        "particle_cloud(1)%shell_outer_radius": 0.35,
                        "particle_cloud(1)%moving_ibm": 0,
                        "particle_cloud(1)%seed": 12345,
                        "patch_icpp(1)%vel(1)": 0.001,
                        "patch_icpp(2)%vel(1)": 0.001,
                        "patch_icpp(3)%vel(1)": 0.001,
                    },
                )
            )

    def ibm_stl():
        common_mods = {
            "t_step_stop": Nt,
            "t_step_save": Nt,
            "fd_order": 2,
            "num_stl_models": 1,
            "patch_ib(1)%model_id": 1,
            "stl_models(1)%model_scale(1)": 5.0,
            "stl_models(1)%model_scale(2)": 5.0,
            "stl_models(1)%model_scale(3)": 5.0,
            "stl_models(1)%model_threshold": 0.5,
        }

        for ndim in range(2, 4):
            mods = dict(common_mods)
            if ndim == 2:
                # The 2D deck sets D = 5 over a domain of +/-6D, but Circle_IBM.stl is 0.1 across, so
                # scale 5 leaves a disc of 0.5 against dx = 0.375: 1.33 cells, with the nearest cell
                # centres 0.265 from the centre against a radius of 0.25. Nothing reached the 0.5
                # occupancy threshold, ib_markers was identically zero, and the golden recorded an
                # empty domain rather than a body (#1928). Scale 50 gives the D = 5 the deck asks
                # for, 13 cells across.
                mods.update({f"stl_models(1)%model_scale({i})": 50.0 for i in (1, 2, 3)})
            else:
                # The deck's 100x50x50 grid took up to ~1 h in debug builds, and Cube_IBM.stl (0.1 across) at
                # scale 5 marked a 2-cell blob. Scale 25 on 25^3 cells over +/-3 gives a 2.5 cube, ~10 cells a side.
                mods.update({f"stl_models(1)%model_scale({i})": 25.0 for i in (1, 2, 3)})
                for d, nd in zip("xyz", "mnp"):
                    mods.update({nd: 24, f"{d}_domain%beg": -3.0, f"{d}_domain%end": 3.0})
            cases.append(define_case_f(f"{ndim}D -> IBM -> STL", f"examples/{ndim}D_ibm_stl_test/case.py", ["--ndim", str(ndim)], mods=mods))

        # ICPP STL: the same flat-array winding-number model path as IBM, exercised as a constant-IC patch (geometry 21)
        cases.append(define_case_f("3D -> ICPP -> STL", "examples/3D_icpp_stl_cube/case.py", [], mods={"t_step_stop": Nt, "t_step_save": Nt}))
        cases.append(define_case_f("2D -> ICPP -> STL", "examples/2D_icpp_stl_circle/case.py", [], mods={"t_step_stop": Nt, "t_step_save": Nt}))

    ibm_stl()

    def alter_acoustic_src(dim_info):
        stack.push("Acoustic Source", {"acoustic_source": "T", "acoustic(1)%support": 1, "dt": 1e-3, "t_step_stop": 50, "t_step_save": 50})

        transducer_params = {"acoustic(1)%loc(1)": 0.2, "acoustic(1)%foc_length": 0.4, "acoustic(1)%aperture": 0.6}

        if len(dim_info[0]) == 1:
            for pulse_type in ["Sine", "Square"]:
                stack.push(pulse_type, {"acoustic(1)%pulse": 1 if pulse_type == "Sine" else 3})
                cases.append(define_case_d(stack, "Frequency", {"acoustic(1)%frequency": 50}))
                cases.append(define_case_d(stack, "Wavelength", {"acoustic(1)%wavelength": 0.02}))
                cases.append(define_case_d(stack, "Delay", {"acoustic(1)%delay": 0.02, "acoustic(1)%wavelength": 0.02}))
                cases.append(define_case_d(stack, "Number of Pulses", {"acoustic(1)%npulse": 2, "acoustic(1)%wavelength": 0.01}))
                stack.pop()

            stack.push("Gaussian", {"acoustic(1)%pulse": 2, "acoustic(1)%delay": 0.02})
            cases.append(define_case_d(stack, "Sigma Time", {"acoustic(1)%gauss_sigma_time": 0.01}))
            cases.append(define_case_d(stack, "Sigma Dist", {"acoustic(1)%gauss_sigma_dist": 0.01}))
            cases.append(define_case_d(stack, "Dipole", {"acoustic(1)%gauss_sigma_dist": 0.01, "acoustic(1)%dipole": "T"}))
            # Fluid 2 is absent everywhere, so the source must add no mass to it: its partial density stays
            # exactly zero (MFlowCode/MFC#1921, where every continuity equation received the whole source).
            absent = {"num_fluids": 2, "fluid_pp(2)%gamma": 2.5, "fluid_pp(2)%eos": "ideal_gas"}
            absent.update({f"patch_icpp({i})%{v}(2)": 0.0 for i in range(1, 4) for v in ["alpha_rho", "alpha"]})
            cases.append(define_case_d(stack, ["2 Fluid(s)", "Absent Fluid"], {"acoustic(1)%gauss_sigma_time": 0.01, **absent}))
            # The added mass must carry its formation energy qv into E, and under the six-equation model each
            # phasic internal energy must take its share, or a qv that differs between the phases unbalances
            # the phasic pressures and the relaxation moves the volume fractions
            six_eq = {"num_fluids": 2, "model_eqns": 3, "fluid_pp(1)%qv": 1.0, "acoustic(1)%gauss_sigma_time": 0.01, **TWO_FLUID_MODS}
            cases.append(define_case_d(stack, ["2 Fluid(s)", "model_eqns=3"], six_eq))
            stack.pop()

        elif len(dim_info[0]) == 2:
            stack.push("", {"acoustic(1)%loc(2)": 0.5, "acoustic(1)%wavelength": 0.02})

            stack.push("Planar", {})
            stack.push("support=2", {"acoustic(1)%support": 2})
            cases.append(define_case_d(stack, "", {}))
            cases.append(define_case_d(stack, "Dipole", {"acoustic(1)%dipole": "T"}))
            stack.pop()
            stack.pop()

            stack.push("Transducer", transducer_params)
            for support in [5, 6]:
                stack.push(f"support={support}", {"acoustic(1)%support": support, "cyl_coord": "T" if support == 6 else "F", "bc_y%beg": -2 if support == 6 else -3})
                cases.append(define_case_d(stack, "Sine", {}))
                cases.append(define_case_d(stack, "Gaussian", {"acoustic(1)%pulse": 2, "acoustic(1)%delay": 0.02, "acoustic(1)%gauss_sigma_dist": 0.01}))
                cases.append(define_case_d(stack, "Delay", {"acoustic(1)%delay": 0.02}))
                stack.pop()
            stack.pop()

            stack.push("Transducer Array", {**transducer_params, "acoustic(1)%num_elements": 4, "acoustic(1)%element_spacing_angle": 0.05, "acoustic(1)%element_on": 0})
            stack.push("support=9", {"acoustic(1)%support": 9})
            cases.append(define_case_d(stack, "All Elements", {}))
            cases.append(define_case_d(stack, "One element", {"acoustic(1)%element_on": 1}))
            stack.pop()
            cases.append(define_case_d(stack, "support=10", {"acoustic(1)%support": 10, "cyl_coord": "T", "bc_y%beg": -2}))
            stack.pop()

            stack.pop()

        elif len(dim_info[0]) == 3:
            stack.push("", {"acoustic(1)%loc(2)": 0.5, "acoustic(1)%loc(3)": 0.5, "acoustic(1)%wavelength": 0.02})

            stack.push("Planar", {})
            stack.push("support=3", {"acoustic(1)%support": 3, "acoustic(1)%height": 0.25})
            cases.append(define_case_d(stack, "", {}))
            cases.append(define_case_d(stack, "Dipole", {"acoustic(1)%dipole": "T"}))
            stack.pop()
            stack.pop()

            stack.push("Transducer", transducer_params)
            cases.append(define_case_d(stack, "support=7", {"acoustic(1)%support": 7}))
            stack.pop()

            stack.push("Transducer Array", {**transducer_params, "acoustic(1)%num_elements": 6, "acoustic(1)%element_polygon_ratio": 0.7})
            stack.push("support=11", {"acoustic(1)%support": 11})
            cases.append(define_case_d(stack, "All Elements", {}))
            cases.append(define_case_d(stack, "One element", {"acoustic(1)%element_on": 1}))
            stack.pop()
            stack.pop()

            stack.pop()

        stack.pop()

    def alter_bubbles(dim_info):
        if len(dim_info[0]) > 0:
            stack.push("Bubbles", {"bubbles_euler": "T"})

            stack.push(
                "",
                {
                    "nb": 3,
                    **BUBBLE_EE_MODS,
                    "patch_icpp(1)%pres": 1.0,
                    "patch_icpp(2)%pres": 1.0,
                    "patch_icpp(3)%pres": 1.0,
                    "acoustic(1)%support": 1,
                    "acoustic(1)%wavelength": 0.25,
                },
            )

            # Two-fluid bubbly: the void fraction is the last advection slot, so the mixture rule must
            # sum the material slots only. Nothing else in the suite runs bubbles_euler with
            # num_fluids > 1, which is why summing the void went unnoticed (MFlowCode/MFC#1762 review).
            two_fluid = {
                "num_fluids": 2,
                "fluid_pp(2)%gamma": 2.5,
                "fluid_pp(2)%eos": "stiffened_gas",
                "fluid_pp(2)%pi_inf": 0.0,
                "patch_icpp(1)%alpha_rho(2)": 1e-08,
                "patch_icpp(2)%alpha_rho(2)": 1e-08,
                "patch_icpp(3)%alpha_rho(2)": 1e-08,
                "patch_icpp(1)%alpha(2)": 4e-02,
                "patch_icpp(2)%alpha(2)": 4e-02,
                "patch_icpp(3)%alpha(2)": 4e-02,
            }
            if len(dim_info[0]) == 1:
                cases.append(define_case_d(stack, "2 Fluid(s)", two_fluid))
                # mpp_lim rescales the liquid fractions to the void fraction per cell in pre_process
                cases.append(define_case_d(stack, ["2 Fluid(s)", "mpp_lim"], {**two_fluid, "mpp_lim": "T"}))

            stack.push("", {"acoustic_source": "T"})

            if len(dim_info[0]) >= 2:
                stack.push("", {"acoustic(1)%loc(2)": 0.5, "acoustic(1)%support": 2})

            if len(dim_info[0]) >= 3:
                stack.push("", {"acoustic(1)%support": 3, "acoustic(1)%height": 1e10})

            for polytropic in ["T", "F"]:
                stack.push("Polytropic" if polytropic == "T" else "", {"polytropic": polytropic})

                for bubble_model in [3, 2]:
                    stack.push(f"bubble_model={bubble_model}", {"bubble_model": bubble_model})

                    if not (polytropic == "F" and bubble_model == 3):
                        cases.append(define_case_d(stack, "", {}))

                    stack.pop()

                stack.pop()

            stack.push("", {"polytropic": "T", "bubble_model": 2})
            # The mixture is the liquid alone (fluid 1), so the source must leave fluid 2 at its initial value.
            if len(dim_info[0]) == 1:
                cases.append(define_case_d(stack, ["2 Fluid(s)", "Acoustic Source"], two_fluid))
            cases.append(define_case_d(stack, "nb=1", {"nb": 1}))

            stack.push("adv_n=T", {"adv_n": "T"})
            cases.append(define_case_d(stack, "", {}))
            cases.append(define_case_d(stack, "adap_dt=T", {"adap_dt": "T"}))
            stack.pop()

            stack.push("", {"fluid_pp(1)%eos": "stiffened_gas", "fluid_pp(1)%pi_inf": 351.5})
            cases.append(define_case_d(stack, "artificial_Ma", {"pi_fac": 0.1}))

            stack.pop()

            cases.append(define_case_d(stack, "low_Mach=1", {"low_Mach": 1}))
            cases.append(define_case_d(stack, "low_Mach=2", {"low_Mach": 2}))

            stack.push("QBMM", qbmm_mods(dim_info))
            cases.append(define_case_d(stack, "", {}))

            stack.push("Non-polytropic", {"polytropic": "F"})
            cases.append(define_case_d(stack, "", {}))

            stack.pop()

            stack.push("bubble_model=3", {"bubble_model": 3, "polytropic": "T"})
            cases.append(define_case_d(stack, "", {}))

            stack.push("Non-polytropic", {"polytropic": "F"})
            cases.append(define_case_d(stack, "", {}))

            for _ in range(7):
                stack.pop()

            if len(dim_info[0]) >= 2:
                stack.pop()

            if len(dim_info[0]) >= 3:
                stack.pop()

    def alter_hypoelasticity(dim_info):
        # Hypoelasticity checks
        for num_fluids in [1, 2]:
            stack.push(
                f"Hypoelasticity -> {num_fluids} Fluid(s)",
                {
                    "hypoelasticity": "T",
                    "num_fluids": num_fluids,
                    "riemann_solver": 1,
                    "fd_order": 4,
                    "fluid_pp(1)%gamma": 0.3,
                    "fluid_pp(1)%eos": "stiffened_gas",
                    "fluid_pp(1)%pi_inf": 7.8e05,
                    "patch_icpp(1)%pres": 1.0e06,
                    "patch_icpp(1)%alpha_rho(1)": 1000.0e00,
                    "patch_icpp(2)%pres": 1.0e05,
                    "patch_icpp(2)%alpha_rho(1)": 1000.0e00,
                    "patch_icpp(3)%pres": 5.0e05,
                    "patch_icpp(3)%alpha_rho(1)": 1000.0e00,
                    "patch_icpp(1)%tau_e(1)": 0.0e-00,
                    "patch_icpp(2)%tau_e(1)": 0.0e-00,
                    "patch_icpp(3)%tau_e(1)": 0.0e-00,
                    "fluid_pp(1)%G": 1.0e05,
                },
            )

            if num_fluids == 2:
                stack.push(
                    "",
                    {
                        "fluid_pp(2)%gamma": 0.3,
                        "fluid_pp(2)%eos": "stiffened_gas",
                        "fluid_pp(2)%pi_inf": 7.8e05,
                        "patch_icpp(1)%alpha_rho(1)": 900.0e00,
                        "patch_icpp(1)%alpha(1)": 0.9,
                        "patch_icpp(1)%alpha_rho(2)": 100,
                        "patch_icpp(1)%alpha(2)": 0.1,
                        "patch_icpp(2)%alpha_rho(1)": 100,
                        "patch_icpp(2)%alpha(1)": 0.1,
                        "patch_icpp(2)%alpha_rho(2)": 900,
                        "patch_icpp(2)%alpha(2)": 0.9,
                        "patch_icpp(3)%alpha_rho(1)": 900,
                        "patch_icpp(3)%alpha(1)": 0.9,
                        "patch_icpp(3)%alpha_rho(2)": 100,
                        "patch_icpp(3)%alpha(2)": 0.1,
                        "fluid_pp(2)%G": 5.0e04,
                    },
                )

            if len(dim_info[0]) >= 2:
                stack.push(
                    "",
                    {
                        "patch_icpp(1)%tau_e(2)": 0.0e00,
                        "patch_icpp(1)%tau_e(3)": 0.0e00,
                        "patch_icpp(2)%tau_e(2)": 0.0e00,
                        "patch_icpp(2)%tau_e(3)": 0.0e00,
                        "patch_icpp(3)%tau_e(2)": 0.0e00,
                        "patch_icpp(3)%tau_e(3)": 0.0e00,
                    },
                )

            if num_fluids == 2 and len(dim_info[0]) == 2:
                cases.append(
                    define_case_d(
                        stack,
                        "eos=mie_gruneisen",
                        {
                            "fluid_pp(1)%eos": "mie_gruneisen",
                            "fluid_pp(1)%gamma": None,
                            "fluid_pp(1)%pi_inf": None,
                            "fluid_pp(1)%mg_rho0": 1000.0,
                            "fluid_pp(1)%mg_c0": 1500.0,
                            "fluid_pp(1)%mg_s": 2.0,
                            "fluid_pp(1)%mg_gruneisen": 0.5,
                        },
                    )
                )
            if len(dim_info[0]) == 3:
                stack.push(
                    "",
                    {
                        "patch_icpp(1)%tau_e(4)": 0.0e00,
                        "patch_icpp(1)%tau_e(5)": 0.0e00,
                        "patch_icpp(1)%tau_e(6)": 0.0e00,
                        "patch_icpp(2)%tau_e(4)": 0.0e00,
                        "patch_icpp(2)%tau_e(5)": 0.0e00,
                        "patch_icpp(2)%tau_e(6)": 0.0e00,
                        "patch_icpp(3)%tau_e(4)": 0.0e00,
                        "patch_icpp(3)%tau_e(5)": 0.0e00,
                        "patch_icpp(3)%tau_e(6)": 0.0e00,
                    },
                )

            cases.append(define_case_d(stack, "", {}))

            if len(dim_info[0]) == 2 and num_fluids == 1:
                cases.append(
                    define_case_d(
                        stack,
                        "probe -> nonuniform stress",
                        {
                            "probe_wrt": "T",
                            "num_probes": 1,
                            "probe(1)%x": 0.5,
                            "probe(1)%y": 0.5,
                            "patch_icpp(1)%tau_e(1)": 1.0e04,
                            "patch_icpp(1)%tau_e(2)": 5.0e03,
                            "patch_icpp(1)%tau_e(3)": 2.0e03,
                            "patch_icpp(2)%tau_e(1)": -1.0e04,
                            "patch_icpp(2)%tau_e(2)": 3.0e03,
                            "patch_icpp(2)%tau_e(3)": -2.0e03,
                        },
                    )
                )

            reflective_params = {"bc_x%beg": -2, "bc_x%end": -2, "bc_y%beg": -2, "bc_y%end": -2}
            if len(dim_info[0]) == 3:
                reflective_params.update({"bc_z%beg": -2, "bc_z%end": -2})

            if num_fluids == 1:
                # Tensile initial stress above ambient p + positive threshold keep the golden
                # discriminating (regressions in driver, eigenvalues, carrier, or fluxes move D)
                cases.append(
                    define_case_d(
                        stack,
                        "cont_damage",
                        {"cont_damage": "T", "tau_star": 1.0e5, "cont_damage_s": 2.0, "alpha_bar": 3e-5, "patch_icpp(2)%tau_e(1)": 5.0e5},
                    )
                )
                if len(dim_info[0]) == 2:
                    cases.append(
                        define_case_d(
                            stack,
                            "cont_damage -> HLLC -> nonuniform stress",
                            {
                                "riemann_solver": 2,
                                "cont_damage": "T",
                                "tau_star": 1.0e5,
                                "cont_damage_s": 2.0,
                                "alpha_bar": 3e-5,
                                "patch_icpp(1)%tau_e(1)": 5.0e5,
                                "patch_icpp(1)%tau_e(2)": 1.25e5,
                                "patch_icpp(1)%tau_e(3)": -5.0e5,
                                "patch_icpp(2)%tau_e(1)": 1.0e6,
                                "patch_icpp(2)%tau_e(2)": 2.5e5,
                                "patch_icpp(2)%tau_e(3)": -1.0e6,
                                "patch_icpp(3)%tau_e(1)": 1.5e6,
                                "patch_icpp(3)%tau_e(2)": 3.75e5,
                                "patch_icpp(3)%tau_e(3)": -1.5e6,
                            },
                        )
                    )
                if len(dim_info[0]) >= 2:
                    cases.append(define_case_d(stack, "bc=-2", reflective_params))
                if len(dim_info[0]) == 2:
                    cases.append(define_case_d(stack, "Axisymmetric", {**reflective_params, "cyl_coord": "T"}))

            if num_fluids == 2 and len(dim_info[0]) == 2:
                # Covers the hoop-stress branch and the solid-partial-mass carrier with a
                # non-damageable fluid present (all other damage tests are single-fluid, m_s = rho)
                cases.append(
                    define_case_d(
                        stack,
                        "cont_damage -> Axisymmetric",
                        {
                            **reflective_params,
                            "cyl_coord": "T",
                            "cont_damage": "T",
                            "tau_star": 1.0e5,
                            "cont_damage_s": 2.0,
                            "alpha_bar": 3e-5,
                            "fluid_pp(2)%G": 0.0,
                            "patch_icpp(2)%tau_e(4)": 5.0e5,
                        },
                    )
                )

            stack.pop()

            if num_fluids == 2:
                stack.pop()

            if len(dim_info[0]) == 2:
                stack.pop()

            if len(dim_info[0]) == 3:
                for _ in range(2):
                    stack.pop()

    def alter_body_forces(dim_info):
        ndims = len(dim_info[0])

        stack.push("Bodyforces", {"bf_x": "T", "k_x": 1, "w_x": 1, "p_x": 1, "g_x": 10})

        if ndims >= 2:
            stack.push("", {"bf_y": "T", "k_y": 1, "w_y": 1, "p_y": 1, "g_y": 10})

        if ndims == 3:
            stack.push("", {"bf_z": "T", "k_z": 1, "w_z": 1, "p_z": 1, "g_z": 10})

        cases.append(define_case_d(stack, "", {}))

        stack.push("cfl_adap_dt=T", {"cfl_adap_dt": "T", "cfl_target": 0.08, "t_save": 0.025, "n_start": 0, "t_stop": 0.025})
        cases.append(define_case_d(stack, "", {}))

        stack.pop()

        stack.pop()

        if ndims >= 2:
            stack.pop()

        if ndims == 3:
            stack.pop()

        # Spatially supported body force (Wei & Freund, JFM 2005) in isolation: no
        # bf_x/y/z, no chemistry, so this golden pins the forcing kernel (momentum
        # sources + u*f energy work term) at the default 1e-12 tolerance. The only
        # other coverage (Spatial Reacting Mixing Layer) entangles it with stiff
        # chemistry at 1e-6. 2D-only by construction (m_checker rejects 1D/3D).
        if ndims == 2:
            stack.push(
                "SpatialBodyforces",
                {
                    "bf_spatial_support": "T",
                    "spatial_bf%amp": 1.0,
                    "spatial_bf%x_centroid": 0.5,
                    "spatial_bf%y_centroid": 0.5,
                    "spatial_bf%conv_vel": 1.0,
                    "spatial_bf%sigma": 100.0,
                    **{f"spatial_bf%freq({i})": 2.0 * i for i in range(1, 9)},
                    **{f"spatial_bf%phase({i})": 0.3 * i for i in range(1, 9)},
                },
            )
            cases.append(define_case_d(stack, "", {}))
            # a static block over the force's support: the fine post-RK hook recomputes the source from the block's own coordinates
            amr_block = {"amr_block_beg(1)": 6, "amr_block_end(1)": 30, "amr_block_beg(2)": 6, "amr_block_end(2)": 25}
            cases.append(define_case_d(stack, "AMR", {"amr": "T", **amr_block, "amr_regrid_int": 0, "amr_max_grid_size": 64}))
            stack.pop()

            # Mean pressure gradient: constant in x, bulk-mass-flux controller in y
            stack.push(
                "MeanDpdx",
                {"bc_x%beg": -1, "bc_x%end": -1, "bc_y%beg": -1, "bc_y%end": -1, "mean_dpdx(1)": -0.5, "mean_mflux(2)": 0.05, "mean_dpdx_gain": 0.5},
            )
            cases.append(define_case_d(stack, "", {}))
            # the controller measures level 0 after the fold; every level gets the same uniform source
            amr_mpg = {"amr": "T", **amr_block, "amr_regrid_int": 0, "amr_max_grid_size": 64}
            cases.append(define_case_d(stack, "AMR", amr_mpg))
            cases.append(define_case_d(stack, "AMR -> amr_subcycle", {**amr_mpg, "amr_subcycle": "T"}))
            stack.pop()

    def alter_synthetic_turbulence(dim_info):
        # 3-D solenoidal synthetic-turbulence forcing (m_body_forces): a quiescent,
        # triply-periodic single-fluid box driven by a deterministic (compiler-independent)
        # random-Fourier-mode volume force over two energy shells. Forced turbulence is
        # chaotic: tiny cross-compiler libm differences (cos/exp) amplify to O(field) within
        # ~20 steps (the reason the airfoil example is skipped). Run only 3 steps, where the
        # solution is still ~dt*F -- the deterministic forcing itself -- so the double-precision
        # golden holds to <1e-12 across CI compilers while fully exercising mode generation +
        # assembly + application. Single precision needs a looser tolerance (see
        # compute_tolerance): roundoff-driven divergence reaches ~1e-3 by t_step 3.
        if len(dim_info[0]) == 3:
            synth = {
                "m": 24,
                "n": 24,
                "p": 24,
                "dt": 1e-2,
                "t_step_stop": 3,
                "t_step_save": 3,
                "num_fluids": 1,
                "x_domain%beg": 0.0,
                "x_domain%end": 1.0,
                "y_domain%beg": 0.0,
                "y_domain%end": 1.0,
                "z_domain%beg": 0.0,
                "z_domain%end": 1.0,
                "bc_x%beg": -1,
                "bc_x%end": -1,
                "bc_y%beg": -1,
                "bc_y%end": -1,
                "bc_z%beg": -1,
                "bc_z%end": -1,
                # Keep the base's three box-tiling patches (all active, vel=0) but set
                # them to a single uniform quiescent state, so the IC has no
                # discontinuity -- the forcing alone drives the field.
                "patch_icpp(1)%pres": 1.0,
                "patch_icpp(1)%alpha_rho(1)": 1.0,
                "patch_icpp(1)%alpha(1)": 1.0,
                "patch_icpp(2)%pres": 1.0,
                "patch_icpp(2)%alpha_rho(1)": 1.0,
                "patch_icpp(2)%alpha(1)": 1.0,
                "patch_icpp(3)%pres": 1.0,
                "patch_icpp(3)%alpha_rho(1)": 1.0,
                "patch_icpp(3)%alpha(1)": 1.0,
                "synthetic_turbulence": "T",
                "synth_seed": 1,
                "synth_n_shells": 2,
                "synth_U_inf": 1.0,
                "num_turbulent_sources": 1,
                "synth_k_shell(1)": 2 * math.pi / 0.5,
                "synth_k_shell(2)": 2 * math.pi / 0.25,
                "synth_amp_shell(1)": 0.02,
                "synth_amp_shell(2)": 0.01,
                "synth_n_waves_per_shell(1)": 2,
                "synth_n_waves_per_shell(2)": 3,
                "turb_pos(1,1)": 0.5,
                "turb_pos(1,2)": 0.5,
                "turb_pos(1,3)": 0.5,
                "synth_L(1,1)": 4.0,
                "synth_L(1,2)": 4.0,
                "synth_L(1,3)": 4.0,
            }
            cases.append(define_case_d(stack, "synthetic_turbulence", synth))
            # a static block inside the forcing zone: the fine post-RK hook evaluates the forcing on the block's own grid and state
            synth_blk = {f"amr_block_{e}({d})": v for d in (1, 2, 3) for e, v in (("beg", 6), ("end", 17))}
            synth_amr = {**synth, "amr": "T", **synth_blk, "amr_regrid_int": 0, "amr_max_grid_size": 13}
            cases.append(define_case_d(stack, "synthetic_turbulence -> AMR", synth_amr))
            cases.append(define_case_d(stack, "synthetic_turbulence -> AMR -> subcycle", {**synth_amr, "amr_subcycle": "T"}))
            # two ranks need 50 cells in x (25 per rank for WENO5); the block straddles the seam at x index 25. The finer x
            # spacing needs half the dt for the fine cells' CFL limit.
            synth_np2 = {**synth_amr, "m": 49, "dt": synth_amr["dt"] / 2, "amr_block_beg(1)": 18, "amr_block_end(1)": 31}
            cases.append(define_case_d(stack, "synthetic_turbulence -> AMR -> 2 MPI Ranks", synth_np2, ppn=2))
            if ARG("rdma_mpi"):
                cases.append(define_case_d(stack, "synthetic_turbulence -> AMR -> 2 MPI Ranks -> RDMA MPI", {**synth_np2, "rdma_mpi": "T"}, ppn=2))

    def alter_mixlayer_perturb(dim_info):
        if len(dim_info[0]) == 3:
            cases.append(
                define_case_d(
                    stack,
                    "mixlayer_perturb",
                    {
                        "m": 24,
                        "n": 64,
                        "p": 24,
                        "dt": 1e-2,
                        "num_patches": 1,
                        "num_fluids": 1,
                        "x_domain%beg": 0.0,
                        "x_domain%end": 20.0,
                        "bc_x%beg": -1,
                        "bc_x%end": -1,
                        "y_domain%beg": -10.0,
                        "y_domain%end": 10.0,
                        "bc_y%beg": -6,
                        "bc_y%end": -6,
                        "z_domain%beg": 0.0,
                        "z_domain%end": 20.0,
                        "bc_z%beg": -1,
                        "bc_z%end": -1,
                        "mixlayer_vel_profile": "T",
                        "mixlayer_perturb": "T",
                        "weno_Re_flux": "F",
                        "weno_avg": "T",
                        "wenoz": "T",
                        "fluid_pp(1)%gamma": 2.5,
                        "fluid_pp(1)%eos": "ideal_gas",
                        "fluid_pp(1)%Re(1)": 1.6881644098979287,
                        "viscous": "T",
                        "patch_icpp(1)%geometry": 9,
                        "patch_icpp(1)%x_centroid": 10.0,
                        "patch_icpp(1)%length_x": 20.0,
                        "patch_icpp(1)%y_centroid": 0.0,
                        "patch_icpp(1)%length_y": 20.0,
                        "patch_icpp(1)%z_centroid": 10.0,
                        "patch_icpp(1)%length_z": 20.0,
                        "patch_icpp(1)%vel(1)": 1.0,
                        "patch_icpp(1)%vel(2)": 0.0,
                        "patch_icpp(1)%vel(3)": 0.0,
                        "patch_icpp(1)%pres": 17.8571428571,
                        "patch_icpp(1)%alpha_rho(1)": 1.0,
                        "patch_icpp(1)%alpha(1)": 1.0,
                        "patch_icpp(1)%r0": -1e6,
                        "patch_icpp(1)%v0": -1e6,
                        "patch_icpp(2)%geometry": -100,
                        "patch_icpp(2)%x_centroid": -1e6,
                        "patch_icpp(2)%length_x": -1e6,
                        "patch_icpp(2)%y_centroid": -1e6,
                        "patch_icpp(2)%length_y": -1e6,
                        "patch_icpp(2)%z_centroid": -1e6,
                        "patch_icpp(2)%length_z": -1e6,
                        "patch_icpp(2)%vel(1)": -1e6,
                        "patch_icpp(2)%vel(2)": -1e6,
                        "patch_icpp(2)%vel(3)": -1e6,
                        "patch_icpp(2)%r0": -1e6,
                        "patch_icpp(2)%v0": -1e6,
                        "patch_icpp(3)%geometry": -100,
                        "patch_icpp(3)%x_centroid": -1e6,
                        "patch_icpp(3)%length_x": -1e6,
                        "patch_icpp(3)%y_centroid": -1e6,
                        "patch_icpp(3)%length_y": -1e6,
                        "patch_icpp(3)%z_centroid": -1e6,
                        "patch_icpp(3)%length_z": -1e6,
                        "patch_icpp(3)%vel(1)": -1e6,
                        "patch_icpp(3)%vel(2)": -1e6,
                        "patch_icpp(3)%vel(3)": -1e6,
                        "patch_icpp(3)%r0": -1e6,
                        "patch_icpp(3)%v0": -1e6,
                    },
                )
            )

    def alter_phasechange(dim_info):
        ndims = len(dim_info[0])

        # Phase Change checks
        for relax_model in [5] + ([6] if ndims <= 2 else []):
            for num_fluids in ([2] if ndims == 1 or relax_model == 5 else []) + [3]:
                for model_eqns in [3, 2]:
                    # pTg (model 6) costs ~5 ms per cell and step on CPU and far more on GPUs (the iterative solve): 2D 50x40 for
                    # 50 steps took 16 min on CI, so it runs on the smallest WENO5 grid; 1D took 7 min per test (14 with AMR) on
                    # CCE GPUs. Both run 10 steps.
                    pc_size = {"t_step_stop": 10, "t_step_save": 10} if relax_model == 6 else {}
                    if ndims == 2 and relax_model == 6:
                        pc_size.update({"m": 24, "n": 24})
                    stack.push(
                        f"Phase Change model {relax_model} -> {num_fluids} Fluid(s) -> model equation -> {model_eqns}",
                        {
                            **pc_size,
                            "relax": "T",
                            "relax_model": relax_model,
                            "model_eqns": model_eqns,
                            "palpha_eps": 1e-02,
                            "ptgalpha_eps": 1e-02,
                            "num_fluids": num_fluids,
                            "riemann_solver": 2,
                            "fluid_pp(1)%gamma": 0.7409,
                            "fluid_pp(1)%eos": "stiffened_gas",
                            "fluid_pp(1)%pi_inf": 1.7409e09,
                            "fluid_pp(1)%cv": 1816,
                            "fluid_pp(1)%qv": -1167000,
                            "fluid_pp(1)%qvp": 0.0,
                            "fluid_pp(2)%gamma": 2.3266,
                            "fluid_pp(2)%eos": "ideal_gas",
                            "fluid_pp(2)%cv": 1040,
                            "fluid_pp(2)%qv": 2030000,
                            "fluid_pp(2)%qvp": -23400,
                            "patch_icpp(1)%pres": 4.3755e05,
                            "patch_icpp(1)%alpha(1)": 8.7149e-06,
                            "patch_icpp(1)%alpha_rho(1)": 9.6457e02 * 8.7149e-06,
                            "patch_icpp(1)%alpha(2)": 1 - 8.7149e-06,
                            "patch_icpp(1)%alpha_rho(2)": 2.3132 * (1 - 8.7149e-06),
                            "patch_icpp(2)%pres": 9.6602e04,
                            "patch_icpp(2)%alpha(1)": 3.6749e-05,
                            "patch_icpp(2)%alpha_rho(1)": 1.0957e03 * 3.6749e-05,
                            "patch_icpp(2)%alpha(2)": 1 - 3.6749e-05,
                            "patch_icpp(2)%alpha_rho(2)": 0.5803 * (1 - 3.6749e-05),
                            "patch_icpp(3)%pres": 9.6602e04,
                            "patch_icpp(3)%alpha(1)": 3.6749e-05,
                            "patch_icpp(3)%alpha_rho(1)": 1.0957e03 * 3.6749e-05,
                            "patch_icpp(3)%alpha(2)": 1 - 3.6749e-05,
                            "patch_icpp(3)%alpha_rho(2)": 0.5803 * (1 - 3.6749e-05),
                        },
                    )

                    if num_fluids == 3:
                        stack.push(
                            "",
                            {
                                "fluid_pp(3)%gamma": 2.4870,
                                "fluid_pp(3)%eos": "ideal_gas",
                                "fluid_pp(3)%cv": 717.5,
                                "fluid_pp(3)%qv": 0.0e00,
                                "fluid_pp(3)%qvp": 0.0,
                                "patch_icpp(1)%alpha(2)": 2.5893e-02,
                                "patch_icpp(1)%alpha_rho(2)": 2.3132 * 2.5893e-02,
                                "patch_icpp(2)%alpha(2)": 2.8728e-02,
                                "patch_icpp(2)%alpha_rho(2)": 0.5803 * 2.8728e-02,
                                "patch_icpp(3)%alpha(2)": 2.8728e-02,
                                "patch_icpp(3)%alpha_rho(2)": 0.5803 * 2.8728e-02,
                                "patch_icpp(1)%alpha(3)": 1 - 8.7149e-06 - 2.5893e-02,
                                "patch_icpp(1)%alpha_rho(3)": 3.5840 * (1 - 8.7149e-06 - 2.5893e-02),
                                "patch_icpp(2)%alpha(3)": 1 - 3.6749e-05 - 2.8728e-02,
                                "patch_icpp(2)%alpha_rho(3)": 0.8991 * (1 - 3.6749e-05 - 2.8728e-02),
                                "patch_icpp(3)%alpha(3)": 1 - 3.6749e-05 - 2.8728e-02,
                                "patch_icpp(3)%alpha_rho(3)": 0.8991 * (1 - 3.6749e-05 - 2.8728e-02),
                            },
                        )

                    if ndims == 1:
                        stack.push("", {"patch_icpp(1)%vel(1)": 606.15, "patch_icpp(2)%vel(1)": 10.0, "patch_icpp(3)%vel(1)": 10.0})
                    elif ndims == 2:
                        stack.push(
                            "",
                            {
                                "patch_icpp(1)%vel(1)": 0.0,
                                "patch_icpp(2)%vel(1)": 0.0,
                                "patch_icpp(3)%vel(1)": 0.0,
                                "patch_icpp(1)%vel(2)": 606.15,
                                "patch_icpp(2)%vel(2)": 10.0,
                                "patch_icpp(3)%vel(2)": 10.0,
                            },
                        )
                    elif ndims == 3:
                        stack.push(
                            "",
                            {
                                "patch_icpp(1)%vel(1)": 0.0,
                                "patch_icpp(2)%vel(1)": 0.0,
                                "patch_icpp(3)%vel(1)": 0.0,
                                "patch_icpp(1)%vel(2)": 0.0,
                                "patch_icpp(2)%vel(2)": 0.0,
                                "patch_icpp(3)%vel(2)": 0.0,
                                "patch_icpp(1)%vel(3)": 606.15,
                                "patch_icpp(2)%vel(3)": 10.0,
                                "patch_icpp(3)%vel(3)": 10.0,
                            },
                        )

                    cases.append(define_case_d(stack, "", {}))

                    # AMR: the fine blocks are relaxed at the end of the step too, then restricted
                    if ndims == 1 and num_fluids == 2:
                        amr_blk = {"amr": "T", "mpp_lim": "T", "amr_block_beg(1)": 25, "amr_block_end(1)": 174, "amr_max_grid_size": 64}
                        cases.append(define_case_d(stack, "AMR", {**amr_blk, "amr_regrid_int": 0}))
                        if relax_model == 6 and model_eqns == 2:
                            cases.append(define_case_d(stack, "AMR -> dynamic regrid", {**amr_blk, "amr_regrid_int": 5, "amr_tag_eps": 1.0e-2, "amr_buf": 2}))
                    elif ndims == 2 and num_fluids == 3 and relax_model == 6 and model_eqns == 2:
                        amr_blk = {f"amr_block_{e}({d})": v for d, e, v in ((1, "beg", 6), (1, "end", 17), (2, "beg", 6), (2, "end", 17))}
                        # NVHPC differs from the amdflang golden by 1.1e-10 in a near-zero transverse momentum (iterative pTg solve)
                        cases.append(define_case_d(stack, "AMR", {"amr": "T", "mpp_lim": "T", **amr_blk, "amr_regrid_int": 0, "amr_max_grid_size": 16}, override_tol=1e-8))

                    stack.pop()
                    stack.pop()

                    if num_fluids == 3:
                        stack.pop()

    def alter_viscosity(dim_info):
        # Viscosity & bubbles checks
        if len(dim_info[0]) > 0:
            stack.push("Viscosity -> Bubbles", {"fluid_pp(1)%Re(1)": 50, "bubbles_euler": "T", "viscous": "T"})

            stack.push(
                "",
                {
                    "nb": 1,
                    **BUBBLE_EE_MODS,
                    "patch_icpp(1)%pres": 1.0,
                    "patch_icpp(2)%pres": 1.0,
                    "patch_icpp(3)%pres": 1.0,
                },
            )

            for polytropic in ["T", "F"]:
                stack.push("Polytropic" if polytropic == "T" else "", {"polytropic": polytropic})

                for bubble_model in [3, 2]:
                    stack.push(f"bubble_model={bubble_model}", {"bubble_model": bubble_model})

                    if not (polytropic == "F" and bubble_model == 3):
                        cases.append(define_case_d(stack, "", {}))

                    stack.pop()

                stack.pop()

            stack.push("", {"polytropic": "T", "bubble_model": 2})
            cases.append(define_case_d(stack, "nb=1", {"nb": 1}))

            stack.push("QBMM", qbmm_mods(dim_info))
            cases.append(define_case_d(stack, "", {}))

            stack.push("bubble_model=3", {"bubble_model": 3})
            cases.append(define_case_d(stack, "", {}))

            stack.push("cfl_adap_dt=T", {"cfl_adap_dt": "T", "cfl_target": 0.8, "t_save": 0.01, "n_start": 0, "t_stop": 0.01, "m": 24})
            cases.append(define_case_d(stack, "", {}))

            stack.pop()

            stack.push("cfl_const_dt=T", {"cfl_const_dt": "T", "cfl_target": 0.8, "t_save": 0.01, "n_start": 0, "t_stop": 0.01, "m": 24})
            cases.append(define_case_d(stack, "", {}))

            for _ in range(6):
                stack.pop()

        # Plane Poiseuille channel, no-slip walls, impulsive start, constant mu: weno_Re_flux_compact removes the wall-row velocity
        # sawtooth of the WENO viscous gradient. The option-off behaviour is covered by the existing weno_Re_flux goldens.
        if len(dim_info[0]) == 2:
            mu, ny, dy, u0 = 0.02, 32, 1.0 / 32, 0.02
            channel = {
                "m": 24,
                "n": ny - 1,
                "x_domain%end": 25 * dy,
                "y_domain%beg": 0.0,
                "y_domain%end": 1.0,
                "dt": 0.4 * dy / (1.0 + u0),
                "t_step_stop": 440,
                "t_step_save": 440,
                "bc_x%beg": -1,
                "bc_x%end": -1,
                "bc_y%beg": -16,
                "bc_y%end": -16,
                "viscous": "T",
                "weno_order": 5,
                "mapped_weno": "T",
                "weno_Re_flux": "T",
                "weno_avg": "T",
                "weno_Re_flux_compact": "T",
                "riemann_solver": 1,
                "fluid_pp(1)%gamma": 2.5,
                "fluid_pp(1)%Re(1)": 1.0 / mu,
                "mean_dpdx(1)": -12.0 * mu * u0,
                **{
                    f"patch_icpp({i})%{key}": val
                    for i in (1, 2, 3)  # the three default patches all hold the same uniform state
                    for key, val in {
                        "geometry": 3,
                        "x_centroid": 12.5 * dy,
                        "y_centroid": 0.5,
                        "length_x": 25 * dy,
                        "length_y": 1.0,
                        "vel(1)": u0,
                        "vel(2)": 0.0,
                        "pres": 1.0 / 1.4,
                        "alpha_rho(1)": 1.0,
                        "alpha(1)": 1.0,
                    }.items()
                },
            }
            # GNU 12.3, Intel 2024.2, NVHPC 25.11 (CPU) and an A100 agree to 4e-14: the default tolerance
            cases.append(define_case_d(stack, "Viscous Channel -> weno_Re_flux -> weno_Re_flux_compact", channel))

    def alter_particles(dim_info):
        # Lagrangian solid particles; input/particles.dat is written by create_input_particles
        ndims = len(dim_info[0])
        if ndims == 1:
            return

        lag_part = {
            "particles_lagrange": "T",
            "fd_order": 2,
            "particle_pp%rho0ref_particle": 10.0,
            "particle_params%input_path": "input/particles.dat",
            "particle_params%nparticles_glb": PARTICLE_TEST_COUNT,  # particles in the generated input file
            "particle_params%coupling": "two_way",
            "particle_params%vel_model": 2,
            "particle_params%qs_force": 3,
            "particle_params%pressure_gradient_force": "T",
            "particle_params%added_mass_force": 1,
            "particle_params%mu_ref(1)": 1.0e-3,
            "particle_params%interpolation_order": 2,
            "particle_params%valmaxvoid": 0.9,
            "particle_params%write_particles": "T",
            "particle_params%charwidth": 0.02 if ndims == 2 else None,
        }
        stack.push("Lagrange Particles", lag_part)

        one_way = {"particle_params%coupling": "one_way", "particle_params%pressure_gradient_force": "F", "particle_params%added_mass_force": 0}
        fluct = {"particle_params%qs_fluct_force": "T"}
        # The default 3D grid is too small to split over 2 ranks with the particle halo (as in alter_ppn)
        mpi_grid = {"m": 29, "n": 29, "p": 49} if ndims == 3 else {}
        cases.append(define_case_d(stack, "One-way Coupling", one_way))
        cases.append(define_case_d(stack, ["One-way Coupling", "2 MPI Ranks"], {**one_way, **mpi_grid}, ppn=2))
        # Tracers move with the interpolated fluid velocity and carry no forces
        cases.append(define_case_d(stack, ["One-way Coupling", "Tracer"], {**one_way, "particle_params%vel_model": 1, "particle_params%qs_force": 0}))
        cases.append(define_case_d(stack, "Two-way Coupling", {}))
        cases.append(define_case_d(stack, ["Two-way Coupling", "2 MPI Ranks"], mpi_grid, ppn=2))
        # Pressure gradient without added mass: the velocity gradients are stored but not the density gradients
        cases.append(define_case_d(stack, ["Two-way Coupling", "No Added Mass"], {"particle_params%added_mass_force": 0}))
        # The only force that reads the projected velocity-squared fields
        cases.append(define_case_d(stack, ["Two-way Coupling", "qs_fluct_force"], fluct))
        cases.append(define_case_d(stack, ["Two-way Coupling", "qs_fluct_force", "2 MPI Ranks"], {**fluct, **mpi_grid}, ppn=2))
        thermal = {
            "fluid_pp(1)%eos": "ideal_gas",
            "fluid_pp(1)%pi_inf": None,
            "fluid_pp(1)%cv": 2.5,
            "particle_pp%cp_particle": 4.0,
            "particle_pp%T0_particle": 0.5,
            "particle_params%added_mass_force": 0,
            "particle_params%qs_force": 0,
        }
        if ndims == 2:
            for model in range(1, 6):
                params = {**thermal, "m": 50, "particle_params%heat_transfer": model}
                if model == 1:
                    params.update({**one_way, "particle_params%vel_model": 0, "lag_temp_wrt": "T"})
                cases.append(define_case_d(stack, ["Heat Transfer", f"model={model}"], params, restart_check=model == 3))
        else:
            cases.append(define_case_d(stack, ["Heat Transfer", "2 MPI Ranks"], {**thermal, **mpi_grid, "particle_params%heat_transfer": 2}, ppn=2))
        # Widest particle halo, and the widest interpolation stencil fd_order = 2 allows, across a rank boundary
        cases.append(define_case_d(stack, ["Two-way Coupling", "fd_order=4", "2 MPI Ranks"], {"fd_order": 4, **mpi_grid}, ppn=2))
        interp6 = {"particle_params%interpolation_order": 6, **mpi_grid}
        cases.append(define_case_d(stack, ["Two-way Coupling", "interpolation_order=6", "2 MPI Ranks"], interp6, ppn=2))
        if ndims == 2:
            # a static block clear of the particles (they stay on level 0), across the y = 0.8 pressure jump
            blk = {"amr": "T", "amr_regrid_int": 0, "amr_max_grid_size": 64}
            blk.update({"amr_block_beg(1)": 37, "amr_block_end(1)": 43, "amr_block_beg(2)": 24, "amr_block_end(2)": 33})
            cases.append(define_case_d(stack, ["One-way Coupling", "AMR"], {**one_way, **blk}))
            cases.append(define_case_d(stack, ["Two-way Coupling", "AMR"], blk))
            cases.append(define_case_d(stack, ["Two-way Coupling", "AMR", "2 MPI Ranks"], blk, ppn=2))
            cases.append(define_case_d(stack, ["Two-way Coupling", "AMR", "subcycle"], {**blk, "amr_subcycle": "T"}))
            # a cloud across both faces of a block (no added mass: its fluid acceleration is level 0's only); one particle crosses a
            # face mid-run. The regrid retags the pressure jumps, moving the block off the cloud.
            cloud = {**blk, **LAG_CLOUD_BLOCK, "particle_params%nparticles_glb": LAG_CLOUD_COUNT, "particle_params%added_mass_force": 0}
            regrid = {"amr_regrid_int": 5, "amr_tag_eps": 1.0e-3, "amr_buf": 2}
            for cpl, extra in (("Two-way Coupling", {}), ("One-way Coupling", one_way)):
                cases.append(define_case_d(stack, [cpl, "AMR", "cloud under block"], {**cloud, **extra}))
            cases.append(define_case_d(stack, ["Two-way Coupling", "AMR", "cloud under block", "2 MPI Ranks"], cloud, ppn=2))
            heat_cloud = {**cloud, **thermal, "particle_params%heat_transfer": 2}
            cases.append(define_case_d(stack, ["Heat Transfer", "AMR", "cloud under block", "2 MPI Ranks"], heat_cloud, ppn=2))
            if ARG("rdma_mpi"):
                cases.append(define_case_d(stack, ["Two-way Coupling", "AMR", "cloud under block", "2 MPI Ranks", "RDMA MPI"], {**cloud, "rdma_mpi": "T"}, ppn=2))
            cases.append(define_case_d(stack, ["Two-way Coupling", "AMR", "cloud under block", "dynamic regrid"], {**cloud, **regrid}))
            cases.append(define_case_d(stack, ["Two-way Coupling", "AMR", "cloud under block", "Restart"], cloud, restart_check=True))
            _lag_amr_checks(cases, {k: v for d in stack.mods for k, v in d.items()}, "particles")
            for qs_force in [1, 2]:
                cases.append(define_case_d(stack, ["Two-way Coupling", f"qs_force={qs_force}"], {"particle_params%qs_force": qs_force}))
            # Restart roundtrip (serial I/O) with the saved seed and fluctuation state; added mass is off because its fluid
            # acceleration is not saved
            restart = {**fluct, "particle_params%added_mass_force": 0}
            cases.append(define_case_d(stack, ["Two-way Coupling", "qs_fluct_force", "Restart"], restart, restart_check=True))
            uniform = {f"patch_icpp({i})%{v}": 1.0 for i in (2, 3) for v in ("pres", "alpha_rho(1)")}
            # Fixed particles in an uneven cloud, gas at rest at uniform pressure: the gas must stay at rest
            cases.append(define_case_d(stack, ["Two-way Coupling", "Quiescent Cloud"], {**uniform, "particle_params%vel_model": 0}))
            # Slip walls on every side, gas at rest: moving particles exchange momentum and energy with the gas only
            walls = {f"bc_{d}%{e}": -15 for d in "xy" for e in ("beg", "end")}
            cases.append(define_case_d(stack, ["Two-way Coupling", "Closed Box"], {**uniform, **walls}))
            # Particles pressed against two walls: wall ghost-cell deposits, the wall clamp, and cells at the void limit
            wall_layer = {"particle_params%nparticles_glb": PARTICLE_WALL_TEST_COUNT, "particle_params%valmaxvoid": 0.1}
            cases.append(define_case_d(stack, ["Two-way Coupling", "Closed Box", "Wall Layer"], {**uniform, **walls, **wall_layer}))
            # Contacts with periodic x and a reflective y wall: a head-on pair on the rank face, a pair across the periodic
            # seam and a wall bounce, with the halo, periodic images and mirror images each on one or two ranks
            four_way = {
                "particle_params%coupling": "four_way",
                "particle_params%nparticles_glb": PARTICLE_COLLISION_TEST_COUNT,
                "collision_model": 1,
                "coefficient_of_restitution": 0.8,
                "collision_time": 0.01,
                "bc_x%beg": -1,
                "bc_x%end": -1,
                "bc_y%beg": -2,
                "bc_y%end": -2,
            }
            cases.append(define_case_d(stack, "Four-way Coupling", four_way))
            cases.append(define_case_d(stack, ["Four-way Coupling", "2 MPI Ranks"], four_way, ppn=2))
        if ndims == 3:
            # Two jittered FCC blocks at rest in still gas with periodic boundaries, up to 12 contacts per particle: on 2 ranks one
            # block crosses the rank face and the other the periodic corner, and their spread makes the bin cap bind
            lattice = {
                "particle_params%coupling": "four_way",
                "particle_params%nparticles_glb": PARTICLE_LATTICE_TEST_COUNT,
                "particle_pp%rho0ref_particle": 1.0e4,
                "collision_model": 1,
                "coefficient_of_restitution": 0.8,
                "collision_time": 0.01,
                **{f"bc_{d}%{e}": -1 for d in "xyz" for e in ("beg", "end")},
                **{f"patch_icpp({i})%{v}": 1.0 for i in (2, 3) for v in ("pres", "alpha_rho(1)")},
            }
            cases.append(define_case_d(stack, ["Four-way Coupling", "Dense Lattice"], lattice))
            cases.append(define_case_d(stack, ["Four-way Coupling", "Dense Lattice", "2 MPI Ranks"], {**lattice, **mpi_grid}, ppn=2))
            # A bed thinning out along x on 4 ranks: the rank cuts follow the particles (they need parallel_io); the golden keeps
            # only the cuts, for the Python search's test
            graded = {"m": 119, "n": 24, "p": 24, "particle_params%nparticles_glb": PARTICLE_GRADED_TEST_COUNT, "parallel_io": "T", "particle_params%load_balance": "T"}
            graded["particle_params%write_particles"] = "F"
            cases.append(define_case_d(stack, ["Two-way Coupling", "Rank Cuts", "4 MPI Ranks"], graded, ppn=4, honor_io_keys=True))
            # Hand-placed uneven cuts (rank_cuts.dat, written by the test harness); the golden matches the same case on one rank
            uneven = {**mpi_grid, "m": 59, "parallel_io": "T", "particle_params%load_balance": "T"}
            cases.append(define_case_d(stack, ["Two-way Coupling", "Uneven Cuts", "4 MPI Ranks"], uneven, ppn=4, honor_io_keys=True))

        stack.pop()

    def alter_lag_bubbles(dim_info):
        # Lagrangian bubbles
        if len(dim_info[0]) > 1:
            for adap_dt in ["F", "T"]:
                for coupling_method in [1, 2]:
                    lag_bub = {
                        "bubbles_lagrange": "T",
                        "dt": 1e-06,
                        "lag_params%pressure_corrector": "T",
                        "bubble_model": 2,
                        "num_fluids": 2,
                        "lag_params%heatTransfer_model": "T",
                        "lag_params%massTransfer_model": "T",
                        "fluid_pp(1)%gamma": 0.16,
                        "fluid_pp(1)%eos": "stiffened_gas",
                        "fluid_pp(1)%pi_inf": 3515.0,
                        "fluid_pp(2)%gamma": 2.5,
                        "fluid_pp(2)%eos": "ideal_gas",
                        "patch_icpp(1)%alpha_rho(1)": 0.96,
                        "patch_icpp(1)%alpha(1)": 4e-02,
                        "patch_icpp(1)%alpha_rho(2)": 0.0,
                        "patch_icpp(1)%alpha(2)": 0.0,
                        "patch_icpp(2)%alpha_rho(1)": 0.96,
                        "patch_icpp(2)%alpha(1)": 4e-02,
                        "patch_icpp(2)%alpha_rho(2)": 0.0,
                        "patch_icpp(2)%alpha(2)": 0.0,
                        "patch_icpp(3)%alpha_rho(1)": 0.96,
                        "patch_icpp(3)%alpha(1)": 4e-02,
                        "patch_icpp(3)%alpha_rho(2)": 0.0,
                        "patch_icpp(3)%alpha(2)": 0.0,
                        "patch_icpp(1)%pres": 1.0,
                        "patch_icpp(2)%pres": 1.0,
                        "patch_icpp(3)%pres": 1.0,
                        "acoustic_source": "T",
                        "acoustic(1)%loc(2)": 0.5,
                        "acoustic(1)%wavelength": 0.25,
                        "acoustic(1)%mag": 2e04,
                        "t_step_start": 0,
                        "t_step_stop": 50,
                        "t_step_save": 50,
                        "lag_txt_wrt": "T",
                        "lag_header": "T",
                        "lag_db_wrt": "T",
                        "lag_id_wrt": "T",
                        "lag_pos_wrt": "T",
                        "lag_pos_prev_wrt": "T",
                        "lag_vel_wrt": "T",
                        "lag_rad_wrt": "T",
                        "lag_rvel_wrt": "T",
                        "lag_r0_wrt": "T",
                        "lag_rmax_wrt": "T",
                        "lag_rmin_wrt": "T",
                        "lag_dphidt_wrt": "T",
                        "lag_pres_wrt": "T",
                        "lag_mv_wrt": "T",
                        "lag_mg_wrt": "T",
                        "lag_betaT_wrt": "T",
                        "lag_betaC_wrt": "T",
                        "lag_params%write_bubbles": "T",
                        "lag_params%write_bubbles_stats": "T",
                        "lag_params%write_void_evol": "T",
                        "lag_params%valmaxvoid": 0.99,
                        "lag_params%nBubs_glb": 1,
                        "polytropic": "F",
                        "bub_pp%R0ref": 1.0,
                        "bub_pp%p0ref": 1.0,
                        "bub_pp%rho0ref": 1.0,
                        "bub_pp%T0ref": 1.0,
                        "bub_pp%ss": 7.131653759435349e-07,
                        "bub_pp%pv": 0.02292716400352907,
                        "bub_pp%vd": 2.4752475247524753e-06,
                        "bub_pp%mu_l": 9.920792079207921e-08,
                        "bub_pp%gam_v": 1.33,
                        "bub_pp%gam_g": 1.4,
                        "bub_pp%M_v": 18.02,
                        "bub_pp%M_g": 28.97,
                        "bub_pp%k_v": 5.618695895665441e-06,
                        "bub_pp%k_g": 7.392868685947116e-06,
                        "bub_pp%R_v": 1347.810235139403,
                        "bub_pp%R_g": 838.3686723235085,
                        "bub_pp%cp_g": 2921.2822272326243,
                        "bub_pp%cp_v": 6134.692677188511,
                    }
                    stack.push("Lagrange Bubbles", lag_bub)

                    if len(dim_info[0]) == 2:
                        stack.push("", {"acoustic(1)%support": 2, "lag_params%charwidth": 2, "lag_params%charNz": 25})
                    else:
                        stack.push("", {"acoustic(1)%support": 3, "acoustic(1)%height": 1e10})

                    if coupling_method == 1:
                        stack.push("One-way Coupling", {"lag_params%coupling": "one_way"})
                    else:
                        stack.push("Two-way Coupling", {"lag_params%coupling": "two_way"})

                    if adap_dt == "F":
                        stack.push("", {})
                    else:
                        stack.push("adap_dt=T", {"adap_dt": "T"})

                    cases.append(define_case_d(stack, "", {}))
                    # AMR block clear of the bubble cloud; EL alphas prolong without the sum-to-one closure.
                    # Known: post-detected NaN on the NVHPC 24.1/24.3 compat lanes only (non-gating).
                    if len(dim_info[0]) == 2 and coupling_method == 2:
                        stack.push("AMR", {"amr": "T", "amr_block_beg(1)": 7, "amr_block_end(1)": 13, "amr_block_beg(2)": 7, "amr_block_end(2)": 12, "amr_regrid_int": 0, "amr_max_grid_size": 64})
                        cases.append(define_case_d(stack, "", {}))
                        if adap_dt == "F":
                            regrid = {"amr_regrid_int": 5, "amr_tag_eps": 1.0e-3, "amr_buf": 2}
                            cases.append(define_case_d(stack, "dynamic regrid", regrid))
                            # the one bubble lives on one rank; the other writes header-only Lagrangian files
                            cases.append(define_case_d(stack, "dynamic regrid -> 2 MPI Ranks", regrid, ppn=2))
                            # a cloud across both faces of a block: level-0 kernels reach into it and its own reach past it;
                            # 2 ranks split it at x = 0.5
                            cloud = {"lag_params%nBubs_glb": LAG_CLOUD_COUNT, **LAG_CLOUD_BLOCK}
                            cases.append(define_case_d(stack, "cloud under block", cloud))
                            cases.append(define_case_d(stack, "cloud under block -> 2 MPI Ranks", cloud, ppn=2))
                            if ARG("rdma_mpi"):
                                cases.append(define_case_d(stack, "cloud under block -> 2 MPI Ranks -> RDMA MPI", {**cloud, "rdma_mpi": "T"}, ppn=2))
                            cases.append(define_case_d(stack, "cloud under block -> dynamic regrid", {**cloud, **regrid}))
                            _lag_amr_checks(cases, {k: v for d in stack.mods for k, v in d.items()}, "bubbles")
                            _lag_axisym_check(cases, {k: v for d in stack.mods for k, v in d.items() if not k.startswith("amr")})
                        # the cloud advances with level 0's stages; the subcycled fine substeps never touch it
                        cases.append(define_case_d(stack, "subcycle", {"amr_subcycle": "T"}))
                        stack.pop()

                    # Regression guard for issue #1706: the Lagrange bubble initial gas
                    # pressure open-coded the stiffened-gas inversion and dropped the qv
                    # term, so seeding qv /= 0 is the only way to catch it. Every other
                    # lag-bubble case leaves qv at its 0 default, which is why the bug
                    # survived. Restricted to one configuration to add a single golden.
                    if len(dim_info[0]) == 2 and coupling_method == 1 and adap_dt == "F":
                        stack.push("qv_nonzero", {"fluid_pp(1)%qv": 0.01})
                        cases.append(define_case_d(stack, "", {}))
                        stack.pop()

                    if len(dim_info[0]) == 3 and coupling_method == 2:
                        stack.push("Tracer Bubbles", {"lag_params%vel_model": 1, "fd_order": 2})
                        cases.append(define_case_d(stack, "", {}))
                        stack.pop()

                        stack.push(
                            "Inertial Bubbles",
                            {"lag_params%vel_model": 2, "viscous": "T", "fluid_pp(1)%Re(1)": 100.0, "fluid_pp(2)%Re(1)": 100.0},
                        )
                        if adap_dt == "F":
                            inertial_matrix = [(d, f) for d in [0, 1, 2] for f in [1, 2, 4]]
                        else:
                            inertial_matrix = [(0, 1), (1, 2), (2, 4)]
                        for dragModel, fdOrder in inertial_matrix:
                            stack.push(f"drag_model={dragModel}", {"lag_params%drag_model": dragModel})
                            stack.push(f"fd_order={fdOrder}", {"fd_order": fdOrder})
                            cases.append(define_case_d(stack, "", {}))
                            stack.pop()
                            stack.pop()
                        stack.pop()

                    if len(dim_info[0]) == 2 and coupling_method == 1:
                        stack.push("Tracer Bubbles", {"lag_params%vel_model": 1, "fd_order": 2})
                        cases.append(define_case_d(stack, "", {}))
                        stack.pop()

                        stack.push(
                            "Inertial Bubbles",
                            {"lag_params%vel_model": 2, "lag_params%drag_model": 2, "fd_order": 2, "viscous": "T", "fluid_pp(1)%Re(1)": 100.0, "fluid_pp(2)%Re(1)": 100.0},
                        )
                        cases.append(define_case_d(stack, "", {}))
                        stack.pop()

                    stack.pop()

                    stack.pop()

                    stack.pop()

                    stack.pop()

    def alter_elliptic_smoothing():
        # Elliptic Smoothing

        stack.push("Smoothing", {"elliptic_smoothing": "T", "elliptic_smoothing_iters": 10})

        cases.append(define_case_d(stack, "", {}))

        stack.pop()

    def alter_bc_patches(dim_info):
        # BC_Patches

        stack.push("BC Patches", {"num_bc_patches": 1})

        if len(dim_info[0]) > 2:
            for direc in [1, 2, 3]:
                stack.push(
                    "Circle",
                    {
                        "patch_bc(1)%geometry": 2,
                        "patch_bc(1)%dir": direc,
                        "patch_bc(1)%type": -17,
                        "patch_bc(1)%loc": -1,
                    },
                )

                if direc == 1:
                    stack.push(
                        "X",
                        {
                            "patch_bc(1)%centroid(2)": 0,
                            "patch_bc(1)%centroid(3)": 0,
                            "patch_bc(1)%radius": 0.000125,
                        },
                    )
                elif direc == 2:
                    stack.push(
                        "Y",
                        {
                            "patch_bc(1)%centroid(1)": 0,
                            "patch_bc(1)%centroid(3)": 0,
                            "patch_bc(1)%radius": 0.000125,
                        },
                    )
                else:
                    stack.push(
                        "Z",
                        {
                            "patch_bc(1)%centroid(1)": 0,
                            "patch_bc(1)%centroid(2)": 0,
                            "patch_bc(1)%radius": 0.000125,
                        },
                    )

                cases.append(define_case_d(stack, "", {}))

                stack.pop()

                stack.pop()

        elif len(dim_info[0]) > 1:
            for direc in [1, 2]:
                stack.push("Line Segment", {"patch_bc(1)%geometry": 1, "patch_bc(1)%dir": direc, "patch_bc(1)%type": -17, "patch_bc(1)%loc": -1})

                if direc == 1:
                    stack.push("X", {"patch_bc(1)%centroid(2)": 0.0, "patch_bc(1)%length(2)": 0.0025})
                else:
                    stack.push("Y", {"patch_bc(1)%centroid(1)": 0.0, "patch_bc(1)%length(1)": 0.0025})

                cases.append(define_case_d(stack, "", {}))

                stack.pop()

                stack.pop()

        stack.pop()

    def mhd_cases():
        params = {
            "1D": {"m": 200, "dt": 0.001, "t_step_stop": 200, "t_step_save": 200},
            "2D": {"m": 50, "n": 50, "dt": 0.002, "t_step_stop": 500, "t_step_save": 500},
            "3D": {"m": 25, "n": 25, "p": 25, "dt": 0.005, "t_step_stop": 200, "t_step_save": 200},
        }

        case_specs = [
            ("1D -> MHD -> HLL", "examples/1D_brio_wu/case.py", params["1D"]),
            ("1D -> MHD -> HLLD", "examples/1D_brio_wu_hlld/case.py", params["1D"]),
            ("1D -> RMHD", "examples/1D_brio_wu_rmhd/case.py", params["1D"]),
            ("2D -> MHD -> HLL", "examples/2D_orszag_tang/case.py", params["2D"]),
            ("2D -> MHD -> HLLD", "examples/2D_orszag_tang/case.py", {**params["2D"], "riemann_solver": 4}),
            ("2D -> MHD -> hyper_cleaning", "examples/2D_orszag_tang_hyper_cleaning/case.py", params["2D"]),
            ("2D -> RMHD", "examples/2D_shock_cloud_rmhd/case.py", params["2D"]),
            ("3D -> MHD", "examples/3D_brio_wu/case.py", params["3D"]),
            ("3D -> RMHD", "examples/3D_brio_wu/case.py", {**params["3D"], "relativity": "T"}),
        ]

        for name, path, param in case_specs:
            cases.append(define_case_f(name, path, mods=param))

    def hypo_example_cases():
        # Inline Riemann problem configs for hypoelastic solver regression testing.
        # Two-material pressure discontinuity: liquid (fluid 1) vs solid (fluid 2).
        # Enriched ICs: non-zero transverse velocity and initial stress to exercise
        # all solver code paths including shear and geometry source terms.
        _eps = 1e-8
        _fl_g = 1.0e00 / (4.4e00 - 1.0e00)
        _fl_p = 4.4e00 * 5.57e08 / (4.4e00 - 1.0e00)
        _fluids = {
            "fluid_pp(1)%gamma": _fl_g,
            "fluid_pp(1)%eos": "stiffened_gas",
            "fluid_pp(1)%pi_inf": _fl_p,
            "fluid_pp(1)%G": 0.0,
            "fluid_pp(2)%gamma": _fl_g,
            "fluid_pp(2)%eos": "stiffened_gas",
            "fluid_pp(2)%pi_inf": _fl_p,
            "fluid_pp(2)%G": 1e7,
        }
        _common = {
            "run_time_info": "T",
            "t_step_start": 0,
            "t_step_stop": 10,
            "t_step_save": 10,
            "num_patches": 2,
            "model_eqns": 2,
            "alt_soundspeed": "F",
            "num_fluids": 2,
            "mpp_lim": "T",
            "mixture_err": "F",
            "time_stepper": 1,
            "weno_order": 1,
            "weno_eps": 1.0e-20,
            "null_weights": "F",
            "mp_weno": "F",
            "riemann_solver": 4,
            "wave_speeds": 1,
            "avg_state": 2,
            "format": 1,
            "precision": 2,
            "prim_vars_wrt": "T",
            "rho_wrt": "T",
            "parallel_io": "T",
            "hypoelasticity": "T",
            "fd_order": 4,
            **_fluids,
        }
        _patch1_2d = {
            "patch_icpp(1)%geometry": 3,
            "patch_icpp(1)%x_centroid": 0.5,
            "patch_icpp(1)%y_centroid": 0.5,
            "patch_icpp(1)%length_x": 1.0,
            "patch_icpp(1)%length_y": 1.0,
            "patch_icpp(1)%vel(1)": 0.0,
            "patch_icpp(1)%vel(2)": 10.0,
            "patch_icpp(1)%pres": 1e6,
            "patch_icpp(1)%tau_e(1)": 1e4,
            "patch_icpp(1)%alpha_rho(1)": 1000 * (1.0 - _eps),
            "patch_icpp(1)%alpha(1)": 1.0 - _eps,
            "patch_icpp(1)%alpha_rho(2)": 1000 * _eps,
            "patch_icpp(1)%alpha(2)": _eps,
        }
        _patch2_2d = {
            "patch_icpp(2)%alter_patch(1)": "T",
            "patch_icpp(2)%geometry": 3,
            "patch_icpp(2)%x_centroid": 0.75,
            "patch_icpp(2)%y_centroid": 0.5,
            "patch_icpp(2)%length_x": 0.5,
            "patch_icpp(2)%length_y": 1.0,
            "patch_icpp(2)%vel(1)": 0.0,
            "patch_icpp(2)%vel(2)": -10.0,
            "patch_icpp(2)%pres": 1e5,
            "patch_icpp(2)%tau_e(1)": -1e4,
            "patch_icpp(2)%alpha_rho(1)": 1000 * _eps,
            "patch_icpp(2)%alpha(1)": _eps,
            "patch_icpp(2)%alpha_rho(2)": 1000 * (1.0 - _eps),
            "patch_icpp(2)%alpha(2)": 1.0 - _eps,
        }
        base_configs = {
            "2D -> Hypoelasticity": {
                **_common,
                "m": 24,
                "n": 24,
                "p": 0,
                "dt": 6.0e-6,
                "x_domain%beg": 0.0,
                "x_domain%end": 1.0,
                "y_domain%beg": 0.0,
                "y_domain%end": 1.0,
                "bc_x%beg": -3,
                "bc_x%end": -3,
                "bc_y%beg": -3,
                "bc_y%end": -3,
                **_patch1_2d,
                **_patch2_2d,
            },
            "2D -> Axisymmetric -> Hypoelasticity": {
                **_common,
                "m": 24,
                "n": 24,
                "p": 0,
                "dt": 4.0e-6,
                "cyl_coord": "T",
                "x_domain%beg": 0.0,
                "x_domain%end": 1.0,
                "y_domain%beg": 0.0,
                "y_domain%end": 1.0,
                "bc_x%beg": -2,
                "bc_x%end": -2,
                "bc_y%beg": -2,
                "bc_y%end": -2,
                **_patch1_2d,
                **_patch2_2d,
                # Axis regularity: vel(2) is the radial velocity here, and a nonzero
                # value at r = 0 is not a smooth axisymmetric state (v_r must be O(r)).
                # Move the two-stream dynamics to the axial component instead.
                "patch_icpp(1)%vel(1)": 10.0,
                "patch_icpp(1)%vel(2)": 0.0,
                "patch_icpp(2)%vel(1)": -10.0,
                "patch_icpp(2)%vel(2)": 0.0,
            },
            "3D -> Hypoelasticity": {
                **_common,
                "m": 24,
                "n": 24,
                "p": 24,
                "dt": 6.0e-6,
                "cyl_coord": "F",
                "x_domain%beg": 0.0,
                "x_domain%end": 1.0,
                "y_domain%beg": 0.0,
                "y_domain%end": 1.0,
                "z_domain%beg": 0.0,
                "z_domain%end": 1.0,
                "bc_x%beg": -3,
                "bc_x%end": -3,
                "bc_y%beg": -3,
                "bc_y%end": -3,
                "bc_z%beg": -3,
                "bc_z%end": -3,
                "patch_icpp(1)%geometry": 9,
                "patch_icpp(1)%x_centroid": 0.5,
                "patch_icpp(1)%y_centroid": 0.5,
                "patch_icpp(1)%z_centroid": 0.5,
                "patch_icpp(1)%length_x": 1.0,
                "patch_icpp(1)%length_y": 1.0,
                "patch_icpp(1)%length_z": 1.0,
                "patch_icpp(1)%vel(1)": 0.0,
                "patch_icpp(1)%vel(2)": 10.0,
                "patch_icpp(1)%vel(3)": 5.0,
                "patch_icpp(1)%pres": 1e6,
                "patch_icpp(1)%tau_e(1)": 1e4,
                "patch_icpp(1)%alpha_rho(1)": 1000 * (1.0 - _eps),
                "patch_icpp(1)%alpha(1)": 1.0 - _eps,
                "patch_icpp(1)%alpha_rho(2)": 1000 * _eps,
                "patch_icpp(1)%alpha(2)": _eps,
                "patch_icpp(2)%alter_patch(1)": "T",
                "patch_icpp(2)%geometry": 9,
                "patch_icpp(2)%x_centroid": 0.75,
                "patch_icpp(2)%y_centroid": 0.5,
                "patch_icpp(2)%z_centroid": 0.5,
                "patch_icpp(2)%length_x": 0.5,
                "patch_icpp(2)%length_y": 1.0,
                "patch_icpp(2)%length_z": 1.0,
                "patch_icpp(2)%vel(1)": 0.0,
                "patch_icpp(2)%vel(2)": -10.0,
                "patch_icpp(2)%vel(3)": -5.0,
                "patch_icpp(2)%pres": 1e5,
                "patch_icpp(2)%tau_e(1)": -1e4,
                "patch_icpp(2)%alpha_rho(1)": 1000 * _eps,
                "patch_icpp(2)%alpha(1)": _eps,
                "patch_icpp(2)%alpha_rho(2)": 1000 * (1.0 - _eps),
                "patch_icpp(2)%alpha(2)": 1.0 - _eps,
            },
        }

        solver_specs = [
            {"trace": "HLLD", "mods": {"riemann_solver": 4}},
            {"trace": "HLLD -> ADC", "mods": {"riemann_solver": 4, "riemann_hypo_ADC": "T", "ADC_kappa": 1.0}},
            {"trace": "HLLC", "mods": {"riemann_solver": 2}},
            {"trace": "HLLC -> ADC", "mods": {"riemann_solver": 2, "riemann_hypo_ADC": "T", "ADC_kappa": 1.0}},
            {"trace": "HLL -> Interface RHS", "mods": {"riemann_solver": 1, "hypo_hll_interface_rhs": "T"}},
            {"trace": "HLL -> u-interface -> Interface RHS", "mods": {"riemann_solver": 1, "hypo_hll_interface_rhs": "T", "hll_u_interface": "T"}},
        ]

        def apply_solver(case: dict, base_cfg: dict, solver_mods: dict, alt_soundspeed: str):
            case.update(base_cfg)
            for key in ["riemann_hypo_ADC", "ADC_kappa", "hypo_hll_interface_rhs", "hll_u_interface"]:
                case.pop(key, None)
            case["alt_soundspeed"] = alt_soundspeed
            case.update(solver_mods)

        for base_trace, base_cfg in base_configs.items():
            for solver_spec in solver_specs:
                solver_trace = solver_spec["trace"]
                solver_mods = solver_spec["mods"]
                for alt_soundspeed in ["F", "T"]:
                    # 2D axisymmetric HLL Method 1 + alt_soundspeed remains intentionally unsupported.
                    if base_trace == "2D -> Axisymmetric -> Hypoelasticity" and solver_trace == "HLL -> Interface RHS" and alt_soundspeed == "T":
                        continue

                    # Axisymmetric HLLD: the second patch ends at r = 0.7137 and its x-face is moved off the centre of cell 12,
                    # so the shear stress is a solution, not round-off (the r-uniform state left tau_xr at 1e-7 on a 1e8 scale).
                    is_axisym_hlld = base_trace == "2D -> Axisymmetric -> Hypoelasticity" and solver_trace in {"HLLD", "HLLD -> ADC"}
                    cfg = {**base_cfg, "patch_icpp(2)%x_centroid": 0.75 + 0.04 * _OFF_X, "patch_icpp(2)%y_centroid": 0.35685, "patch_icpp(2)%length_y": 0.7137} if is_axisym_hlld else base_cfg
                    tol = 1e-5 if is_axisym_hlld else None

                    trace = f"{base_trace} -> {solver_trace} -> alt_soundspeed={alt_soundspeed}"
                    cases.append(
                        define_case_f(
                            trace,
                            "",
                            mods={},
                            override_tol=tol,
                            functor=lambda case, bc=cfg, sm=solver_mods, alt_ss=alt_soundspeed: apply_solver(case, bc, sm, alt_ss),
                        )
                    )

        # Surface tension on the HLLC branch: the color function takes no -c v/r geometric source. Patch 2 stops short of the outer
        # wall so the flow has a radial component.
        st_cfg = {
            **base_configs["2D -> Axisymmetric -> Hypoelasticity"],
            "patch_icpp(2)%y_centroid": 0.35685,
            "patch_icpp(2)%length_y": 0.7137,
            "surface_tension": "T",
            "sigma": 1.0,
            "patch_icpp(1)%cf_val": 1,
            "patch_icpp(2)%cf_val": 0,
        }
        cases.append(define_case_f("2D -> Axisymmetric -> Hypoelasticity -> HLLC -> surface_tension", "", mods={}, functor=lambda case: apply_solver(case, st_cfg, {"riemann_solver": 2}, "F")))

        multifluid_cfg = {
            **base_configs["2D -> Hypoelasticity"],
            "num_fluids": 3,
            "alt_soundspeed": "F",
            "fluid_pp(3)%gamma": _fl_g,
            "fluid_pp(3)%eos": "stiffened_gas",
            "fluid_pp(3)%pi_inf": _fl_p,
            "fluid_pp(3)%G": 5e6,
            "patch_icpp(1)%alpha_rho(1)": 600.0,
            "patch_icpp(1)%alpha(1)": 0.6,
            "patch_icpp(1)%alpha_rho(2)": 300.0,
            "patch_icpp(1)%alpha(2)": 0.3,
            "patch_icpp(1)%alpha_rho(3)": 100.0,
            "patch_icpp(1)%alpha(3)": 0.1,
            "patch_icpp(2)%alpha_rho(1)": 100.0,
            "patch_icpp(2)%alpha(1)": 0.1,
            "patch_icpp(2)%alpha_rho(2)": 300.0,
            "patch_icpp(2)%alpha(2)": 0.3,
            "patch_icpp(2)%alpha_rho(3)": 600.0,
            "patch_icpp(2)%alpha(3)": 0.6,
        }
        multifluid_solvers = [
            ("HLL -> u-interface -> Interface RHS", {"riemann_solver": 1, "hypo_hll_interface_rhs": "T", "hll_u_interface": "T"}),
            ("HLLC", {"riemann_solver": 2}),
        ]
        for solver_trace, solver_mods in multifluid_solvers:
            cases.append(
                define_case_f(
                    f"2D -> Hypoelasticity -> 3 Fluid(s) -> {solver_trace} -> alt_soundspeed=F",
                    "",
                    mods={**multifluid_cfg, **solver_mods},
                )
            )

        edge_common = {
            "run_time_info": "F",
            "x_domain%beg": 0.0,
            "x_domain%end": 1.0,
            "y_domain%beg": 0.0,
            "y_domain%end": 1.0,
            "n": 7,
            "p": 0,
            "t_step_start": 0,
            "t_step_stop": 1,
            "t_step_save": 1,
            "num_patches": 2,
            "model_eqns": 2,
            "alt_soundspeed": "F",
            "num_fluids": 2,
            "mpp_lim": "F",
            "mixture_err": "F",
            "time_stepper": 1,
            "recon_type": 1,
            "weno_order": 1,
            "weno_eps": 1.0e-16,
            "riemann_solver": 4,
            "wave_speeds": 1,
            "avg_state": 2,
            "riemann_hypo_ADC": "F",
            "bc_x%beg": -3,
            "bc_x%end": -3,
            "bc_y%beg": -1,
            "bc_y%end": -1,
            "format": 1,
            "precision": 2,
            "parallel_io": "F",
            "hypoelasticity": "T",
            "fd_order": 4,
        }

        # A solid-anchored, light-gas face puts the raw right shear wave outside
        # the outer fan. Tangential slip makes HLL fallback differ from clipping.
        gamma = 1.4
        p0 = 1.0
        G_solid = 1.0
        rho_solid = 1.0
        rho_gas = 1.0e-2
        eps_alpha = 1.0e-12
        nx = 32
        dx = 1.0 / nx
        c_outer = math.sqrt(gamma * p0 / rho_gas)
        fan_order_cfg = {
            **edge_common,
            "m": nx - 1,
            "dt": 0.2 * dx / c_outer,
            "fluid_pp(1)%gamma": 1.0 / (gamma - 1.0),
            "fluid_pp(1)%eos": "ideal_gas",
            "fluid_pp(1)%G": G_solid,
            "fluid_pp(2)%gamma": 1.0 / (gamma - 1.0),
            "fluid_pp(2)%eos": "ideal_gas",
            "fluid_pp(2)%G": 0.0,
            "patch_icpp(1)%geometry": 3,
            "patch_icpp(1)%x_centroid": 0.5,
            "patch_icpp(1)%y_centroid": 0.5,
            "patch_icpp(1)%length_x": 1.0,
            "patch_icpp(1)%length_y": 1.0,
            "patch_icpp(1)%vel(1)": 0.0,
            "patch_icpp(1)%vel(2)": 0.0,
            "patch_icpp(1)%pres": p0,
            "patch_icpp(1)%tau_e(1)": 0.0,
            "patch_icpp(1)%tau_e(2)": 0.0,
            "patch_icpp(1)%tau_e(3)": 0.0,
            "patch_icpp(1)%alpha_rho(1)": rho_solid * (1.0 - eps_alpha),
            "patch_icpp(1)%alpha(1)": 1.0 - eps_alpha,
            "patch_icpp(1)%alpha_rho(2)": rho_solid * eps_alpha,
            "patch_icpp(1)%alpha(2)": eps_alpha,
            "patch_icpp(2)%alter_patch(1)": "T",
            "patch_icpp(2)%geometry": 3,
            "patch_icpp(2)%x_centroid": 0.75,
            "patch_icpp(2)%y_centroid": 0.5,
            "patch_icpp(2)%length_x": 0.5,
            "patch_icpp(2)%length_y": 1.0,
            "patch_icpp(2)%vel(1)": 0.0,
            "patch_icpp(2)%vel(2)": 1.0,
            "patch_icpp(2)%pres": p0,
            "patch_icpp(2)%tau_e(1)": 0.0,
            "patch_icpp(2)%tau_e(2)": 0.0,
            "patch_icpp(2)%tau_e(3)": 0.0,
            "patch_icpp(2)%alpha_rho(1)": rho_gas * eps_alpha,
            "patch_icpp(2)%alpha(1)": eps_alpha,
            "patch_icpp(2)%alpha_rho(2)": rho_gas * (1.0 - eps_alpha),
            "patch_icpp(2)%alpha(2)": 1.0 - eps_alpha,
        }
        cases.append(
            define_case_f(
                "2D -> Hypoelasticity -> HLLD -> Fan-order fallback",
                "",
                mods=fan_order_cfg,
            )
        )

        # Exercise the two changed G_eff = G_hat + tau_nn_hat outcomes: resolved
        # positive HLLD and negative-state HLL fallback. The exact-zero HLLC
        # limit is unchanged by this patch.

        def make_shear_guard_cfg(regime):
            gamma = 1.4
            if regime == "positive":
                G = 1.0e-8
                rho0 = 1.0e-5
                p0 = 1.0e-5
                tau_xx = 0.0
            else:
                G = 1.0
                rho0 = 1.0
                p0 = 1.0
                tau_xx = -1.1 * G
            tau_yy = -tau_xx

            nx = 16
            dx = 1.0 / nx
            c_outer = math.sqrt((gamma * p0 + 4.0 * G / 3.0 + tau_xx) / rho0)
            return {
                **edge_common,
                "m": nx - 1,
                "dt": 0.2 * dx / c_outer,
                "fluid_pp(1)%gamma": 1.0 / (gamma - 1.0),
                "fluid_pp(1)%eos": "ideal_gas",
                "fluid_pp(1)%G": G,
                "fluid_pp(2)%gamma": 1.0 / (gamma - 1.0),
                "fluid_pp(2)%eos": "ideal_gas",
                "fluid_pp(2)%G": G,
                "patch_icpp(1)%geometry": 3,
                "patch_icpp(1)%x_centroid": 0.5,
                "patch_icpp(1)%y_centroid": 0.5,
                "patch_icpp(1)%length_x": 1.0,
                "patch_icpp(1)%length_y": 1.0,
                "patch_icpp(1)%vel(1)": 0.0,
                "patch_icpp(1)%vel(2)": 1.0,
                "patch_icpp(1)%pres": p0,
                "patch_icpp(1)%tau_e(1)": tau_xx,
                "patch_icpp(1)%tau_e(2)": 0.0,
                "patch_icpp(1)%tau_e(3)": tau_yy,
                "patch_icpp(1)%alpha_rho(1)": 0.5 * rho0,
                "patch_icpp(1)%alpha(1)": 0.5,
                "patch_icpp(1)%alpha_rho(2)": 0.5 * rho0,
                "patch_icpp(1)%alpha(2)": 0.5,
                "patch_icpp(2)%alter_patch(1)": "T",
                "patch_icpp(2)%geometry": 3,
                "patch_icpp(2)%x_centroid": 0.75,
                "patch_icpp(2)%y_centroid": 0.5,
                "patch_icpp(2)%length_x": 0.5,
                "patch_icpp(2)%length_y": 1.0,
                "patch_icpp(2)%vel(1)": 0.0,
                "patch_icpp(2)%vel(2)": 2.0,
                "patch_icpp(2)%pres": p0,
                "patch_icpp(2)%tau_e(1)": tau_xx,
                "patch_icpp(2)%tau_e(2)": 0.0,
                "patch_icpp(2)%tau_e(3)": tau_yy,
                "patch_icpp(2)%alpha_rho(1)": 0.5 * rho0,
                "patch_icpp(2)%alpha(1)": 0.5,
                "patch_icpp(2)%alpha_rho(2)": 0.5 * rho0,
                "patch_icpp(2)%alpha(2)": 0.5,
            }

        for label, regime, override_tol in [
            # The positive-case signal is O(1e-8), below the generic hypoelastic
            # absolute tolerance; 1e-9 keeps the regression discriminating while
            # remaining loose relative to single-precision roundoff at O(1e-5).
            ("Resolved positive", "positive", 1e-9),
            ("Negative fallback", "negative", None),
        ]:
            cases.append(
                define_case_f(
                    f"2D -> Hypoelasticity -> HLLD -> Shear guard -> {label}",
                    "",
                    mods=make_shear_guard_cfg(regime),
                    override_tol=override_tol,
                )
            )

        # Axisymmetric fallback-face trace consistency: tau_rr = -1.1*G makes the
        # radial-sweep fan invalid everywhere (G_eff < 0), so the radial geometric
        # source and NC velocity traces must come from the HLL/one-sided face state
        # that matches the fallback flux -- not from the rejected fan's contact
        # speed and star states. The stress IC is deviatoric with tau_rr = tau_qq
        # (axis-regular); the radial band contrast (rho, p, axial velocity) makes
        # the two trace families measurably different at the band interface. The
        # ADC twin pins that ADC on/off is identical on fallback-selected faces.
        def make_axisym_fallback_cfg(adc):
            G = 1.0
            cfg = {
                **edge_common,
                "m": 15,
                "cyl_coord": "T",
                "bc_x%beg": -3,
                "bc_x%end": -3,
                "bc_y%beg": -2,
                "bc_y%end": -3,
                "dt": 2.0e-3,
                "fluid_pp(1)%gamma": 2.5,
                "fluid_pp(1)%eos": "ideal_gas",
                "fluid_pp(1)%G": G,
                "fluid_pp(2)%gamma": 2.5,
                "fluid_pp(2)%eos": "ideal_gas",
                "fluid_pp(2)%G": G,
                "patch_icpp(1)%geometry": 3,
                "patch_icpp(1)%x_centroid": 0.5,
                "patch_icpp(1)%y_centroid": 0.5,
                "patch_icpp(1)%length_x": 1.0,
                "patch_icpp(1)%length_y": 1.0,
                "patch_icpp(1)%vel(1)": 0.0,
                "patch_icpp(1)%vel(2)": 0.0,
                "patch_icpp(1)%pres": 1.0,
                "patch_icpp(1)%tau_e(1)": 2.2 * G,
                "patch_icpp(1)%tau_e(2)": 0.0,
                "patch_icpp(1)%tau_e(3)": -1.1 * G,
                "patch_icpp(1)%tau_e(4)": -1.1 * G,
                "patch_icpp(1)%alpha_rho(1)": 0.5,
                "patch_icpp(1)%alpha(1)": 0.5,
                "patch_icpp(1)%alpha_rho(2)": 0.5,
                "patch_icpp(1)%alpha(2)": 0.5,
                "patch_icpp(2)%alter_patch(1)": "T",
                "patch_icpp(2)%geometry": 3,
                "patch_icpp(2)%x_centroid": 0.5,
                "patch_icpp(2)%y_centroid": 0.75,
                "patch_icpp(2)%length_x": 1.0,
                "patch_icpp(2)%length_y": 0.5,
                "patch_icpp(2)%vel(1)": 0.5,
                "patch_icpp(2)%vel(2)": 0.0,
                "patch_icpp(2)%pres": 1.5,
                "patch_icpp(2)%tau_e(1)": 2.2 * G,
                "patch_icpp(2)%tau_e(2)": 0.0,
                "patch_icpp(2)%tau_e(3)": -1.1 * G,
                "patch_icpp(2)%tau_e(4)": -1.1 * G,
                "patch_icpp(2)%alpha_rho(1)": 0.25,
                "patch_icpp(2)%alpha(1)": 0.5,
                "patch_icpp(2)%alpha_rho(2)": 0.25,
                "patch_icpp(2)%alpha(2)": 0.5,
            }
            if adc:
                cfg.update({"riemann_hypo_ADC": "T", "ADC_kappa": 1.0})
            return cfg

        for label, adc in [("", False), (" -> ADC", True)]:
            cases.append(
                define_case_f(
                    f"2D -> Axisymmetric -> Hypoelasticity -> HLLD -> Fallback traces{label}",
                    "",
                    mods=make_axisym_fallback_cfg(adc),
                )
            )

        # Uniform-state preservation across a characteristic boundary: the CBC flux
        # rebuild must reproduce HLLD's folded volume-fraction representation
        # (adv_src_mode_none; -/+ K*u_n under alt_soundspeed). The WENO5 path is the
        # one that calls the primitive-to-flux converter at the boundary. Pre-fix,
        # this alt_soundspeed case drifted alpha by O(1e-3) within five steps; the
        # golden pins exact uniformity. A uniform 50/50 mixture makes K large enough
        # for a robust regression. In simulations, HLLD characteristic boundaries
        # are limited to fluid regions; material interfaces must remain away.
        def make_cbc_uniform_cfg(alt_soundspeed):
            nx, ny = 64, 32
            alpha_w = 0.5
            return {
                **edge_common,
                "m": nx - 1,
                "n": ny - 1,
                "t_step_stop": 5,
                "dt": 1.0e-6,
                "time_stepper": 3,
                "weno_order": 5,
                "mapped_weno": "T",
                "alt_soundspeed": alt_soundspeed,
                "num_patches": 1,
                "bc_x%beg": -6,
                "bc_x%end": -6,
                "fluid_pp(1)%gamma": 1.0 / (4.4 - 1.0),
                "fluid_pp(1)%eos": "stiffened_gas",
                "fluid_pp(1)%pi_inf": 4.4 * 6.0e8 / (4.4 - 1.0),
                "fluid_pp(1)%G": 0.0,
                "fluid_pp(2)%gamma": 1.0 / (1.4 - 1.0),
                "fluid_pp(2)%eos": "ideal_gas",
                "fluid_pp(2)%G": 0.0,
                "patch_icpp(1)%geometry": 3,
                "patch_icpp(1)%x_centroid": 0.5,
                "patch_icpp(1)%y_centroid": 0.5,
                "patch_icpp(1)%length_x": 1.0,
                "patch_icpp(1)%length_y": 1.0,
                "patch_icpp(1)%vel(1)": 10.0,
                "patch_icpp(1)%vel(2)": 0.0,
                "patch_icpp(1)%pres": 1.0e5,
                "patch_icpp(1)%tau_e(1)": 0.0,
                "patch_icpp(1)%tau_e(2)": 0.0,
                "patch_icpp(1)%tau_e(3)": 0.0,
                "patch_icpp(1)%alpha_rho(1)": alpha_w * 1000.0,
                "patch_icpp(1)%alpha(1)": alpha_w,
                "patch_icpp(1)%alpha_rho(2)": (1.0 - alpha_w) * 1.2,
                "patch_icpp(1)%alpha(2)": 1.0 - alpha_w,
            }

        cases.append(
            define_case_f(
                "2D -> Hypoelasticity -> HLLD -> CBC uniform preservation -> alt_soundspeed",
                "",
                mods=make_cbc_uniform_cfg("T"),
            )
        )

        # Pins the recommended WENO5-M + RK3 configuration on interior two-patch
        # dynamics (the CBC cases share the discretization but test the boundary).
        weno5_cfg = {
            **make_cbc_uniform_cfg("T"),
            "bc_x%beg": -3,
            "bc_x%end": -3,
            "t_step_stop": 10,
            "num_patches": 2,
            "patch_icpp(2)%alter_patch(1)": "T",
            "patch_icpp(2)%geometry": 3,
            "patch_icpp(2)%x_centroid": 0.75,
            "patch_icpp(2)%y_centroid": 0.5,
            "patch_icpp(2)%length_x": 0.5,
            "patch_icpp(2)%length_y": 1.0,
            "patch_icpp(2)%vel(1)": 10.0,
            "patch_icpp(2)%vel(2)": 0.0,
            "patch_icpp(2)%pres": 2.0e5,
            "patch_icpp(2)%tau_e(1)": 1.0e3,
            "patch_icpp(2)%tau_e(2)": 5.0e2,
            "patch_icpp(2)%tau_e(3)": -1.0e3,
            "patch_icpp(2)%alpha_rho(1)": 0.9 * 1000.0,
            "patch_icpp(2)%alpha(1)": 0.9,
            "patch_icpp(2)%alpha_rho(2)": 0.1 * 1.2,
            "patch_icpp(2)%alpha(2)": 0.1,
            "fluid_pp(1)%G": 1.0e6,
            "fluid_pp(2)%G": 0.0,
        }
        cases.append(
            define_case_f(
                "2D -> Hypoelasticity -> HLLD -> WENO5 RK3",
                "",
                mods=weno5_cfg,
            )
        )

        # IB force and torque with the dual-pass RHS, which updates a fluid cell with the hat-L flux at its right face and the
        # hat-R flux at its left: a body in the pressure jump, fixed and two-way, and a sphere in 3D.
        ib_cfg = {
            **weno5_cfg,
            "ib": "T",
            "num_ibs": 1,
            "ib_state_wrt": "T",
            "ib_force_wrt": "T",
            "patch_ib(1)%geometry": 2,
            "patch_ib(1)%x_centroid": 0.5,
            "patch_ib(1)%y_centroid": 0.5,
            "patch_ib(1)%radius": 0.2,
            "patch_ib(1)%slip": "F",
        }
        ib_3d_cfg = {
            **ib_cfg,
            "m": 27,
            "n": 27,
            "p": 27,
            "t_step_stop": 3,
            "t_step_save": 3,
            "z_domain%beg": 0.0,
            "z_domain%end": 1.0,
            "bc_z%beg": -1,
            "bc_z%end": -1,
            "patch_ib(1)%geometry": 8,
            "patch_ib(1)%z_centroid": 0.5,
            "patch_ib(1)%radius": 0.25,
        }
        for i in (1, 2):
            ib_3d_cfg.update(
                {
                    f"patch_icpp({i})%geometry": 9,
                    f"patch_icpp({i})%z_centroid": 0.5,
                    f"patch_icpp({i})%length_z": 1.0,
                    f"patch_icpp({i})%vel(3)": 0.0,
                    **{f"patch_icpp({i})%tau_e({k})": weno5_cfg.get(f"patch_icpp({i})%tau_e({k})", 0.0) for k in (1, 2, 3)},
                    **{f"patch_icpp({i})%tau_e({k})": 0.0 for k in (4, 5, 6)},
                }
            )
        # A100 (NVHPC) differs from the CPU golden by up to 1.5e-6 in 11 of 2.3e5 stress values near the body, above the default tolerance
        for label, mods, tol in [
            ("2D -> Hypoelasticity -> HLLD -> IBM -> Fixed Circle -> Force", ib_cfg, 1e-5),
            ("2D -> Hypoelasticity -> HLLD -> IBM -> Two-way Circle", {**ib_cfg, "patch_ib(1)%moving_ibm": 2, "patch_ib(1)%mass": 0.1}, 1e-5),
            # with the default TSC and quadratic wall fill, Cray CCE (Frontier, OpenACC) differs from GNU by 1.1e-6 (abs) in a stress
            ("3D -> Hypoelasticity -> HLLD -> IBM -> Fixed Sphere -> Force", ib_3d_cfg, 1e-5),
        ]:
            cases.append(define_case_f(label, "", mods=mods, override_tol=tol))

        # Rigid axial translation in axisymmetric coordinates: every stress rate must
        # vanish identically (the pre-repair operator produced d(tau_xr)/dt = G*U0/r).
        # The golden pins the invariant as a permanent semantic regression.
        rigid_cfg = {
            **edge_common,
            "m": 23,
            "n": 23,
            "t_step_stop": 10,
            "dt": 1.0e-6,
            "cyl_coord": "T",
            "bc_x%beg": -3,
            "bc_x%end": -3,
            "bc_y%beg": -2,
            "bc_y%end": -2,
            "num_patches": 1,
            "fluid_pp(1)%gamma": 1.0 / (4.4 - 1.0),
            "fluid_pp(1)%eos": "stiffened_gas",
            "fluid_pp(1)%pi_inf": 4.4 * 6.0e8 / (4.4 - 1.0),
            "fluid_pp(1)%G": 1.0e6,
            "fluid_pp(2)%gamma": 1.0 / (1.4 - 1.0),
            "fluid_pp(2)%eos": "ideal_gas",
            "fluid_pp(2)%G": 1.0e6,
            "patch_icpp(1)%geometry": 3,
            "patch_icpp(1)%x_centroid": 0.5,
            "patch_icpp(1)%y_centroid": 0.5,
            "patch_icpp(1)%length_x": 1.0,
            "patch_icpp(1)%length_y": 1.0,
            "patch_icpp(1)%vel(1)": 10.0,
            "patch_icpp(1)%vel(2)": 0.0,
            "patch_icpp(1)%pres": 1.0e5,
            "patch_icpp(1)%tau_e(1)": 0.0,
            "patch_icpp(1)%tau_e(2)": 0.0,
            "patch_icpp(1)%tau_e(3)": 0.0,
            "patch_icpp(1)%alpha_rho(1)": 0.5 * 1000.0,
            "patch_icpp(1)%alpha(1)": 0.5,
            "patch_icpp(1)%alpha_rho(2)": 0.5 * 1.2,
            "patch_icpp(1)%alpha(2)": 0.5,
        }
        cases.append(
            define_case_f(
                "2D -> Axisymmetric -> Hypoelasticity -> HLLD -> Rigid axial translation",
                "",
                mods=rigid_cfg,
            )
        )

    def foreach_dimension():
        for dim_info, dim_params in get_dimensions():
            stack.push(f"{len(dim_info[0])}D", dim_params)
            alter_bcs(dim_info)
            alter_grcbc(dim_info)
            alter_weno(dim_info)
            alter_muscl(dim_info)
            alter_num_fluids(dim_info)
            if len(dim_info[0]) == 2:
                alter_2d()
                alter_icpp_airfoil()
            if len(dim_info[0]) == 3:
                alter_3d()
            alter_lag_bubbles(dim_info)
            alter_particles(dim_info)
            alter_ppn(dim_info)
            stack.push("", {"dt": [1e-07, 1e-06, 1e-06][len(dim_info[0]) - 1]})
            alter_acoustic_src(dim_info)
            alter_bubbles(dim_info)
            alter_hypoelasticity(dim_info)
            alter_phasechange(dim_info)
            alter_viscosity(dim_info)
            alter_elliptic_smoothing()
            alter_body_forces(dim_info)
            alter_synthetic_turbulence(dim_info)
            alter_mixlayer_perturb(dim_info)
            alter_bc_patches(dim_info)
            stack.pop()
            stack.pop()

    def foreach_example():
        # Each example runs about 50 steps or fewer. Fixed dt: a step cap, default 50; 2D pTg phase change costs ~5 ms per cell
        # and step (see alter_phasechange). CFL mode stops on physical time, which the step cap never reaches; these decks took
        # 1800 to 6800 steps, so they run the fraction of t_stop that takes about 50.
        example_steps = {"2D_phasechange_bubble": 10}
        example_t_stop = {"2D_herschel_bulkley_poiseuille_nn": 0.01, "2D_ibm_reacting_surface": 0.04, "2D_poiseuille_thickening_nn": 0.03, "2D_richtmyer_meshkov": 0.01}
        for path in os.listdir(common.MFC_EXAMPLE_DIRPATH):
            if path == "scaling":
                continue

            # # List of all example cases that will be skipped during testing
            cases_to_skip = [
                "2D_ibm_cfl_dt",
                # Full-length demonstration runs (800 x 240, 1 to 2 ms); IB injection is tested on 2D_ibm_liquid_injector
                "2D_ibm_cavity_flameholder",
                "2D_ibm_cavity_injectors",
                "2D_ibm_cavity_sidewall_ports",
                # Mass-budget check run by hand (mass_budget.py); ib_flux_wall is tested on 2D_ibm_reacting_surface
                "2D_ibm_wall_mass_budget",
                # Gas-only carbon mechanism: its simulation binary is used by no other test, and thermal_bc = 3 is tested on 2D_ibm_reacting_surface
                "2D_ibm_lumped_wall",
                "1D_sodHypo",
                "2D_viscous",
                "2D_laplace_pressure_jump",
                "2D_bubbly_steady_shock",
                "2D_advection",
                # Order-of-accuracy study run by hand (check_smooth.py); its file IC (hcid = 170) is written per grid
                "1D_smooth_wave_order",
                "2D_hardcoded_ic",
                # Analytic initial conditions need their own build; the suite covers the projection's gravity
                "2D_rising_bubble_projection",
                "2D_rising_bubble_expansion",
                "2D_rayleigh_benard_projection",
                # Analytic initial conditions need their own build, and the 25-cell cap leaves the orifice patch under two cells
                "2D_gas_injection_projection",
                # The 25-cell cap leaves the inflow patch under one cell, so the suite would run a box of gas at rest
                "2D_jet_projection",
                # File-based IC (hcid=273/274/371) sized to the full grid; the Example
                # suite's m/n/p cap breaks it. Covered by the Chemistry golden tests.
                "2D_reacting_mixing_layer",
                # Registered below at its own size (the 25-cell cap does not fit the 32-cell gap); Nu = 7.541 is checked by check_nu.py.
                "2D_thermal_channel",
                "2D_spatial_reacting_mixing_layer",
                "3D_reacting_mixing_layer",
                "2D_ibm_multiphase",
                "2D_acoustic_broadband",
                "1D_inert_shocktube",
                "1D_reactive_shocktube",
                "1D_reactive_shocktube_adaptive",
                "2D_detonation_cell",
                "2D_ibm_steady_shock",
                "3D_performance_test",
                "3D_ibm_stl_ellipsoid",
                "3D_sphbubcollapse",
                "2D_ibm_stl_wedge",
                "3D_ibm_stl_pyramid",
                "3D_ibm_bowshock",
                "3D_turb_mixing",
                "2D_mixing_artificial_Ma",
                "2D_lagrange_bubblescreen",
                "3D_lagrange_bubblescreen",
                "2D_triple_point",
                "1D_shuosher_analytical",
                "1D_titarevtorro_analytical",
                "2D_acoustic_pulse_analytical",
                "2D_isentropicvortex_analytical",
                "1D_euler_convergence",
                "1D_advection_convergence",
                "1D_sod_convergence",
                "2D_advection_convergence",
                "3D_advection_convergence",
                "2D_hypo_shear_contact",  # exercised by the convergence suite
                "1D_mg_acoustic",  # exercised by the convergence suite
                "1D_mg_impact",  # exercised by the convergence suite
                "1D_isentropic_release",  # exercised by the convergence suite
                "2D_zero_circ_vortex_analytical",
                "3D_TaylorGreenVortex_analytical",
                # An analytic initial condition (a patch_icpp expression) is codegen'd into a
                # per-case case.fpp, so every such example costs its own full MFC compile --
                # about an hour of device link on amdflang. No example that enters the suite may
                # have one; the convergence and *_analytical examples above are skipped for the
                # same reason. The conduction physics is covered by the Conduction suite cases,
                # whose patches are all numeric.
                "1D_conduction_convergence",
                "2D_axisym_conduction_convergence",
                "2D_jet_in_crossflow",  # analytic tanh inflow profile
                "3D_cyl_azimuthal_conduction_convergence",
                # Its initial state is written by run_mms.py between pre_process and simulation. Regression cover: 3D -> Cylindrical ->
                # Viscous -> Azimuthal (3D), 2D -> Axisymmetric -> Viscous -> Radial (2D), and the Cylindrical Species Diffusion cases
                "3D_cyl_viscous_mms",
                "3D_IGR_TaylorGreenVortex_nvidia",
                "2D_backward_facing_step",
                "2D_forward_facing_step",
                "1D_convergence",
                "3D_IGR_33jet",
                "1D_multispecies_diffusion",
                "2D_ibm_stl_MFCCharacter",
                # Its analytic particle_cloud pdf is codegen'd into case.fpp, costing a full pre_process compile.
                "2D_ibm_particle_cloud_pdf",
                "1D_qbmm",  # formatted I/O field overflow on gfortran 12
                "2D_moving_lag_bubs",  # adap_dt hangs on reduced grid
                "3D_moving_lag_bubbles",  # adap_dt hangs on reduced grid
                "2D_premixed_landau_insta",
                "1D_flamelet",
                "2D_premixed_flame_vortex",
                "2D_Thermal_Flatplate",  # formatted I/O field overflow on gfortran 12
                "2D_hypo_hlld",  # acoustic demo case, not a regression test
                "3D_hypo_hlld",  # acoustic demo case, not a regression test
                "2D_axisym_hypo_hlld",  # acoustic demo case, not a regression test
                "2D_lagrange_rising_bubble",
                "2D_lagrange_in_crossflow",
                "2D_particle_periodic_collision",  # contact starts at step ~507; verified by its analyze.py instead
                # Non-Newtonian validation cases whose cfl_adap_dt run is viscous-CFL limited
                # by a large mu_max: even on the downsized grid the step count to reach t_stop
                # is too large for the CI smoke suite. The faster NN examples remain tested.
                "2D_poiseuille_nn",
                "2D_bingham_poiseuille_nn",
                # The CI grid cap (~25x25) thins this case's immersed-boundary wall slabs
                # to ~2 cells, an under-resolved IB whose body-forced dead-fluid dynamics
                # is platform-marginal (CPU goldens fail on most GPU lanes). The fast
                # "Non-Newtonian -> IBM" suite case covers IBM+NN portably at 1e-12.
                "2D_ibm_poiseuille_nn",
                # Registered in the Face Bound cases at a size that reaches the collapse
                "2D_vacuum_collapse",
                # Synthetic turbulence now uses a deterministic (compiler-independent) PRNG,
                # but the 50-step forced run with a moving airfoil IB is FP-sensitive enough
                # that Intel's aggressive FP model (FMA/fast trig) diverges from the golden on
                # one variable past the 1e-3 Example tolerance, while all other lanes pass.
                # The forcing physics is correct; the golden is just cross-compiler-marginal.
                "2D_synthetic_turbulence",
                # Chaotic stiff collisional case: fields diverge across compilers, so the golden is not portable.
                "3D_mibm_periodic_collision",
                # The violently stiff 3D bubble collapse amplifies compiler/arch floating-point
                # differences past the 1e-3 Example tolerance under the always-pTg phase-change
                # solver (a Newton equilibrium solve per cavitating cell, replacing the old
                # shortcut). CI's own value is compiler-version-dependent -- nvhpc 24.5 and 26.1
                # disagree by ~1.1e-3 (> tol) -- so no single golden passes every lane regardless
                # of where it is generated. The 2D bubble and all 18 phase-change unit tests remain
                # portable and CPU/GPU machine-zero; only this stiff 3D collapse is non-portable.
                "3D_phasechange_bubble",
                # An AMR block needs >= buff_size cells inside the domain, which the capped 25x25 grid cannot hold;
                # covered by amr_golden_tests.
                "1D_amr_reactive_shocktube",
                "2D_amr_droplet",
                "2D_amr_blast_multilevel",
                "2D_amr_ibm_cylinder",
                "3D_amr_blast",
                "1D_amr_sod",
                "2D_amr_conservation",
                # Registered in amr_golden_tests at their own sizes (validation examples)
                "2D_amr_isentropic_vortex",
                "3D_amr_sedov",
                # A long validation run (Cd and St over many shedding periods); the same AMR+IB path is in amr_golden_tests.
                "2D_amr_cylinder_wake",
                # A weak-scaling benchmark sized at 200^3 coarse cells per rank.
                "3D_amr_blast_lattice",
                # An accuracy-against-cost study run to t = 0.08 on up to 512^3 cells.
                "3D_amr_sedov_cost",
                # A 300-sphere cloud on 2N x N x N cells, sized for several GPUs.
                "3D_amr_ibm_sphere_cloud",
                # Finite-rate propellant flame: the flame-front position after 50 steps is set by
                # accumulated stiff-kinetics roundoff, so it drifts past the 1e-3 Example tolerance
                # across compilers (nvhpc 25.11 golden vs 24.3/GNU/Intel/CCE/AMD disagree by ~1-5e-3).
                # No single golden is portable -- same class as the other flame examples above. The
                # reactive_burn detonation golden tests remain portable (machine-zero across lanes).
                "1D_propellant_flame",
                # Same finite-rate-flame non-portability as 1D_propellant_flame above: the diffusion
                # flame over the fuel slab is set by accumulated stiff-kinetics roundoff, so by step 50
                # the transverse momentum drifts past the 1e-3 Example tolerance across compilers
                # (nvhpc passes; Intel and CCE disagree by ~2e-3 absolute). No single golden is portable.
                "2D_hybrid_slab",
                # The Example suite caps the grid at 25 cells per direction, which puts this case's 5-percent-chord
                # plate at a third of a cell: the body occupies no cells at all and the golden is a uniform field
                # that no code change can perturb. The same kinematics are covered meaningfully by the
                # "IBM -> Prescribed Kinematics -> Pitch Ramp" case below, whose plate is four cells thick.
                "3D_ibm_pitchup_plate",
                # A grid-resolution study; the Example suite's 25-cell cap removes the resolution it measures.
                "2D_ibm_thin_plate_force",
                # The bug it shows needs two consecutive runs in one directory; a single Example run cannot see it.
                "2D_probe_rerun",
                # Needs its 16 x 2 x 2 rank topology; the Example suite runs it on one rank and a shrunken grid.
                "3D_ibm_neighborhood_radius",
                # A resolution-dependent validation case; the airfoil patch is already covered by 2D_ibm_airfoil.
                "2D_ibm_airfoil_surface_pressure",
                # Same airfoil deck; second-order IB velocities are covered by "Circle -> second order vel".
                "2D_ibm_second_order_airfoil",
                # Same as 3D_ibm_pitchup_plate above: the 25-cell cap shrinks the grid until the body is
                # thinner than a cell, no cell passes the interior test, ib_markers is identically zero and
                # the golden is the immersed boundary's own absence. Measured body width at the capped grid:
                #   2D_ibm_viscous_drag_over_cylinder  0.87 cells   (circle D = 1.0, dx = 1.15)
                #   2D_ibm_ellipse                     1.73 cells   (Lx = 4e-4, dx = 2.3e-4)
                #   2D_ibm_stl_test                    0.04 cells   (STL D = 0.1, dx = 2.31)
                #   3D_ibm_stl_test                    0.11 cells   (STL D = 0.1, dx = 0.92)
                # Even the 1.73- and 0.87-cell bodies mark nothing: the interior test samples cell centres,
                # and no centre lands inside a body that small. Each deck is correct at its own resolution,
                # so what the cap produces is not a smaller version of the case but a different one, and
                # skipping is the same remedy already applied to 3D_ibm_pitchup_plate. Only the Example
                # registration goes; "3D -> IBM -> STL" still runs 3D_ibm_stl_test at full resolution. Its
                # 2D counterpart is dead for the same reason at its own grid -- see issue #1928. The
                # cylinder and ellipse decks have no suite counterpart and are now untested in CI.
                "2D_ibm_viscous_drag_over_cylinder",
                "2D_ibm_ellipse",
                "2D_ibm_stl_test",
                "3D_ibm_stl_test",
                # Registered below at the resolution where the hot-wall NaN appears; the 25-cell cap would not reach it.
                "3D_ibm_hot_rod",
                # Registered below with its own arguments: the 50-step cap would stop it before the ignition
                "1D_h2_air_ignition",
                # Docs-only: 165 thousand steps at the coarsest grid, and it writes its Cantera profile into IC/ at run time
                "1D_h2_air_flame_speed",
                # Registered below at their own sizes: the 25-cell cap would move the body by a fraction of a cell
                "2D_mibm_constant_acceleration",
                "3D_mibm_wall_collision",
                # Registered below at their own sizes (12 cells per radius, 8 cells across the gap): the 25-cell cap would change the wall resolution they test
                "2D_ibm_taylor_couette",
                "2D_ibm_plane_poiseuille",
                # Registered below at 12 cells per radius: at the 25-cell cap the gap holds about 4 cells
                "2D_ibm_conduction_annulus",
                # The annulus deck again, for its order study (order_study.py); the annulus registration covers it
                "2D_ibm_accuracy_limits",
                # Registered below at 16 cells per diameter, where the body is resolved
                "2D_ibm_cylinder_drag_nu",
                # Registered below at their own sizes: the 25-cell cap would leave the bodies unresolved (12 cylinders need about 96 cells)
                "2D_ibm_periodic_array",
                "2D_ibm_shock_curtain",
                # Registered below with its own sizes: the 25-cell cap and 50 steps would stop them before the physics
                "1D_cj_detonation",
                "2D_flame_vortex_pair",
                "nD_ibm_carbon_burn",
                # Docs-only: pre_process writes a uniform state and ic3d.py overwrites the restart file, so a one-command run cannot start it
                "3D_flame_vortex_ring",
                # Registered below at their own sizes: the 25-cell, 50-step cap leaves the erf front a fraction of a cell, the
                # cylinder under a cell, and the heat transient too short to absorb anything
                "1D_diffusion_verification",
                "2D_ibm_slip_cylinder",
                "2D_ibm_cold_wall_transient",
                # Registered below at 24 cells per diameter (the moving body crosses cells), 6 (sphere) and 16 (stand-off)
                "2D_ibm_moving_mass_budget",
                "3D_ibm_sphere_drag_nu",
                "2D_ibm_cylinder_standoff",
            ]
            if path in cases_to_skip:
                continue
            name = f"{path.split('_')[0]} -> Example -> {'_'.join(path.split('_')[1:])}"
            case_path = os.path.join(common.MFC_EXAMPLE_DIRPATH, path, "case.py")
            if not os.path.isfile(case_path):
                continue

            # bound as defaults now: the functor runs after the loop
            def modify_example_case(case: dict, steps: int = example_steps.get(path, 50), t_frac: float = example_t_stop.get(path, 1.0)):
                case["parallel_io"] = "F"
                case["file_per_process"] = "F"
                # Lagrangian Silo output needs parallel_io and is written by post_process, which this suite does not run
                if case.get("lag_db_wrt") == "T":
                    case["lag_db_wrt"] = "F"
                # Particle examples run in CFL mode; cap the physical time so the reduced grid takes tens of steps, not thousands
                if case.get("particles_lagrange") == "T" and "t_stop" in case:
                    case["t_stop"] = min(case["t_stop"], 5.0e-5)
                    case["t_save"] = case["t_stop"]
                elif t_frac < 1.0:
                    case["t_stop"] *= t_frac
                    case["t_save"] = case["t_stop"]
                if "t_step_stop" in case and case["t_step_stop"] >= 50:
                    case["t_step_start"] = 0
                    case["t_step_stop"] = steps
                    case["t_step_save"] = case["t_step_stop"]

                if case.get("recon_type") == 2:
                    for k in ("weno_order", "weno_eps", "wenoz_q", "teno_CT"):
                        case[k] = None

                case_size = case["m"] * max(case["n"], 1) * max(case["p"], 1)
                if case_size > 25 * 25:
                    if case["n"] == 0 and case["p"] == 0:
                        case["m"] = 25 * 25
                    elif case["p"] == 0:
                        case["m"] = 25
                        case["n"] = 25
                    elif case_size > 25 * 25 * 25:
                        case["m"] = 25
                        case["n"] = 25
                        case["p"] = 25

            cases.append(define_case_f(name, case_path, [], {}, functor=modify_example_case))

    def chemistry_cases():
        common_mods = {"t_step_stop": Nt, "t_step_save": Nt}
        for ndim in range(1, 4):
            cases.append(define_case_f(f"{ndim}D -> Chemistry -> Perfect Reactor", "examples/nD_perfect_reactor/case.py", ["--ndim", str(ndim)], mods=common_mods))

        # Operator-split, sub-stepped reaction integration (chem_params%reaction_substeps > 0): the
        # autoigniting reactor exercises the split path that keeps stiff mechanisms stable.
        cases.append(
            define_case_f(
                "1D -> Chemistry -> Perfect Reactor -> Sub-stepped Reactions",
                "examples/nD_perfect_reactor/case.py",
                ["--ndim", "1"],
                mods={**common_mods, "chem_params%reaction_substeps": 10},
            )
        )
        # The same reactor with a static block (np=2: across the rank seam): the state is uniform, so level 0 must match the run above
        # to round-off, which holds only if each block reacts before the fold (s_amr_split_fine)
        amr_reactor = {"amr": "T", "amr_block_beg(1)": 8, "amr_block_end(1)": 17, "amr_regrid_int": 0}
        for ppn, label, sub in ((1, "AMR", {}), (2, "AMR -> 2 MPI Ranks", {}), (1, "AMR -> amr_subcycle", {"amr_subcycle": "T"})):
            cases.append(
                define_case_f(
                    f"1D -> Chemistry -> Perfect Reactor -> Sub-stepped Reactions -> {label}",
                    "examples/nD_perfect_reactor/case.py",
                    ["--ndim", "1"],
                    ppn=ppn,
                    mods={**common_mods, "chem_params%reaction_substeps": 10, **amr_reactor, **sub, **({"amr_max_grid_size": 64} if ppn == 1 else {})},
                )
            )

        # Constant-volume H2/air ignition (T0 = 1200 K) through the ignition and into the burnt state with the split integrator; the
        # uniform box has no fluxes, so the run is smooth and does not amplify cross-compiler round-off. compare_cantera.py checks the
        # ignition delay and T(t) against a Cantera reactor. Golden: GNU 13 double; NVHPC 25.11 (A100) agrees to 2e-12, NVHPC 25.5
        # differs by up to 1e-3 relative in minor species (issue 2181); skipped on NVHPC < 25.11 GPU builds (test.py).
        cases.append(define_case_f("1D -> Chemistry -> H2-Air Ignition -> Split Reactions", "examples/1D_h2_air_ignition/case.py", ["--T0", "1200", "--dt", "2e-8", "--tend", "1e-4", "--nsaves", "5"]))

        # Front formation of a 1D detonation in 2H2 + O2 + 7Ar (100 kPa): a driver slug of equilibrium products initiates a wave that
        # couples within 300 steps (200 cells, 2.5 per induction length, the front 3 mm from the wall). check_cj.py measures the front
        # speed against the equilibrium CJ solution on long runs; this is the regression guard for the split reaction integrator at the
        # front. Golden: GNU 13 (CPU, double). Largest relative difference from it: 2e-6 on NVHPC 25.11 (A100), 1.5e-7 on NVHPC 25.11
        # (CPU); NVHPC 25.5 (A100) differs by 2e-2 (known chemistry difference, issue 2181; skipped there, see test.py).
        cases.append(
            define_case_f(
                "1D -> Chemistry -> CJ Detonation -> Front Formation",
                "examples/1D_cj_detonation/case.py",
                ["--ppi", "2.5", "--L", "0.0061", "--steps", "300", "--nsave", "1"],
                mods={"parallel_io": "F"},
                override_tol=1e-5,
            )
        )

        # Premixed H2/air flame hit by a vortex pair on 64 x 64 cells (hcid 274 initial condition written to IC/ by case.py), 100 fixed
        # steps with the characteristic outflow (bc_x%end = -8, GRCBC). GNU 13 golden; NVHPC 25.11 (A100) agrees to 1e-12, NVHPC 25.11
        # (CPU) differs by 3e-7 relative; NVHPC 25.5 (A100) by 1e-3 in a minor species (issue 2181; skipped there, see test.py).
        cases.append(
            define_case_f(
                "2D -> Chemistry -> Flame Vortex Pair", "examples/2D_flame_vortex_pair/case.py", ["--N", "64"], mods={"parallel_io": "F", "t_step_stop": 100, "t_step_save": 100}, override_tol=3e-6
            )
        )

        # Burning carbon cylinder in quiescent hot air (ib_flux_wall, isothermal wall, CO flame) at 12 cells per diameter, 5e-7 s: the
        # 1D radial reference of compare_burn_rate.py checks the burn rate on long runs. GNU 12.3 golden (per-species ghost mirror
        # weight); an A100 (NVHPC 25.11) agrees to 8e-9. The earlier golden spread 4e-7 (NVHPC 25.11, A100) and 6e-7 (NVHPC 25.11, CPU).
        cases.append(
            define_case_f(
                "2D -> Chemistry -> IBM Carbon Cylinder -> Burn Rate",
                "examples/nD_ibm_carbon_burn/case.py",
                ["--cells_per_D", "12"],
                mods={"parallel_io": "F", "t_stop": 5.0e-7, "t_save": 5.0e-7},
                override_tol=3e-6,
            )
        )
        # Species diffusion and heat conduction against the erfc solution of a step, and the transport-limited dt on a one-cell temperature
        # spike. check_diffusion.py validates the physics; the goldens are regression guards. Golden: GNU 13 double on the AMD host CPU of
        # an MI300A node. An A100 (NVHPC 25.11 and 25.5) agrees to 4e-11 and a GNU 13 build on an Intel Ice Lake CPU to 4e-11, so 1e-6 is the
        # usual start for a checker-validated golden until CI shows the spread of the GitHub runners. Chemistry cases are skipped in the
        # single-precision lane.
        for name, args in (
            ("Species Erf", ["--mode", "erf_species"]),
            ("Heat Erf", ["--mode", "erf_heat"]),
            ("Unity-Lewis Transport-Limited dt", ["--mode", "stab", "--tm", "2"]),
        ):
            cases.append(define_case_f(f"1D -> Chemistry -> Diffusion Verification -> {name}", "examples/1D_diffusion_verification/case.py", args, override_tol=1e-6))

        # Mean gas temperature source in the periodic reactor: a constant heat source, and the controller that holds a bulk T.
        for name, thermo in (("Heat Source", {"mean_qdot": 1.0e9}), ("Temperature Controller", {"mean_temp": 1250.0, "mean_temp_gain": 0.5})):
            cases.append(define_case_f(f"1D -> Chemistry -> Perfect Reactor -> Thermostat -> {name}", "examples/nD_perfect_reactor/case.py", ["--ndim", "1"], mods={**common_mods, **thermo}))
        # A static block over the uniform reactor: level 0 must match the run above to round-off
        cases.append(
            define_case_f(
                "1D -> Chemistry -> Perfect Reactor -> Thermostat -> Temperature Controller -> AMR",
                "examples/nD_perfect_reactor/case.py",
                ["--ndim", "1"],
                mods={**common_mods, "mean_temp": 1250.0, "mean_temp_gain": 0.5, "amr": "T", "amr_block_beg(1)": 8, "amr_block_end(1)": 17, "amr_regrid_int": 0, "amr_max_grid_size": 64},
            )
        )

        # Chemistry AMR: reactive H2/O2/AR shocktube, static 2:1 block; ppn=2 puts the block across the rank seam,
        # which needs the temperature-ghost exchange for the fine cons->prim Newton guess.
        amr_chem_mods = {
            "m": 48,
            "t_step_start": 0,
            "t_step_stop": 20,
            "t_step_save": 20,
            "amr": "T",
            "amr_block_beg(1)": 16,
            "amr_block_end(1)": 31,
            "amr_regrid_int": 0,
            "chem_params%reaction_substeps": 0,  # the example's sub-stepping is not what these tests cover
        }
        # np=1 pins a non-tiling cap (batched advance); np=2 keeps the derived cap, tiling the block to the rank extent.
        for ppn, label in ((1, "Reactive Shocktube AMR"), (2, "Reactive Shocktube AMR -> 2 MPI Ranks")):
            cases.append(
                define_case_f(
                    f"1D -> Chemistry -> {label}",
                    "examples/1D_reactive_shocktube/case.py",
                    [],
                    ppn=ppn,
                    mods={**amr_chem_mods, "amr_max_grid_size": 64} if ppn == 1 else amr_chem_mods,
                    override_tol=10 ** (-8),
                )
            )

        # Subcycled: the blocks substep the reacting front at dt/2 between time-blended coarse ghosts
        cases.append(
            define_case_f(
                "1D -> Chemistry -> Reactive Shocktube AMR -> amr_subcycle",
                "examples/1D_reactive_shocktube/case.py",
                [],
                mods={**amr_chem_mods, "amr_max_grid_size": 64, "amr_subcycle": "T"},
                override_tol=10 ** (-8),
            )
        )

        # amr_tag_var = 6: the block starts away from the diaphragm (cell 24) and regrids onto its temperature jump.
        cases.append(
            define_case_f(
                "1D -> Chemistry -> Reactive Shocktube AMR -> Tag Temperature",
                "examples/1D_reactive_shocktube/case.py",
                [],
                mods={**amr_chem_mods, "amr_block_beg(1)": 4, "amr_block_end(1)": 11, "amr_regrid_int": 2, "amr_buf": 2, "amr_tag_var": 6, "amr_max_grid_size": 64},
                override_tol=10 ** (-8),
            )
        )

        # amr_tag_var = 4: the same regrid onto the pressure jump (s_compute_pressure's reacting branch); np=2 splits it
        for ppn, label in ((1, "Tag Pressure"), (2, "Tag Pressure -> 2 MPI Ranks")):
            cases.append(
                define_case_f(
                    f"1D -> Chemistry -> Reactive Shocktube AMR -> {label}",
                    "examples/1D_reactive_shocktube/case.py",
                    [],
                    ppn=ppn,
                    mods={**amr_chem_mods, "amr_block_beg(1)": 4, "amr_block_end(1)": 11, "amr_regrid_int": 2, "amr_buf": 2, "amr_tag_var": 4, "amr_max_grid_size": 64 if ppn == 1 else 16},
                    override_tol=10 ** (-8),
                )
            )

        # ./mfc.sh amr_check on the same block: 48 cells put the diaphragm on a coarse face (cell 24), inside the block. One
        # step, so the core (7 cells from the block edges) is the two cells at the diaphragm. -j 4 is for the chemistry build.
        chk = ConvergenceSpec(runner=run_amr_check, case_path="examples/1D_reactive_shocktube/case.py", expected_order=0.0, tol=1.0e-8)
        chk.params = {**amr_chem_mods, "m": 47, "amr_max_grid_size": 64}
        chk.extra_args = ["--", "-j", "4"]
        cases.append(define_convergence_case("Convergence -> amr_check -> 1D -> chemistry", chk))

        # Chemistry diffusion AMR: species/energy diffusion flux reflux; at np=2 the block boundary is also a rank seam.
        for ppn, label in ((1, "Species Diffusion"), (2, "Species Diffusion -> 2 MPI Ranks")):
            cases.append(
                define_case_f(
                    f"1D -> Chemistry -> Reactive Shocktube AMR -> {label}",
                    "examples/1D_reactive_shocktube/case.py",
                    [],
                    ppn=ppn,
                    mods={**amr_chem_mods, "chem_params%diffusion": "T", **({"amr_max_grid_size": 64} if ppn == 1 else {})},
                    override_tol=10 ** (-8),
                )
            )

        for riemann_solver, gamma_method in itertools.product([1, 2], [1, 2]):
            cases.append(
                define_case_f(
                    f"1D -> Chemistry -> Inert Shocktube -> Riemann Solver {riemann_solver} -> Gamma Method {gamma_method}",
                    "examples/1D_inert_shocktube/case.py",
                    mods={**common_mods, "riemann_solver": riemann_solver, "chem_params%gamma_method": gamma_method, "weno_order": 3, "mapped_weno": "F", "mp_weno": "F"},
                    override_tol=10 ** (-10),
                )
            )

        # The reacting Roe sound speed - the chemistry average state, c_sum_Yi_Phi, and the
        # c = sqrt(c_c - (gamma - 1)*(vel_sum - H)) branch of s_compute_speed_of_sound_avg - is
        # reached only with avg_state = 1 AND wave_speeds = 2. Every other chemistry case sets
        # wave_speeds = 1, so nothing else covers it. HLLC must pass the real wave_speeds, not a literal 0.
        cases.append(
            define_case_f(
                "1D -> Chemistry -> Inert Shocktube -> Reacting Roe Average",
                "examples/1D_inert_shocktube/case.py",
                mods={**common_mods, "riemann_solver": 1, "avg_state": 1, "wave_speeds": 2, "weno_order": 3, "mapped_weno": "F", "mp_weno": "F"},
                override_tol=10 ** (-10),
            )
        )
        cases.append(
            define_case_f(
                "1D -> Chemistry -> Inert Shocktube -> Reacting Roe Average -> HLLC",
                "examples/1D_inert_shocktube/case.py",
                mods={**common_mods, "riemann_solver": 2, "avg_state": 1, "wave_speeds": 2, "weno_order": 3, "mapped_weno": "F", "mp_weno": "F"},
                override_tol=10 ** (-10),
            )
        )

        # The slip wall (-5) and the subsonic outflows (-9, -10) used to leave the species L entries uninitialized.
        for bc_end in [-9, -10]:
            cases.append(
                define_case_f(
                    f"1D -> Chemistry -> Inert Shocktube -> bc=-5 -> bc={bc_end}",
                    "examples/1D_inert_shocktube/case.py",
                    mods={**common_mods, "m": 99, "bc_x%beg": -5, "bc_x%end": bc_end, "chem_params%reactions": "F"},
                    override_tol=10 ** (-10),
                )
            )

        # Left state holds only Ar, so the H2/O2 jump at the contact and shock starts from Y = 0: unlimited WENO5
        # undershoots it, which the species-bounds limiter must prevent.
        species_bounds_mods = {
            **common_mods,
            "riemann_solver": 2,
            "mp_weno": "F",
            **{f"patch_icpp(1)%Y({i})": 0.0 for i in range(1, 11)},
            "patch_icpp(1)%Y(9)": 1.0,
        }
        muscl_mods = {"recon_type": 2, "muscl_order": 2, "muscl_lim": 1, "weno_order": None, "weno_eps": None, "wenoz_q": None, "teno_CT": None, "mapped_weno": None, "mp_weno": None}
        for name, extra in [("Species Bounds", {}), ("Species Bounds MUSCL", muscl_mods)]:
            cases.append(
                define_case_f(
                    f"1D -> Chemistry -> Inert Shocktube -> {name}",
                    "examples/1D_inert_shocktube/case.py",
                    mods={**species_bounds_mods, **extra},
                    # The limiter switches on a threshold, so compilers differ by up to ~6e-7 (rel) across CI lanes
                    override_tol=10 ** (-5),
                )
            )

        # 1D -> Chemistry -> Flamelet: temporarily removed from the suite. The stiff flamelet
        # integration is the most FP-sensitive chemistry case; on the Frontier CCE OpenMP-offload
        # backend it diverges from the single-reference golden by ~1e-9 (rel) -- compiler
        # FMA-contraction noise, not a physics difference (every other backend matches to <1e-10,
        # the pinned override_tol). Surfaced by the Riemann device-helper refactor (#1572). Re-enable
        # once goldens are regenerated per-backend or the tolerance model gains backend awareness.
        # cases.append(define_case_f("1D -> Chemistry -> Flamelet", "examples/1D_flamelet/case.py", mods={"t_step_stop": 1, "t_step_save": 1}, override_tol=10 ** (-10)))

        # Both reacting mixing-layer goldens drift across compiler/arch: on the temporal
        # case, a GCC-15 arm64 build (the macOS CI lane's architecture) diverges from the
        # GNU-13-Linux golden by up to 6.65e-8 (rel) on a momentum component after 50 stiff
        # chemistry steps, so the 1e-12 default is not portable. 1e-6 clears that with margin
        # (and headroom for the other compiler lanes) while still catching real regressions,
        # which shift these fields by far more. The spatial case adds bf_spatial_support's
        # Fourier forcing but stays in the same band on this short run.
        cases.append(
            define_case_f(
                "2D -> Chemistry -> Reacting Mixing Layer",
                "examples/2D_reacting_mixing_layer/case.py",
                ["--scale", "0.1"],  # cold (non-reacting) profile by default; see case.py
                mods=common_mods,
                override_tol=10 ** (-6),
            )
        )

        # 3D_reacting_mixing_layer is not tested: its sandiego.yaml mechanism forces a second
        # chemistry build of every target, which takes too long to compile.

        cases.append(
            define_case_f(
                "2D -> Chemistry -> Spatial Reacting Mixing Layer",
                "examples/2D_spatial_reacting_mixing_layer/case.py",
                ["--scale", "0.1"],  # cold (non-reacting) profile by default; see case.py
                mods=common_mods,
                override_tol=10 ** (-6),
            )
        )

        stack.push(
            "1D -> Chemistry -> Dual Isothermal Wall Gradient",
            {
                "m": 49,
                "n": 0,  # 1D case
                "p": 0,
                "dt": 8.0e-08,
                "num_patches": 1,
                "num_fluids": 1,
                "x_domain%beg": 0.0,
                "x_domain%end": 0.05,
                "bc_x%beg": -16,  # Left Isothermal Wall
                "bc_x%end": -16,  # Right Isothermal Wall
                "bc_x%isothermal_in": "T",
                "bc_x%Twall_in": 600.0,
                "bc_x%isothermal_out": "T",
                "bc_x%Twall_out": 900.0,
                "weno_order": 5,
                "weno_eps": 1e-16,
                "mapped_weno": "T",
                "mp_weno": "T",
                "riemann_solver": 2,
                "wave_speeds": 1,
                "avg_state": 2,
                "time_stepper": 3,
                "chemistry": "T",
                "chem_params%diffusion": "T",
                "chem_params%reactions": "F",
                "chem_wrt_T": "T",
                "cantera_file": "h2o2.yaml",
                "viscous": "T",
                "fluid_pp(1)%gamma": 1.0e00 / (1.4e00 - 1.0e00),
                "fluid_pp(1)%eos": "ideal_gas",
                "fluid_pp(1)%Re(1)": 100000,
                "patch_icpp(1)%geometry": 1,
                "patch_icpp(1)%hcid": 191,
                "patch_icpp(1)%x_centroid": 0.025,
                "patch_icpp(1)%length_x": 0.05,
                "patch_icpp(1)%vel(1)": 0.0,
                "patch_icpp(1)%pres": 101325.0,
                "patch_icpp(1)%alpha(1)": 1.0,
                "patch_icpp(1)%Y(1)": 1.0,
                "t_step_start": 0,
                "t_step_stop": 1000,
                "t_step_save": 1000,
            },
        )

        cases.append(define_case_d(stack, "", {}, override_tol=10 ** (-10)))

        # A 10 um domain, where the H2 diffusion limit is ~3x tighter than the acoustic one
        cases.append(
            define_case_d(
                stack,
                "Transport-Limited dt",
                {
                    "x_domain%end": 1.0e-5,
                    "patch_icpp(1)%x_centroid": 5.0e-6,
                    "patch_icpp(1)%length_x": 1.0e-5,
                    "cfl_adap_dt": "T",
                    "cfl_target": 0.5,
                    "n_start": 0,
                    "t_save": 7.0e-10,
                    "t_stop": 7.0e-10,
                    "chem_params%transport_dt": "T",
                },
                override_tol=10 ** (-10),
            )
        )

        stack.pop()

        stack.push(
            "2D -> Chemistry -> Isothermal Wall",
            {
                "m": 49,
                "n": 49,
                "dt": 4.0e-08,
                "num_patches": 1,
                "num_fluids": 1,
                "x_domain%beg": 0.0,
                "x_domain%end": 0.05,
                "y_domain%beg": 0.0,
                "y_domain%end": 0.05,
                "bc_x%beg": -3,
                "bc_x%end": -3,
                "bc_y%beg": -16,
                "bc_y%end": -3,
                "bc_y%isothermal_in": "T",
                "bc_y%Twall_in": 600.0,
                "weno_order": 5,
                "weno_eps": 1e-16,
                "mapped_weno": "T",
                "mp_weno": "T",
                "riemann_solver": 2,
                "wave_speeds": 1,
                "avg_state": 2,
                "time_stepper": 3,
                "chemistry": "T",
                "chem_params%diffusion": "T",
                "chem_params%reactions": "F",
                "chem_wrt_T": "T",
                "cantera_file": "h2o2.yaml",
                "viscous": "T",
                "fluid_pp(1)%gamma": 1.0e00 / (1.4e00 - 1.0e00),
                "fluid_pp(1)%eos": "ideal_gas",
                "fluid_pp(1)%Re(1)": 100000,
                "patch_icpp(1)%geometry": 3,
                "patch_icpp(1)%hcid": 291,
                "patch_icpp(1)%x_centroid": 0.025,
                "patch_icpp(1)%y_centroid": 0.025,
                "patch_icpp(1)%length_x": 0.05,
                "patch_icpp(1)%length_y": 0.05,
                "patch_icpp(1)%vel(1)": 0.0,
                "patch_icpp(1)%vel(2)": 0.0,
                "patch_icpp(1)%pres": 101325.0,
                "patch_icpp(1)%alpha(1)": 1.0,
                "patch_icpp(1)%Y(1)": 1.0,
                "t_step_start": 0,
                "t_step_stop": 50,
                "t_step_save": 50,
            },
        )
        cases.append(define_case_d(stack, "", {}, override_tol=10 ** (-10)))
        stack.pop()

        stack.push(
            "1D -> Chemistry -> MultiComponent Diffusion",
            {
                "m": 200,
                "dt": 0.1e-06,
                "num_patches": 1,
                "num_fluids": 1,
                "x_domain%beg": 0.0,
                "x_domain%end": 0.05,
                "bc_x%beg": -1,
                "bc_x%end": -1,
                "weno_order": 5,
                "weno_eps": 1e-16,
                "weno_avg": "F",
                "mapped_weno": "T",
                "mp_weno": "T",
                "weno_Re_flux": "F",
                "riemann_solver": 2,
                "wave_speeds": 1,
                "avg_state": 1,
                "chemistry": "T",
                "chem_params%diffusion": "T",
                "chem_params%reactions": "F",
                "chem_wrt_T": "T",
                "patch_icpp(1)%geometry": 1,
                "patch_icpp(1)%hcid": 182,
                "patch_icpp(1)%x_centroid": 0.05 / 2,
                "patch_icpp(1)%length_x": 0.05,
                "patch_icpp(1)%vel(1)": "0",
                "patch_icpp(1)%pres": 1.01325e5,
                "patch_icpp(1)%alpha(1)": 1,
                "fluid_pp(1)%gamma": 1.0e00 / (1.9326e00 - 1.0e00),
                "fluid_pp(1)%eos": "ideal_gas",
                "cantera_file": "h2o2.yaml",
                "t_step_start": 0,
                "t_step_stop": 50,
                "t_step_save": 50,
            },
        )
        cases.append(define_case_d(stack, "", {}, override_tol=10 ** (-10)))

        stack.pop()

        # Cylindrical species diffusion (#1910): the radial geometric term and the axis cell (2D axisymmetric), the theta face gradient
        # and divergence (3D), both transport models. An H2-rich block off the axis, at rest; in 3D the cuboid (Cartesian test
        # coordinates) covers an off-centre (r, theta) wedge.
        cyl_chem = {
            "num_patches": 2,
            "num_fluids": 1,
            "dt": 2.0e-9,
            "t_step_start": 0,
            "t_step_stop": 20,
            "t_step_save": 20,
            "cyl_coord": "T",
            "x_domain%beg": 0.0,
            "x_domain%end": 1.0e-3,
            "y_domain%beg": 0.0,
            "y_domain%end": 1.0e-3,
            "bc_x%beg": -3,
            "bc_x%end": -3,
            "bc_y%end": -3,
            "weno_order": 5,
            "weno_eps": 1e-16,
            "mapped_weno": "T",
            "riemann_solver": 2,
            "wave_speeds": 1,
            "avg_state": 2,
            "time_stepper": 3,
            "chemistry": "T",
            "chem_params%diffusion": "T",
            "chem_params%reactions": "F",
            "cantera_file": "h2o2.yaml",
            "fluid_pp(1)%gamma": 1.0e00 / (1.4e00 - 1.0e00),
            "fluid_pp(1)%eos": "ideal_gas",
            **{f"patch_icpp({i})%{q}": v for i in (1, 2) for q, v in (("pres", 101325.0), ("alpha(1)", 1.0), ("vel(1)", 0.0), ("vel(2)", 0.0))},
            "patch_icpp(1)%alpha_rho(1)": 1.0,
            "patch_icpp(1)%Y(1)": 0.02,
            "patch_icpp(1)%Y(4)": 0.22,
            "patch_icpp(1)%Y(10)": 0.76,
            "patch_icpp(2)%alter_patch(1)": "T",
            "patch_icpp(2)%alpha_rho(1)": 0.9,
            "patch_icpp(2)%Y(1)": 0.05,
            "patch_icpp(2)%Y(4)": 0.22,
            "patch_icpp(2)%Y(10)": 0.73,
            "patch_icpp(2)%x_centroid": 0.47e-3,
            "patch_icpp(2)%length_x": 0.5e-3,
            "patch_icpp(2)%y_centroid": 0.37e-3,
            "patch_icpp(2)%length_y": 0.4e-3,
        }
        cyl_2d = {
            "m": 24,
            "n": 24,
            "p": 0,
            "bc_y%beg": -2,
            "patch_icpp(1)%geometry": 3,
            "patch_icpp(1)%x_centroid": 0.5e-3,
            "patch_icpp(1)%y_centroid": 0.5e-3,
            "patch_icpp(1)%length_x": 1.0e-3,
            "patch_icpp(1)%length_y": 1.0e-3,
            "patch_icpp(2)%geometry": 3,
        }
        cyl_3d = {
            "m": 25,
            "n": 25,
            "p": 25,
            "bc_y%beg": -14,
            "bc_z%beg": -1,
            "bc_z%end": -1,
            "z_domain%beg": 0.0,
            "z_domain%end": 2.0 * 3.141592653589793,
            "patch_icpp(1)%geometry": 10,
            "patch_icpp(1)%x_centroid": 0.5e-3,
            "patch_icpp(1)%y_centroid": 0.0,
            "patch_icpp(1)%z_centroid": 0.0,
            "patch_icpp(1)%length_x": 1.0e-3,
            "patch_icpp(1)%radius": 2.0e-3,
            "patch_icpp(1)%vel(3)": 0.0,
            "patch_icpp(2)%vel(3)": 0.0,
            "patch_icpp(2)%geometry": 9,
            "patch_icpp(2)%z_centroid": 0.13e-3,
            "patch_icpp(2)%length_z": 0.5e-3,
        }
        stack.push("Cylindrical Species Diffusion", cyl_chem)
        cases.append(define_case_d(stack, "2D Axisymmetric", cyl_2d, override_tol=10 ** (-10)))
        cases.append(define_case_d(stack, "3D Cylindrical", cyl_3d, override_tol=10 ** (-10)))
        cases.append(define_case_d(stack, "3D Cylindrical -> Unity Lewis", {**cyl_3d, "chem_params%transport_model": 2}, override_tol=10 ** (-10)))
        # With viscosity the axis cell's energy takes the species-diffusion face flux beside the cell-centred stress (#2513); the
        # H2-rich block fills the axis ring only
        visc = {"viscous": "T", "fluid_pp(1)%Re(1)": 5.0e4, "patch_icpp(2)%y_centroid": 0.0, "patch_icpp(2)%length_y": 0.06e-3}
        cases.append(define_case_d(stack, "2D Axisymmetric -> Viscous", {**cyl_2d, **visc, "m": 25, "n": 25}, override_tol=10 ** (-10)))
        cases.append(define_case_d(stack, "3D Cylindrical -> Viscous", {**cyl_3d, **visc, "patch_icpp(2)%z_centroid": 0.0, "patch_icpp(2)%length_z": 0.06e-3}, override_tol=10 ** (-10)))
        # Radial flow: each solver's species rows take the same -rho Y v/r geometric source as the density row
        radial = {f"patch_icpp({i})%vel(2)": 10.0 for i in (1, 2)}
        for solver, rs in (("HLLC", 2), ("HLL", 1), ("LF", 5)):
            cases.append(define_case_d(stack, f"2D Axisymmetric -> Radial Flow -> {solver}", {**cyl_2d, **radial, "riemann_solver": rs}, override_tol=10 ** (-10)))
        stack.pop()

    foreach_dimension()

    mhd_cases()
    hypo_example_cases()

    foreach_example()

    chemistry_cases()

    def reactive_burn_cases():
        # Condensed-phase programmed burn (m_reactive_burn): a uniform two-fluid stiffened-gas
        # reactant above the ignition pressure, so the burn source converts reactant (fluid 1)
        # to product (fluid 2) and releases energy through the qv difference. Uniform IC isolates
        # the source term (no shock/gradient) for a stable, reproducible golden; it also exercises
        # the reactive_burn precondition checks (num_fluids=2, shared EOS, qv(1) > qv(2)).
        stack.push(
            "1D -> Reactive Burn -> Condensed Programmed Detonation",
            {
                "m": 99,
                "n": 0,
                "p": 0,
                "dt": 1.0e-9,
                "num_patches": 1,
                "num_fluids": 2,
                "model_eqns": 2,
                "x_domain%beg": 0.0,
                "x_domain%end": 0.005,
                "bc_x%beg": -3,
                "bc_x%end": -3,
                "weno_order": 5,
                "weno_eps": 1e-16,
                "mapped_weno": "F",
                "mp_weno": "F",
                "riemann_solver": 2,
                "wave_speeds": 1,
                "avg_state": 2,
                "time_stepper": 3,
                "reactive_burn": "T",
                "rburn%k": 1.0e7,
                "rburn%pign": 1.0e9,
                "rburn%pref": 2.0e9,
                "rburn%n": 1.0,
                "fluid_pp(1)%gamma": 1.0e00 / (3.0e00 - 1.0e00),
                "fluid_pp(1)%eos": "stiffened_gas",
                "fluid_pp(1)%pi_inf": 9.0e8,
                "fluid_pp(1)%qv": 4.0e6,
                "fluid_pp(2)%gamma": 1.0e00 / (3.0e00 - 1.0e00),
                "fluid_pp(2)%eos": "stiffened_gas",
                "fluid_pp(2)%pi_inf": 9.0e8,
                "fluid_pp(2)%qv": 0.0,
                "patch_icpp(1)%geometry": 1,
                "patch_icpp(1)%x_centroid": 0.0025,
                "patch_icpp(1)%length_x": 0.005,
                # Uniform advection velocity: the field stays spatially uniform (sub-cell drift over
                # 40 steps), so the source term is still isolated, but the momentum output is now a
                # well-resolved O(1e5) quantity instead of near-zero roundoff -- otherwise the golden
                # compares ~0 momentum at 1e-12 tolerance, which is not portable across recompiles/backends.
                "patch_icpp(1)%vel(1)": 100.0,
                "patch_icpp(1)%pres": 2.0e9,
                "patch_icpp(1)%alpha_rho(1)": 1900.0 * 0.95,
                "patch_icpp(1)%alpha_rho(2)": 1900.0 * 0.05,
                "patch_icpp(1)%alpha(1)": 0.95,
                "patch_icpp(1)%alpha(2)": 0.05,
                "t_step_start": 0,
                "t_step_stop": 40,
                "t_step_save": 40,
            },
        )
        cases.append(define_case_d(stack, "", {}))
        # the burn source is part of the shared RHS, so a fine block burns at the same rate as the base grid
        cases.append(define_case_d(stack, "AMR", {"amr": "T", "amr_block_beg(1)": 30, "amr_block_end(1)": 69, "amr_regrid_int": 0, "amr_max_grid_size": 64, "mpp_lim": "T"}))
        # A Mie-Gruneisen reactant burning to JWL products: the two families share qv as the energy zero, and the
        # Arrhenius factor reads the reactant temperature from its own reference curve.
        mg_to_jwl = {
            "fluid_pp(1)%eos": "mie_gruneisen",
            "fluid_pp(1)%gamma": None,
            "fluid_pp(1)%pi_inf": None,
            "fluid_pp(1)%mg_rho0": 1900.0,
            "fluid_pp(1)%mg_c0": 2500.0,
            "fluid_pp(1)%mg_s": 1.5,
            "fluid_pp(1)%mg_gruneisen": 1.0,
            "fluid_pp(2)%eos": "jwl",
            "fluid_pp(2)%gamma": None,
            "fluid_pp(2)%pi_inf": None,
            "fluid_pp(2)%jwl_a": 3.0e10,
            "fluid_pp(2)%jwl_b": 2.0e9,
            "fluid_pp(2)%jwl_r1": 4.15,
            "fluid_pp(2)%jwl_r2": 0.95,
            "fluid_pp(2)%jwl_omega": 0.3,
            "fluid_pp(2)%jwl_rho0": 1900.0,
            "fluid_pp(1)%mg_t0": 300.0,
            "fluid_pp(2)%jwl_t0": 300.0,
        }
        # Same burn on the 6-equation model (model_eqns=3): the reactant->product qv release
        # must manifest through the qv-consistent phasic-pressure relaxation. Guards that the
        # 5-eq source term is correct on the 6-eq model and that the qv threading holds up.
        stack.push("6eq", {"model_eqns": 3})
        cases.append(define_case_d(stack, "", {}))
        stack.pop()
        # Arrhenius temperature-driven rate: rburn%ta > 0 multiplies the rate by exp(-rburn%ta/T_r),
        # with T_r the reactant phasic temperature (needs cv > 0). rburn%ta/cv are chosen so the
        # factor is O(0.4) at the IC temperature -- exercises the branch instead of leaving it ~1.
        stack.push("Arrhenius", {"rburn%ta": 500.0, "fluid_pp(1)%cv": 1500.0, "fluid_pp(2)%cv": 1500.0})
        cases.append(define_case_d(stack, "", {}))
        cases.append(define_case_d(stack, "eos=mie_gruneisen -> jwl", mg_to_jwl))
        stack.pop()
        # Operator-split burn (rburn%substeps > 0): the source is integrated per cell after the flow
        # update rather than entering the flow RHS, so the reaction time scale is decoupled from the
        # acoustic CFL. Nothing else reaches s_reactive_burn_substep. Run on 2 ranks because substeps
        # is the one integer among the rburn members: a broadcast emitted with the real kind leaves
        # rank 1 sub-stepping a garbage count, which a single-rank golden cannot see.
        stack.push("substeps", {"rburn%substeps": 10})
        cases.append(define_case_d(stack, "", {}, ppn=2))
        # the fine block takes the split burn too, before the fold (the field is uniform: level 0 matches the run without a block)
        burn_amr = {"amr": "T", "amr_block_beg(1)": 30, "amr_block_end(1)": 69, "amr_regrid_int": 0, "amr_max_grid_size": 64, "mpp_lim": "T"}
        cases.append(define_case_d(stack, "AMR", burn_amr))
        cases.append(define_case_d(stack, "AMR -> amr_subcycle", {**burn_amr, "amr_subcycle": "T"}))
        stack.pop()
        # Same burn on 2 MPI ranks: the rburn parameters must be broadcast to non-root ranks, or
        # rank 1's half of the domain burns with the sentinel default and diverges. The single-rank
        # goldens cannot catch a broken rburn broadcast; this one does.
        stack.push("2 ranks", {})
        cases.append(define_case_d(stack, "", {}, ppn=2))
        stack.pop()
        stack.pop()

    reactive_burn_cases()

    def ibm_burn_rate_cases():
        """Vieille's-law pressure-coupled IB burn rate (patch_ib%burn_rate_exp/pref).

        The ibm_burning_grain/ibm_flameholder Example goldens cover surface injection
        (v_blow, inj_species) but both leave burn_rate_exp at 0, so the pressure-coupled
        scaling v_blow*(p/pref)^n has no golden. This registers the same example with the
        coupling on, at reduced resolution to stay cheap.
        """
        cases.append(
            define_case_f(
                "2D -> IBM -> Vieille Burn Rate",
                "examples/2D_ibm_burning_grain/case.py",
                ["--burn_exp", "0.5"],
                mods={"m": 25, "n": 25, "t_step_stop": 50, "t_step_save": 50, "parallel_io": "F"},
                functor=_ib_off_grid,
                # The grain is off the grid's mirror lines by (_OFF_X, _OFF_Y) cells. GNU 12.3, Intel 2024.2, NVHPC 25.11 (CPU) and an
                # A100 agree to 5e-13 and a 1e-12 nudge of the centre moves it by 2e-11, so 1e-9 (the 1e-3 hid a stale golden, 2e-7 off).
                # Single precision differs from it by up to 3.2e-4 in the force history (GNU 12.3), so 3e-3 there.
                override_tol=1e-9,
                override_tol_single=3e-3,
            )
        )

        # TSC image points (ib_ip_interp = 2) on an injecting body: its own ghost cells hold the injected state and must not be
        # sampled, which put the near-wall H2 at ~0.15 kg/m^3 instead of ~0.04 kg/m^3.
        cases.append(
            define_case_f(
                "2D -> IBM -> Injecting Body -> ib_ip_interp=2",
                "examples/2D_ibm_burning_grain/case.py",
                mods={"m": 25, "n": 25, "t_step_stop": 50, "t_step_save": 50, "parallel_io": "F", "ib_ip_interp": 2},
                functor=_ib_off_grid,
                override_tol=1e-8,  # spread 5e-13, nudge sensitivity 6e-10
                override_tol_single=3e-3,  # single precision: 2.6e-4 in the force history (GNU 12.3)
            )
        )

        # The ignition kernel next to the injecting grain is too stiff for the explicit RK3 reaction source at the flow dt of a coarse
        # grid (dt * |lambda_max| ~ 6 to 26 at 1500 to 2000 K). The Example integrates the reactions by operator splitting; without
        # it (chem_params%reaction_substeps = 0) this case aborts with VCFL = Inf at step ~35. A 1500 K oxidizer ignites at once, so
        # the 60 steps cover the ignition and stay short of the point past which GPU vendors drift apart (~step 80 from 1200 K).
        cases.append(
            define_case_f(
                "2D -> Chemistry -> IBM -> Injecting Body -> Coarse Ignition",
                "examples/2D_ibm_burning_grain/case.py",
                ["--res", "0.2", "--T0", "1500"],
                mods={"dt": 3.84e-7, "t_step_stop": 60, "t_step_save": 60, "parallel_io": "F"},
                functor=_ib_off_grid,
                # Off the grid: centred on a cell-centre line a 1e-12 nudge moved the result by 0.34; now by 1e-9 (spread 4e-11)
                override_tol=1e-8,
            )
        )

    ibm_burn_rate_cases()

    # Near-vacuum collapse (#2469): unlimited WENO5 goes NaN when the converging gas reaches the disc centre; face_bound = 2 carries
    # it through. Each runs past the collapse on a 40^2 grid.
    for fluids, model in [(1, "5eq"), (2, "5eq"), (2, "6eq")]:
        cases.append(
            define_case_f(
                f"2D -> Face Bound -> Vacuum Collapse -> {fluids} fluid(s) -> {model}",
                "examples/2D_vacuum_collapse/case.py",
                args=["-N", "40", "--fluids", str(fluids), "--model", model, "--t-end", "0.09", "--saves", "1"],
                mods={"parallel_io": "F"},
            )
        )

    # A hot-wall finite cylinder goes NaN near its caps from step ~245 without face_bound (WENO face temperature past T_surface_max).
    # Run only 6 steps of a 4500 K wall in a tilted stream: face_bound already limits faces there (the state differs from face_bound = 0
    # by ~2e-4) and the field is still smooth, so compilers agree to ~2e-13 (override_tol 1e-9 leaves margin for Intel and Cray). The 300-step run is chaotic at the cap rims (gfortran
    # differs from NVHPC by up to 24% there), and with an axis-aligned stream CPU and GPU differ by ~1e-4 in the transverse momentum.
    cases.append(
        define_case_f(
            "3D -> Chemistry -> IBM -> Hot Rod -> Face Bound",
            "examples/3D_ibm_hot_rod/case.py",
            args=["--cells_per_D", "7", "--steps", "6", "--Twall", "4500", "--tilt", "0.2"],
            mods={"parallel_io": "F"},
            override_tol=1e-9,
        )
    )

    # Re 20 cylinder at Mach 0.2 (16 cells per diameter, 192 x 128 cells, 200 fixed steps, not steady): the face-flux force and heat
    # histories (ib_forces.dat, ib_heat.dat) are in the golden. The checker script validates the physics; the golden is a regression guard.
    # Golden: GNU 13 double on an x86 CPU. An AMD MI300A (OpenMP offload) run differs from it by up to 5e-5 (min of absolute and relative
    # error; the y-momentum near zero and ib_heat.dat are the largest, the fields otherwise 3e-6), so 5e-4 is ten times that spread.
    cases.append(define_case_f("2D -> Chemistry -> IBM -> Cylinder Drag Nu", "examples/2D_ibm_cylinder_drag_nu/case.py", args=["--tw_ratio", "1.1"], mods={"parallel_io": "F"}, override_tol=5e-4))

    # Fixed random array of 12 no-slip cylinders (phi 0.2, Re_m 20, 96 x 96 cells, 200 steps) held at a bulk mass flux by the
    # mean_mflux controller, on 2 ranks (one seam through the bodies). The flow is far from steady: the golden is a regression
    # guard for the periodic bodies, the controller and the force record; check_array.py validates the physics offline. Golden: GNU 13 double,
    # 2 ranks (x86 CPU). An NVIDIA A100 (NVHPC 25.11 and 25.5, both ranks on one GPU or on two) differs by 1.1e-10 (min of absolute and relative
    # error), so 1e-6 is four orders above the spread; a chemistry test, so the single-precision lane skips it.
    cases.append(define_case_f("2D -> Chemistry -> IBM -> Periodic Array", "examples/2D_ibm_periodic_array/case.py", ppn=2, override_tol=1e-6))
    # Ms 1.66 shock entering a curtain of 12 fixed no-slip cylinders (inviscid, 240 x 96 cells, 300 steps: the shock is inside the curtain).
    # Golden: GNU 13 double (x86 CPU). An NVIDIA A100 (NVHPC 25.11 and 25.5) differs by 1.4e-8, so 1e-6 is about 70 times the spread. Skipped in
    # the single-precision lane (see test.py).
    cases.append(define_case_f("2D -> IBM -> Shock Curtain", "examples/2D_ibm_shock_curtain/case.py", override_tol=1e-6))
    # Fixed slip cylinder in a fully periodic box (uniform Mach 0.5 flow, 8 cells per R, 100 steps, default ib_mass_relax: no return for a
    # fixed body), so the gas mass drifts: check_slip.py reads it from the saves. Skipped in the single-precision lane (see test.py).
    # Golden: GNU 13 double on the AMD host CPU of an MI300A node. An A100 (NVHPC 25.11 and 25.5) differs from it by up to 1.4e-7 and a GNU
    # build on an Intel Ice Lake CPU by 1.0e-7, so 1e-6 is seven times the larger. The ib_mass_relax = 1 case is not registered: on an A100
    # the relaxation-only path does nothing in this periodic box (page validation_slip_walls); "IBM -> Fixed Circle -> Slip ->
    # ib_mass_relax" covers the option on CPU and does not discriminate on a GPU.
    cases.append(define_case_f("2D -> IBM -> Slip Cylinder -> Mass Budget", "examples/2D_ibm_slip_cylinder/case.py", override_tol=1e-6))

    # Cold cylinder in quiescent 1500 K air with the sub-grid wall conduction column (12 cells per R, to 0.03 R^2/alpha, 99 steps): the heat
    # the body takes (ib_heat.dat) is in the golden; check_heat.py compares it with a body-fitted 1D reference. Golden: GNU 13 double on the
    # AMD host CPU of an MI300A node. The CPU builds that once differed by 2e-2 (Intel Ice Lake GNU, NVHPC CPU) picked the column-top
    # probe's interpolant on round-off (issue 2443, fixed in s_tsc_weights); an NVHPC 25.11 CPU build now agrees to 2e-8 and an A100 to
    # 1.4e-8, so 1e-6 keeps a factor 50.
    cases.append(define_case_f("2D -> Chemistry -> IBM -> Cold Wall Transient -> Wall Column", "examples/2D_ibm_cold_wall_transient/case.py", override_tol=1e-6))
    # Moving circle in a closed periodic box (examples/2D_ibm_moving_mass_budget): the gas mass it creates with the solver-default
    # ib_mass_relax (30 for a moving body), and its viscous isothermal twin (cold wall, Re 40). 24 cells per diameter, 100 steps (a
    # quarter of a diameter of travel), TSC image points. GNU 12.3, Intel 2024.2, NVHPC 25.11 (CPU) and an A100 agree to 5e-12 on the
    # inviscid case and a 1e-12 nudge of the centre moves it by 4e-12, so 1e-9. The example's start offset used to put the centre on a
    # cell-centre line at some Runge-Kutta stages, where the inverse-distance stencil is chosen by round-off (#2419). The checker
    # script holds the physics. Skipped in the single-precision lane (see test.py).
    # The cold-wall twin is viscous: the HLLC viscous work takes the central tangential velocity at its wall faces (#2453), so an A100
    # and GNU 13 agree on it to 2e-11.
    cases.append(define_case_f("2D -> IBM -> Moving Circle -> Mass Budget", "examples/2D_ibm_moving_mass_budget/case.py", args=["--ip_interp", "2"], mods={"parallel_io": "F"}, override_tol=1e-9))
    cases.append(
        define_case_f(
            "2D -> IBM -> Moving Circle -> Mass Budget -> Cold Wall",
            "examples/2D_ibm_moving_mass_budget/case.py",
            args=["--Re", "40", "--Twall", "0.9", "--ip_interp", "2"],
            mods={"parallel_io": "F"},
            # GNU 12.3 and NVHPC 25.11 (Quadro RTX 6000) agreed to 2e-11 with the default TSC and quadratic wall fill
            override_tol=1e-9,
        )
    )

    # Sphere at Re 20, Mach 0.2, 6 cells per diameter (25 x 25 x 25 cells, 30 fixed steps, not steady): a smoke-level body that runs the
    # 3D face-flux force and heat (ib_forces.dat, ib_heat.dat) in the golden. The table runs of the example are at 12 cells per diameter.
    # Golden: GNU 13 double on an x86 CPU. An NVIDIA A100 (NVHPC 25.11 and 25.5, OpenACC) differs from it by up to 3e-4 (min of absolute and
    # relative error, in the y-momentum, which is near zero), so 3e-3 is ten times that spread; the CPU compilers agree to 1e-11 on
    # the other IBM goldens of this family. Chemistry tests are skipped in the single-precision lane.
    cases.append(define_case_f("3D -> Chemistry -> IBM -> Sphere Drag Nu", "examples/3D_ibm_sphere_drag_nu/case.py", args=["--tw_ratio", "1.1"], mods={"parallel_io": "F"}, override_tol=3e-3))

    # Mach 2 bow shock of a cylinder, 16 cells per diameter, 150 fixed steps (before the shock has settled).
    cases.append(define_case_f("2D -> IBM -> Bow Shock Standoff", "examples/2D_ibm_cylinder_standoff/case.py", mods={"parallel_io": "F"}, override_tol=1e-6))

    # Exact kinematics of a two-way body: a circle under a body force moves as g t^2 / 2 while the gas falls with it. First-order
    # reconstruction keeps the run free of WENO weights, which amplify round-off. The golden holds the ib_forces.dat history
    # (velocity and centroid) and the cons fields. Regenerate it whenever a default in the moving-body numerics changes (the first
    # golden went stale when ib_mass_relax became the default for moving bodies, and every CI lane then differed from it by the same
    # 3.6e-5). Against a golden generated on the current master, GNU, Intel, NVHPC and macOS CI lanes agree to 1e-13 absolute on the
    # fields and 5e-9 relative on ib_forces entries, so 1e-6 is two to three orders above the observed spread and still fails a wrong
    # stage weight (a 1e-3 position error). The checker script validates the physics; the golden is a regression guard. Skipped in the
    # single-precision lane (see test.py).
    cases.append(define_case_f("2D -> IBM -> Moving Circle -> Constant Acceleration", "examples/2D_mibm_constant_acceleration/case.py", mods={"parallel_io": "F"}, override_tol=1e-6))

    # Soft-sphere wall collision (collision_model = 1) in air at 1e5 Pa: a normal impact at e = 0.8 and a 50 degree impact that slides.
    # The contact begins half a step into a step so no compiler can move it by one. The sticking regime is left to check_collision.py:
    # where the contact point stops sliding, the friction direction is the sign of a velocity that goes to zero, so the rebound depends
    # on round-off. Against goldens generated on the current master, the CI lanes agree to 1e-14 absolute on the fields and 5e-9
    # relative on the contact force (1e-9 on tiny entries), so 1e-6 leaves two orders of margin and still fails a one-step shift of the
    # contact (order 1e-2). Regenerate the goldens whenever a default in the moving-body numerics changes.
    # Reflective: the 50 degree impact against a symmetry face, which is frictionless, so mu = 0.092 leaves v_t unchanged.
    for label, args in (("Normal", []), ("Sliding Friction", ["--angle", "50", "--e", "0.98", "--mu", "0.092"]), ("Reflective", ["--wall-bc", "-2", "--angle", "50", "--e", "0.98", "--mu", "0.092"])):
        cases.append(define_case_f(f"3D -> IBM -> Wall Collision -> {label}", "examples/3D_mibm_wall_collision/case.py", args=args, mods={"parallel_io": "F"}, override_tol=1e-6))

    # Wall-normal ghost velocity (ib_wall_order = 2) at viscous no-slip walls whose exact solutions are known: a rotating inner circle with
    # an STL outer ring (Taylor-Couette, 100 steps: the reldebug lanes take minutes per 100 steps) and two flat rectangle walls (plane
    # Poiseuille, 300 steps). Both run at their CI size, far from steady state, and save only the last step, so the golden is a regression
    # guard on the cons fields and the ib_forces.dat history; the accuracy against the exact solutions is measured by check_couette.py and
    # check_poiseuille.py (see the Validation page). Order 1 is covered by the ib_wall_order=1 variants above. The annulus has a
    # rotating inner wall: its golden changes with the wall-point velocity fix (#2383, merged: a rotating body's ghost-cell wall velocity
    # evaluated at the wall point, not the ghost point; this golden has it); the channel golden does not. Against double-precision
    # goldens (GNU, CPU), the GNU, Intel, NVHPC and macOS CI lanes differ by at most 1e-13 absolute and an A100 (NVHPC 25.11) by 1e-14,
    # so override_tol = 1e-10. The earlier 1e-4 covered an annulus golden generated in single precision, not a CPU/GPU gap. The annulus runs
    # inverse-distance image points (--ip_interp 1) with the solver-default compact viscous gradient.
    cases.append(define_case_f("2D -> IBM -> Taylor-Couette -> ib_wall_order=2", "examples/2D_ibm_taylor_couette/case.py", args=["--steps", "100"], mods={"t_step_save": 100}, override_tol=1e-10))
    cases.append(define_case_f("2D -> IBM -> Plane Poiseuille -> ib_wall_order=2", "examples/2D_ibm_plane_poiseuille/case.py", mods={"t_step_save": 300}, override_tol=1e-10))

    # Isothermal conduction annulus (inner circle, outer STL ring) against the exact ln(r) profile, with inverse-distance and TSC
    # image points. 12 cells per radius (64 x 64) and 300 steps (about 3 conduction times). The gas starts on the exact profile, so the run
    # stays close to the steady state and the golden is a regression guard; check_annulus.py validates the physics. Golden generated with
    # GNU 13 (CPU, double); AMD MI300A amdflang (GPU) and GNU debug agree to 1e-14 absolute and 1e-11 relative. override_tol = 1e-6 leaves
    # room for the other CPU architectures of the CI lanes (cf. the moving-body tests); the single-precision lane passes against the
    # double golden.
    for label, args in (("Inverse Distance", []), ("TSC", ["--interp", "2"])):
        cases.append(
            define_case_f(f"2D -> IBM -> Conduction Annulus -> {label}", "examples/2D_ibm_conduction_annulus/case.py", args=[*args, "--steps", "300"], mods={"parallel_io": "F"}, override_tol=1e-6)
        )

    # ib_surface_wrt on the reacting-surface Example's mechanism (no new chemistry binary): the per-ghost-point surface records.
    cases.append(
        define_case_f(
            "2D -> Chemistry -> IBM Reacting Surface -> Surface Output",
            "examples/2D_ibm_reacting_surface/case.py",
            mods={"m": 24, "n": 24, "parallel_io": "F", "t_stop": 2.0e-5, "t_save": 2.0e-5, "ib_surface_wrt": "T"},
        )
    )
    # The Example's --bc2 configuration, the one setup that combines a radiating thermal_bc = 2 wall, the initial thermal layer,
    # the Stefan velocity fill, low_Mach = 2 and the thermochemical acoustic CFL, on a coarser grid (6 cells per diameter) for 1e-5 s
    cases.append(
        define_case_f(
            "2D -> Chemistry -> IBM Reacting Surface -> BC2 Radiation",
            "examples/2D_ibm_reacting_surface/case.py",
            args=["--bc2"],
            mods={"m": 47, "n": 35, "parallel_io": "F", "t_stop": 1.0e-5, "t_save": 1.0e-5},
            # Its surface solves converge to about 1e-6 (energy residual); a -O1 gcov build moves the result by up to 1.3e-6
            override_tol=1e-5,
        )
    )
    # The same wall inside a static AMR block (extrapolated inflow: AMR does not take the characteristic one), the body centred so
    # the block stays buff_size = 10 cells inside the domain
    react_amr = {"amr": "T", "amr_regrid_int": 0, "patch_ib(1)%x_centroid": 7.0e-3, **{f"amr_block_{e}({d})": v for d in (1, 2) for e, v in (("beg", 17), ("end", 32))}}
    cases.append(
        define_case_f(
            "2D -> Chemistry -> IBM Reacting Surface -> AMR",
            "examples/2D_ibm_reacting_surface/case.py",
            mods={"m": 48, "n": 48, "parallel_io": "F", "t_stop": 1.0e-5, "t_save": 1.0e-5, "bc_x%beg": -3, "bc_x%grcbc_in": "F", **react_amr},
            override_tol=1e-6,
        )
    )
    # In the block: the energy-balance wall (each block solves it at its own ghosts), the initial thermal layer (evaluated on the
    # block's cells) and ib_flux_wall (each block lays out its own wall fields). 64 cells: on 2 ranks the 16-cell block, across the
    # rank seam, still fits a rank's local grid
    react_amr_mods = {"m": 63, "n": 63, "parallel_io": "F", "t_stop": 1.0e-5, "t_save": 1.0e-5, "bc_x%beg": -3, "bc_x%grcbc_in": "F", **react_amr}
    react_amr_mods.update({"amr_block_beg(1)": 24, "amr_block_end(1)": 39, "amr_block_beg(2)": 20, "amr_block_end(2)": 35})
    energy = {"patch_ib(1)%thermal_bc": 2, "patch_icpp(1)%alpha_rho(1)": 0.2336783034007213, "bc_x%alpha_rho_in(1)": 0.2336783034007213}
    for label, extra in (("Energy Balance", energy), ("Thermal Layer", {"patch_ib(1)%thermal_layer": 1.0e-3}), ("Flux Wall", {"ib_flux_wall": "T"})):
        for ppn in (1, 2):
            cases.append(
                define_case_f(
                    f"2D -> Chemistry -> IBM Reacting Surface -> AMR -> {label}" + (" -> 2 MPI Ranks" if ppn == 2 else ""),
                    "examples/2D_ibm_reacting_surface/case.py",
                    mods={**react_amr_mods, **extra},
                    ppn=ppn,
                    override_tol=1e-6,
                )
            )

    # No registered case for the reacting surface: the ibm_reacting_surface Example is
    # auto-registered from examples/ and covers it, including the species side of the
    # ghost-state limiter (theta_Y ~ 0.006 at ~114k ghost updates). Its carbon mechanism is
    # the suite's second, paid for by retiring sandiego.yaml above -- the Frontier AMD GPU
    # lane links one chemistry binary per mechanism inside a 1h59m walltime, so the budget
    # is a count of mechanisms, and this one displaced a case that did not earn its own.
    #
    # A cold-wall case pinning the *temperature* side (theta_T ~ 0.1) was tried twice and
    # withdrawn: its golden did not survive a change of compiler. Generated under nvhpc
    # 25.11 it missed GNU and every other nvhpc release by ~1e0 relative in energy at
    # t = 2e-5, and still by 1.2e-3 -- past the 1e-3 tolerance -- when shortened to a
    # single step. The obvious explanation is wrong: the thermodynamic fits are no worse
    # conditioned at the 201 K ghost temperature the limiter produces than at 4900 K
    # (both respond ~1e-12 to a 1e-12 nudge), so the divergence is not simply the NASA
    # T_low edge and was not identified. Rather than carry a golden that red-lights every
    # PR, the theta_T branch is left without one. See MFlowCode/MFC#1892: once the surface
    # solver is a module of its own, this is a unit test with no CFD in it.

    # The initial conductive layer (patch_ib%thermal_layer) on the same example and mechanism, at the Example grid cap:
    # delta = D/2 is ~2 cells there, and 2e-5 s is ~16 steps.
    cases.append(
        define_case_f(
            "2D -> Chemistry -> IBM Reacting Surface -> Thermal Layer",
            "examples/2D_ibm_reacting_surface/case.py",
            mods={"m": 24, "n": 24, "parallel_io": "F", "t_stop": 2.0e-5, "t_save": 2.0e-5, "patch_ib(1)%thermal_layer": 1.0e-3},
            # the golden keeps seven decimals: one last-digit flip on a value near 750 is 1.3e-10 (seen with Intel)
            override_tol=1e-9,
        )
    )

    # The sub-grid wall conduction column (patch_ib%wall_column) on an inert isothermal cylinder in the same example: the column's
    # wall flux, its time-step limit (wall_column_dt_frac) and its heat booking (ib_heat_wrt).
    wall_column = {
        "m": 24,
        "n": 24,
        "parallel_io": "F",
        "t_stop": 2.0e-5,
        "t_save": 2.0e-5,
        "patch_ib(1)%surface_reaction": 0,
        "patch_ib(1)%wall_column": "T",
        "ib_heat_wrt": "T",
    }
    # 1e-4: the golden was generated with nvhpc on an A100. The amdflang MI300A run differs from it by up to 4e-8 relative in the
    # energy and 1e-7 absolute in a mole fraction, and the Intel CPU run by 2e-6 relative in a conservative variable (1.2e-6 in
    # another, 1.2e-6 absolute in a 7e-5 mole fraction): the column's implicit solves and the time-step limit pass roundoff on.
    cases.append(define_case_f("2D -> Chemistry -> IBM Reacting Surface -> Wall Column", "examples/2D_ibm_reacting_surface/case.py", mods=wall_column, override_tol=1e-4))
    # 1e-3: with the limit binding, the end state follows the step sequence to first order (a 0.1 % change of wall_column_dt_frac moves
    # a momentum entry by 1.6e-3). Against the nvhpc A100 golden, a CCE CPU run agrees to 1.5e-10 relative, but the Intel (ifx) release
    # CPU run differs by up to 1.5e-4 absolute (7.7e-4 relative at a near-zero entry); the Intel reldebug run passes at 1e-4.
    cases.append(
        define_case_f(
            "2D -> Chemistry -> IBM Reacting Surface -> Wall Column -> Time-Step Limit",
            "examples/2D_ibm_reacting_surface/case.py",
            mods={**wall_column, "wall_column_dt_frac": 1.0e-3},
            override_tol=1e-3,
        )
    )

    # ib_flux_wall (with its surface records) on the same example and mechanism: the wall faces carry the surface solve's species,
    # mass and energy fluxes. 1e-7: the GitHub ubuntu GNU lane differs from the Phoenix GNU 12.3 golden by 4e-9 relative.
    cases.append(
        define_case_f(
            "2D -> Chemistry -> IBM Reacting Surface -> Flux Wall",
            "examples/2D_ibm_reacting_surface/case.py",
            mods={"m": 24, "n": 24, "parallel_io": "F", "t_stop": 2.0e-5, "t_save": 2.0e-5, "ib_flux_wall": "T", "ib_surface_wrt": "T"},
            override_tol=1e-7,
        )
    )

    # The same on a 48 x 48 grid: a species the cell holds almost none of (OH) and the wall barely consumes starved the whole wall
    # from step ~27 (the burn rate fell 12 % by 2e-5 s) before it stopped setting the positivity factor. The 1e-6 band covers the
    # single-precision output of the other vendor.
    cases.append(
        define_case_f(
            "2D -> Chemistry -> IBM Reacting Surface -> Flux Wall -> Trace Species",
            "examples/2D_ibm_reacting_surface/case.py",
            mods={"m": 48, "n": 48, "parallel_io": "F", "t_stop": 2.0e-5, "t_save": 2.0e-5, "ib_flux_wall": "T", "ib_surface_wrt": "T"},
            override_tol=1e-6,
        )
    )

    # Inert flux wall: the same cylinder with surface_reaction = 0 under ib_flux_wall. Its wall faces carry no mass or species,
    # only conduction, pressure and viscous stresses, in the freestream flow and in a closed periodic box (examples/2D_ibm_wall_mass_budget).
    cases.append(
        define_case_f(
            "2D -> Chemistry -> IBM Inert Surface -> Flux Wall",
            "examples/2D_ibm_reacting_surface/case.py",
            mods={"m": 24, "n": 24, "parallel_io": "F", "t_stop": 2.0e-5, "t_save": 2.0e-5, "patch_ib(1)%surface_reaction": 0, "ib_flux_wall": "T"},
            override_tol=1e-6,
        )
    )
    # Slip wall in reacting flow (no ib_slip_ccst: the option is refused with chemistry): the ghost pressure of the wall carries the
    # curvature term and the composition and temperature of the ghost follow it; the test harness asserts 0 <= Y <= 1.
    cases.append(
        define_case_f(
            "2D -> Chemistry -> IBM Inert Surface -> Slip Wall",
            "examples/2D_ibm_reacting_surface/case.py",
            mods={"m": 24, "n": 24, "parallel_io": "F", "t_stop": 2.0e-5, "t_save": 2.0e-5, "patch_ib(1)%surface_reaction": 0, "patch_ib(1)%slip": "T"},
            override_tol=1e-6,
        )
    )
    cases.append(
        define_case_f(
            "2D -> Chemistry -> IBM Inert Surface -> Flux Wall -> Closed Box",
            "examples/2D_ibm_wall_mass_budget/case.py",
            args=["--flux_wall", "--cells_per_D", "12"],
            mods={"parallel_io": "F", "t_stop": 1.0e-5, "t_save": 1.0e-5, "patch_ib(1)%surface_reaction": 0, "ib_surface_wrt": "F"},
            override_tol=1e-6,
        )
    )

    # The reacting-surface cases below solve an iterative surface equation: goldens made on one vendor differ by ~1e-8 on another
    # (measured AMD vs NVIDIA), so they use the 1e-6 band of the other stiff chemistry cases.
    # ib_heat_wrt on the prescribed-temperature surface: the per-body mass loss and fluid heat rate (D/ib_heat.dat) of a body
    # that is not lumped.
    cases.append(
        define_case_f(
            "2D -> Chemistry -> IBM Reacting Surface -> Heat Output",
            "examples/2D_ibm_reacting_surface/case.py",
            mods={"m": 24, "n": 24, "parallel_io": "F", "t_stop": 2.0e-5, "t_save": 2.0e-5, "ib_heat_wrt": "T"},
            override_tol=1e-6,
        )
    )

    # ib_heat_wrt on a prescribed-translating body: the heat in the body frame, with the cells the body sweeps booked at every
    # Runge-Kutta placement (s_add_swept_cells); with ib_mass_relax the same cells also feed the mass bank.
    for label, extra in (("", {}), (" -> ib_mass_relax", {"ib_mass_relax": 5}), (" -> ib_uncover_fill", {"ib_uncover_fill": "T"})):
        cases.append(
            define_case_f(
                f"2D -> Chemistry -> IBM Reacting Surface -> Moving Heat Output{label}",
                "examples/2D_ibm_reacting_surface/case.py",
                mods={
                    "m": 24,
                    "n": 24,
                    "parallel_io": "F",
                    "t_stop": 2.0e-5,
                    "t_save": 2.0e-5,
                    "ib_heat_wrt": "T",
                    "patch_ib(1)%moving_ibm": 1,
                    "patch_ib(1)%vel(1)": 5.0,
                    **extra,
                },
                override_tol=1e-6,
            )
        )

    # thermal_bc = 2 (surface energy balance) on the same example and mechanism, in 1500 K air (rho at 1 atm), so every ghost
    # point starts past ignition: its only root is the diffusion-limited one ~1400 K above the gas, which the walk from T_IP has
    # to reach (#1892). The harness fails the case if the run reports a non-converged or ill-posed surface solve.
    cases.append(
        define_case_f(
            "2D -> Chemistry -> IBM Reacting Surface -> Energy Balance",
            "examples/2D_ibm_reacting_surface/case.py",
            mods={
                "m": 24,
                "n": 24,
                "parallel_io": "F",
                "t_stop": 2.0e-5,
                "t_save": 2.0e-5,
                "ib_surface_wrt": "T",
                "patch_ib(1)%thermal_bc": 2,
                "patch_icpp(1)%alpha_rho(1)": 0.2336783034007213,
                "bc_x%alpha_rho_in(1)": 0.2336783034007213,
            },
            override_tol=1e-6,
        )
    )

    # thermal_bc = 3 on the same example and mechanism, at the Example grid cap (~16 steps to 2e-5 s). rho*c = 1e4 J/m^3/K,
    # far below graphite's, so the wall temperature moves by a few K within the test; ib_surface_wrt and ib_heat_wrt exercise the
    # writers.
    lumped_wall = {
        "m": 24,
        "n": 24,
        "parallel_io": "F",
        "t_stop": 2.0e-5,
        "t_save": 2.0e-5,
        "patch_ib(1)%thermal_bc": 3,
        "patch_ib(1)%rho_solid": 10.0,
        "patch_ib(1)%cp_solid": 1000.0,
    }
    cases.append(
        define_case_f(
            "2D -> Chemistry -> IBM Reacting Surface -> Lumped Wall",
            "examples/2D_ibm_reacting_surface/case.py",
            mods={**lumped_wall, "t_save": 1.0e-5, "ib_surface_wrt": "T", "ib_heat_wrt": "T"},
            override_tol=1e-6,
        )
    )
    # Two saves: the restart check restarts from the first and compares with the straight run, Twall included. Diffusion is off
    # here and on in the next case, which also carries the wall conduction temperature (ghost_point%T_cond) across the restart.
    cases.append(
        define_case_f(
            "2D -> Chemistry -> IBM Reacting Surface -> Lumped Wall -> Restart",
            "examples/2D_ibm_reacting_surface/case.py",
            mods={**lumped_wall, "t_save": 1.0e-5, "ib_surface_wrt": "T", "ib_heat_wrt": "T", "chem_params%diffusion": "F"},
            override_tol=1e-6,
            restart_check=True,
        )
    )
    cases.append(
        define_case_f(
            "2D -> Chemistry -> IBM Reacting Surface -> Lumped Wall -> Restart -> Diffusion",
            "examples/2D_ibm_reacting_surface/case.py",
            mods={**lumped_wall, "t_save": 1.0e-5, "chem_params%diffusion": "T"},
            override_tol=1e-6,
            restart_check=True,
        )
    )
    # The initial conductive layer around the lumped body: it starts at its initial Twall like a prescribed wall.
    cases.append(
        define_case_f(
            "2D -> Chemistry -> IBM Reacting Surface -> Lumped Wall -> Thermal Layer",
            "examples/2D_ibm_reacting_surface/case.py",
            mods={**lumped_wall, "patch_ib(1)%thermal_layer": 1.0e-3},
            override_tol=1e-6,
        )
    )
    # Radiation and a heat source on an inert lumped body (no surface reaction), so the balance has all of its terms.
    cases.append(
        define_case_f(
            "2D -> Chemistry -> IBM Reacting Surface -> Lumped Wall -> Radiation",
            "examples/2D_ibm_reacting_surface/case.py",
            mods={
                **lumped_wall,
                "patch_ib(1)%surface_reaction": 0,
                "patch_ib(1)%emissivity": 0.8,
                "patch_ib(1)%T_rad": 300.0,
                "patch_ib(1)%heat_power": 100.0,
                "ib_heat_wrt": "T",
            },
            # with TSC and the quadratic wall fill (the defaults) Intel oneAPI (CI) differs from GNU by 1.24e-6 in the heat record
            override_tol=1e-5,
        )
    )

    # The surface records, the face heat and mass, and the lumped wall on a static AMR block over the reacting-surface cylinder: each
    # is taken on the block, the coarse ghost points and faces under it skipped. A smaller body and block than the AMR case above, so
    # the block fits half a rank's subdomain (a static body block is owned whole); on 2 ranks the rank seam crosses it.
    # 64 x 64 cells: WENO5 on 2 ranks needs 25 per rank
    react_amr_mods = {"m": 63, "n": 63, "parallel_io": "F", "t_stop": 1.0e-5, "t_save": 1.0e-5, "bc_x%beg": -3, "bc_x%grcbc_in": "F", **react_amr}
    react_amr_mods.update({"patch_ib(1)%radius": 6.0e-4, **{f"amr_block_{e}({d})": v for d in (1, 2) for e, v in (("beg", 24), ("end", 39))}})
    lumped_amr = {"patch_ib(1)%thermal_bc": 3, "patch_ib(1)%rho_solid": 10.0, "patch_ib(1)%cp_solid": 1000.0, "ib_heat_wrt": "T"}
    for label, extra in (("Surface Output", {"ib_surface_wrt": "T"}), ("Heat Output", {"ib_heat_wrt": "T"}), ("Lumped Wall", lumped_amr)):
        for ppn in (1, 2):
            cases.append(
                define_case_f(
                    f"2D -> Chemistry -> IBM Reacting Surface -> {label} -> AMR" + (" -> 2 MPI Ranks" if ppn == 2 else ""),
                    "examples/2D_ibm_reacting_surface/case.py",
                    mods={**react_amr_mods, **extra},
                    ppn=ppn,
                    override_tol=1e-6,
                )
            )
    # A moving body elsewhere: the fixed lumped body still takes its face heat on the block (Twall drifts ~10 K)
    mover = {"num_ibs": 2, "patch_ib(2)%geometry": 2, "patch_ib(2)%x_centroid": 2.0e-3, "patch_ib(2)%y_centroid": 2.0e-3, "patch_ib(2)%radius": 5.0e-4}
    mover.update({"patch_ib(2)%slip": "F", "patch_ib(2)%moving_ibm": 1, "patch_ib(2)%vel(1)": 0.0, "patch_ib(2)%vel(2)": 1.0})
    cases.append(
        define_case_f(
            "2D -> Chemistry -> IBM Reacting Surface -> Lumped Wall -> AMR -> Moving Body",
            "examples/2D_ibm_reacting_surface/case.py",
            mods={**react_amr_mods, **lumped_amr, "ib_heat_wrt": "F", **mover},
            override_tol=1e-6,
        )
    )

    # The thermostat on the reacting-surface cylinder in a periodic box: the source and the controller's sums skip the body.
    ibm_thermostat_mods = {
        "m": 24,
        "n": 24,
        "parallel_io": "F",
        "t_stop": 2.0e-5,
        "t_save": 2.0e-5,
        "bc_x%beg": -1,
        "bc_x%end": -1,
        "bc_x%grcbc_in": "F",
        "mean_temp": 400.0,
        "mean_temp_gain": 0.001,  # small, so the source stays near its initial value and the golden is portable across vendors
        # The controller needs a constant time step (#2194)
        "cfl_adap_dt": "F",
        "cfl_const_dt": "T",
    }
    for label, extra in (("Thermostat", {}), ("Thermostat -> Wall Temperature", {"mean_temp_wall": 1200.0, "mean_mflux(1)": 1.0, "mean_dpdx_gain": 0.001})):
        cases.append(
            define_case_f(
                f"2D -> Chemistry -> IBM Reacting Surface -> {label}",
                "examples/2D_ibm_reacting_surface/case.py",
                mods={**ibm_thermostat_mods, **extra},
                # The reacting surface solves an iterative equation: compilers differ by ~1e-7 (like the other reacting-surface cases)
                override_tol=1e-6,
            )
        )

    # Thermally developed plane channel (mean_temp_wall), first 100 steps, 32 x 25 cells; the developed state and Nu = 7.541 (WENO5)
    # are checked by examples/2D_thermal_channel/check_nu.py. The golden uses non-mapped WENO3 with weno_eps = 1e-6: with the
    # example's mapped WENO5 and weno_eps = 1e-16, round-off in the weights moves the wall-row transverse momentum by 2-3 % between GNU
    # -O3 and debug builds within 20 steps. With these settings GNU 13 double -O3, reldebug and debug agree to 5e-8 (-O3 repeats
    # bitwise) and an AMD MI250X (Cray Fortran, OpenMP offload) run and an AMD CPU build (amdflang) differ from the GNU golden by 8e-8 and 6e-8, so 1e-6 leaves a factor 12.
    # Single precision differs from double by 4e-4: skipped there (label "Chemistry", test.py). Those spreads were measured with
    # weno_avg = F; with weno_avg = T (and HLLC, whose viscous work takes the central tangential velocity at the walls, #2453) GNU 13,
    # an NVHPC CPU build and an A100 agree to 2e-12.
    channel_mods = {"weno_order": 3, "mapped_weno": "F", "weno_eps": 1e-6, "t_step_stop": 100, "t_step_save": 100}
    cases.append(define_case_f("2D -> Chemistry -> Thermal Channel -> Wall Temperature", "examples/2D_thermal_channel/case.py", mods=channel_mods, override_tol=1e-6))
    # Under AMR (subcycled: the fine level needs half the step) on a 48 x 48 grid, a block a buff_size from the lower isothermal wall,
    # alone and with an isothermal body in it: each block's source reads its own temperatures, the dissipation removal its own markers.
    channel_amr = {**channel_mods, "t_step_stop": 20, "t_step_save": 20, "amr": "T", "amr_subcycle": "T", "amr_regrid_int": 0}
    channel_amr.update({"amr_block_beg(1)": 12, "amr_block_end(1)": 35, "amr_block_beg(2)": 10, "amr_block_end(2)": 33})
    cases.append(
        define_case_f("2D -> Chemistry -> Thermal Channel -> Wall Temperature -> AMR", "examples/2D_thermal_channel/case.py", args=["--nx", "48", "--ny", "48"], mods=channel_amr, override_tol=1e-6)
    )
    cases.append(
        define_case_f(
            "2D -> Chemistry -> Thermal Channel -> Wall Temperature -> AMR -> IBM",
            "examples/2D_thermal_channel/case.py",
            args=["--nx", "48", "--ny", "48", "--body"],
            mods=channel_amr,
            override_tol=1e-6,
        )
    )

    def direction_symmetry_tests():
        """3D tests with shock propagating in x and y directions.

        Default 3D tests have the shock along z. These test x and y
        code paths to catch direction-specific bugs in reconstruction,
        Riemann solvers, and gradient calculations.
        """
        for direction in ["x", "y"]:
            others = [d for d in ["x", "y", "z"] if d != direction]
            mods = {
                "m": 24,
                "n": 24,
                "p": 24,
                "x_domain%beg": 0.0e00,
                "x_domain%end": 1.0e00,
                "y_domain%beg": 0.0e00,
                "y_domain%end": 1.0e00,
                "z_domain%beg": 0.0e00,
                "z_domain%end": 1.0e00,
                "bc_x%beg": -3,
                "bc_x%end": -3,
                "bc_y%beg": -3,
                "bc_y%end": -3,
                "bc_z%beg": -3,
                "bc_z%end": -3,
            }

            centroids = [0.05, 0.45, 0.9]
            lengths = [0.1, 0.7, 0.2]

            for patch_id in range(1, 4):
                mods[f"patch_icpp({patch_id})%geometry"] = 9
                mods[f"patch_icpp({patch_id})%vel(1)"] = 0.0
                mods[f"patch_icpp({patch_id})%vel(2)"] = 0.0
                mods[f"patch_icpp({patch_id})%vel(3)"] = 0.0
                mods[f"patch_icpp({patch_id})%{direction}_centroid"] = centroids[patch_id - 1]
                mods[f"patch_icpp({patch_id})%length_{direction}"] = lengths[patch_id - 1]
                for od in others:
                    mods[f"patch_icpp({patch_id})%{od}_centroid"] = 0.5
                    mods[f"patch_icpp({patch_id})%length_{od}"] = 1.0

            stack.push(f"3D Direction Symmetry -> Shock in {direction.upper()}", mods)
            cases.append(define_case_d(stack, "", {}))
            stack.pop()

    direction_symmetry_tests()

    def mpi_consistency_tests():
        """ppn=2 tests for physics sensitive to MPI decomposition.

        Exercises bubble dynamics, viscous flows, and hypoelasticity
        with 2 MPI ranks to catch broadcast/reduction bugs.
        """
        base_3d = {
            "m": 29,
            "n": 29,
            "p": 49,
            "x_domain%beg": 0.0e00,
            "x_domain%end": 1.0e00,
            "y_domain%beg": 0.0e00,
            "y_domain%end": 1.0e00,
            "z_domain%beg": 0.0e00,
            "z_domain%end": 1.0e00,
            "bc_x%beg": -3,
            "bc_x%end": -3,
            "bc_y%beg": -3,
            "bc_y%end": -3,
            "bc_z%beg": -3,
            "bc_z%end": -3,
        }

        base_3d.update(make_3d_box_patches())

        # Bubbles with 2 MPI ranks
        stack.push(
            "MPI Consistency -> 3D -> Bubbles",
            {
                **base_3d,
                "dt": 1e-06,
                "bubbles_euler": "T",
                "nb": 1,
                "polytropic": "T",
                "bubble_model": 2,
                **BUBBLE_EE_MODS,
                "patch_icpp(1)%pres": 1.0,
                "patch_icpp(2)%pres": 1.0,
                "patch_icpp(3)%pres": 1.0,
            },
        )
        cases.append(define_case_d(stack, "", {}, ppn=2))
        stack.pop()

        # Viscous with 2 MPI ranks
        stack.push(
            "MPI Consistency -> 3D -> Viscous",
            {
                **base_3d,
                "dt": 1e-11,
                "fluid_pp(1)%Re(1)": 0.0001,
                "viscous": "T",
                "patch_icpp(1)%vel(1)": 1.0,
                "patch_icpp(2)%vel(1)": 1.0,
                "patch_icpp(3)%vel(1)": 1.0,
            },
        )
        cases.append(define_case_d(stack, "", {}, ppn=2))
        stack.pop()

        # Hypoelasticity with 2 MPI ranks
        stack.push(
            "MPI Consistency -> 3D -> Hypoelasticity",
            {
                **base_3d,
                "dt": 1e-06,
                "hypoelasticity": "T",
                "riemann_solver": 1,
                "fd_order": 4,
                "fluid_pp(1)%gamma": 0.3,
                "fluid_pp(1)%eos": "stiffened_gas",
                "fluid_pp(1)%pi_inf": 7.8e05,
                "fluid_pp(1)%G": 1.0e05,
                "patch_icpp(1)%pres": 1.0e06,
                "patch_icpp(1)%alpha_rho(1)": 1000.0e00,
                "patch_icpp(2)%pres": 1.0e05,
                "patch_icpp(2)%alpha_rho(1)": 1000.0e00,
                "patch_icpp(3)%pres": 5.0e05,
                "patch_icpp(3)%alpha_rho(1)": 1000.0e00,
                "patch_icpp(1)%tau_e(1)": 0.0e00,
                "patch_icpp(2)%tau_e(1)": 0.0e00,
                "patch_icpp(3)%tau_e(1)": 0.0e00,
                "patch_icpp(1)%tau_e(2)": 0.0e00,
                "patch_icpp(1)%tau_e(3)": 0.0e00,
                "patch_icpp(2)%tau_e(2)": 0.0e00,
                "patch_icpp(2)%tau_e(3)": 0.0e00,
                "patch_icpp(3)%tau_e(2)": 0.0e00,
                "patch_icpp(3)%tau_e(3)": 0.0e00,
                "patch_icpp(1)%tau_e(4)": 0.0e00,
                "patch_icpp(1)%tau_e(5)": 0.0e00,
                "patch_icpp(1)%tau_e(6)": 0.0e00,
                "patch_icpp(2)%tau_e(4)": 0.0e00,
                "patch_icpp(2)%tau_e(5)": 0.0e00,
                "patch_icpp(2)%tau_e(6)": 0.0e00,
                "patch_icpp(3)%tau_e(4)": 0.0e00,
                "patch_icpp(3)%tau_e(5)": 0.0e00,
                "patch_icpp(3)%tau_e(6)": 0.0e00,
            },
        )
        cases.append(define_case_d(stack, "", {}, ppn=2))
        stack.pop()

    mpi_consistency_tests()

    def restart_roundtrip_tests():
        """Tests that verify save-restart roundtrip fidelity.

        Each test runs a straight simulation, then a restart from the
        midpoint. The restarted output is compared against the straight
        run output to verify restart I/O doesn't introduce drift.
        """
        # 1D restart
        stack.push(
            "Restart Roundtrip -> 1D",
            {
                "m": 299,
                "n": 0,
                "p": 0,
                "x_domain%beg": 0.0e00,
                "x_domain%end": 1.0e00,
                "bc_x%beg": -3,
                "bc_x%end": -3,
                "patch_icpp(1)%geometry": 1,
                "patch_icpp(2)%geometry": 1,
                "patch_icpp(3)%geometry": 1,
                "patch_icpp(1)%x_centroid": 0.05,
                "patch_icpp(1)%length_x": 0.1,
                "patch_icpp(2)%x_centroid": 0.45,
                "patch_icpp(2)%length_x": 0.7,
                "patch_icpp(3)%x_centroid": 0.9,
                "patch_icpp(3)%length_x": 0.2,
                "patch_icpp(1)%vel(1)": 0.0,
                "patch_icpp(2)%vel(1)": 0.0,
                "patch_icpp(3)%vel(1)": 0.0,
            },
        )
        cases.append(define_case_d(stack, "", {}, restart_check=True))
        # Serial I/O restart through pre_process old_ic, which read past the end of the interior-only record (#2494)
        cases.append(define_case_d(stack, "pre_process old_ic", {"parallel_io": "F"}, restart_check="old_ic"))
        # CFL mode: restarts from save indices 1-4 must not rewrite their own checkpoint. t_save = 2^-8 keeps
        # n_start*t_save exact, so the first-step save check sees mytime - n_start*t_save within an ulp of dt.
        cases.append(define_case_d(stack, "cfl_adap_dt=T", {"cfl_adap_dt": "T", "cfl_target": 0.45, "n_start": 0, "t_save": 2.0**-8, "t_stop": 5 * 2.0**-8}, restart_check=True))
        stack.pop()

        # 3D restart
        base_3d = {
            "m": 24,
            "n": 24,
            "p": 24,
            "x_domain%beg": 0.0e00,
            "x_domain%end": 1.0e00,
            "y_domain%beg": 0.0e00,
            "y_domain%end": 1.0e00,
            "z_domain%beg": 0.0e00,
            "z_domain%end": 1.0e00,
            "bc_x%beg": -3,
            "bc_x%end": -3,
            "bc_y%beg": -3,
            "bc_y%end": -3,
            "bc_z%beg": -3,
            "bc_z%end": -3,
        }
        base_3d.update(make_3d_box_patches())
        stack.push("Restart Roundtrip -> 3D", base_3d)
        cases.append(define_case_d(stack, "", {}, restart_check=True))
        stack.pop()

    restart_roundtrip_tests()

    def kernel_golden_tests():
        """Focused golden-value tests for specific physics kernels.

        Grid stretching in 3D: exercises non-uniform grid spacing in all
        three directions. Stretching interacts with WENO reconstruction
        and gradient calculations in direction-specific ways. Not covered
        by any dynamic test (only via examples at reduced resolution).

        MTHINC on stretched 2D grid: a circular bubble creates diagonal
        interface normals that have components in both x and y. With a
        non-uniform x grid, the reference-space normal weighting
        (Δx_j / (x_cc(j+1)-x_cc(j-1))) differs from 0.5, exercising the
        grid-spacing correction in s_compute_mthinc_normals.
        """
        base_3d = {
            "m": 24,
            "n": 24,
            "p": 24,
            "x_domain%beg": 0.0e00,
            "x_domain%end": 1.0e00,
            "y_domain%beg": 0.0e00,
            "y_domain%end": 1.0e00,
            "z_domain%beg": 0.0e00,
            "z_domain%end": 1.0e00,
            "bc_x%beg": -3,
            "bc_x%end": -3,
            "bc_y%beg": -3,
            "bc_y%end": -3,
            "bc_z%beg": -3,
            "bc_z%end": -3,
        }
        base_3d.update(make_3d_box_patches())

        # 3D grid stretching in all directions.
        # The cosh-based stretching expands the domain beyond the original
        # bounds (e.g., [0,1] → ~[0,1.39] with a=2, x_a=0.3, x_b=0.7).
        # Patches must be enlarged to cover the stretched domain, otherwise
        # cells beyond the original bounds are uninitialized (zero density),
        # causing ICFL blowup.
        stack.push(
            "Kernel -> 3D -> Grid Stretching",
            {
                **base_3d,
                "stretch_x": "T",
                "a_x": 2.0,
                "x_a": 0.3,
                "x_b": 0.7,
                "loops_x": 1,
                "stretch_y": "T",
                "a_y": 2.0,
                "y_a": 0.3,
                "y_b": 0.7,
                "loops_y": 1,
                "stretch_z": "T",
                "a_z": 2.0,
                "z_a": 0.3,
                "z_b": 0.7,
                "loops_z": 1,
                # Enlarge x/y coverage for all patches (stretched domain reaches ~1.39)
                "patch_icpp(1)%x_centroid": 0.75,
                "patch_icpp(1)%length_x": 1.5,
                "patch_icpp(1)%y_centroid": 0.75,
                "patch_icpp(1)%length_y": 1.5,
                "patch_icpp(2)%x_centroid": 0.75,
                "patch_icpp(2)%length_x": 1.5,
                "patch_icpp(2)%y_centroid": 0.75,
                "patch_icpp(2)%length_y": 1.5,
                "patch_icpp(3)%x_centroid": 0.75,
                "patch_icpp(3)%length_x": 1.5,
                "patch_icpp(3)%y_centroid": 0.75,
                "patch_icpp(3)%length_y": 1.5,
                # Extend last z-patch to cover stretched z range
                "patch_icpp(3)%z_centroid": 1.15,
                "patch_icpp(3)%length_z": 0.7,
            },
        )
        cases.append(define_case_d(stack, "", {}))
        stack.pop()

        # 2D MTHINC on a stretched (non-uniform) x-grid.
        # A circular bubble creates diagonal interface normals (components in both
        # x and y), so the reference-space weighting Δx_j/(x_cc(j+1)-x_cc(j-1))
        # differs from 0.5 and changes the normalized normal on non-uniform grids.
        # Axis-aligned interfaces would not catch this because the unit normal is
        # the same regardless of the gradient scaling.
        eps = 1e-6
        stack.push(
            "Kernel -> 2D -> MTHINC -> Grid Stretching",
            {
                "m": 24,
                "n": 24,
                "p": 0,
                "x_domain%beg": 0.0,
                "x_domain%end": 1.0,
                "y_domain%beg": 0.0,
                "y_domain%end": 1.0,
                "bc_x%beg": -3,
                "bc_x%end": -3,
                "bc_y%beg": -3,
                "bc_y%end": -3,
                "num_patches": 2,
                "num_fluids": 2,
                "fluid_pp(2)%gamma": 2.5,
                "fluid_pp(2)%eos": "ideal_gas",
                # Patch 1: fluid 1 background rectangle; length covers stretched extent (~1.39).
                # vel(1)=0.5 provides advection so MTHINC reconstruction affects the solution.
                "patch_icpp(1)%geometry": 3,
                "patch_icpp(1)%x_centroid": 0.75,
                "patch_icpp(1)%length_x": 1.5,
                "patch_icpp(1)%y_centroid": 0.5,
                "patch_icpp(1)%length_y": 1.0,
                "patch_icpp(1)%vel(1)": 0.5,
                "patch_icpp(1)%vel(2)": 0.0,
                "patch_icpp(1)%alpha_rho(1)": 1.0 - eps,
                "patch_icpp(1)%alpha(1)": 1.0 - eps,
                "patch_icpp(1)%alpha_rho(2)": eps,
                "patch_icpp(1)%alpha(2)": eps,
                # Patch 2: fluid 2 circular bubble centered in the stretched region;
                # alter_patch(1)=T needed so patch 2 can overwrite patch 1 cells
                "patch_icpp(2)%geometry": 2,
                "patch_icpp(2)%alter_patch(1)": "T",
                "patch_icpp(2)%x_centroid": 0.5,
                "patch_icpp(2)%y_centroid": 0.5,
                "patch_icpp(2)%radius": 0.2,
                "patch_icpp(2)%vel(1)": 0.5,
                "patch_icpp(2)%vel(2)": 0.0,
                "patch_icpp(2)%alpha_rho(1)": eps,
                "patch_icpp(2)%alpha(1)": eps,
                "patch_icpp(2)%alpha_rho(2)": 1.0 - eps,
                "patch_icpp(2)%alpha(2)": 1.0 - eps,
                # MTHINC
                "int_comp": 2,
                # x-stretching creates non-uniform cells at the bubble interface
                "stretch_x": "T",
                "a_x": 2.0,
                "x_a": 0.3,
                "x_b": 0.7,
                "loops_x": 1,
            },
        )
        cases.append(define_case_d(stack, "", {}))
        stack.pop()

    kernel_golden_tests()

    def amr_golden_tests():
        """Golden tests for the block-structured AMR module.

        Extent guard (per axis): amr_ref_ratio**level * (amr_block_end - amr_block_beg + 1) - 1
        must not exceed the base grid; the 1D base uses m=63, block 16..47.
        """
        # Common 1D domain + Sod IC setup
        amr_1d_base = {
            "m": 63,
            "n": 0,
            "p": 0,
            "dt": 5.0e-4,
            "t_step_stop": 6,
            "t_step_save": 6,
            "x_domain%beg": 0.0,
            "x_domain%end": 1.0,
            "bc_x%beg": -3,
            "bc_x%end": -3,
            # 1D geometry for the three BASE_CFG patches
            "patch_icpp(1)%geometry": 1,
            "patch_icpp(1)%x_centroid": 0.05,
            "patch_icpp(1)%length_x": 0.1,
            "patch_icpp(1)%vel(1)": 0.0,
            "patch_icpp(2)%geometry": 1,
            "patch_icpp(2)%x_centroid": 0.45,
            "patch_icpp(2)%length_x": 0.7,
            "patch_icpp(2)%vel(1)": 0.0,
            "patch_icpp(3)%geometry": 1,
            "patch_icpp(3)%x_centroid": 0.9,
            "patch_icpp(3)%length_x": 0.2,
            "patch_icpp(3)%vel(1)": 0.0,
            # 2:1 fine block spanning coarse indices 16..47
            "amr": "T",
            "amr_block_beg(1)": 16,
            "amr_block_end(1)": 47,
        }
        # Euler-Euler bubbles out of equilibrium at the patches' pressures and with a wall speed (a bubble field at rest for one step
        # would read its roundoff relative to a near-zero amr_check scale): the bubble source acts in every block cell. The fine
        # cells' liquid sound speed limits dt to 5e-5.
        bub_amr = {**BUBBLE_EE_MODS, "bubbles_euler": "T", "nb": 1, "bubble_model": 2, "dt": 2.5e-5, **{f"patch_icpp({i})%v0": 0.1 for i in (1, 2, 3)}}
        bub_gold = {**bub_amr, "t_step_stop": 40, "t_step_save": 40}
        # polytropic QBMM (three R0 bins) on milder jumps than bub_amr's, which the uniform-grid QBMM does not survive either:
        # a 0.8 pressure step and a 2% void fraction step at x = 0.8. Wall speed 0.05: at v0 = sigV (0.1) a velocity node sits at 0,
        # where the moment inversion takes a negative power of it, and at v0 = 0 the nodes are symmetric and amr_check reads 4e-7.
        qbmm_amr = {**bub_amr, "qbmm": "T", "nb": 3, "dt": 1.0e-5, "patch_icpp(3)%alpha(1)": 0.02, "patch_icpp(3)%alpha_rho(1)": 0.98}
        qbmm_amr.update({"patch_icpp(1)%pres": 1.0, "patch_icpp(2)%pres": 1.0, "patch_icpp(3)%pres": 0.8})
        qbmm_amr.update({f"patch_icpp({i})%v0": 0.05 for i in (1, 2, 3)})
        # a tenth of BUBBLE_EE_MODS' liquid stiffness: at 3515 the pressure is E less a 3515 offset, which single precision
        # resolves to ~1e-4, and the runs drifted 1.1e-2 from the double goldens in 40 steps (2.6e-3 at 351.5)
        qbmm_amr["fluid_pp(1)%pi_inf"] = 351.5
        qbmm_gold = {**qbmm_amr, "t_step_stop": 40, "t_step_save": 40}

        # static block
        stack.push("AMR -> 1D -> static block", {**amr_1d_base, "amr_regrid_int": 0})
        cases.append(define_case_d(stack, "", {"amr_max_grid_size": 32}, restart_check=True))
        # two members per rank, the block across the rank seam
        cases.append(define_case_d(stack, "qbmm np=2", {"amr_max_grid_size": 16, **qbmm_gold}, ppn=2, override_tol=1e-9, override_tol_single=1e-2))
        # non-polytropic: the blocks carry the node pb/mv in their store columns
        qbmm_np = {**qbmm_gold, "polytropic": "F"}
        cases.append(define_case_d(stack, "qbmm -> non-polytropic", {"amr_max_grid_size": 16, **qbmm_np}, restart_check=True, override_tol=1e-9, override_tol_single=1e-2))
        cases.append(define_case_d(stack, "qbmm -> non-polytropic np=2", {"amr_max_grid_size": 16, **qbmm_np}, ppn=2, override_tol=1e-9, override_tol_single=1e-2))
        stack.pop()

        # amr_ref_ratio=4, the only golden at ratio /= 2: block halved to 24..39 so the fine extent 4*16 - 1 = 63 fills
        # the base-grid scratch. Guards the ratio-scaled prolong/restrict/reflux index arithmetic.
        stack.push(
            "AMR -> 1D -> static block ref_ratio 4",
            {
                **amr_1d_base,
                "amr_regrid_int": 0,
                "amr_ref_ratio": 4,
                "amr_block_beg(1)": 24,
                "amr_block_end(1)": 39,
            },
        )
        cases.append(define_case_d(stack, "", {"amr_max_grid_size": 16}))
        # the quarter-cell quartic (ghost fill and block seed); np=2 must match np=1
        cases.append(define_case_d(stack, "quartic prolongation", {"amr_max_grid_size": 16, "amr_prolong": 2}))
        cases.append(define_case_d(stack, "quartic prolongation np=2", {"amr_max_grid_size": 16, "amr_prolong": 2}, ppn=2))
        stack.pop()

        # dynamic regrid
        stack.push(
            "AMR -> 1D -> dynamic regrid",
            {
                **amr_1d_base,
                "amr_regrid_int": 2,
                "amr_tag_eps": 0.1,
                "amr_buf": 2,
            },
        )
        # restart_check on the regridded layout: a regridded block set cannot be rebuilt from the ICs
        cases.append(define_case_d(stack, "", {"amr_max_grid_size": 32}, restart_check=True))
        # 1e-9: bubble round-off grows through the regrids; NVHPC against the amdflang golden differs by up to 2.5e-10
        cases.append(define_case_d(stack, "bubbles_euler", {"amr_max_grid_size": 32, **bub_gold}, restart_check=True, override_tol=1e-9, override_tol_single=1e-2))
        # tagged on the bubbly mixture pressure, threshold 0.3 between the patch steps (0.5, 0.8) and the bubbles' smaller jumps, so
        # single precision tags the same cells; softer liquid as qbmm_amr
        cases.append(
            define_case_d(
                stack,
                "bubbles_euler -> tag pressure",
                {"amr_max_grid_size": 32, **bub_gold, "amr_tag_var": 4, "amr_tag_eps": 0.3, "fluid_pp(1)%pi_inf": 351.5},
                override_tol=1e-9,
                override_tol_single=1e-2,
            )
        )
        # the density step is 2%: a lower threshold, so the blocks follow it
        qbmm_dyn = {"amr_max_grid_size": 32, **qbmm_gold, "amr_tag_eps": 0.005}
        cases.append(define_case_d(stack, "qbmm", qbmm_dyn, restart_check=True, override_tol=1e-9, override_tol_single=1e-2))
        cases.append(define_case_d(stack, "qbmm -> subcycle", {**qbmm_dyn, "amr_subcycle": "T"}, override_tol=1e-9, override_tol_single=1e-2))
        np_dyn = {**qbmm_dyn, "polytropic": "F"}
        cases.append(define_case_d(stack, "qbmm -> non-polytropic", np_dyn, restart_check=True, override_tol=1e-9, override_tol_single=1e-2))
        cases.append(define_case_d(stack, "qbmm -> non-polytropic -> subcycle", {**np_dyn, "amr_subcycle": "T"}, override_tol=1e-9, override_tol_single=1e-2))
        cases.append(define_case_d(stack, "qbmm -> non-polytropic np=2", {**np_dyn, "amr_max_grid_size": 16}, ppn=2, override_tol=1e-9, override_tol_single=1e-2))
        # non-polytropic without QBMM: the bubble pressure and vapour mass are conserved variables; softer liquid as qbmm_amr
        cases.append(
            define_case_d(stack, "bubbles_euler -> non-polytropic", {"amr_max_grid_size": 32, **bub_gold, "polytropic": "F", "fluid_pp(1)%pi_inf": 351.5}, override_tol=1e-9, override_tol_single=1e-2)
        )
        # quartic prolongation (amr_prolong = 2) through regrids of a moving shock
        cases.append(define_case_d(stack, "quartic prolongation", {"amr_prolong": 2}))
        # SSP-RK1 and RK2: the reflux weights and stage times come from the scheme's coefficients (s_amr_set_rk_table)
        for ts in (1, 2):
            cases.append(define_case_d(stack, f"time_stepper={ts}", {"time_stepper": ts}))
        cases.append(define_case_d(stack, "time_stepper=2 -> subcycle", {"time_stepper": 2, "amr_subcycle": "T"}))
        # quartic at the foot of a steep monotone front (a 100:1 density contact carried at u = 10, Mach 3 in the dense gas): the
        # children must stay within the coarse averages; an undershoot there is positive, so the admissibility fallback does not
        # catch it
        cases.append(
            define_case_d(
                stack,
                "quartic prolongation -> hypersonic contact",
                {
                    "amr_prolong": 2,
                    "dt": 1.0e-4,  # ICFL 0.53 on the fine level
                    "t_step_stop": 120,
                    "t_step_save": 120,
                    **{f"patch_icpp({i})%vel(1)": 10.0 for i in (1, 2, 3)},
                    **{f"patch_icpp({i})%pres": 700.0 for i in (1, 2, 3)},
                    "patch_icpp(1)%alpha_rho(1)": 1.0,
                    "patch_icpp(2)%alpha_rho(1)": 100.0,
                    "patch_icpp(3)%alpha_rho(1)": 1.0,
                },
                override_tol=1.0e-10,  # NVHPC and amdflang differ by 1.3e-12 relative here
            )
        )
        # Riemann-extrapolation boundaries (bc = -4): the fine frames skip the boundary's edge-state copy, the coarse grid applies it
        cases.append(define_case_d(stack, "bc=-4", {"bc_x%beg": -4, "bc_x%end": -4}))
        # CFL-based dt: limited by the finest cell over each coarse cell, so it follows the blocks through the regrids
        cfl = {"cfl_target": 0.8, "n_start": 0, "t_save": 0.1, "t_stop": 0.1}
        cases.append(define_case_d(stack, "cfl_adap_dt", {"cfl_adap_dt": "T", **cfl}))
        cases.append(define_case_d(stack, "cfl_adap_dt -> subcycle", {"cfl_adap_dt": "T", "amr_subcycle": "T", **cfl}))
        # dt is fixed from the initial state, whose wave speeds are ~1.4x lower than the developed flow's
        cases.append(define_case_d(stack, "cfl_const_dt", {"cfl_const_dt": "T", **cfl, "cfl_target": 0.4}))
        # Block cap pinned small so one rank outgrows the flat store's initial 8 slots mid-read: the reader must push each
        # block to the device and never push the host mirror back. Invisible on CPU; exists for the GPU gate.
        stack.push("store growth", {"amr_max_grid_size": 4, "amr_max_blocks": 32})
        cases.append(define_case_d(stack, "", {}, restart_check=True))
        stack.pop()
        # 2 ranks + parallel_io: the only test of the MPI-IO AMR restart write/read and multi-rank dynamic regrid.
        # Run-only (kind="smoke"): the parallel writer emits no D/ dump to compare.
        stack.push("2 MPI Ranks", {"parallel_io": "T"})
        cases.append(define_case_d(stack, "", {"amr_max_grid_size": 16}, ppn=2, restart_check=True, honor_io_keys=True, kind="smoke"))
        stack.pop()
        stack.pop()
        # nothing tagged (#2222): the block retracts to the dormant seed block at the domain center, and restarts from it
        stack.push("AMR -> 1D -> nothing tagged", {**amr_1d_base, "amr_regrid_int": 2, "amr_tag_eps": 1.0e6, "amr_buf": 2})
        cases.append(define_case_d(stack, "", {"amr_max_grid_size": 32}, restart_check=True))
        stack.pop()

        # 1D MHD + RMHD: div(B) is identically zero in 1D, so By/Bz reflux as ordinary scalars.
        # Brio-Wu with HLLD, plus a relativistic variant.
        mhd_1d_base = {
            **amr_1d_base,
            # 200 cells, so the patch edge at x = 0.5 is a cell face: with 201 a cell centre sat on it, and which patch
            # claimed that cell depended on the rank count
            "m": 199,
            "dt": 1.0e-3,
            "t_step_stop": 20,
            "t_step_save": 20,
            "num_patches": 2,
            "mhd": "T",
            "Bx0": 0.75,
            "riemann_solver": 4,
            "wave_speeds": 1,
            "num_fluids": 1,
            "patch_icpp(1)%x_centroid": 0.25,
            "patch_icpp(1)%length_x": 0.5,
            "patch_icpp(1)%vel(2)": 0.0,
            "patch_icpp(1)%vel(3)": 0.0,
            "patch_icpp(1)%By": 1.0,
            "patch_icpp(1)%Bz": 0.0,
            "patch_icpp(2)%x_centroid": 0.75,
            "patch_icpp(2)%length_x": 0.5,
            "patch_icpp(2)%pres": 0.1,
            "patch_icpp(2)%alpha_rho(1)": 0.125,
            "patch_icpp(2)%vel(2)": 0.0,
            "patch_icpp(2)%vel(3)": 0.0,
            "patch_icpp(2)%By": -1.0,
            "patch_icpp(2)%Bz": 0.0,
            "patch_icpp(3)%pres": None,
            "patch_icpp(3)%alpha_rho(1)": None,
            "patch_icpp(3)%geometry": None,
            "patch_icpp(3)%x_centroid": None,
            "patch_icpp(3)%length_x": None,
            "patch_icpp(3)%vel(1)": None,
            "amr_block_beg(1)": 60,
            "amr_block_end(1)": 145,
            "amr_max_grid_size": 128,  # untiled (86-cell block); pins the cap so the batched advance is the default path
        }
        stack.push("AMR -> 1D -> MHD -> HLLD", {**mhd_1d_base, "amr_regrid_int": 0})
        cases.append(define_case_d(stack, "", {}))
        cases.append(define_case_d(stack, "dynamic regrid", {"amr_regrid_int": 5, "amr_tag_eps": 0.05, "amr_buf": 3, "amr_snap": 0}))
        # tagged on the pressure, which excludes the magnetic pressure (with Bx0)
        cases.append(define_case_d(stack, "dynamic regrid -> tag pressure", {"amr_regrid_int": 5, "amr_tag_eps": 0.05, "amr_buf": 3, "amr_snap": 0, "amr_tag_var": 4}))
        stack.pop()
        stack.push(
            "AMR -> 1D -> RMHD",
            {**mhd_1d_base, "relativity": "T", "riemann_solver": 1, "Bx0": 0.5, "amr_regrid_int": 0},
        )
        cases.append(define_case_d(stack, "", {}))
        stack.pop()

        # A block spanning the np=2 rank seam (cap pinned, not tiled): one rank owns a block the other's subdomain covers.
        # Targets post_process under --test-all with parallel_io = F, which must use the file's own per-block data flag;
        # honor_io_keys keeps parallel_io = F when post_process joins the run.
        stack.push(
            "AMR -> 1D -> block spanning the rank seam np=2",
            {**amr_1d_base, "amr_regrid_int": 0, "amr_max_grid_size": 64, "parallel_io": "F"},
        )
        cases.append(define_case_d(stack, "", {}, ppn=2, honor_io_keys=True))
        stack.pop()

        # A uniform two-fluid flow entering a static block, with volume fractions summing to 1.01: the state must stay uniform.
        # A ghost closure alpha_n = 1 - sum hid the coarse sum from the fine side, and the reflux of the interface fractions then
        # drifted the coarse cell outside the inflow face (the 3D cylindrical droplet blew up this way).
        sum_off = {**amr_1d_base, "num_fluids": 2, "mpp_lim": "T", "fluid_pp(2)%gamma": 1.5, "fluid_pp(2)%pi_inf": 0.0}
        sum_off.update({"amr_regrid_int": 0, "t_step_stop": 50, "t_step_save": 50})
        for i in (1, 2, 3):
            sum_off.update({f"patch_icpp({i})%{k}": v for k, v in (("vel(1)", -0.5), ("pres", 1.0), ("alpha(1)", 0.3), ("alpha(2)", 0.71))})
            sum_off.update({f"patch_icpp({i})%alpha_rho(1)": 0.3, f"patch_icpp({i})%alpha_rho(2)": 0.71})
        stack.push("AMR -> 1D -> two fluids -> volume fractions summing to 1.01 -> inflow", sum_off)
        cases.append(define_case_d(stack, "", {}))
        stack.pop()

        # body forces: accel is evaluated at the coarse stage time t_rhs on the fine blocks, as in the coarse RK3 stages
        stack.push(
            "AMR -> 1D -> bodyforces",
            {**amr_1d_base, "amr_regrid_int": 0, "bf_x": "T", "k_x": 1, "w_x": 1, "p_x": 1, "g_x": 10},
        )
        cases.append(define_case_d(stack, "", {}))
        stack.pop()

        # reconstruction and Riemann switches that leave the block coupling untouched; each matches the uniform fine-grid run
        # to roundoff in the block interior (./mfc.sh amr_check)
        amr_two_fluid = {"num_fluids": 2, "mpp_lim": "T", "fluid_pp(2)%gamma": 1.5, "fluid_pp(2)%pi_inf": 0.0}
        for i, (a1, rho) in enumerate([(1 - 1e-6, 1.0), (1 - 1e-6, 0.5), (1e-6, 0.125)], start=1):
            amr_two_fluid.update(
                {
                    f"patch_icpp({i})%alpha(1)": a1,
                    f"patch_icpp({i})%alpha(2)": 1 - a1,
                    f"patch_icpp({i})%alpha_rho(1)": a1 * rho,
                    f"patch_icpp({i})%alpha_rho(2)": (1 - a1) * rho,
                }
            )
        # ./mfc.sh amr_check under `--only Convergence`: a static block's core must match the uniform fine-grid run to
        # roundoff. The patches meet on coarse faces (cells 32 and 48), the first inside the block.
        amr_chk = {**BASE_CFG, **amr_1d_base, "amr_max_grid_size": 64, "patch_icpp(1)%x_centroid": 0.25, "patch_icpp(1)%length_x": 0.5}
        amr_chk.update({"patch_icpp(2)%x_centroid": 0.625, "patch_icpp(2)%length_x": 0.25, "patch_icpp(3)%x_centroid": 0.875, "patch_icpp(3)%length_x": 0.25})
        # two fluids at a 1e-2 minor fraction: amr_check scales each variable by its largest value in the block, so at
        # amr_two_fluid's 1e-6 the roundoff of the minor fluid reads as 5e-9
        chk_two_fluid = dict(amr_two_fluid)
        for i, (a1, rho) in enumerate([(0.99, 1.0), (0.99, 0.5), (0.01, 0.125)], start=1):
            chk_two_fluid.update({f"patch_icpp({i})%alpha(1)": a1, f"patch_icpp({i})%alpha(2)": 1 - a1})
            chk_two_fluid.update({f"patch_icpp({i})%alpha_rho(1)": a1 * rho, f"patch_icpp({i})%alpha_rho(2)": (1 - a1) * rho})
        for label, chk_mods in (
            ("Euler", {}),
            ("viscous", {"viscous": "T", "fluid_pp(1)%Re(1)": 100.0}),
            ("subcycle", {"amr_subcycle": "T"}),
            ("two fluids", chk_two_fluid),
            ("bubbles_euler", bub_amr),
            ("bubbles_euler -> adv_n", {**bub_amr, "adv_n": "T"}),
            ("bubbles_euler -> polydisperse", {**bub_amr, "nb": 3, "polydisperse": "T", "poly_sigma": 0.3}),
            ("bubbles_euler -> qbmm", {**qbmm_amr, "dt": 2.0e-5, "patch_icpp(2)%pres": 0.9}),
            ("bubbles_euler -> qbmm -> non-polytropic", {**qbmm_amr, "dt": 2.0e-5, "patch_icpp(2)%pres": 0.9, "polytropic": "F"}),
            ("bubbles_euler -> non-polytropic", {**bub_amr, "polytropic": "F"}),
        ):
            spec = ConvergenceSpec(runner=run_amr_check, case_path="", expected_order=0.0, tol=1.0e-8, params={**amr_chk, **chk_mods})
            cases.append(define_convergence_case(f"Convergence -> amr_check -> 1D -> {label}", spec))
        # ratio 4 with the quarter-cell quartic ghost fill: the block is a quarter of the base so its fine extent fits
        r4_chk = {**amr_chk, "amr_ref_ratio": 4, "amr_prolong": 2, "amr_block_beg(1)": 24, "amr_block_end(1)": 39, "amr_max_grid_size": 16}
        spec = ConvergenceSpec(runner=run_amr_check, case_path="", expected_order=0.0, tol=1.0e-8, params=r4_chk)
        cases.append(define_convergence_case("Convergence -> amr_check -> 1D -> ratio 4 quartic", spec))
        # 2D bubbles: a 0.25-wide square at half the pressure inside the block, which splits into four members (seams through the core)
        bub_2d = {k: v for k, v in {**BASE_CFG, **bub_amr}.items() if not k.startswith("patch_icpp(3)")}
        bub_2d.update({"m": 63, "n": 63, "num_patches": 2, "amr": "T", "amr_regrid_int": 0, "amr_max_grid_size": 32, "patch_icpp(2)%alter_patch(1)": "T"})
        bub_2d.update({f"{d}_domain%{e}": v for d in "xy" for e, v in (("beg", 0.0), ("end", 1.0))})
        bub_2d.update({f"bc_{d}%{e}": -3 for d in "xy" for e in ("beg", "end")})
        bub_2d.update({f"amr_block_{e}({d})": v for d in (1, 2) for e, v in (("beg", 16), ("end", 47))})
        for i, w in ((1, 1.0), (2, 0.25)):
            bub_2d.update({f"patch_icpp({i})%{k}": v for k, v in (("geometry", 3), ("x_centroid", 0.5), ("y_centroid", 0.5), ("length_x", w), ("length_y", w))})
            bub_2d.update({f"patch_icpp({i})%vel(1)": 0.0, f"patch_icpp({i})%vel(2)": 0.0})
        spec = ConvergenceSpec(runner=run_amr_check, case_path="", expected_order=0.0, tol=1.0e-8, params=bub_2d)
        cases.append(define_convergence_case("Convergence -> amr_check -> 2D -> bubbles_euler", spec))

        stack.push("AMR -> 1D -> static block", {**amr_1d_base, "amr_regrid_int": 0, "amr_max_grid_size": 64})
        # the bubbly patches meet inside the block, as in the amr_check above
        bub_blk = {**bub_gold, **{k: v for k, v in amr_chk.items() if k.endswith(("x_centroid", "length_x"))}}
        # 1e-9 for these bubble goldens: NVHPC against the amdflang golden differs by up to 1.3e-10; 5e-2 single: GNU single
        # differs from the double golden by up to 2.3e-2 in the bubble variables
        bub_tol = {"override_tol": 1e-9, "override_tol_single": 5e-2}
        cases.append(define_case_d(stack, "bubbles_euler", bub_blk, **bub_tol))
        # the bubble-number transport and a 3-bin polydisperse cloud through the same block, as in the amr_checks above
        cases.append(define_case_d(stack, "bubbles_euler -> adv_n", {**bub_blk, "adv_n": "T"}, **bub_tol))
        cases.append(define_case_d(stack, "bubbles_euler -> polydisperse", {**bub_blk, "nb": 3, "polydisperse": "T", "poly_sigma": 0.3}, **bub_tol))
        # non-reflecting subsonic buffer at both ends: the coarse grid applies it, the block's edges are coarse/fine faces
        cases.append(define_case_d(stack, "CBC", {"bc_x%beg": -6, "bc_x%end": -6}))
        # GRCBC subsonic inflow and outflow relaxing toward a state the initial one is not
        grcbc = {"bc_x%beg": -7, "bc_x%end": -8, "bc_x%pres_in": 1.2, "bc_x%alpha_rho_in(1)": 1.0, "bc_x%alpha_in(1)": 1.0, "bc_x%pres_out": 0.2}
        grcbc.update({f"bc_x%vel_{s}({d})": 0.5 * (d == 1) for s in ("in", "out") for d in (1, 2, 3)})
        cases.append(define_case_d(stack, "grcbc", {**grcbc, **{f"bc_x%grcbc_{k}": "T" for k in ("in", "out", "vel_out")}}))
        cases.append(define_case_d(stack, "teno", {"teno": "T", "teno_CT": 1.0e-6}))
        cases.append(define_case_d(stack, "wenoz", {"wenoz": "T"}))
        cases.append(define_case_d(stack, "null_weights", {"null_weights": "T"}))
        # bc = -4 edits the weights at the rank's boundary columns; the block (64 fine cells, wider than the subdomain) must not see
        # them, so the patch interfaces sit beside its faces (x = 0.27 and 0.73), where the weights matter
        nw4 = {"null_weights": "T", "bc_x%beg": -4, "bc_x%end": -4}
        nw4.update({f"patch_icpp({i})%{k}": v for i, c, w in ((1, 0.135, 0.27), (2, 0.5, 0.46), (3, 0.865, 0.27)) for k, v in (("x_centroid", c), ("length_x", w))})
        cases.append(define_case_d(stack, "null_weights -> bc = -4", nw4))
        cases.append(define_case_d(stack, "null_weights -> bc = -4 -> 2 MPI Ranks", nw4, ppn=2))
        cases.append(define_case_d(stack, "hll_u_interface", {"riemann_solver": 1, "hll_u_interface": "T"}))
        cases.append(define_case_d(stack, "alt_soundspeed", {**amr_two_fluid, "alt_soundspeed": "T"}))
        stack.pop()

        # 3D static block: 26^3 base (WENO5 floor), slabs along z, 12^3 fine block at coarse indices 6..17 per axis
        amr_3d_base = {
            "m": 25,
            "n": 25,
            "p": 25,
            "dt": 2.0e-3,
            "t_step_stop": 6,
            "t_step_save": 6,
            "x_domain%beg": 0.0,
            "x_domain%end": 1.0,
            "y_domain%beg": 0.0,
            "y_domain%end": 1.0,
            "z_domain%beg": 0.0,
            "z_domain%end": 1.0,
            "bc_x%beg": -3,
            "bc_x%end": -3,
            "bc_y%beg": -3,
            "bc_y%end": -3,
            "bc_z%beg": -3,
            "bc_z%end": -3,
            # 3D geometry: the BASE_CFG states as full-x/y slabs along z
            **{
                f"patch_icpp({i})%{key}": val
                for i in (1, 2, 3)
                for key, val in (
                    ("geometry", 9),
                    ("x_centroid", 0.5),
                    ("length_x", 1.0),
                    ("y_centroid", 0.5),
                    ("length_y", 1.0),
                    ("vel(1)", 0.0),
                    ("vel(2)", 0.0),
                    ("vel(3)", 0.0),
                )
            },
            "patch_icpp(1)%z_centroid": 0.05,
            "patch_icpp(1)%length_z": 0.1,
            "patch_icpp(2)%z_centroid": 0.45,
            "patch_icpp(2)%length_z": 0.7,
            "patch_icpp(3)%z_centroid": 0.9,
            "patch_icpp(3)%length_z": 0.2,
            # 2:1 fine block spanning coarse indices 6..17 per axis
            "amr": "T",
            "amr_block_beg(1)": 6,
            "amr_block_beg(2)": 6,
            "amr_block_beg(3)": 6,
            "amr_block_end(1)": 17,
            "amr_block_end(2)": 17,
            "amr_block_end(3)": 17,
        }

        # restart_check: the only 3D AMR restart coverage (the reader validates fine extent per axis)
        stack.push("AMR -> 3D -> static block", {**amr_3d_base, "amr_regrid_int": 0})
        cases.append(define_case_d(stack, "", {"amr_max_grid_size": 13}, restart_check=True))
        cases.append(define_case_d(stack, "bc=-4", {"amr_max_grid_size": 13, **{f"bc_{d}%{e}": -4 for d in "xyz" for e in ("beg", "end")}}))
        stack.pop()

        # 3D dynamic regrid: the only 3D tagger/clusterer/regrid coverage. Density-gradient tags fire on both z-interfaces,
        # and candidate boxes exceed amr_maxc_fit and tile in x/y (amr_max_blocks=16 covers the 2x2 tiling of both).
        stack.push(
            "AMR -> 3D -> dynamic regrid",
            {
                **amr_3d_base,
                "amr_regrid_int": 2,
                "amr_tag_eps": 0.1,
                "amr_buf": 2,
                "amr_max_blocks": 16,
            },
        )
        cases.append(define_case_d(stack, "", {"amr_max_grid_size": 13}))
        stack.pop()

        # two-fluid: material interface (density ratio 10) at x=0.5 inside the initial block; uniform p and u advect it under regrid
        eps_a = 1.0e-6
        stack.push(
            "AMR -> 1D -> two-fluid",
            {
                **amr_1d_base,
                "amr_regrid_int": 2,
                "amr_tag_eps": 0.1,
                "amr_buf": 2,
                "num_fluids": 2,
                "mpp_lim": "T",
                "fluid_pp(2)%gamma": 1.0e00 / (1.6e00 - 1.0e00),
                "fluid_pp(2)%pi_inf": 0.0,
                "fluid_pp(2)%cv": 0.0,
                "fluid_pp(2)%qv": 0.0,
                "fluid_pp(2)%qvp": 0.0,
                "patch_icpp(1)%pres": 1.0,
                "patch_icpp(2)%pres": 1.0,
                "patch_icpp(3)%pres": 1.0,
                "patch_icpp(1)%vel(1)": 0.5,
                "patch_icpp(2)%vel(1)": 0.5,
                "patch_icpp(3)%vel(1)": 0.5,
                "patch_icpp(2)%x_centroid": 0.3,
                "patch_icpp(2)%length_x": 0.4,
                "patch_icpp(3)%x_centroid": 0.75,
                "patch_icpp(3)%length_x": 0.5,
                "patch_icpp(1)%alpha_rho(1)": (1.0 - eps_a) * 1.0,
                "patch_icpp(1)%alpha_rho(2)": eps_a * 10.0,
                "patch_icpp(1)%alpha(1)": 1.0 - eps_a,
                "patch_icpp(1)%alpha(2)": eps_a,
                "patch_icpp(2)%alpha_rho(1)": (1.0 - eps_a) * 1.0,
                "patch_icpp(2)%alpha_rho(2)": eps_a * 10.0,
                "patch_icpp(2)%alpha(1)": 1.0 - eps_a,
                "patch_icpp(2)%alpha(2)": eps_a,
                "patch_icpp(3)%alpha_rho(1)": eps_a * 1.0,
                "patch_icpp(3)%alpha_rho(2)": (1.0 - eps_a) * 10.0,
                "patch_icpp(3)%alpha(1)": eps_a,
                "patch_icpp(3)%alpha(2)": 1.0 - eps_a,
            },
        )
        cases.append(define_case_d(stack, "", {}))
        # THINC interface compression on the advecting interface (WENO + int_comp under regrid)
        stack.push("thinc", {"int_comp": 1})
        cases.append(define_case_d(stack, "", {}))
        stack.pop()
        # 6-equation model on the same interface advection: per-stage pressure relaxation runs per member after the batched RK update
        stack.push("6eq", {"model_eqns": 3})
        cases.append(define_case_d(stack, "", {}))
        # with a body force: the fine hooks must apply it before relaxing, in the coarse stage's order
        cases.append(define_case_d(stack, "body force", {"bf_x": "T", "k_x": 1, "w_x": 1, "p_x": 1, "g_x": 10}))
        stack.pop()
        # a stiffened-gas / ideal-gas interface crossing a static block's low face at uniform p and u (#2503): the volume fractions'
        # reflux must correct their alpha*div(u) source with the flux, or the interface loses p/u equilibrium at the face
        stiff = {"amr_regrid_int": 0, "fluid_pp(1)%eos": "stiffened_gas", "fluid_pp(1)%gamma": 1.0 / 3.4, "fluid_pp(1)%pi_inf": 4.4 * 10.0 / 3.4}
        # the interface starts one coarse cell upstream of the face (x = 15/64), so it crosses the outside cell and the face
        stiff.update({"patch_icpp(2)%x_centroid": 0.1671875, "patch_icpp(2)%length_x": 0.134375, "patch_icpp(3)%x_centroid": 0.6171875, "patch_icpp(3)%length_x": 0.765625})
        cases.append(define_case_d(stack, "stiffened gas at a static block face", stiff))
        # the subcycled state reflux takes alpha from the step-start state
        cases.append(define_case_d(stack, "stiffened gas at a static block face -> subcycle", {**stiff, "amr_subcycle": "T"}))
        # HLL Method 1: the source is u*(alpha*_l - alpha*_r)/dx with the interface alphas, which the registers carry per fluid
        cases.append(define_case_d(stack, "stiffened gas at a static block face -> HLL", {**stiff, "riemann_solver": 1}))
        stack.pop()

        # hypoelasticity: 1D hypoelastic shock config on a static 2:1 block; the fine swap recomputes the
        # spacing-dependent FD coefficients of the stress source.
        stack.push(
            "AMR -> 1D -> hypoelastic static block",
            {
                **amr_1d_base,
                "amr_regrid_int": 0,
                "amr_max_grid_size": 64,  # untiled (32-cell block); the batched advance is the default path
                # stiff water EOS: c ~ 83; dt=5e-5 keeps the 2:1 fine block at CFL ~ 0.5
                "dt": 5.0e-5,
                "hypoelasticity": "T",
                "riemann_solver": 1,
                "fd_order": 4,
                "fluid_pp(1)%gamma": 0.3,
                "fluid_pp(1)%eos": "stiffened_gas",
                "fluid_pp(1)%pi_inf": 7.8e05,
                "fluid_pp(1)%G": 1.0e05,
                "patch_icpp(1)%pres": 1.0e06,
                "patch_icpp(1)%alpha_rho(1)": 1000.0e00,
                "patch_icpp(2)%pres": 1.0e05,
                "patch_icpp(2)%alpha_rho(1)": 1000.0e00,
                "patch_icpp(3)%pres": 5.0e05,
                "patch_icpp(3)%alpha_rho(1)": 1000.0e00,
                "patch_icpp(1)%tau_e(1)": 0.0e-00,
                "patch_icpp(2)%tau_e(1)": 0.0e-00,
                "patch_icpp(3)%tau_e(1)": 0.0e-00,
            },
        )
        cases.append(define_case_d(stack, "", {}))
        cases.append(define_case_d(stack, "hypo_hll_interface_rhs", {"hypo_hll_interface_rhs": "T"}))
        cases.append(define_case_d(stack, "riemann_hypo_ADC", {"riemann_solver": 2, "riemann_hypo_ADC": "T"}))
        # regrid tagged on the pressure, which excludes the elastic energy
        cases.append(define_case_d(stack, "dynamic regrid -> tag pressure", {"amr_regrid_int": 2, "amr_tag_eps": 0.05, "amr_buf": 2, "amr_tag_var": 4}))
        # continuum damage on hypoelasticity: cell-local source
        stack.push("cont_damage", {"cont_damage": "T", "tau_star": 0.0, "cont_damage_s": 2.0, "alpha_bar": 1e-4})
        cases.append(define_case_d(stack, "", {}))
        stack.pop()
        stack.pop()

        # acoustic source: sine pulse on the coarse grid with a static fine block downstream
        stack.push(
            "AMR -> 1D -> acoustic static block",
            {
                **amr_1d_base,
                "amr_regrid_int": 0,
                "amr_block_beg(1)": 28,
                "dt": 2.0e-3,
                "t_step_stop": 200,
                "t_step_save": 200,
                # uniform quiescent background
                "patch_icpp(1)%pres": 1.0,
                "patch_icpp(2)%pres": 1.0,
                "patch_icpp(3)%pres": 1.0,
                "patch_icpp(1)%alpha_rho(1)": 1.0,
                "patch_icpp(2)%alpha_rho(1)": 1.0,
                "patch_icpp(3)%alpha_rho(1)": 1.0,
                "acoustic_source": "T",
                "acoustic(1)%support": 1,
                "acoustic(1)%loc(1)": 0.1,
                "acoustic(1)%pulse": 1,
                "acoustic(1)%wavelength": 0.2,
            },
        )
        # override_tol 1e-8 (both cases): intel -O3 drifts past the 1e-12 default
        cases.append(define_case_d(stack, "", {"amr_max_grid_size": 32}, override_tol=1.0e-8))
        cases.append(define_case_d(stack, "dipole", {"amr_max_grid_size": 32, "acoustic(1)%dipole": "T"}, override_tol=1.0e-8))
        # dynamic regrid chasing the emitted wave
        stack.push("dynamic regrid", {"amr_regrid_int": 2, "amr_tag_eps": 0.01, "amr_buf": 2})
        cases.append(define_case_d(stack, "", {"amr_max_grid_size": 32}, override_tol=1.0e-8))
        stack.pop()
        stack.pop()

        # acoustic source under a block: every level deposits the cell average of one kernel whose width the base grid sets, so the
        # block core matches a uniform fine grid that keeps that width (amr_check doubles support_width); the support (cells
        # 23..40) lies inside the block (16..47), or across its face at x = 0.25
        quiet = {f"patch_icpp({i})%{k}": 1.0 for i in (1, 2, 3) for k in ("pres", "alpha_rho(1)")}
        ac_blk = {**quiet, "acoustic_source": "T", "acoustic(1)%support": 1, "acoustic(1)%loc(1)": 0.5, "acoustic(1)%pulse": 2}
        ac_blk.update({"acoustic(1)%delay": 0.001, "acoustic(1)%gauss_sigma_time": 0.01})
        stack.push("AMR -> 1D -> acoustic source under block", {**amr_1d_base, **ac_blk, "amr_regrid_int": 0, "t_step_stop": 40, "t_step_save": 40})
        cases.append(define_case_d(stack, "", {}))
        cases.append(define_case_d(stack, "regrid", {"amr_regrid_int": 5, "amr_tag_eps": 0.001, "amr_buf": 2}))
        cases.append(define_case_d(stack, "amr_subcycle", {"amr_subcycle": "T"}))
        cases.append(define_case_d(stack, "two levels", {"amr_max_level": 2, "amr_max_blocks": 8}))
        # three levels under regrid: level-3 tags come from level-2 blocks (4 fine cells per base cell)
        cases.append(define_case_d(stack, "three levels -> regrid", {"amr_max_level": 3, "amr_max_blocks": 16, "amr_regrid_int": 5, "amr_tag_eps": 0.001, "amr_buf": 2}))
        cases.append(define_case_d(stack, "across face", {"acoustic(1)%loc(1)": 0.25}))
        cases.append(define_case_d(stack, "across face -> regrid", {"acoustic(1)%loc(1)": 0.25, "amr_regrid_int": 5, "amr_tag_eps": 0.001, "amr_buf": 2}))
        stack.pop()
        chk_ac = {k: v for k, v in {**BASE_CFG, **amr_1d_base, **ac_blk}.items() if not k.startswith("amr")}
        spec = ConvergenceSpec(runner=run_amr_check, case_path="", expected_order=0.0, tol=1.0e-10, params={**chk_ac, "amr_block_beg(1)": 16, "amr_block_end(1)": 47})
        cases.append(define_convergence_case("Convergence -> amr_check -> 1D -> acoustic source under block", spec))
        # viscous: single-fluid Sod, Re=100, under regrid; viscous fluxes reflux through the same registers as advective ones
        stack.push(
            "AMR -> 1D -> viscous",
            {
                **amr_1d_base,
                "amr_regrid_int": 2,
                "amr_tag_eps": 0.1,
                "amr_buf": 2,
                "viscous": "T",
                "weno_Re_flux": "T",
                "weno_Re_flux_compact": "T",
                "weno_avg": "T",
                "fluid_pp(1)%Re(1)": 100.0,
            },
        )
        cases.append(define_case_d(stack, "", {}))
        # power-law viscosity: the shear rate comes from the fine block's own velocity gradients
        nn = {"non_newtonian": "T", "tau0": 0.0, "K": 1.0e-2, "nn": 0.5, "mu_max": 1.0e-2, "mu_min": 1.0e-6, "hb_m": 1000.0}
        cases.append(define_case_d(stack, "non_newtonian", {f"fluid_pp(1)%{k}": v for k, v in nn.items()}))
        stack.pop()

        # multi-block: density interfaces at x=0.25 and 0.75 (~32 coarse cells apart, > buff_size + 2*amr_buf), so
        # clustering forms two blocks; both blocks' flux registers are filled from one coarse RHS.
        stack.push(
            "AMR -> 1D -> multi-block",
            {
                **amr_1d_base,
                "amr_regrid_int": 2,
                "amr_tag_eps": 0.1,
                "amr_buf": 2,
                "amr_max_blocks": 4,
                "patch_icpp(1)%x_centroid": 0.125,
                "patch_icpp(1)%length_x": 0.25,
                "patch_icpp(1)%alpha_rho(1)": 1.0,
                "patch_icpp(1)%pres": 1.0,
                "patch_icpp(2)%x_centroid": 0.5,
                "patch_icpp(2)%length_x": 0.5,
                "patch_icpp(2)%alpha_rho(1)": 0.2,
                "patch_icpp(2)%pres": 1.0,
                "patch_icpp(3)%x_centroid": 0.875,
                "patch_icpp(3)%length_x": 0.25,
                "patch_icpp(3)%alpha_rho(1)": 1.0,
                "patch_icpp(3)%pres": 1.0,
            },
        )
        cases.append(define_case_d(stack, "", {"amr_max_grid_size": 32}))
        stack.pop()

        # viscous + two-fluid + multi-block: two material interfaces (density ratio 10) with a velocity step across each,
        # so both blocks reflux viscous and per-fluid species fluxes under regrid.
        stack.push(
            "AMR -> 1D -> viscous multifluid multiblock",
            {
                **amr_1d_base,
                "amr_regrid_int": 2,
                "amr_tag_eps": 0.1,
                "amr_buf": 2,
                "amr_max_blocks": 4,
                "num_fluids": 2,
                "mpp_lim": "T",
                "viscous": "T",
                "weno_Re_flux": "T",
                "weno_avg": "T",
                "fluid_pp(1)%Re(1)": 100.0,
                "fluid_pp(2)%gamma": 1.0e00 / (1.6e00 - 1.0e00),
                "fluid_pp(2)%pi_inf": 0.0,
                "fluid_pp(2)%cv": 0.0,
                "fluid_pp(2)%qv": 0.0,
                "fluid_pp(2)%qvp": 0.0,
                "fluid_pp(2)%Re(1)": 100.0,
                # fluid1 | fluid2 | fluid1 => total-density interfaces at x=0.25 and x=0.75
                "patch_icpp(1)%x_centroid": 0.125,
                "patch_icpp(1)%length_x": 0.25,
                "patch_icpp(1)%pres": 1.0,
                "patch_icpp(1)%vel(1)": 0.5,
                "patch_icpp(1)%alpha_rho(1)": (1.0 - eps_a) * 1.0,
                "patch_icpp(1)%alpha_rho(2)": eps_a * 10.0,
                "patch_icpp(1)%alpha(1)": 1.0 - eps_a,
                "patch_icpp(1)%alpha(2)": eps_a,
                "patch_icpp(2)%x_centroid": 0.5,
                "patch_icpp(2)%length_x": 0.5,
                "patch_icpp(2)%pres": 1.0,
                "patch_icpp(2)%vel(1)": 0.3,
                "patch_icpp(2)%alpha_rho(1)": eps_a * 1.0,
                "patch_icpp(2)%alpha_rho(2)": (1.0 - eps_a) * 10.0,
                "patch_icpp(2)%alpha(1)": eps_a,
                "patch_icpp(2)%alpha(2)": 1.0 - eps_a,
                "patch_icpp(3)%x_centroid": 0.875,
                "patch_icpp(3)%length_x": 0.25,
                "patch_icpp(3)%pres": 1.0,
                "patch_icpp(3)%vel(1)": 0.5,
                "patch_icpp(3)%alpha_rho(1)": (1.0 - eps_a) * 1.0,
                "patch_icpp(3)%alpha_rho(2)": eps_a * 10.0,
                "patch_icpp(3)%alpha(1)": 1.0 - eps_a,
                "patch_icpp(3)%alpha(2)": eps_a,
            },
        )
        cases.append(define_case_d(stack, "", {}))
        stack.pop()

        # surface tension: a static capillary droplet (6-equation model, HLLC) in a periodic box. The block cuts the interface,
        # so the capillary flux crosses its faces (refluxed without viscous) and the fine gradient reads the block's ghosts.
        st_drop = {
            "m": 47,
            "n": 47,
            "p": 0,
            "dt": 3.0e-4,
            "t_step_stop": 20,
            "t_step_save": 20,
            "num_patches": 2,
            "num_fluids": 2,
            "model_eqns": 3,
            "mpp_lim": "T",
            "mixture_err": "T",
            "mapped_weno": "T",
            "x_domain%beg": 0.0,
            "x_domain%end": 1.0,
            "y_domain%beg": 0.0,
            "y_domain%end": 1.0,
            **{f"bc_{d}%{e}": -1 for d in "xy" for e in ("beg", "end")},
            "surface_tension": "T",
            "sigma": 0.05,
            "fluid_pp(1)%eos": "stiffened_gas",
            "fluid_pp(1)%gamma": 1.0 / 1.1,
            "fluid_pp(1)%pi_inf": 21.0 / 1.1,
            "fluid_pp(2)%eos": "ideal_gas",
            "fluid_pp(2)%gamma": 2.5,
            "patch_icpp(1)%geometry": 3,
            "patch_icpp(1)%x_centroid": 0.5,
            "patch_icpp(1)%y_centroid": 0.5,
            "patch_icpp(1)%length_x": 1.0,
            "patch_icpp(1)%length_y": 1.0,
            "patch_icpp(1)%alpha_rho(1)": 1.0e-6,
            "patch_icpp(1)%alpha_rho(2)": 0.1,
            "patch_icpp(1)%alpha(1)": 1.0e-6,
            "patch_icpp(1)%alpha(2)": 1.0 - 1.0e-6,
            "patch_icpp(1)%cf_val": 0,
            "patch_icpp(2)%geometry": 2,
            "patch_icpp(2)%x_centroid": 0.5,
            "patch_icpp(2)%y_centroid": 0.5,
            "patch_icpp(2)%radius": 0.2,
            "patch_icpp(2)%alter_patch(1)": "T",
            "patch_icpp(2)%smoothen": "T",
            "patch_icpp(2)%smooth_patch_id": 1,
            "patch_icpp(2)%smooth_coeff": 0.95,
            "patch_icpp(2)%pres": 1.0,
            "patch_icpp(2)%alpha_rho(1)": 1.0,
            "patch_icpp(2)%alpha_rho(2)": 1.0e-7,
            "patch_icpp(2)%alpha(1)": 1.0 - 1.0e-6,
            "patch_icpp(2)%alpha(2)": 1.0e-6,
            "patch_icpp(2)%cf_val": 1,
            **{f"patch_icpp({i})%vel({d})": 0.0 for i in (1, 2) for d in (1, 2)},
        }
        st_blk = {"amr": "T", "amr_block_beg(1)": 24, "amr_block_end(1)": 41, "amr_block_beg(2)": 12, "amr_block_end(2)": 35}
        stack.push("AMR -> 2D -> surface tension droplet", {**st_drop, **st_blk, "amr_regrid_int": 0})
        cases.append(define_case_d(stack, "", {}))
        # pre_process rejects the 48-cell grid on two ranks; on 64 the block spans the rank seam (cell 32 either way)
        cases.append(define_case_d(stack, "2 MPI Ranks", {"m": 63, "n": 63}, ppn=2))
        cases.append(define_case_d(stack, "regrid", {"amr_regrid_int": 5, "amr_tag_eps": 0.1, "amr_max_blocks": 16}))
        cases.append(define_case_d(stack, "amr_subcycle", {"amr_subcycle": "T"}))
        # 2x2 tiles: the capillary flux at a seam reads the corner ghosts, which must match the diagonal tile
        cases.append(define_case_d(stack, "tiles", {"amr_max_grid_size": 12}))
        stack.pop()
        # two levels on 64 cells: the level-1 block and its inset level-2 block both cut the interface; both span cell 32 (the rank
        # seam on two ranks)
        st_two = {**st_drop, **st_blk, "m": 63, "n": 63, "amr_regrid_int": 0, "amr_max_level": 2, "amr_max_blocks": 16}
        st_two.update({"amr_block_beg(1)": 30, "amr_block_end(1)": 53, "amr_block_beg(2)": 16, "amr_block_end(2)": 47})
        stack.push("AMR -> 2D -> surface tension droplet -> two levels", st_two)
        cases.append(define_case_d(stack, "", {}))
        cases.append(define_case_d(stack, "amr_subcycle", {"amr_subcycle": "T"}))
        cases.append(define_case_d(stack, "2 MPI Ranks", {}, ppn=2))
        stack.pop()
        # partial densities and momentum to round-off over 50 steps on two levels with 2x2 level-1 tiles, on one and two ranks. Not
        # energy: with surface tension the capillary work u.(div Omega) is a cell-velocity source, so rho*E is not a discrete invariant
        st_cons = {**BASE_CFG, **st_two, "amr_max_grid_size": 16, "t_step_stop": 50, "t_step_save": 5}
        for ppn in (1, 2):
            spec = ConvergenceSpec(runner=run_amr_conservation, case_path="", expected_order=0.0, tol=1.0e-13, params=st_cons, num_ranks=ppn)
            spec.cons_vars = [("alpha_rho 1", 1), ("alpha_rho 2", 2), ("x-momentum", 3), ("y-momentum", 4)]
            cases.append(define_convergence_case(f"Convergence -> conservation -> 2D -> surface tension two levels np={ppn}", spec, ppn=ppn))
        # the capillary work at the cell velocity on the level-0 cells next to the block, refluxed momentum included
        spec = ConvergenceSpec(runner=run_capillary_work, case_path="", expected_order=0.0, tol=1.0e-8, params={"2D AMR": {**BASE_CFG, **st_drop, **st_blk, "amr_regrid_int": 0}})
        cases.append(define_convergence_case("Convergence -> Surface Tension -> capillary work -> AMR", spec))
        # the block core's first step must match the fine grid's: a square drop with its edges on base-grid faces (so both
        # start from the same state) inside the core of the default block (central half)
        chk_st = {k: v for k, v in {**BASE_CFG, **st_drop}.items() if "smooth" not in k and k != "patch_icpp(2)%radius"}
        chk_st.update({"m": 63, "n": 63, "patch_icpp(2)%geometry": 3, "patch_icpp(2)%length_x": 0.25, "patch_icpp(2)%length_y": 0.25})
        spec = ConvergenceSpec(runner=run_amr_check, case_path="", expected_order=0.0, tol=1.0e-8, params=chk_st)
        cases.append(define_convergence_case("Convergence -> amr_check -> 2D -> surface tension", spec))

        # static immersed boundary: a fixed circular body on a static fine block. Each fine block builds its own IB
        # markers/ghost points and applies the IB state correction. buff_size is floored to 10 by ib, so the 64x64 base
        # and the 24-cell block (20..43) satisfy the block guards.
        stack.push(
            "AMR -> 2D -> static IBM circle",
            {
                "m": 63,
                "n": 63,
                "p": 0,
                "dt": 1.0e-4,
                "t_step_stop": 10,
                "t_step_save": 10,
                "num_patches": 1,
                "mixture_err": "T",
                "mapped_weno": "T",
                "mp_weno": "T",
                "x_domain%beg": 0.0,
                "x_domain%end": 1.0,
                "y_domain%beg": 0.0,
                "y_domain%end": 1.0,
                "bc_x%beg": -3,
                "bc_x%end": -3,
                "bc_y%beg": -3,
                "bc_y%end": -3,
                # single uniform patch: quiescent flow drifting toward +x
                "patch_icpp(1)%geometry": 3,
                "patch_icpp(1)%x_centroid": 0.5,
                "patch_icpp(1)%y_centroid": 0.5,
                "patch_icpp(1)%length_x": 1.0,
                "patch_icpp(1)%length_y": 1.0,
                "patch_icpp(1)%vel(1)": 0.1,
                "patch_icpp(1)%vel(2)": 0.0,
                "patch_icpp(1)%pres": 1.0,
                "patch_icpp(1)%alpha_rho(1)": 1.0,
                "patch_icpp(1)%alpha(1)": 1.0,
                # static circular body at the domain center, inside the fine block
                "ib": "T",
                "num_ibs": 1,
                "fd_order": 2,
                "viscous": "F",
                "patch_ib(1)%geometry": 2,
                "patch_ib(1)%x_centroid": 0.5,
                "patch_ib(1)%y_centroid": 0.5,
                "patch_ib(1)%radius": 0.1,
                "patch_ib(1)%slip": "F",
                # static fine block covering the body (2:1)
                "amr": "T",
                "amr_block_beg(1)": 20,
                "amr_block_beg(2)": 20,
                "amr_block_end(1)": 43,
                "amr_block_end(2)": 43,
                "amr_regrid_int": 0,
            },
        )
        cases.append(define_case_d(stack, "", {"amr_max_grid_size": 32}))
        # the body sits in the block's core, so the fine IB state must reproduce the uniform fine-grid run there
        chk_ib = {**BASE_CFG, "amr_max_grid_size": 32}
        for mod in stack.mods:
            chk_ib.update(mod)
        spec = ConvergenceSpec(runner=run_amr_check, case_path="", expected_order=0.0, tol=1.0e-8, params=chk_ib)
        cases.append(define_convergence_case("Convergence -> amr_check -> 2D -> immersed body", spec))
        # ib_visc_compact (default T with weno_Re_flux) on the fine block reads the fine markers, so the compact faces match
        visc_ib = {"viscous": "T", "fluid_pp(1)%Re(1)": 1000.0, "weno_Re_flux": "T", "weno_avg": "T", "ib_visc_compact": "T"}
        spec = ConvergenceSpec(runner=run_amr_check, case_path="", expected_order=0.0, tol=1.0e-8, params={**chk_ib, **visc_ib})
        cases.append(define_convergence_case("Convergence -> amr_check -> 2D -> immersed body -> ib_visc_compact", spec))
        # weno_Re_flux_compact on every face (no ib_visc_compact override): the face difference uses the fine block's own spacing
        spec = ConvergenceSpec(runner=run_amr_check, case_path="", expected_order=0.0, tol=1.0e-8, params={**chk_ib, **visc_ib, "ib_visc_compact": "F", "weno_Re_flux_compact": "T"})
        cases.append(define_convergence_case("Convergence -> amr_check -> 2D -> immersed body -> weno_Re_flux_compact", spec))
        # Isothermal wall without chemistry (gas T = 2.5, Twall = 1.5): the fine ghost state carries Twall into the Fourier flux
        isothermal = {"patch_ib(1)%thermal_bc": 1, "patch_ib(1)%Twall": 1.5, "fluid_pp(1)%k_therm": 1.0e-3, "fluid_pp(1)%cv": 1.0}
        cases.append(define_case_d(stack, "isothermal", {"amr_max_grid_size": 32, **isothermal}))
        spec = ConvergenceSpec(runner=run_amr_check, case_path="", expected_order=0.0, tol=1.0e-8, params={**chk_ib, **isothermal})
        cases.append(define_convergence_case("Convergence -> amr_check -> 2D -> immersed body -> isothermal", spec))
        # An injection port under ib_flux_wall (no chemistry): the block lays out its own port faces' wall fields
        port = {"patch_ib(1)%v_blow": 0.05, "patch_ib(1)%inj_fluid": 1, "patch_ib(1)%inj_rho": 1.5, "patch_ib(1)%inj_radius": 0.06}
        port.update({"patch_ib(1)%inj_center(1)": 0.1, "ib_flux_wall": "T", "riemann_solver": 2})
        cases.append(define_case_d(stack, "inj_fluid port -> ib_flux_wall", {"amr_max_grid_size": 32, **port}))
        spec = ConvergenceSpec(runner=run_amr_check, case_path="", expected_order=0.0, tol=1.0e-8, params={**chk_ib, **port})
        cases.append(define_convergence_case("Convergence -> amr_check -> 2D -> immersed body -> inj_fluid port -> ib_flux_wall", spec))
        # Inert H2/air species and heat diffusion across x = L/2 (300 K air | 500 K H2/N2, same pressure) past the body: the fine
        # frames read the fine markers and the blocks' own ghost conduction temperatures (the coarse ones gave 6e-6 in the core)
        chem_ib = {k: v for k, v in chk_ib.items() if not k.startswith("patch_icpp")}
        chem_ib.update({"x_domain%end": 1.0e-2, "y_domain%end": 1.0e-2, "dt": 1.0e-8, "num_patches": 2, "patch_ib(1)%x_centroid": 5.0e-3})
        chem_ib.update({"patch_ib(1)%y_centroid": 5.0e-3, "patch_ib(1)%radius": 1.0e-3, "chemistry": "T", "cantera_file": "h2o2.yaml"})
        chem_ib.update({"chem_params%diffusion": "T", "chem_params%reactions": "F", "chem_params%transport_model": 1})
        for i, (xc, lx, rho, ys) in enumerate(((5.0e-3, 1.0e-2, 1.17197, {4: 0.232909, 10: 0.767091}), (2.5e-3, 5.0e-3, 0.492694, {1: 0.029919, 10: 0.970081})), 1):
            chem_ib.update({f"patch_icpp({i})%{k}": v for k, v in (("geometry", 3), ("x_centroid", xc), ("y_centroid", 5.0e-3), ("length_x", lx), ("length_y", 1.0e-2))})
            chem_ib.update({f"patch_icpp({i})%{k}": v for k, v in (("vel(1)", 0.0), ("vel(2)", 0.0), ("pres", 101325.0), ("alpha_rho(1)", rho), ("alpha(1)", 1.0))})
            chem_ib.update({f"patch_icpp({i})%Y({s})": y for s, y in ys.items()})
        chem_ib["patch_icpp(2)%alter_patch(1)"] = "T"
        spec = ConvergenceSpec(runner=run_amr_check, case_path="", expected_order=0.0, tol=1.0e-8, params=chem_ib)
        spec.extra_args = ["--", "-j", "4"]
        cases.append(define_convergence_case("Convergence -> amr_check -> 2D -> immersed body -> chemistry diffusion", spec))
        # The fine ghosts' T_cond survives a restart (ib_tcond_<step>_L1.dat beside the coarse file); at an isothermal wall it is the
        # mirror temperature, not the ghost's own
        tc_rst = {**chem_ib, "amr_max_grid_size": 32, "t_step_stop": 4, "t_step_save": 4, "patch_ib(1)%thermal_bc": 1, "patch_ib(1)%Twall": 400.0}
        cases.append(define_case_d(stack, "chemistry diffusion -> isothermal", tc_rst, restart_check=True))
        # patch_ib%wall_column on the static block: the block's ghosts carry their own columns, the WCOL limit (cfl_adap_dt) takes the
        # min over the levels; on 2 ranks, and across restarts (ib_wcol_<n>_L1.dat beside the level-0 ib_wcol file)
        wcol = {**tc_rst, "patch_ib(1)%wall_column": "T", "cfl_adap_dt": "T", "cfl_target": 0.5, "n_start": 0, "t_save": 2.0e-7, "t_stop": 4.0e-7}
        cases.append(define_case_d(stack, "chemistry diffusion -> wall_column", wcol))
        # a static IB block fits a rank's subdomain: the domain doubled in y, split there, with the body on the rank seam
        wcol2 = {**wcol, "n": 127, "y_domain%end": 2.0e-2, "patch_ib(1)%y_centroid": 1.0e-2, "amr_block_beg(2)": 52, "amr_block_end(2)": 75}
        wcol2.update({f"patch_icpp({i})%{k}": v for i in (1, 2) for k, v in (("y_centroid", 1.0e-2), ("length_y", 2.0e-2))})
        cases.append(define_case_d(stack, "chemistry diffusion -> wall_column -> 2 MPI Ranks", wcol2, ppn=2))
        cases.append(define_case_d(stack, "chemistry diffusion -> wall_column -> restart", wcol, restart_check=True))
        # ib_heat_wrt books each column's guard heat once, on the finest level holding its ghost
        cases.append(define_case_d(stack, "chemistry diffusion -> wall_column -> ib_heat_wrt", {**wcol, "ib_heat_wrt": "T"}))
        # Isothermal wall with chemistry: the fine ghosts' T_cond carries Twall into the diffusion flux; inert at 400 K, and at 1200 K
        # with the gas reactions on
        for tag, tw, rx in (("isothermal", 400.0, "F"), ("isothermal -> reactions", 1200.0, "T")):
            iso = {"patch_ib(1)%thermal_bc": 1, "patch_ib(1)%Twall": tw, "chem_params%reactions": rx}
            spec = ConvergenceSpec(runner=run_amr_check, case_path="", expected_order=0.0, tol=1.0e-8, params={**chem_ib, **iso})
            spec.extra_args = ["--", "-j", "4"]
            cases.append(define_convergence_case(f"Convergence -> amr_check -> 2D -> immersed body -> chemistry diffusion -> {tag}", spec))
        # Mean pressure gradient and heat source past the body: the fine body-force hook zeroes them in the block's own solid cells
        # (the periodic body case alone leaves 9e-9 next to the body, hence tol 1e-7 for mean_dpdx)
        periodic = {f"bc_{d}%{e}": -1 for d in "xy" for e in ("beg", "end")}
        spec = ConvergenceSpec(runner=run_amr_check, case_path="", expected_order=0.0, tol=1.0e-7, params={**chk_ib, **periodic, "mean_dpdx(1)": -5.0})
        cases.append(define_convergence_case("Convergence -> amr_check -> 2D -> immersed body -> mean_dpdx", spec))
        spec = ConvergenceSpec(runner=run_amr_check, case_path="", expected_order=0.0, tol=1.0e-8, params={**chem_ib, **periodic, "mean_qdot": 1.0e11})
        spec.extra_args = ["--", "-j", "4"]
        cases.append(define_convergence_case("Convergence -> amr_check -> 2D -> immersed body -> chemistry diffusion -> mean_qdot", spec))
        # STL body on the static block: Circle_IBM.stl (0.1 across) scaled to the same radius-0.1 disc, drawn on the fine cells
        stl = {"patch_ib(1)%geometry": 5, "patch_ib(1)%model_id": 1, "num_stl_models": 1, "stl_models(1)%model_threshold": 0.95}
        stl["stl_models(1)%model_filepath"] = os.path.join(common.MFC_EXAMPLE_DIRPATH, "2D_ibm_stl_test", "Circle_IBM.stl")
        stl.update({f"stl_models(1)%model_scale({i})": 2.0 for i in (1, 2, 3)})
        stl.update({f"stl_models(1)%model_translate({i})": -0.05 for i in (1, 2)})
        cases.append(define_case_d(stack, "stl", {"amr_max_grid_size": 32, **stl}))
        spec = ConvergenceSpec(runner=run_amr_check, case_path="", expected_order=0.0, tol=1.0e-8, params={**chk_ib, **stl})
        cases.append(define_convergence_case("Convergence -> amr_check -> 2D -> immersed body -> stl", spec))
        # The reacting carbon cylinder of examples/2D_ibm_reacting_surface (1200 K wall, gas reactions) in a closed 4D box, the body
        # in the block's core: each block solves the surface balance at its own ghost points. Each absent species is seeded at 1e-4
        # (from N2): amr_check scales a variable by its own largest value, so a trace radical would read its roundoff as O(1).
        L = 8.0e-3
        react = {"x_domain%end": L, "y_domain%end": L, "m": 63, "n": 63, "dt": 5.0e-8, "t_step_start": 0, "cfl_adap_dt": "F", "bc_x%grcbc_in": "F"}
        react.update({f"bc_{d}%{e}": -3 for d in "xy" for e in ("beg", "end")})
        react.update({f"patch_icpp(1)%{k}": v for k, v in (("x_centroid", L / 2), ("y_centroid", L / 2), ("length_x", L), ("length_y", L))})
        react.update({"patch_ib(1)%x_centroid": L / 2, "patch_ib(1)%y_centroid": L / 2, "parallel_io": "F", "format": 1, "precision": 2})
        react.update({f"patch_icpp(1)%Y({k})": 1.0e-4 for k in (1, 3, 7, 8, 9, 10, 11)})
        react["patch_icpp(1)%Y(6)"] = 0.760557 - 7.0e-4
        react.update({"amr": "T", "amr_regrid_int": 0, "amr_max_grid_size": 32, **{f"amr_block_{e}({d})": v for d in (1, 2) for e, v in (("beg", 16), ("end", 47))}})
        spec = ConvergenceSpec(runner=run_amr_check, case_path="examples/2D_ibm_reacting_surface/case.py", expected_order=0.0, tol=1.0e-8, params=react)
        spec.extra_args = ["--", "-j", "4"]
        cases.append(define_convergence_case("Convergence -> amr_check -> 2D -> immersed body -> reacting surface", spec))
        # The same with the energy-balance wall, the initial thermal layer (the block evaluates it on its own cells, so its initial
        # data is the fine grid's) and ib_flux_wall (the block's own wall fields)
        for label, extra in (("thermal_bc = 2", {"patch_ib(1)%thermal_bc": 2}), ("thermal_layer", {"patch_ib(1)%thermal_layer": 3.0e-4}), ("ib_flux_wall", {"ib_flux_wall": "T"})):
            # 1e-7 for the energy balance: its bracketed solve stops at its own tolerance (5.6e-9 measured on MI250X)
            tol = 1.0e-7 if "thermal_bc" in label else 1.0e-8
            spec = ConvergenceSpec(runner=run_amr_check, case_path="examples/2D_ibm_reacting_surface/case.py", expected_order=0.0, tol=tol, params={**react, **extra})
            # level 0 starts from pre_process's layer at the coarse centres, the block from its own
            spec.extra_args = (["--ic-on-blocks"] if "thermal_layer" in label else []) + ["--", "-j", "4"]
            cases.append(define_convergence_case(f"Convergence -> amr_check -> 2D -> immersed body -> reacting surface -> {label}", spec))
        # Body force and torque from the face fluxes: taken on the fine block, which covers the body, so D/ib_forces.dat is the
        # fine-grid force (the coarse faces under the block are skipped)
        cases.append(define_case_d(stack, "ib forces", {"amr_max_grid_size": 32, "ib_state_wrt": "T", "ib_force_wrt": "T"}))
        # The default TSC image points read solid ghost cells and the fine block's halo; these run the inverse-distance opt-out
        # (ib_ip_interp = 1). Quiescent at a realistic pressure, the exact solution is the initial state.
        cases.append(define_case_d(stack, "ib_ip_interp=1", {"amr_max_grid_size": 32, "ib_ip_interp": 1}))
        tsc_rest = {"dt": 1.0e-6, "patch_icpp(1)%pres": 1.0e5, "patch_icpp(1)%alpha_rho(1)": 1.2, "patch_icpp(1)%vel(1)": 0.0}
        cases.append(define_case_d(stack, "ib_ip_interp=1 quiescent", {"amr_max_grid_size": 32, "ib_ip_interp": 1, **tsc_rest}))
        # A circle spinning in gas at rest: the fine block's ghost pressure carries the centripetal term of the wall point
        cases.append(define_case_d(stack, "spinning", {"amr_max_grid_size": 32, "patch_ib(1)%moving_ibm": 1, "patch_ib(1)%angular_vel(3)": 300.0, **tsc_rest}))
        # The wall-value ghost velocity (ib_wall_order = 1, the opt-out of the default quadratic fill, whose two TSC probes reach
        # up to two fine cells off the no-slip wall)
        cases.append(define_case_d(stack, "ib_wall_order=1", {"amr_max_grid_size": 32, "ib_wall_order": 1}))
        # body options that act through the ghost-point update shared by the fine blocks
        cases.append(define_case_d(stack, "slip", {"amr_max_grid_size": 32, "patch_ib(1)%slip": "T"}))
        # ghost-state options of the slip and viscous walls, both checked with ./mfc.sh amr_check
        cases.append(define_case_d(stack, "slip -> ib_slip_ccst", {"amr_max_grid_size": 32, "patch_ib(1)%slip": "T", "ib_slip_ccst": "T"}))
        cases.append(define_case_d(stack, "viscous", {"amr_max_grid_size": 32, "viscous": "T", "fluid_pp(1)%Re(1)": 1000.0}))
        cases.append(define_case_d(stack, "viscous -> ib_visc_compact", {"amr_max_grid_size": 32, **visc_ib}))
        cases.append(define_case_d(stack, "ib_second_order_vel", {"amr_max_grid_size": 32, "ib_second_order_vel": "T", "ib_ip_min_dist": 1.5}))
        cases.append(define_case_d(stack, "many_ib_patch_parallelism", {"amr_max_grid_size": 32, "many_ib_patch_parallelism": "T"}))
        # dynamic regrid with a static body: boxes expand to contain the body + margin and the fine IB state rebuilds each regrid
        stack.push("dynamic regrid", {"amr_regrid_int": 2, "amr_tag_eps": 1.0e-4, "amr_buf": 2, "t_step_stop": 20, "t_step_save": 20})
        cases.append(define_case_d(stack, "", {"amr_max_grid_size": 32}))
        # 4 ranks (split in y): the body is two rank hops from rank 0, its block's SFC owner, and ranks hold only bodies one hop
        # away (ib_neighborhood_radius), so the block goes to the body's rank (matches np=1 bitwise)
        far = {"m": 255, "n": 47, "x_domain%end": 4.0, "y_domain%end": 0.75, "patch_icpp(1)%x_centroid": 2.0, "patch_icpp(1)%y_centroid": 0.375}
        far.update({"patch_icpp(1)%length_x": 4.0, "patch_icpp(1)%length_y": 0.75, "patch_ib(1)%x_centroid": 3.5, "patch_ib(1)%y_centroid": 0.375})
        far.update({"amr_max_grid_size": 32, **{f"amr_block_{e}({d})": v for d, b in ((1, 216), (2, 16)) for e, v in (("beg", b), ("end", b + 15))}})
        cases.append(define_case_d(stack, "body far from its SFC owner np=4", far, ppn=4))
        # a non-box body: the containment box is the bounding radius the marker drawing uses (#2241)
        cases.append(define_case_d(stack, "ellipse", {"amr_max_grid_size": 32, "patch_ib(1)%geometry": 6, "patch_ib(1)%length_x": 0.26, "patch_ib(1)%length_y": 0.14}))
        # an STL body: the containment box is the model's rotated box
        cases.append(define_case_d(stack, "stl", {"amr_max_grid_size": 32, **stl}))
        # quartic prolongation next to a body: the admissibility fallback to limited linear guards the fills
        cases.append(define_case_d(stack, "quartic prolongation", {"amr_prolong": 2}))
        # The only distributed AMR+IB coverage: at ppn=1 the level-1 tag path and per-level (index, parent) gather are skipped.
        # Guards that each rank filling only its own level-0 cells of the body bbox yields the same box set as filling all of it.
        # Grid/body resized for this arm: an untiled IB block must fit each rank's local extent (128^2: 2*24 - 1 = 47 <= 63).
        cases.append(
            define_case_d(
                stack,
                "2 MPI Ranks",
                {
                    "m": 127,
                    "n": 127,
                    "patch_ib(1)%radius": 0.05,
                    "amr_block_beg(1)": 52,
                    "amr_block_beg(2)": 52,
                    "amr_block_end(1)": 75,
                    "amr_block_end(2)": 75,
                },
                ppn=2,
            )
        )
        # Two identical bodies (x = 0.5, 1.5) whose blocks advance as one two-member batch (pinned cap 32); the only
        # golden with a body in a batched member other than the first.
        cases.append(
            define_case_d(
                stack,
                "batched pair",
                {
                    "amr_max_grid_size": 32,
                    "m": 127,
                    "x_domain%end": 2.0,
                    "patch_icpp(1)%x_centroid": 1.0,
                    "patch_icpp(1)%length_x": 2.0,
                    "num_ibs": 2,
                    "patch_ib(2)%geometry": 2,
                    "patch_ib(2)%x_centroid": 1.5,
                    "patch_ib(2)%y_centroid": 0.5,
                    "patch_ib(2)%radius": 0.1,
                    "patch_ib(2)%slip": "F",
                },
            )
        )
        stack.pop()
        stack.pop()

        # multi-body static IB AMR: two static bodies share one static 2:1 fine block; both are marked/ghosted on it.
        stack.push(
            "AMR -> 2D -> static IBM two circles",
            {
                "m": 63,
                "n": 63,
                "p": 0,
                "dt": 1.0e-4,
                "t_step_stop": 10,
                "t_step_save": 10,
                "num_patches": 1,
                "mixture_err": "T",
                "mapped_weno": "T",
                "mp_weno": "T",
                "x_domain%beg": 0.0,
                "x_domain%end": 1.0,
                "y_domain%beg": 0.0,
                "y_domain%end": 1.0,
                "bc_x%beg": -3,
                "bc_x%end": -3,
                "bc_y%beg": -3,
                "bc_y%end": -3,
                "patch_icpp(1)%geometry": 3,
                "patch_icpp(1)%x_centroid": 0.5,
                "patch_icpp(1)%y_centroid": 0.5,
                "patch_icpp(1)%length_x": 1.0,
                "patch_icpp(1)%length_y": 1.0,
                "patch_icpp(1)%vel(1)": 0.1,
                "patch_icpp(1)%vel(2)": 0.0,
                "patch_icpp(1)%pres": 1.0,
                "patch_icpp(1)%alpha_rho(1)": 1.0,
                "patch_icpp(1)%alpha(1)": 1.0,
                # two static circular bodies, both inside the fine block
                "ib": "T",
                "num_ibs": 2,
                "fd_order": 2,
                "viscous": "F",
                "patch_ib(1)%geometry": 2,
                "patch_ib(1)%x_centroid": 0.42,
                "patch_ib(1)%y_centroid": 0.5,
                "patch_ib(1)%radius": 0.06,
                "patch_ib(1)%slip": "F",
                "patch_ib(2)%geometry": 2,
                "patch_ib(2)%x_centroid": 0.58,
                "patch_ib(2)%y_centroid": 0.5,
                "patch_ib(2)%radius": 0.06,
                "patch_ib(2)%slip": "F",
                # single static 2:1 fine block covering both bodies
                "amr": "T",
                "amr_block_beg(1)": 20,
                "amr_block_beg(2)": 20,
                "amr_block_end(1)": 43,
                "amr_block_end(2)": 43,
                "amr_regrid_int": 0,
            },
        )
        cases.append(define_case_d(stack, "", {"amr_max_grid_size": 32}))
        stack.pop()

        # multi-level static IB AMR: one fixed body with a level-2 cascade (margin widened by (amr_max_level-1)*amr_cpat_mar).
        # Quiescent (vel=0) so the field stays exactly uniform and the golden is portable across compilers/backends;
        # a flow-past-body variant is not cross-config reproducible. Static body only (the name predates the 2-rank variant).
        stack.push(
            "AMR -> 2D -> multi-level IB (static cylinder, np=1)",
            {
                "m": 63,
                "n": 63,
                "p": 0,
                "dt": 1.0e-4,
                "t_step_stop": 20,
                "t_step_save": 20,
                "num_patches": 1,
                "mixture_err": "T",
                "mapped_weno": "T",
                "mp_weno": "T",
                "x_domain%beg": 0.0,
                "x_domain%end": 1.0,
                "y_domain%beg": 0.0,
                "y_domain%end": 1.0,
                "bc_x%beg": -3,
                "bc_x%end": -3,
                "bc_y%beg": -3,
                "bc_y%end": -3,
                "patch_icpp(1)%geometry": 3,
                "patch_icpp(1)%x_centroid": 0.5,
                "patch_icpp(1)%y_centroid": 0.5,
                "patch_icpp(1)%length_x": 1.0,
                "patch_icpp(1)%length_y": 1.0,
                "patch_icpp(1)%vel(1)": 0.0,  # quiescent: uniform field => byte-identical golden across all CI lanes (see header)
                "patch_icpp(1)%vel(2)": 0.0,
                "patch_icpp(1)%pres": 1.0,
                "patch_icpp(1)%alpha_rho(1)": 1.0,
                "patch_icpp(1)%alpha(1)": 1.0,
                # static circular body at the domain center
                "ib": "T",
                "num_ibs": 1,
                "fd_order": 2,
                "viscous": "F",
                "patch_ib(1)%geometry": 2,
                "patch_ib(1)%x_centroid": 0.5,
                "patch_ib(1)%y_centroid": 0.5,
                "patch_ib(1)%radius": 0.05,
                "patch_ib(1)%slip": "F",
                # initial 2:1 fine block over the body
                "amr": "T",
                "amr_block_beg(1)": 18,
                "amr_block_beg(2)": 18,
                "amr_block_end(1)": 45,
                "amr_block_end(2)": 45,
                # dynamic regrid refining the body to level 2
                "amr_max_level": 2,
                "amr_max_blocks": 16,
                "amr_regrid_int": 2,
                "amr_tag_eps": 1.0e-4,
                "amr_buf": 2,
            },
        )
        cases.append(define_case_d(stack, "", {"amr_max_grid_size": 32}))
        # Two ranks, the body on the rank seam: a finer grid and smaller body, so each level's box fits half a subdomain
        ml_seam = {"m": 127, "n": 127, "patch_ib(1)%x_centroid": 0.5003, "patch_ib(1)%radius": 0.025, "amr_max_grid_size": 32}
        ml_seam.update({"amr_block_beg(1)": 52, "amr_block_beg(2)": 52, "amr_block_end(1)": 75, "amr_block_end(2)": 75})
        cases.append(define_case_d(stack, "2 MPI Ranks", ml_seam, ppn=2))
        stack.pop()

        # prescribed-motion moving IB: a body translating at prescribed velocity (moving_ibm=1) through quiescent flow on a
        # static fine block containing its trajectory; fine IB markers are rebuilt each RK stage.
        stack.push(
            "AMR -> 2D -> moving IBM circle",
            {
                "m": 63,
                "n": 63,
                "p": 0,
                "dt": 1.0e-3,
                # Gentle, short run: without a geometric-conservation-law treatment a faster wall develops a spurious-pressure
                # blow-up that tips OpenMP-offload past stability (MFlowCode/MFC#1636).
                "t_step_stop": 4,
                "t_step_save": 4,
                "num_patches": 1,
                "mixture_err": "T",
                "mapped_weno": "T",
                "mp_weno": "T",
                "x_domain%beg": 0.0,
                "x_domain%end": 1.0,
                "y_domain%beg": 0.0,
                "y_domain%end": 1.0,
                "bc_x%beg": -3,
                "bc_x%end": -3,
                "bc_y%beg": -3,
                "bc_y%end": -3,
                # quiescent uniform flow; the body's prescribed motion is the sole driver
                "patch_icpp(1)%geometry": 3,
                "patch_icpp(1)%x_centroid": 0.5,
                "patch_icpp(1)%y_centroid": 0.5,
                "patch_icpp(1)%length_x": 1.0,
                "patch_icpp(1)%length_y": 1.0,
                "patch_icpp(1)%vel(1)": 0.0,
                "patch_icpp(1)%vel(2)": 0.0,
                "patch_icpp(1)%pres": 1.0,
                "patch_icpp(1)%alpha_rho(1)": 1.0,
                "patch_icpp(1)%alpha(1)": 1.0,
                # circular body at the domain center translating in +y (prescribed, moving_ibm=1)
                "ib": "T",
                "num_ibs": 1,
                "fd_order": 2,
                "viscous": "F",
                "patch_ib(1)%geometry": 2,
                # off-grid-line centre (x != y) keeps image points off cell boundaries, so a 1-ULP host/GPU difference cannot flip a cell
                "patch_ib(1)%x_centroid": 0.4880,
                "patch_ib(1)%y_centroid": 0.5130,
                "patch_ib(1)%radius": 0.1,
                "patch_ib(1)%slip": "F",
                "patch_ib(1)%moving_ibm": 1,
                # slow wall for stability on OpenMP-offload (MFlowCode/MFC#1636); still nonzero so motion is exercised
                "patch_ib(1)%vel(2)": 0.02,
                # static fine block containing the body's whole trajectory (2:1)
                "amr": "T",
                "amr_block_beg(1)": 20,
                "amr_block_beg(2)": 20,
                "amr_block_end(1)": 43,
                "amr_block_end(2)": 43,
                "amr_regrid_int": 0,
            },
        )
        cases.append(define_case_d(stack, "", {}, restart_check=True))
        # A moving body advances on the stage's complete force, the fine faces included: with the body wholly inside the block,
        # D/ib_forces.dat is the fine-grid force (it was zero while the bodies moved before the fine frames ran)
        cases.append(define_case_d(stack, "ib forces", {"ib_state_wrt": "T", "ib_force_wrt": "T"}))
        # Force-driven (moving_ibm = 2): the body decelerates on that force, so its velocity in D/ib_forces.dat guards the same path
        force_driven = {"patch_ib(1)%moving_ibm": 2, "patch_ib(1)%mass": 0.0628, "ib_state_wrt": "T", "ib_force_wrt": "T"}
        cases.append(define_case_d(stack, "force-driven", force_driven))
        # subcycled: each fine stage moves the body to its own time before the fine IB rebuild
        cases.append(define_case_d(stack, "subcycle", {"amr_subcycle": "T"}))
        # The same on two ranks: the block is owned whole by one rank and spans the rank boundary, so it has to fit in half a
        # subdomain (hence the finer grid and smaller body)
        two_rank = {"m": 127, "n": 127, "patch_ib(1)%radius": 0.05, "patch_ib(1)%mass": 0.0157}
        two_rank.update({"amr_block_beg(1)": 50, "amr_block_end(1)": 73, "amr_block_beg(2)": 53, "amr_block_end(2)": 76})
        cases.append(define_case_d(stack, "force-driven -> 2 MPI Ranks", {**force_driven, **two_rank}, ppn=2))
        # subcycled force-driven: the step impulse takes the fine substeps' faces (reduced across ranks on two)
        cases.append(define_case_d(stack, "force-driven -> subcycle", {**force_driven, "amr_subcycle": "T"}))
        cases.append(define_case_d(stack, "force-driven -> subcycle -> 2 MPI Ranks", {**force_driven, **two_rank, "amr_subcycle": "T"}, ppn=2))
        # Two levels under dynamic regrid (lock-step, np=1): each level's blocks nest over the body and rebuild its markers per stage
        ml_regrid = {"patch_ib(1)%radius": 0.05, "amr_max_grid_size": 32, "amr_max_level": 2, "amr_max_blocks": 16}
        ml_regrid.update({"amr_regrid_int": 2, "amr_tag_eps": 1.0e-4, "amr_buf": 2})
        cases.append(define_case_d(stack, "multi-level dynamic regrid", ml_regrid, restart_check=True))
        # The same on two ranks (the body under its level-1 and level-2 blocks on the rank seam), lock-step and subcycled
        ml_two = {**ml_regrid, **{k: v for k, v in two_rank.items() if k != "patch_ib(1)%mass"}, "patch_ib(1)%radius": 0.025}
        cases.append(define_case_d(stack, "multi-level dynamic regrid -> 2 MPI Ranks", ml_two, ppn=2, restart_check=True))
        cases.append(define_case_d(stack, "multi-level dynamic regrid -> subcycle -> 2 MPI Ranks", {**ml_two, "amr_subcycle": "T"}, ppn=2))
        # ib_uncover_fill and ib_mass_relax on the blocks: a faster wall crosses fine cells, so the fill and the swept-cell booking
        # run there
        fill = {"patch_ib(1)%vel(2)": 1.0, "ib_uncover_fill": "T"}
        relax = {"patch_ib(1)%vel(2)": 1.0, "ib_mass_relax": 5}
        two_rank_kin = {k: v for k, v in two_rank.items() if k != "patch_ib(1)%mass"}
        cases.append(define_case_d(stack, "ib_uncover_fill", fill))
        cases.append(define_case_d(stack, "ib_uncover_fill -> subcycle", {**fill, "amr_subcycle": "T"}))
        cases.append(define_case_d(stack, "ib_uncover_fill -> 2 MPI Ranks", {**fill, **two_rank_kin}, ppn=2))
        cases.append(define_case_d(stack, "ib_mass_relax", relax, restart_check=True))
        cases.append(define_case_d(stack, "ib_mass_relax -> subcycle", {**relax, "amr_subcycle": "T"}))
        cases.append(define_case_d(stack, "ib_mass_relax -> multi-level dynamic regrid", {**relax, **ml_regrid}))
        cases.append(define_case_d(stack, "ib_mass_relax -> 2 MPI Ranks", {**relax, **two_rank_kin}, ppn=2))
        # A translating STL body under dynamic regrid: the blocks follow the model's box (centroid_offset from the coarse markers)
        stl_regrid = {"amr_max_grid_size": 32, "amr_regrid_int": 2, "amr_tag_eps": 1.0e-4, "amr_buf": 2}
        cases.append(define_case_d(stack, "stl -> dynamic regrid", {**stl, **stl_regrid}))
        # Two prescribed-motion bodies: exercises the multi-body fine-IB rebuild for moving bodies
        stack.push(
            "two bodies",
            {
                "num_ibs": 2,
                # asymmetric off-grid-line centres keep image points off cell boundaries; the shorter run keeps accumulation under tolerance
                "t_step_stop": 4,
                "t_step_save": 4,
                "patch_ib(1)%x_centroid": 0.4180,
                "patch_ib(1)%radius": 0.06,
                # body 1 keeps its original 0.2 wall speed (independent of the slowed single-body case)
                "patch_ib(1)%vel(2)": 0.2,
                "patch_ib(2)%geometry": 2,
                "patch_ib(2)%x_centroid": 0.6060,
                "patch_ib(2)%y_centroid": 0.4840,
                "patch_ib(2)%radius": 0.06,
                "patch_ib(2)%slip": "F",
                "patch_ib(2)%moving_ibm": 1,
                "patch_ib(2)%vel(2)": 0.2,
            },
        )
        cases.append(define_case_d(stack, "", {}, override_tol=1.0e-5))
        stack.pop()
        stack.pop()

        # A prescribed-motion (moving_ibm = 1) particle cloud: every fine stage rebuilds the bodies' fine IB state at its pose, so
        # it subcycles like a single body. The particles rest (pre_process zeroes their velocity); ib_mass_relax is pinned off.
        stack.push(
            "AMR -> 2D -> moving particle cloud",
            {
                "m": 63,
                "n": 63,
                "p": 0,
                "dt": 1.0e-3,
                "t_step_stop": 4,
                "t_step_save": 4,
                "num_patches": 1,
                "mixture_err": "T",
                "x_domain%beg": 0.0,
                "x_domain%end": 1.0,
                "y_domain%beg": 0.0,
                "y_domain%end": 1.0,
                "bc_x%beg": -3,
                "bc_x%end": -3,
                "bc_y%beg": -3,
                "bc_y%end": -3,
                "patch_icpp(1)%geometry": 3,
                "patch_icpp(1)%x_centroid": 0.5,
                "patch_icpp(1)%y_centroid": 0.5,
                "patch_icpp(1)%length_x": 1.0,
                "patch_icpp(1)%length_y": 1.0,
                "patch_icpp(1)%vel(1)": 0.1,
                "patch_icpp(1)%vel(2)": 0.0,
                "patch_icpp(1)%pres": 1.0,
                "patch_icpp(1)%alpha_rho(1)": 1.0,
                "patch_icpp(1)%alpha(1)": 1.0,
                "ib": "T",
                "num_ibs": 0,
                "num_particle_clouds": 1,
                "fd_order": 2,
                "particle_cloud(1)%cloud_geometry": 1,
                "particle_cloud(1)%packing_method": 1,
                "particle_cloud(1)%x_centroid": 0.5,
                "particle_cloud(1)%y_centroid": 0.5,
                "particle_cloud(1)%length_x": 0.3,
                "particle_cloud(1)%length_y": 0.3,
                "particle_cloud(1)%num_particles": 32,
                "particle_cloud(1)%radius": 0.015,
                "particle_cloud(1)%mass": 1.0,
                "particle_cloud(1)%min_spacing": 0.005,
                "particle_cloud(1)%moving_ibm": 1,
                "particle_cloud(1)%seed": 12345,
                "ib_mass_relax": 0,
                "amr": "T",
                "amr_block_beg(1)": 16,
                "amr_block_beg(2)": 16,
                "amr_block_end(1)": 47,
                "amr_block_end(2)": 47,
                "amr_regrid_int": 0,
                "amr_max_grid_size": 32,
            },
        )
        cases.append(define_case_d(stack, "", {}))
        cases.append(define_case_d(stack, "subcycle", {"amr_subcycle": "T"}))
        cloud_dyn = {"amr_regrid_int": 2, "amr_tag_eps": 1.0e-4, "amr_buf": 2, "amr_max_blocks": 16}
        cases.append(define_case_d(stack, "dynamic regrid -> subcycle", {"amr_subcycle": "T", **cloud_dyn}))
        # force-driven, the static block wider than amr_max_grid_size: an IB block is never tiled, so the cap grows to hold it
        cases.append(define_case_d(stack, "force-driven -> block over amr_max_grid_size", {"particle_cloud(1)%moving_ibm": 2, "amr_max_grid_size": 16}))
        # force-driven, regridded on two ranks: the ghost-point lists park in per-slot segments as the bodies move
        cases.append(define_case_d(stack, "force-driven -> dynamic regrid -> 2 MPI Ranks", {"particle_cloud(1)%moving_ibm": 2, **cloud_dyn}, ppn=2))
        stack.pop()

        # multi-level (amr_max_level=2) restart roundtrip: the only golden with a second refinement level and the multi-level
        # restart path (a level-2 block's fine extent is amr_ref_ratio**2 times its region; the per-block level rebuilds it).
        # Static (a rebuilding L2 can flip a cell under FP reordering).
        stack.push(
            "AMR -> 1D -> multi-level restart",
            {
                **amr_1d_base,
                "amr_regrid_int": 0,
                "amr_max_level": 2,
                "amr_max_blocks": 8,
            },
        )
        cases.append(define_case_d(stack, "", {"amr_max_grid_size": 32}, restart_check=True))
        stack.pop()

        # multi-level + dynamic regrid: the level-2 child is placed by sensor-on-fine tagging. Same eps=0.1 as the single-level
        # dynamic golden (shock cells far from the threshold, so the box is cross-compiler stable). amr_buf=6: the L1 block must be
        # wider than the amr_cpat_mar margin, else buf=2 pins the L2 box to one cell a single tag flip would move. np=1.
        stack.push(
            "AMR -> 1D -> multi-level dynamic regrid",
            {
                **amr_1d_base,
                "amr_regrid_int": 2,
                "amr_tag_eps": 0.1,
                "amr_buf": 6,
                "amr_max_level": 2,
                "amr_max_blocks": 8,
            },
        )
        cases.append(define_case_d(stack, "", {"amr_max_grid_size": 32}))
        stack.pop()

        # multi-level at np=2: static 2-level hierarchy on two ranks. The L2 child is co-located with its L1 parent, so only
        # L0<->L1 crosses ranks. Protects the owner guards in s_amr_restrict_to_parent / s_amr_reflux_to_parent.
        stack.push(
            "AMR -> 1D -> multi-level static np=2",
            {
                **amr_1d_base,
                "amr_regrid_int": 0,
                "amr_max_level": 2,
                "amr_max_blocks": 8,
            },
        )
        cases.append(define_case_d(stack, "", {"amr_max_grid_size": 16}, ppn=2))
        stack.pop()

        # multi-level restart via parallel_io at np=2: the per-block MPI-IO header must carry the refinement level, or the reader
        # sizes L2 blocks at level-1 extents. The only multi-level MPI-IO restart.
        stack.push(
            "AMR -> 1D -> multi-level restart parallel_io np=2",
            {
                **amr_1d_base,
                "amr_regrid_int": 0,
                "amr_max_level": 2,
                "amr_max_blocks": 8,
                "parallel_io": "T",
            },
        )
        cases.append(define_case_d(stack, "", {"amr_max_grid_size": 16}, ppn=2, restart_check=True, honor_io_keys=True, kind="smoke"))
        stack.pop()

        # the same hierarchy and round-trip through the serial writer: the numeric golden for a multi-level restart (the MPI-IO twin is run-only)
        stack.push(
            "AMR -> 1D -> multi-level restart np=2",
            {
                **amr_1d_base,
                "amr_regrid_int": 0,
                "amr_max_level": 2,
                "amr_max_blocks": 8,
            },
        )
        cases.append(define_case_d(stack, "", {}, ppn=2, restart_check=True))
        stack.pop()

        # derived block cap at np=2 with amr_maxc_fit = 32 > the 16-cell floor (m = 127): one Riemann problem at x = 0.8 (patch 1
        # takes patch 2's state) spreads into a single tagged region of about 25 coarse cells by step 120, so at the starting size
        # there is one tile for two ranks and f_amr_rank_tile shrinks it until the region splits over both (#2496)
        one_jump = {"patch_icpp(1)%pres": 0.5, "patch_icpp(1)%alpha_rho(1)": 0.5, "t_step_stop": 120, "t_step_save": 120}
        stack.push(
            "AMR -> 1D -> dynamic regrid np=2 -> derived tiles",
            {**amr_1d_base, **one_jump, "m": 127, "amr_block_beg(1)": 92, "amr_block_end(1)": 111, "amr_regrid_int": 2, "amr_tag_eps": 0.01, "amr_buf": 2},
        )
        cases.append(define_case_d(stack, "", {}, ppn=2))
        # a one-slot block pool: the unguarded rule splits into two tiles and the tiler drops the second, leaving half the region
        # coarse; the pool guard keeps one 28-cell tile
        cases.append(define_case_d(stack, "pool of one", {"amr_max_blocks": 1}, ppn=2))
        stack.pop()

        # multi-level + dynamic regrid at np=2: children are placed by distributed sensor-on-fine nesting (tags OR-reduced
        # across ranks; each child stays co-located with its parent). Same eps=0.1/amr_buf=6 as the np=1 case.
        stack.push(
            "AMR -> 1D -> multi-level dynamic regrid np=2",
            {
                **amr_1d_base,
                "amr_regrid_int": 2,
                "amr_tag_eps": 0.1,
                "amr_buf": 6,
                "amr_max_level": 2,
                "amr_max_blocks": 8,
            },
        )
        cases.append(define_case_d(stack, "", {"amr_max_grid_size": 16}, ppn=2))
        stack.pop()

        # 2D multi-level at np=2: planar Sod on m=63 x n=31, x-split. Level-1 tiles on both ranks put the fine-fine halo across the
        # seam (transverse buffer counts must come from the replicated region metadata). Static for determinism.
        amr_2d_base = {
            "m": 63,
            "n": 31,
            "p": 0,
            "dt": 4.0e-4,
            "t_step_stop": 6,
            "t_step_save": 6,
            "x_domain%beg": 0.0,
            "x_domain%end": 1.0,
            "y_domain%beg": 0.0,
            "y_domain%end": 1.0,
            "bc_x%beg": -3,
            "bc_x%end": -3,
            "bc_y%beg": -3,
            "bc_y%end": -3,
            "patch_icpp(1)%geometry": 3,
            "patch_icpp(1)%x_centroid": 0.05,
            "patch_icpp(1)%y_centroid": 0.5,
            "patch_icpp(1)%length_x": 0.1,
            "patch_icpp(1)%length_y": 1.0,
            "patch_icpp(1)%vel(1)": 0.0,
            "patch_icpp(1)%vel(2)": 0.0,
            "patch_icpp(2)%geometry": 3,
            "patch_icpp(2)%x_centroid": 0.45,
            "patch_icpp(2)%y_centroid": 0.5,
            "patch_icpp(2)%length_x": 0.7,
            "patch_icpp(2)%length_y": 1.0,
            "patch_icpp(2)%vel(1)": 0.0,
            "patch_icpp(2)%vel(2)": 0.0,
            "patch_icpp(3)%geometry": 3,
            "patch_icpp(3)%x_centroid": 0.9,
            "patch_icpp(3)%y_centroid": 0.5,
            "patch_icpp(3)%length_x": 0.2,
            "patch_icpp(3)%length_y": 1.0,
            "patch_icpp(3)%vel(1)": 0.0,
            "patch_icpp(3)%vel(2)": 0.0,
            "amr": "T",
            "amr_block_beg(1)": 16,
            "amr_block_end(1)": 47,
            "amr_block_beg(2)": 8,
            "amr_block_end(2)": 23,
        }
        # 2D planar line source (support 2) across the low x face of a block that spans the rank seam
        ac_2d = {**amr_2d_base, **{f"patch_icpp({i})%{k}": 1.0 for i in (1, 2, 3) for k in ("pres", "alpha_rho(1)")}}
        ac_2d.update({k: v for k, v in ac_blk.items() if k.startswith("acoustic")})
        ac_2d.update({"acoustic(1)%support": 2, "acoustic(1)%loc(1)": 0.3125, "acoustic(1)%loc(2)": 0.5, "acoustic(1)%dir": 0.0, "acoustic(1)%length": 0.25})
        ac_2d.update({"n": 63, "amr_regrid_int": 0, "amr_block_beg(1)": 20, "amr_block_end(1)": 43, "amr_block_beg(2)": 20, "amr_block_end(2)": 43})
        stack.push("AMR -> 2D -> acoustic source under block", {**ac_2d, "t_step_stop": 20, "t_step_save": 20})
        cases.append(define_case_d(stack, "", {}))
        cases.append(define_case_d(stack, "2 MPI Ranks", {}, ppn=2))
        cases.append(define_case_d(stack, "2 MPI Ranks -> regrid", {"amr_regrid_int": 5, "amr_tag_eps": 0.001, "amr_buf": 2}, ppn=2))
        stack.pop()

        # a two-fluid shear layer (u = +0.5 below y = 0.5, -0.5 above; uniform alpha and p) across the static block's x-faces, so
        # the face velocity varies along them: the reflux corrects the alt_soundspeed K*div(u) term and the 6-equation internal
        # energies' alpha_k*p*div(u) with the volume fractions' alpha*div(u)
        shear = {k: v for k, v in amr_2d_base.items() if not k.startswith("patch_icpp(3)")}
        shear.update({"num_patches": 2, "num_fluids": 2, "mpp_lim": "T", "amr_regrid_int": 0})
        shear.update({"fluid_pp(2)%gamma": 1.0 / 3.4, "fluid_pp(2)%pi_inf": 4.4 * 2.0 / 3.4, "fluid_pp(2)%cv": 0.0, "fluid_pp(2)%qv": 0.0, "fluid_pp(2)%qvp": 0.0})
        # the jump at y = 0.51 sits inside coarse cell 16, whose center takes the upper value while its two fine cells take one
        # each, so the fine faces' velocity average differs from the coarse face's from the first step (an aligned jump stays
        # steady with no difference at all)
        for i, (yc, ly, u) in enumerate(((0.255, 0.51, 0.5), (0.755, 0.49, -0.5)), start=1):
            shear.update({f"patch_icpp({i})%x_centroid": 0.5, f"patch_icpp({i})%length_x": 1.0, f"patch_icpp({i})%y_centroid": yc, f"patch_icpp({i})%length_y": ly})
            shear.update({f"patch_icpp({i})%vel(1)": u, f"patch_icpp({i})%vel(2)": 0.0, f"patch_icpp({i})%pres": 1.0})
            shear.update({f"patch_icpp({i})%alpha_rho(1)": 0.5, f"patch_icpp({i})%alpha_rho(2)": 0.25, f"patch_icpp({i})%alpha(1)": 0.5, f"patch_icpp({i})%alpha(2)": 0.5})
        stack.push("AMR -> 2D -> two-fluid shear layer", shear)
        cases.append(define_case_d(stack, "alt_soundspeed", {"alt_soundspeed": "T"}))
        cases.append(define_case_d(stack, "6eq", {"model_eqns": 3}))
        stack.pop()

        stack.push(
            "AMR -> 2D -> multi-level static np=2",
            {**amr_2d_base, "amr_regrid_int": 0, "amr_max_level": 2, "amr_max_blocks": 16},
        )
        cases.append(define_case_d(stack, "", {"amr_max_grid_size": 16}, ppn=2))
        # the per-level memory table (rank_time_wrt): a static multi-level layout is recorded without a regrid
        cases.append(define_case_d(stack, "rank_time_wrt", {"amr_max_grid_size": 16, "rank_time_wrt": "T"}, ppn=2))
        stack.pop()
        # More blocks than the registers' initial 64 slots (12 x 12 tiles of a static block), so the first stage grows them
        # through the device staging path (#2467: NVHPC aborted there with "rc(2:) not present")
        reg_grow = {"m": 127, "n": 127, "amr_block_beg(1)": 8, "amr_block_end(1)": 55, "amr_block_beg(2)": 8, "amr_block_end(2)": 55}
        stack.push("AMR -> 2D -> register growth", {**amr_2d_base, **reg_grow, "amr_regrid_int": 0})
        cases.append(define_case_d(stack, "", {"amr_max_grid_size": 4}))
        stack.pop()

        # 2D dynamic regrid at np=2: a level-1 block whose owner holds none of its covered coarse cells, so the fold-back
        # scatters over MPI and the receiver writes cells it did not restrict. Needs >= 2D: a strided GPU_UPDATE of the covered box
        # is wrong on AMD flang (only the first row lands).
        stack.push(
            "AMR -> 2D -> dynamic regrid np=2",
            {**amr_2d_base, "amr_regrid_int": 2, "amr_tag_eps": 0.1, "amr_buf": 2},
        )
        cases.append(define_case_d(stack, "", {"amr_max_grid_size": 16}, ppn=2))
        # the same regrid across the seam with subcycling (time-interpolated ghosts, registers) and the quartic's wider gathers
        np2_variants = (
            ("subcycle", {"amr_subcycle": "T"}),
            ("quartic prolongation", {"amr_prolong": 2}),
            ("subcycle -> quartic prolongation", {"amr_subcycle": "T", "amr_prolong": 2}),
            # viscous fluxes reflux across the seam too; the 1D viscous tests cannot split
            ("viscous", {"viscous": "T", "fluid_pp(1)%Re(1)": 100.0}),
            # amr_buf = 4 derives amr_snap = 2 (one level): the regrid snap's only golden in 2D
            ("derived snap", {"amr_buf": 4}),
        )
        for label, mods in np2_variants:
            cases.append(define_case_d(stack, label, {"amr_max_grid_size": 16, **mods}, ppn=2))
        stack.pop()
        # the recursive subcycle driver on a two-level hierarchy tiled over both ranks
        stack.push(
            "AMR -> 2D -> multi-level static np=2 -> subcycle",
            {**amr_2d_base, "amr_regrid_int": 0, "amr_max_level": 2, "amr_max_blocks": 16, "amr_subcycle": "T"},
        )
        cases.append(define_case_d(stack, "", {"amr_max_grid_size": 16}, ppn=2))
        stack.pop()
        # owner-aware placement (amr_place_owner) of the same two cases: owners move, results must not
        stack.push(
            "AMR -> 2D -> dynamic regrid np=2 -> place owner",
            {**amr_2d_base, "amr_regrid_int": 2, "amr_tag_eps": 0.1, "amr_buf": 2, "amr_place_owner": "T"},
        )
        cases.append(define_case_d(stack, "", {}, ppn=2))
        stack.pop()
        stack.push(
            "AMR -> 1D -> multi-level dynamic regrid np=2 -> place owner",
            {**amr_1d_base, "amr_regrid_int": 2, "amr_tag_eps": 0.1, "amr_buf": 6, "amr_max_level": 2, "amr_max_blocks": 8, "amr_place_owner": "T"},
        )
        cases.append(define_case_d(stack, "", {}, ppn=2))
        stack.pop()

        # 2D churn + growth at np=2: an off-center cylindrical blast at cap 8. The expanding annulus keeps growing the box count
        # (s_amr_st_reserve) and sweeps the SFC cut so blocks migrate. Guards the device push after migration receive-unpack
        # interleaved with store growth; planar-Sod variants pass without it.
        churn_blast = {
            "m": 127,
            "n": 127,
            "p": 0,
            "dt": 4.0e-4,
            "t_step_stop": 25,
            "t_step_save": 25,
            "x_domain%beg": 0.0,
            "x_domain%end": 1.0,
            "y_domain%beg": 0.0,
            "y_domain%end": 1.0,
            "bc_x%beg": -3,
            "bc_x%end": -3,
            "bc_y%beg": -3,
            "bc_y%end": -3,
            "num_patches": 2,
            "patch_icpp(1)%geometry": 3,
            "patch_icpp(1)%x_centroid": 0.5,
            "patch_icpp(1)%y_centroid": 0.5,
            "patch_icpp(1)%length_x": 1.0,
            "patch_icpp(1)%length_y": 1.0,
            "patch_icpp(1)%vel(1)": 0.0,
            "patch_icpp(1)%vel(2)": 0.0,
            "patch_icpp(1)%pres": 0.1,
            "patch_icpp(1)%alpha_rho(1)": 0.125,
            "patch_icpp(1)%alpha(1)": 1.0,
            "patch_icpp(2)%geometry": 2,
            "patch_icpp(2)%x_centroid": 0.3,
            "patch_icpp(2)%y_centroid": 0.3,
            "patch_icpp(2)%radius": 0.15,
            "patch_icpp(2)%alter_patch(1)": "T",
            "patch_icpp(2)%vel(1)": 0.0,
            "patch_icpp(2)%vel(2)": 0.0,
            "patch_icpp(2)%pres": 5.0,
            "patch_icpp(2)%alpha_rho(1)": 1.0,
            "patch_icpp(2)%alpha(1)": 1.0,
            "amr": "T",
            "amr_regrid_int": 2,
            "amr_tag_eps": 0.05,
            "amr_buf": 2,
            "amr_max_level": 1,
            "amr_max_grid_size": 8,
            "amr_max_blocks": 128,
            "amr_block_beg(1)": 20,
            "amr_block_end(1)": 56,
            "amr_block_beg(2)": 20,
            "amr_block_end(2)": 56,
        }
        # Cross-toolchain spread comes from chaotic amplification of roundoff (blast wave, regrid every 2 steps), not a tag on the
        # threshold. t_step_stop = 25 (12 regrids) bounds the amplification window while still exercising churn and growth;
        # override_tol = 1e-11 covers residual roundoff without hiding a real mesh divergence.
        stack.push("AMR -> 2D -> churn growth np=2", churn_blast)
        cases.append(define_case_d(stack, "", {}, ppn=2, override_tol=1e-11))
        stack.pop()

        # Dynamic regrid at np=4: at np=2 every exchange plan has <= 1 remote peer, leaving multi-peer slicing and ordering
        # unexercised. The 2x2 split adds y seams and multi-peer coarse gathers.
        stack.push("AMR -> 2D -> churn growth np=4", churn_blast)
        cases.append(define_case_d(stack, "", {}, ppn=4, override_tol=1e-11))  # same tag-flip exposure as the np=2 twin
        stack.pop()

        # Three levels at np=4: the blast straddles both rank seams (x = y = 0.5), so union nesting clusters tags gathered from all
        # four ranks and cuts level-2/3 boxes at parent faces owned by different ranks. dt keeps level 3 (8x finer) under ICFL 1.
        three = {**churn_blast, "patch_icpp(2)%x_centroid": 0.42, "patch_icpp(2)%y_centroid": 0.42, "dt": 1.0e-4}
        three.update({"amr_max_level": 3, "amr_max_grid_size": 16, "amr_max_blocks": 512})
        stack.push("AMR -> 2D -> three levels churn np=4", three)
        cases.append(define_case_d(stack, "", {}, ppn=4, override_tol=1e-11))
        cases.append(define_case_d(stack, "subcycle", {"amr_subcycle": "T"}, ppn=4, override_tol=1e-11))
        stack.pop()

        # multi-level + dynamic regrid at np=2 with a wide level-2 feature that max_grid_size tiles into same-parent L2 sub-blocks.
        # The only golden of the L2 fine-fine seam: halo uses the level-aware fine extent, and L2->L1 reflux skips sibling seam faces.
        # Closed walls (bc=-2) give clean conservation; eps=1e-4 keeps tags far from the threshold.
        stack.push(
            "AMR -> 1D -> multi-level dynamic regrid tiled L2 np=2",
            {
                **amr_1d_base,
                "bc_x%beg": -2,
                "bc_x%end": -2,
                "patch_icpp(1)%x_centroid": 0.15,
                "patch_icpp(1)%length_x": 0.3,
                "patch_icpp(2)%x_centroid": 0.5,
                "patch_icpp(2)%length_x": 0.4,
                "patch_icpp(3)%x_centroid": 0.85,
                "patch_icpp(3)%length_x": 0.3,
                "amr_regrid_int": 2,
                "amr_tag_eps": 1.0e-4,
                "amr_buf": 6,
                "amr_max_level": 2,
                "amr_max_blocks": 16,
            },
        )
        cases.append(define_case_d(stack, "", {"amr_max_grid_size": 16}, ppn=2))
        stack.pop()

        # amr_max_grid_size at multi-level, np=2: the only golden that pins the cap. A level>=2 child over a brand-new region
        # must still be tiled to the cap. Knobs are load-bearing: cap 16 splits a wide region into 16 and 15, and integer division
        # (15/4 = 3) gives a child of 9 against a level-2 cap of 8 (cap 20 splits evenly and does not trigger). The blob IC is
        # required: a Sod-like patch never creates brand-new level-2 regions.
        stack.push(
            "AMR -> 2D -> pinned max_grid_size multi-level np=2",
            {
                **amr_2d_base,
                "m": 127,
                "n": 63,
                "dt": 2.0e-4,
                # patch 2 must overlay the whole domain so the hcid stamps blobs everywhere; the AMR block is rescaled to this grid
                "patch_icpp(2)%x_centroid": 0.5,
                "patch_icpp(2)%y_centroid": 0.5,
                "patch_icpp(2)%length_x": 1.0,
                "patch_icpp(2)%length_y": 1.0,
                "patch_icpp(2)%alter_patch(1)": "T",
                "patch_icpp(2)%hcid": 299,
                "patch_icpp(2)%a(2)": 8.0,
                "patch_icpp(2)%a(3)": 1.0,
                "patch_icpp(2)%a(4)": 0.05,
                "patch_icpp(2)%a(5)": 1.5,
                "amr_block_beg(1)": 32,
                "amr_block_end(1)": 95,
                "amr_block_beg(2)": 16,
                "amr_block_end(2)": 47,
                "amr_regrid_int": 2,
                "amr_tag_eps": 0.02,
                "amr_buf": 4,
                "amr_max_level": 2,
                "amr_max_blocks": 64,
                "amr_max_grid_size": 16,
            },
        )
        cases.append(define_case_d(stack, "", {}, ppn=2))
        # the recursive subcycle driver through regrids that create and move level-2 blocks on both ranks
        cases.append(define_case_d(stack, "subcycle", {"amr_subcycle": "T"}, ppn=2))
        stack.pop()

        # 3D pinned cap above a rank's coarse extent, np=4: guards the y/z-axis widening of the borrowed solver scratch (m/n/p_alloc).
        # 40x52x52 cells (dx = 1/52 throughout) over 1x2x2 ranks gives 26-cell y/z subdomains; cap 24 admits 48-fine-cell blocks.
        # amr_buf = 8 and amr_cluster_eff = 0.4 let Berger-Rigoutsos accept the sphere's bounding cube as one box, which the cap then
        # tiles to blocks wider than the subdomain.
        stack.push(
            "AMR -> 3D -> pinned max_grid_size above rank extent multi-level np=4",
            {
                "m": 39,
                "n": 51,
                "p": 51,
                "dt": 4.0e-4,
                "t_step_stop": 20,
                "t_step_save": 20,
                "x_domain%beg": 0.5 - 20 / 52,
                "x_domain%end": 0.5 + 20 / 52,
                "y_domain%beg": 0.0,
                "y_domain%end": 1.0,
                "z_domain%beg": 0.0,
                "z_domain%end": 1.0,
                "bc_x%beg": -3,
                "bc_x%end": -3,
                "bc_y%beg": -3,
                "bc_y%end": -3,
                "bc_z%beg": -3,
                "bc_z%end": -3,
                "num_patches": 2,
                "patch_icpp(1)%geometry": 9,
                "patch_icpp(1)%x_centroid": 0.5,
                "patch_icpp(1)%y_centroid": 0.5,
                "patch_icpp(1)%z_centroid": 0.5,
                "patch_icpp(1)%length_x": 1.0,
                "patch_icpp(1)%length_y": 1.0,
                "patch_icpp(1)%length_z": 1.0,
                "patch_icpp(1)%vel(1)": 0.0,
                "patch_icpp(1)%vel(2)": 0.0,
                "patch_icpp(1)%vel(3)": 0.0,
                "patch_icpp(1)%pres": 1.0,
                "patch_icpp(1)%alpha_rho(1)": 1.0,
                "patch_icpp(1)%alpha(1)": 1.0,
                "patch_icpp(2)%geometry": 8,
                "patch_icpp(2)%x_centroid": 0.5,
                "patch_icpp(2)%y_centroid": 0.5,
                "patch_icpp(2)%z_centroid": 0.5,
                "patch_icpp(2)%radius": 0.15,
                "patch_icpp(2)%alter_patch(1)": "T",
                "patch_icpp(2)%vel(1)": 0.0,
                "patch_icpp(2)%vel(2)": 0.0,
                "patch_icpp(2)%vel(3)": 0.0,
                "patch_icpp(2)%pres": 3.0,
                "patch_icpp(2)%alpha_rho(1)": 2.0,
                "patch_icpp(2)%alpha(1)": 1.0,
                "amr": "T",
                "amr_block_beg(1)": 12,
                "amr_block_beg(2)": 18,
                "amr_block_beg(3)": 18,
                "amr_block_end(1)": 27,
                "amr_block_end(2)": 33,
                "amr_block_end(3)": 33,
                "amr_regrid_int": 10,
                "amr_tag_eps": 0.05,
                "amr_buf": 8,
                "amr_max_level": 2,
                "amr_max_blocks": 64,
                "amr_max_grid_size": 24,
                "amr_cluster_eff": 0.4,
            },
        )
        cases.append(define_case_d(stack, "", {}, ppn=4))
        stack.pop()

        # amr_max_level = 3: the only golden with a third level, guarding the level-general slot cap
        # amr_maxc_fit/amr_ref_ratio**(lev - 1) (a regression to /2 passes every 2-level case) and the box-cap invariant.
        # m = 255, amr_buf = 48 and depth 3 are all required for a box between the two caps. Dynamic regrid is required
        # (the static builder's fixed inset never lands there). np=1; eps = 0.1 on the sharp Sod keeps tags cross-compiler stable.
        stack.push(
            "AMR -> 1D -> three levels",
            {
                **amr_1d_base,
                "m": 255,
                "dt": 2.5e-4,  # the level-3 cells are 8x finer: amr_1d_base's dt exceeds their ICFL = 1 limit
                "amr_block_beg(1)": 64,
                "amr_block_end(1)": 191,
                "amr_regrid_int": 2,
                "amr_tag_eps": 0.1,
                "amr_buf": 48,
                "amr_max_level": 3,
                "amr_max_blocks": 32,
            },
        )
        cases.append(define_case_d(stack, "", {"amr_max_grid_size": 128}))
        stack.pop()

        # static nesting to level 3: one block per level, each inset in its parent, with the patch 2/3 jump moved to x = 0.5 so
        # it crosses all three. np=2 puts the level-1 block (and its co-located children) across the rank seam.
        jump_mid = {"patch_icpp(2)%x_centroid": 0.3, "patch_icpp(2)%length_x": 0.4, "patch_icpp(3)%x_centroid": 0.75, "patch_icpp(3)%length_x": 0.5}
        stack.push("AMR -> 1D -> three levels static", {**amr_1d_base, **jump_mid, "amr_regrid_int": 0, "amr_max_level": 3, "amr_max_blocks": 8})
        cases.append(define_case_d(stack, "", {"amr_max_grid_size": 32}, restart_check=True))
        cases.append(define_case_d(stack, "np=2", {"amr_max_grid_size": 32}, ppn=2))
        # the recursive subcycle driver three levels deep: 8 finest substeps per coarse step
        cases.append(define_case_d(stack, "subcycle", {"amr_max_grid_size": 32, "amr_subcycle": "T"}))
        stack.pop()

        # amr_ref_ratio = 4 on two levels (16 level-2 cells per coarse cell): static at np=1 (restart) and 2, dynamic with every
        # jump on a coarse face so the fine initial data restricts exactly, and a uniform flow that must stay uniform
        r4 = {**amr_1d_base, **jump_mid, "m": 255, "dt": 1.0e-4, "amr_ref_ratio": 4, "amr_max_level": 2, "amr_max_blocks": 16, "amr_block_beg(1)": 112, "amr_block_end(1)": 143}
        stack.push("AMR -> 1D -> ref_ratio 4 two levels", r4)
        cases.append(define_case_d(stack, "static", {"amr_regrid_int": 0}, restart_check=True))
        cases.append(define_case_d(stack, "static np=2", {"amr_regrid_int": 0, "amr_max_grid_size": 64}, ppn=2))
        dyn = {"patch_icpp(1)%x_centroid": 0.0625, "patch_icpp(1)%length_x": 0.125, "patch_icpp(2)%x_centroid": 0.3125, "patch_icpp(2)%length_x": 0.375}
        dyn.update({"amr_regrid_int": 2, "amr_tag_eps": 0.1, "amr_buf": 6, "t_step_stop": 12, "t_step_save": 12})
        cases.append(define_case_d(stack, "dynamic", dyn))
        cases.append(define_case_d(stack, "dynamic np=2", {**dyn, "amr_max_grid_size": 64}, ppn=2))
        uni = {f"patch_icpp({i})%{k}": v for i in (1, 2, 3) for k, v in (("pres", 1.0), ("alpha_rho(1)", 1.0), ("vel(1)", 0.3))}
        cases.append(define_case_d(stack, "free stream", {"amr_regrid_int": 0, **uni}))
        cases.append(define_case_d(stack, "dynamic quartic", {**dyn, "amr_prolong": 2}))
        cases.append(define_case_d(stack, "free stream quartic", {"amr_regrid_int": 0, "amr_prolong": 2, **uni}))
        # subcycled: four substeps per parent step on each level
        cases.append(define_case_d(stack, "static subcycle", {"amr_regrid_int": 0, "amr_subcycle": "T"}))
        cases.append(define_case_d(stack, "dynamic subcycle", {**dyn, "amr_subcycle": "T"}))
        stack.pop()

        # amr_tag_var: features with no density jump, which the default density tagger cannot see. Uniform density and
        # pressure in both; the blocks must leave the initial block and follow the feature.
        uniform = {f"patch_icpp({i})%pres": 1.0 for i in (1, 2, 3)}
        tag_regrid = {"amr_regrid_int": 2, "amr_tag_eps": 0.1, "amr_buf": 2}
        # density-matched two-fluid interface at x = 0.5, advected at u = 0.5: tagged on the volume fraction
        matched = {"num_fluids": 2, "mpp_lim": "T", "fluid_pp(2)%gamma": 1.0e00 / (1.6e00 - 1.0e00), "fluid_pp(2)%pi_inf": 0.0}
        matched.update({"patch_icpp(2)%x_centroid": 0.3, "patch_icpp(2)%length_x": 0.4, "patch_icpp(3)%x_centroid": 0.75, "patch_icpp(3)%length_x": 0.5})
        for i, a1 in ((1, 1.0 - 1.0e-6), (2, 1.0 - 1.0e-6), (3, 1.0e-6)):
            matched.update({f"patch_icpp({i})%vel(1)": 0.5, f"patch_icpp({i})%alpha(1)": a1, f"patch_icpp({i})%alpha(2)": 1.0 - a1})
            matched.update({f"patch_icpp({i})%alpha_rho(1)": a1, f"patch_icpp({i})%alpha_rho(2)": 1.0 - a1})
        stack.push("AMR -> 1D -> tag volume fraction", {**amr_1d_base, **uniform, **tag_regrid, **matched, "amr_tag_var": 2})
        cases.append(define_case_d(stack, "", {}))
        stack.pop()
        # shear layers at x = 0.1 and 0.8 (a jump in the transverse velocity only), outside the initial block: tagged on the speed
        shear = {f"patch_icpp({i})%alpha_rho(1)": 1.0 for i in (1, 2, 3)}
        shear.update({"patch_icpp(2)%vel(2)": 0.5, "amr_tag_abs": "T", "amr_tag_var": 3})
        stack.push("AMR -> 2D -> tag velocity", {**amr_2d_base, **uniform, **tag_regrid, **shear})
        cases.append(define_case_d(stack, "", {"amr_max_grid_size": 16}))
        stack.pop()
        # weak pressure steps at x = 0.1 and 0.8 in a gas of uniform density, outside the initial block: tagged on the pressure
        weak = {f"patch_icpp({i})%alpha_rho(1)": 1.0 for i in (1, 2, 3)}
        weak.update({"patch_icpp(1)%pres": 1.0, "patch_icpp(2)%pres": 1.2, "patch_icpp(3)%pres": 1.0, "amr_tag_eps": 0.05, "amr_tag_var": 4})
        stack.push("AMR -> 1D -> tag pressure", {**amr_1d_base, "amr_regrid_int": 2, "amr_buf": 2, **weak})
        cases.append(define_case_d(stack, "", {}))
        # the 6-equation model on the matched two-fluid gas
        cases.append(define_case_d(stack, "6eq", {**matched, "model_eqns": 3, **{f"patch_icpp({i})%pres": weak[f"patch_icpp({i})%pres"] for i in (1, 2, 3)}}))
        stack.pop()
        # Gresho vortex (hcid 202, uniform density) over the whole domain: tagged on the vorticity. The core and the outer ring reach
        # past the initial block; level 2 (the sensor on the fine blocks) keeps the core only, where |curl u|*dx is largest.
        vortex = {"patch_icpp(3)%x_centroid": 0.5, "patch_icpp(3)%length_x": 1.0, "patch_icpp(3)%alter_patch(1)": "T", "patch_icpp(3)%alter_patch(2)": "T"}
        vortex.update({"patch_icpp(3)%hcid": 202, "patch_icpp(3)%alpha_rho(1)": 1.0, "patch_icpp(3)%vel(2)": 0.8})
        vortex.update({"amr_tag_var": 5, "amr_tag_eps": 0.05, "amr_max_level": 2, "amr_max_blocks": 32})
        stack.push("AMR -> 2D -> tag vorticity", {**amr_2d_base, **tag_regrid, **vortex})
        cases.append(define_case_d(stack, "", {"amr_max_grid_size": 16}))
        stack.pop()
        # the quarter-cell quartic's y pass: the same vortex under one static ratio-4 level
        gresho = {k: v for k, v in vortex.items() if k.startswith("patch")}
        r4_2d = {"amr_regrid_int": 0, "amr_ref_ratio": 4, "amr_block_beg(1)": 24, "amr_block_end(1)": 39, "amr_block_beg(2)": 12, "amr_block_end(2)": 19}
        stack.push("AMR -> 2D -> static block ref_ratio 4", {**amr_2d_base, **gresho, **r4_2d})
        cases.append(define_case_d(stack, "quartic prolongation", {"amr_max_grid_size": 8, "amr_prolong": 2}))
        stack.pop()

        # 3D paths the list above leaves out: the rank seam under regrid, the subcycled registers, and a two-level hierarchy
        # through a restart.
        amr_3d_regrid = {**amr_3d_base, "amr_regrid_int": 2, "amr_tag_eps": 0.1, "amr_buf": 2, "amr_max_blocks": 16, "amr_max_grid_size": 13}
        stack.push("AMR -> 3D -> dynamic regrid", amr_3d_regrid)
        # m = 51: a 26-cell axis split over two ranks is below the WENO5 floor
        cases.append(define_case_d(stack, "2 MPI Ranks", {"m": 51}, ppn=2))
        cases.append(define_case_d(stack, "subcycle", {"amr_subcycle": "T"}))
        # Two levels under regrid, through a restart. A level-2 child lies in its parent inset by amr_cpat_mar = 3 coarse cells
        # per side, and a 26-cell axis caps a block at 13, so only the middle 7 cells of a parent can refine: the slabs' blocks
        # are thinner than that in z, or tiled across the interface. Nested cubes (coarse cells 10..15 and 12..13) instead get one
        # parent, 7..18, whose window is the outer cube.
        cubes = {f"patch_icpp({i})%length_{d}": w / 26 for i, w in ((1, 26), (2, 6), (3, 2)) for d in "xyz"}
        cubes.update({f"patch_icpp({i})%z_centroid": 0.5 for i in (1, 2, 3)})
        cubes.update({f"patch_icpp({i})%alter_patch({j})": "T" for i, j in ((2, 1), (3, 1), (3, 2))})
        cases.append(define_case_d(stack, "multi-level restart", {**cubes, "amr_max_level": 2}, restart_check=True))
        stack.pop()
        stack.push("AMR -> 3D -> multi-level static", {**amr_3d_base, "amr_regrid_int": 0, "amr_max_level": 2, "amr_max_blocks": 16})
        cases.append(define_case_d(stack, "", {"amr_max_grid_size": 13}, restart_check=True))
        stack.pop()

        # Three levels in 2D (the 1D test above is the only other one): 128x64 with amr_buf = 8 leaves level-2 boxes wide
        # enough to nest a third level; the 64x32 base stops at level 2. dt: the level-3 cells are 8x finer than level 0.
        # The level-3 boxes facing each other across a level-2 seam are too wide to extend, so thin blocks of their own join them.
        three_2d = {"m": 127, "n": 63, "dt": 2.5e-5, "amr_block_beg(1)": 32, "amr_block_end(1)": 95, "amr_block_beg(2)": 16, "amr_block_end(2)": 47}
        three_2d.update({"amr_regrid_int": 2, "amr_tag_eps": 0.1, "amr_buf": 8, "amr_max_level": 3, "amr_max_blocks": 64})
        stack.push("AMR -> 2D -> three levels", {**amr_2d_base, **three_2d})
        cases.append(define_case_d(stack, "", {"amr_max_grid_size": 32}))
        stack.pop()
        # Two levels with the level-2 region crossing a level-1 seam. The features at x = 0.1 and 0.8 run the whole height and the
        # level-1 tiles meet at y = 31|32: the level-2 boxes on the two sides are joined across that seam, so their parent
        # patches read the parents' seam ghosts and their reflux skips the shared face. Subcycling blends those ghosts in time.
        seam_2d = {**amr_2d_base, **three_2d, "dt": 5.0e-5, "amr_max_level": 2, "amr_max_grid_size": 32}
        stack.push("AMR -> 2D -> multi-level seam", seam_2d)
        cases.append(define_case_d(stack, "", {}, restart_check=True))
        cases.append(define_case_d(stack, "subcycle", {"amr_subcycle": "T"}))
        # np=2 with the features turned to run along x (y = 0.3 and 0.7): the joined boxes then sit on the level-1 seam
        # x = 63|64, which is the rank boundary, and their parents are owned by different ranks (at np=2 the case above keeps
        # each joined pair's parents on one rank)
        turned = {f"patch_icpp({i})%{k}": v for i, yc, ly in ((1, 0.15, 0.3), (2, 0.5, 0.4), (3, 0.85, 0.3)) for k, v in (("x_centroid", 0.5), ("length_x", 1.0), ("y_centroid", yc), ("length_y", ly))}
        cases.append(define_case_d(stack, "features along x -> 2 MPI Ranks", turned, ppn=2))
        stack.pop()
        # A disc crossing the level-1 seam y = 28|29 near its top: the level-2 boxes on the two sides join across it, so level 2
        # covers y = 13..44 without the unrefined strip of 2*amr_cpat_mar coarse cells (#2312)
        disc = {k: v for k, v in seam_2d.items() if not (k.startswith("patch_icpp(3)") or k.startswith("patch_icpp(2)%length"))}
        disc.update({"num_patches": 2, "patch_icpp(1)%x_centroid": 0.5, "patch_icpp(1)%length_x": 1.0})
        disc.update({"patch_icpp(2)%geometry": 2, "patch_icpp(2)%x_centroid": 0.5, "patch_icpp(2)%y_centroid": 0.45, "patch_icpp(2)%radius": 0.15, "patch_icpp(2)%alter_patch(1)": "T"})
        stack.push("AMR -> 2D -> multi-level seam -> oblique disc", disc)
        cases.append(define_case_d(stack, "", {}))
        stack.pop()
        # A disc across many 16-cell level-1 tiles: the children of neighbouring tiles differ in transverse extent, so they widen
        # to one before joining, and the ring stays refined at every tile seam (a C/F face through it at the seams NaN'd at scale)
        tiles = {"n": 127, "dt": 7.8125e-4, "patch_icpp(2)%y_centroid": 0.5, "patch_icpp(2)%radius": 0.1, "amr_max_grid_size": 16}
        tiles.update({"amr_block_beg(1)": 38, "amr_block_end(1)": 88, "amr_block_beg(2)": 38, "amr_block_end(2)": 88})
        tiles.update({"amr_buf": 4, "amr_tag_eps": 0.05, "amr_subcycle": "T", "t_step_stop": 4, "t_step_save": 4})
        stack.push("AMR -> 2D -> multi-level seam -> disc across tile seams", {**disc, **tiles})
        cases.append(define_case_d(stack, "", {}))
        stack.pop()

        # 2D axisymmetric: a pressure disc on the axis (periodic x; bc_y%beg = -2 is the axis, bc_y%end = -2 a wall), a static block
        # on the axis
        axi = {
            "m": 63,
            "n": 31,
            "x_domain%beg": 0.0,
            "x_domain%end": 2.0,
            "y_domain%beg": 0.0,
            "y_domain%end": 1.0,
            "cyl_coord": "T",
            "bc_x%beg": -1,
            "bc_x%end": -1,
            "bc_y%beg": -2,
            "bc_y%end": -2,
            "dt": 4.0e-3,
            "t_step_stop": 10,
            "t_step_save": 10,
            "num_patches": 2,
            "amr": "T",
            "amr_regrid_int": 0,
            **{f"amr_block_{e}({d})": v for d, e, v in ((1, "beg", 16), (1, "end", 47), (2, "beg", 0), (2, "end", 15))},
        }
        axi.update({f"patch_icpp(1)%{k}": v for k, v in (("geometry", 3), ("x_centroid", 1.0), ("y_centroid", 0.5), ("length_x", 2.0), ("length_y", 1.0))})
        axi.update({f"patch_icpp(2)%{k}": v for k, v in (("geometry", 2), ("x_centroid", 1.0), ("y_centroid", 0.0), ("radius", 0.3), ("alter_patch(1)", "T"))})
        axi.update({"patch_icpp(2)%pres": 2.0, "patch_icpp(2)%alpha_rho(1)": 1.5, **{f"patch_icpp({i})%vel({d})": 0.0 for i in (1, 2) for d in (1, 2)}})
        axi_regrid = {"amr_regrid_int": 2, "amr_tag_eps": 0.05, "amr_max_blocks": 16}
        stack.push("AMR -> 2D -> Axisymmetric -> block on the axis", axi)
        cases.append(define_case_d(stack, "", {}, restart_check=True))
        cases.append(define_case_d(stack, "off the axis", {"amr_block_beg(2)": 8, "amr_block_end(2)": 23}))
        cases.append(define_case_d(stack, "regrid", axi_regrid))
        cases.append(define_case_d(stack, "amr_subcycle", {"amr_subcycle": "T"}))
        cases.append(define_case_d(stack, "tiles", {"amr_max_grid_size": 8}))
        # Re 1000: the quarter-width fine axis cells hold the viscous CFL below one at this dt
        cases.append(define_case_d(stack, "viscous", {"viscous": "T", "fluid_pp(1)%Re(1)": 1000.0}))
        cases.append(define_case_d(stack, "2 MPI Ranks", {}, ppn=2))
        # two levels, the level-2 blocks on the axis too (lock-step at half the dt: a level-2 cell is a quarter of a base cell)
        axi_l2 = {"amr_max_level": 2, "amr_max_blocks": 32, "dt": 2.0e-3}
        axi_l2_regrid = {**axi_l2, "amr_regrid_int": 5, "amr_tag_eps": 0.05, "patch_icpp(2)%radius": 0.12}
        cases.append(define_case_d(stack, "two levels", axi_l2))
        cases.append(define_case_d(stack, "two levels regrid", axi_l2_regrid))
        cases.append(define_case_d(stack, "two levels amr_subcycle", {**axi_l2, "amr_subcycle": "T"}))
        cases.append(define_case_d(stack, "two levels 2 MPI Ranks", axi_l2, ppn=2))
        # the quartic fill: r q quartic-filled radially where the stencil rows have equal widths, linear nearer the axis. The disc
        # sits off the x = 1 face: centred on it, the two cells beside it hold equal averages, and in the momentum near rest (1e-9,
        # with the O(1) state's round-off) the sign of their difference picks the limiter branch, so compilers differ by 1e-11.
        axi_q = {"amr_prolong": 2, "patch_icpp(2)%x_centroid": 1.01}
        cases.append(define_case_d(stack, "quartic", axi_q))
        cases.append(define_case_d(stack, "quartic regrid", {**axi_q, **axi_regrid}))
        cases.append(define_case_d(stack, "two levels quartic regrid", {**axi_q, **axi_l2_regrid}))
        stack.pop()
        # r dr-weighted mass, axial momentum and energy to round-off over 50 steps (the radial momentum has the p/r source)
        axi_cons = {**BASE_CFG, **axi, "t_step_stop": 50, "t_step_save": 5}
        axi_l2_cases = (("two levels static", axi_l2, 1), ("two levels regrid", axi_l2_regrid, 1), ("two levels subcycle", {**axi_l2, "amr_subcycle": "T"}, 1))
        axi_l2_cases += (("quartic regrid", {**axi_q, **axi_regrid}, 1), ("two levels quartic regrid", {**axi_q, **axi_l2_regrid}, 1))
        for label, mods, ppn in (("static", {}, 1), ("regrid", axi_regrid, 1), ("subcycle", {"amr_subcycle": "T"}, 1), ("static np=2", {}, 2), *axi_l2_cases):
            spec = ConvergenceSpec(runner=run_amr_conservation, case_path="", expected_order=0.0, tol=1.0e-13, params={**axi_cons, **mods}, num_ranks=ppn)
            spec.cons_vars = [("mass", 1), ("x-momentum", 2), ("energy", 4)]
            cases.append(define_convergence_case(f"Convergence -> conservation -> 2D -> Axisymmetric -> block on the axis -> {label}", spec, ppn=ppn))
        # a uniform axial stream and quiescent fluid stay exact on level 0 and on every block cell, the axis rows included
        for label, u, mods in (("uniform axial flow", 0.3, {}), ("quiescent", 0.0, {}), ("two levels uniform axial flow", 0.3, axi_l2), ("quartic uniform axial flow", 0.3, {**axi_q, **axi_l2})):
            uni = {**BASE_CFG, **axi, "t_step_stop": 20, "t_step_save": 5, "patch_icpp(2)%pres": 1.0, "patch_icpp(2)%alpha_rho(1)": 1.0, **mods}
            uni.update({"patch_icpp(1)%vel(1)": u, "patch_icpp(2)%vel(1)": u})
            spec = ConvergenceSpec(runner=run_amr_uniform, case_path="", expected_order=0.0, tol=1.0e-13, params=uni)
            cases.append(define_convergence_case(f"Convergence -> 2D -> Axisymmetric -> AMR -> {label}", spec))
        # 3D cylindrical: an off-axis pressure sphere across the axis (periodic x and theta, bc_y%beg = -14 the axis), a static
        # block on the axis spanning the whole azimuth, so the theta seam and the theta+pi axis partner lie inside it
        cyl3 = {**{k: v for k, v in axi.items() if not k.startswith("patch_icpp")}, "p": 31, "n": 31, "m": 31, "dt": 2.0e-3}
        cyl3.update({"z_domain%beg": 0.0, "z_domain%end": 2.0 * 3.141592653589793, "bc_y%beg": -14, "bc_y%end": -3, "bc_z%beg": -1, "bc_z%end": -1})
        cyl3.update({f"amr_block_{e}({d})": v for d, e, v in ((1, "beg", 8), (1, "end", 23), (2, "beg", 0), (2, "end", 11), (3, "beg", 0), (3, "end", 31))})
        cyl3.update({f"patch_icpp(1)%{k}": v for k, v in (("geometry", 10), ("x_centroid", 1.0), ("y_centroid", 0.0), ("z_centroid", 0.0), ("radius", 1.0))})
        cyl3.update({"patch_icpp(1)%length_x": 2.0, "patch_icpp(1)%length_y": -1e6, "patch_icpp(1)%length_z": -1e6})
        cyl3.update({f"patch_icpp(2)%{k}": v for k, v in (("geometry", 8), ("x_centroid", 1.0), ("y_centroid", 0.12), ("z_centroid", 0.05), ("radius", 0.3))})
        cyl3.update({"patch_icpp(2)%alter_patch(1)": "T", "patch_icpp(2)%pres": 2.0, "patch_icpp(2)%alpha_rho(1)": 1.5})
        cyl3.update({f"patch_icpp({i})%vel({d})": 0.0 for i in (1, 2) for d in (1, 2, 3)})
        cyl3_regrid = {"amr_regrid_int": 5, "amr_tag_eps": 0.05, "amr_max_blocks": 16}
        stack.push("AMR -> 3D -> Cylindrical -> block on the axis", cyl3)
        cases.append(define_case_d(stack, "", {}))
        cases.append(define_case_d(stack, "off the axis", {"amr_block_beg(2)": 6, "amr_block_end(2)": 17}))
        cases.append(define_case_d(stack, "regrid", cyl3_regrid))
        cases.append(define_case_d(stack, "amr_subcycle", {"amr_subcycle": "T"}))
        cases.append(define_case_d(stack, "quartic regrid", {**cyl3_regrid, "amr_prolong": 2}))
        # each rank holds the whole azimuth (num_procs_z = 1): 64 axial cells give two ranks the WENO5 minimum of 25 each
        cyl3_wide = {"m": 63, "amr_block_beg(1)": 16, "amr_block_end(1)": 47}
        cases.append(define_case_d(stack, "2 MPI Ranks", cyl3_wide, ppn=2))
        stack.pop()
        # r dr dtheta-weighted mass, axial momentum and energy to round-off
        cyl3_cons = {**BASE_CFG, **cyl3, "t_step_stop": 30, "t_step_save": 5}
        for label, mods, ppn in (("static", {}, 1), ("regrid", cyl3_regrid, 1), ("subcycle", {"amr_subcycle": "T"}, 1), ("regrid np=2", {**cyl3_regrid, **cyl3_wide}, 2)):
            spec = ConvergenceSpec(runner=run_amr_conservation, case_path="", expected_order=0.0, tol=1.0e-13, params={**cyl3_cons, **mods}, num_ranks=ppn)
            spec.cons_vars = [("mass", 1), ("x-momentum", 2), ("energy", 5)]
            cases.append(define_convergence_case(f"Convergence -> conservation -> 3D -> Cylindrical -> block on the axis -> {label}", spec, ppn=ppn))
        # a uniform axial stream and quiescent fluid stay exact on level 0 and on every block cell, the axis rows included
        for label, u in (("uniform axial flow", 0.3), ("quiescent", 0.0)):
            uni = {**BASE_CFG, **cyl3, "t_step_stop": 20, "t_step_save": 5, "patch_icpp(2)%pres": 1.0, "patch_icpp(2)%alpha_rho(1)": 1.0}
            uni.update({"patch_icpp(1)%vel(1)": u, "patch_icpp(2)%vel(1)": u})
            spec = ConvergenceSpec(runner=run_amr_uniform, case_path="", expected_order=0.0, tol=1.0e-13, params=uni)
            cases.append(define_convergence_case(f"Convergence -> 3D -> Cylindrical -> AMR -> {label}", spec))
        # so does a uniform flow across the axis, whose (r, theta) momentum components turn with theta: the transfers between
        # levels and the flux correction on the block's radial faces treat the pair as a vector
        cross = {**BASE_CFG, **cyl3, "t_step_stop": 20, "t_step_save": 5, "patch_icpp(2)%pres": 1.0, "patch_icpp(2)%alpha_rho(1)": 1.0}
        off_axis = {"amr_block_beg(2)": 6, "amr_block_end(2)": 17}
        for label, mods in (("static", {}), ("off the axis", off_axis), ("subcycle", {"amr_subcycle": "T"}), ("quartic", {"amr_prolong": 2})):
            spec = ConvergenceSpec(runner=run_amr_cyl_cross_axis, case_path="", expected_order=0.0, tol=1.0e-11, params={**cross, **mods})
            cases.append(define_convergence_case(f"Convergence -> 3D -> Cylindrical -> AMR -> uniform flow across the axis -> {label}", spec))
            # and an axisymmetric flow with radial and swirl momentum, whose pair is the same around each ring
            spec = ConvergenceSpec(runner=run_amr_cyl_axisym, case_path="", expected_order=0.0, tol=1.0e-11, params={**cross, **mods})
            cases.append(define_convergence_case(f"Convergence -> 3D -> Cylindrical -> AMR -> axisymmetric radial and swirl flow -> {label}", spec))
        # amr_check on an annulus r in [0.5, 1.5] (the half-width axis cell keeps a uniform fine grid from nesting the coarse
        # cells): a square on coarse faces inside the block core, which restricts r dr-weighted
        ann = {**BASE_CFG, **axi, "y_domain%beg": 0.5, "y_domain%end": 1.5, "bc_x%beg": -3, "bc_x%end": -3, "dt": 2.0e-3, "t_step_stop": 6}
        ann = {k: v for k, v in ann.items() if not k.startswith(("amr_block", "amr_regrid")) and k != "patch_icpp(2)%radius"}
        ann.update({"patch_icpp(1)%y_centroid": 1.0, "patch_icpp(2)%geometry": 3, "patch_icpp(2)%y_centroid": 1.0})
        ann.update({"patch_icpp(2)%length_x": 0.5, "patch_icpp(2)%length_y": 0.25})
        # subcycled, a step reaches twice as far: a 64-cell-tall annulus (r in [0.5, 2.5]) gives its central-half block a core
        ann_sub = {"amr_subcycle": "T", "n": 63, "y_domain%end": 2.5, "patch_icpp(1)%y_centroid": 1.5, "patch_icpp(1)%length_y": 2.0}
        ann_sub["patch_icpp(2)%y_centroid"] = 1.5
        for label, mods in (("Euler", {}), ("viscous", {"viscous": "T", "fluid_pp(1)%Re(1)": 100.0}), ("subcycle", ann_sub)):
            spec = ConvergenceSpec(runner=run_amr_check, case_path="", expected_order=0.0, tol=1.0e-8, params={**ann, **mods})
            cases.append(define_convergence_case(f"Convergence -> amr_check -> 2D -> Axisymmetric annulus -> {label}", spec))

        # 2D axisymmetric surface tension: a water-like drop (R = 0.25) on the axis in a light gas at its Laplace pressure, a block
        # over the drop resting on the axis, so the fine blocks run the axis-row capillary terms on their own quarter-width rows
        axi_st = {
            "m": 63,
            "n": 31,
            "p": 0,
            "x_domain%beg": -1.0,
            "x_domain%end": 1.0,
            "y_domain%beg": 0.0,
            "y_domain%end": 1.0,
            "cyl_coord": "T",
            "dt": 2.0e-4,
            "t_step_stop": 10,
            "t_step_save": 10,
            "model_eqns": 2,
            "num_fluids": 2,
            "num_patches": 2,
            "mapped_weno": "T",
            "riemann_solver": 2,
            "mpp_lim": "T",
            "mixture_err": "T",
            "bc_x%beg": -3,
            "bc_x%end": -3,
            "bc_y%beg": -2,
            "bc_y%end": -2,
            "surface_tension": "T",
            "sigma": 0.05,
            "fluid_pp(1)%eos": "stiffened_gas",
            "fluid_pp(1)%gamma": 1.0 / 1.1,
            "fluid_pp(1)%pi_inf": 21.0 / 1.1,
            "fluid_pp(2)%eos": "ideal_gas",
            "fluid_pp(2)%gamma": 2.5,
            "amr": "T",
            "amr_regrid_int": 0,
            **{f"amr_block_{e}({d})": v for d, e, v in ((1, "beg", 19), (1, "end", 44), (2, "beg", 0), (2, "end", 12))},
        }
        axi_st.update({f"patch_icpp(1)%{k}": v for k, v in (("geometry", 3), ("x_centroid", 0.0), ("y_centroid", 0.5), ("length_x", 2.0), ("length_y", 1.0))})
        axi_st.update({"patch_icpp(1)%pres": 1.0, "patch_icpp(1)%alpha_rho(1)": 1.0e-6, "patch_icpp(1)%alpha(1)": 1.0e-6, "patch_icpp(1)%cf_val": 0})
        axi_st.update({"patch_icpp(1)%alpha_rho(2)": 0.1, "patch_icpp(1)%alpha(2)": 1.0 - 1.0e-6})
        axi_st.update({f"patch_icpp(2)%{k}": v for k, v in (("geometry", 2), ("x_centroid", 0.0), ("y_centroid", 0.0), ("radius", 0.25), ("alter_patch(1)", "T"))})
        axi_st.update({"patch_icpp(2)%smoothen": "T", "patch_icpp(2)%smooth_patch_id": 1, "patch_icpp(2)%smooth_coeff": 0.95, "patch_icpp(2)%cf_val": 1})
        axi_st.update({"patch_icpp(2)%pres": 1.4, "patch_icpp(2)%alpha_rho(1)": 1.0, "patch_icpp(2)%alpha_rho(2)": 1.0e-7})
        axi_st.update({"patch_icpp(2)%alpha(1)": 1.0 - 1.0e-6, "patch_icpp(2)%alpha(2)": 1.0e-6, **{f"patch_icpp({i})%vel({d})": 0.0 for i in (1, 2) for d in (1, 2)}})
        stack.push("AMR -> 2D -> Axisymmetric -> surface tension drop on the axis", axi_st)
        cases.append(define_case_d(stack, "", {}))
        cases.append(define_case_d(stack, "regrid", {"amr_regrid_int": 5, "amr_tag_var": 2, "amr_tag_eps": 0.05, "amr_max_blocks": 16}))
        cases.append(define_case_d(stack, "amr_subcycle", {"amr_subcycle": "T"}))
        cases.append(define_case_d(stack, "tiles", {"amr_max_grid_size": 8}))
        cases.append(define_case_d(stack, "2 MPI Ranks", {}, ppn=2))
        stack.pop()
        # r dr-weighted totals to round-off over 30 steps for a drop ring off the axis (centre r = 0.5, radius 0.15) cut by the
        # block's axial face x = 0, so the capillary flux there is refluxed area-weighted (the axis-row capillary terms, not
        # conservative on a uniform grid either, stay out of it). Not the energy: the capillary work u.F is a cell source (#2609),
        # which trades the fluid's energy with the surface's
        st_ring = {**BASE_CFG, **axi_st, "t_step_stop": 30, "t_step_save": 5, "patch_icpp(2)%y_centroid": 0.5, "patch_icpp(2)%radius": 0.15}
        st_ring.update({"amr_block_beg(1)": 32, "amr_block_end(1)": 47, "amr_block_beg(2)": 10, "amr_block_end(2)": 25})
        st_regrid = {"amr_regrid_int": 5, "amr_tag_var": 2, "amr_tag_eps": 0.05, "amr_max_blocks": 16}
        for label, mods in (("static", {}), ("regrid", st_regrid), ("subcycle", {"amr_subcycle": "T"})):
            spec = ConvergenceSpec(runner=run_amr_conservation, case_path="", expected_order=0.0, tol=1.0e-13, params={**st_ring, **mods})
            spec.cons_vars = [("mass 1", 1), ("mass 2", 2), ("x-momentum", 3)]
            cases.append(define_convergence_case(f"Convergence -> conservation -> 2D -> Axisymmetric -> surface tension ring -> {label}", spec))

        # Validation examples at small sizes (docs/documentation/validation_amr.md): Sod with two levels following the shock and the
        # contact to t = 0.2 on a 32-cell base (check_sod.py), and the 2D periodic square of dense gas, two levels subcycled, on
        # a 32^2 base (check_conservation.py)
        cases.append(define_case_f("AMR -> 1D -> Example -> Sod two levels", "examples/1D_amr_sod/case.py", ["-N", "32"]))
        cases.append(define_case_f("AMR -> 2D -> Example -> conservation subcycle", "examples/2D_amr_conservation/case.py", ["-N", "32", "--subcycle", "--steps", "40", "--saves", "2"]))
        # Validation examples (check_vortex.py, check_sedov.py validate the physics on long runs; these are regression guards).
        # Isentropic vortex, 64^2 base, 40 steps: a static block it enters (lock-step, linear) and blocks that follow it
        # (subcycled, linear; quartic differed by 2e-3 between the Cray and AMD CPU builds). The IC is hcid 283, a different
        # Gauss-averaged vortex of about the same strength, so the default build runs it.
        vortex = "examples/2D_amr_isentropic_vortex/case.py"
        io = {"parallel_io": "F", "t_step_stop": 40, "t_step_save": 40, "patch_icpp(1)%hcid": 283, "patch_icpp(1)%epsilon": 3.5}
        io.update({"patch_icpp(1)%x_centroid": -3.0, "patch_icpp(1)%length_x": 26.0, "patch_icpp(1)%alpha_rho(1)": 1.0})
        io.update({"patch_icpp(1)%vel(1)": 1.0, "patch_icpp(1)%vel(2)": 0.0, "patch_icpp(1)%pres": 1.0})
        cases.append(define_case_f("AMR -> 2D -> Example -> isentropic vortex static block", vortex, ["--N", "64", "--mode", "static"], mods=io))
        cases.append(define_case_f("AMR -> 2D -> Example -> isentropic vortex regrid subcycle", vortex, ["--N", "64", "--mode", "regrid", "--subcycle"], mods=io))
        # Sedov blast, 32^3 base, whole sphere, blocks regridded onto the shock, subcycled, to t = 0.005
        sedov_io = {"parallel_io": "F", "t_stop": 0.005, "t_save": 0.005, **{k: None for k in ("weno_order", "weno_eps", "wenoz_q", "teno_CT")}}
        cases.append(define_case_f("AMR -> 3D -> Example -> Sedov regrid subcycle", "examples/3D_amr_sedov/case.py", ["--N", "32", "--mode", "amr", "--subcycle"], mods=sedov_io))

    amr_golden_tests()

    def axisym_drop_tests():
        """Static capillary drop on the axis (_axisym_drop)."""
        stack.push("2D -> Axisymmetric -> Surface Tension -> static drop", _axisym_drop())
        cases.append(define_case_d(stack, "", {}))
        stack.pop()

    axisym_drop_tests()

    def diagnostic_writer_tests():
        """rank_time_wrt (a rank-0 stdout reporter) runs without perturbing the solution; np=2 for its
        cross-rank reductions."""
        stack.push(
            "Diagnostics -> 1D -> rank_time_wrt np=2",
            {
                "m": 63,
                "n": 0,
                "p": 0,
                "dt": 5.0e-4,
                "t_step_stop": 6,
                "t_step_save": 6,
                "x_domain%beg": 0.0,
                "x_domain%end": 1.0,
                "bc_x%beg": -3,
                "bc_x%end": -3,
                "patch_icpp(1)%geometry": 1,
                "patch_icpp(1)%x_centroid": 0.05,
                "patch_icpp(1)%length_x": 0.1,
                "patch_icpp(1)%vel(1)": 0.0,
                "patch_icpp(2)%geometry": 1,
                "patch_icpp(2)%x_centroid": 0.45,
                "patch_icpp(2)%length_x": 0.7,
                "patch_icpp(2)%vel(1)": 0.0,
                "patch_icpp(3)%geometry": 1,
                "patch_icpp(3)%x_centroid": 0.9,
                "patch_icpp(3)%length_x": 0.2,
                "patch_icpp(3)%vel(1)": 0.0,
                "rank_time_wrt": "T",
            },
        )
        cases.append(define_case_d(stack, "", {}, ppn=2))
        stack.pop()

    diagnostic_writer_tests()

    add_convergence_cases(cases)

    # Sanity Check 1
    if stack.size() != 0:
        raise common.MFCException("list_cases: stack isn't fully pop'ed")

    # Sanity Check 2
    uuids = [case.get_uuid() for case in cases]
    l1, l2 = len(uuids), len(set(uuids))
    if l1 != l2:
        raise common.MFCException(f"list_cases: uuids aren't unique ({l1} cases but {l2} unique uuids)")

    # Tag the always-run canary smoke set (see _CANARY_TRACES). Validate first so a renamed
    # or removed trace is a loud error, not a silently dropped canary.
    missing = _CANARY_TRACES - {case.trace for case in cases}
    if missing:
        raise common.MFCException(f"list_cases: canary trace(s) not found (renamed/removed?): {sorted(missing)}")
    for case in cases:
        if case.trace in _CANARY_TRACES:
            case.canary = True

    return cases
