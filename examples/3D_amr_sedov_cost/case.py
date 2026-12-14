#!/usr/bin/env python3
# Sedov blast for AMR accuracy against cost (see docs/documentation/amr.md#amr-payoff).
#
# A Gaussian energy deposit (E = 1, width 0.025) at the center of a periodic unit box of ideal gas, run to t = 0.08
# (shock radius 0.376) at CFL 0.3 with WENO5, HLL and SSP-RK3. --mode uniform runs N^3 cells; lock and sub add --levels
# 2:1 levels that follow the shock (density jump 0.05, regrid every 4 steps), lock-step or subcycled. Compare an AMR run
# on N^3 with the uniform run on (2^levels N)^3: the error is that of the density averaged onto 64^3 against the exact
# solution.
# HLLC carbuncles on this grid-aligned shock at 256^3 + 1 level and at 512^3.
import argparse
import json

parser = argparse.ArgumentParser(prog="3D_amr_sedov_cost", formatter_class=argparse.ArgumentDefaultsHelpFormatter)
parser.add_argument("--mfc", type=json.loads, default="{}", metavar="DICT", help="MFC's toolchain's internal state.")
parser.add_argument("--N", type=int, default=64, help="Base cells per direction.")
parser.add_argument("--mode", choices=["uniform", "lock", "sub"], default="sub", help="No AMR, lock-step AMR or subcycled AMR.")
parser.add_argument("--levels", type=int, default=1, help="Refined levels.")
args = parser.parse_args()

N = args.N
case = {
    # Logistics
    "run_time_info": "T",
    "rank_time_wrt": "T",
    # Computational domain
    "x_domain%beg": 0.0,
    "x_domain%end": 1.0,
    "y_domain%beg": 0.0,
    "y_domain%end": 1.0,
    "z_domain%beg": 0.0,
    "z_domain%end": 1.0,
    "m": N - 1,
    "n": N - 1,
    "p": N - 1,
    "cfl_adap_dt": "T",
    "cfl_target": 0.3,
    "n_start": 0,
    "t_stop": 0.08,
    "t_save": 0.08,
    # Simulation algorithm
    "num_patches": 1,
    "model_eqns": 2,
    "num_fluids": 1,
    "mpp_lim": "F",
    "time_stepper": 3,
    "weno_order": 5,
    "weno_eps": 1.0e-16,
    "mapped_weno": "T",
    "riemann_solver": 1,
    "wave_speeds": 1,
    "avg_state": 2,
    "bc_x%beg": -1,
    "bc_x%end": -1,
    "bc_y%beg": -1,
    "bc_y%end": -1,
    "bc_z%beg": -1,
    "bc_z%end": -1,
    "rdma_mpi": "T",
    # Formatted output
    "format": 1,
    "precision": 2,
    "prim_vars_wrt": "F",
    "parallel_io": "T",
    # Patch 1: the box, with p = 1e-2 + (gamma - 1) E exp(-r^2 / (2 s^2)) / ((2 pi)^(3/2) s^3)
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
    "patch_icpp(1)%pres": "1.0e-2 + 0.4 * exp(-((x-0.5)**2 + (y-0.5)**2 + (z-0.5)**2) / (2.0 * 0.025**2)) / ((2.0 * pi)**1.5 * 0.025**3)",
    "patch_icpp(1)%alpha_rho(1)": 1.0,
    "patch_icpp(1)%alpha(1)": 1.0,
    # Fluid properties
    "fluid_pp(1)%gamma": 1.0 / 0.4,
    "fluid_pp(1)%pi_inf": 0.0,
}

if args.mode != "uniform":
    c, h = N // 2, 4 if args.levels < 3 else 8  # 3+ levels need a wider start block to nest
    case.update(
        {
            "amr": "T",
            "amr_max_level": args.levels,
            "amr_ref_ratio": 2,
            "amr_regrid_int": 4,
            "amr_tag_abs": "T",
            "amr_tag_eps": 0.05,
            "amr_buf": 2,
            "amr_blocking_factor": 8,
            "amr_max_grid_size": 64,
            "amr_max_blocks": 8192,
            "amr_subcycle": "T" if args.mode == "sub" else "F",
            # initial block over the deposit, replaced at the first regrid
            **{f"amr_block_{e}({k})": v for k in (1, 2, 3) for e, v in (("beg", c - h), ("end", c + h - 1))},
        }
    )

print(json.dumps(case))
