#!/usr/bin/env python3
# Weak-scaling benchmark for AMR (see docs/documentation/amr.md#amr-scaling): a periodic lattice of blasts.
#
# The domain is a box of unit cubes, one per GPU, each 200^3 coarse cells with one Gaussian pressure pulse at its center.
# Each pulse drives a spherical shock that a 2:1 refined level follows by regridding every 20 steps (density-jump tag),
# so every rank holds the same work at every GPU count. --gpus sets the box (a power of 2, at least 8); run it with
# that many ranks for weak scaling, or keep --gpus and change the rank count for strong scaling. --mode lock advances both levels with the fine dt, sub subcycles the fine level, and uniform turns AMR
# off (coarse grid only, the cost floor). Lock-step takes the fine dt, so its --steps reach half the simulated time of
# the other modes. The step loop's time is the "step-loop wall" line of rank_time_wrt.
import argparse
import json

parser = argparse.ArgumentParser(prog="3D_amr_blast_lattice", formatter_class=argparse.ArgumentDefaultsHelpFormatter)
parser.add_argument("--mfc", type=json.loads, default="{}", metavar="DICT", help="MFC's toolchain's internal state.")
parser.add_argument("--gpus", type=int, default=8, help="Unit cubes in the box, one per rank in weak scaling (a power of 2, >= 8).")
parser.add_argument("--mode", choices=["sub", "lock", "uniform"], default="sub", help="Subcycled AMR, lock-step AMR or no AMR.")
parser.add_argument("--steps", type=int, default=240, help="Coarse steps.")
args = parser.parse_args()

k = args.gpus.bit_length() - 1
if args.gpus < 8 or args.gpus != 2**k:
    raise SystemExit("--gpus must be a power of 2, at least 8")
ez = k // 3
ey = (k - ez) // 2
L = [2 ** (k - ey - ez), 2**ey, 2**ez]  # unit cubes per dimension, x the longest
N = 200  # coarse cells per unit cube and dimension

case = {
    # Logistics
    "run_time_info": "T",
    "rank_time_wrt": "T",
    # Computational domain
    "x_domain%beg": 0.0,
    "x_domain%end": float(L[0]),
    "y_domain%beg": 0.0,
    "y_domain%end": float(L[1]),
    "z_domain%beg": 0.0,
    "z_domain%end": float(L[2]),
    "m": N * L[0] - 1,
    "n": N * L[1] - 1,
    "p": N * L[2] - 1,
    "dt": 2.0e-4 if args.mode == "lock" else 4.0e-4,
    "t_step_start": 0,
    "t_step_stop": args.steps,
    "t_step_save": args.steps,
    # Simulation algorithm
    "num_patches": 1,
    "model_eqns": 2,
    "num_fluids": 1,
    "mpp_lim": "F",
    "mixture_err": "F",
    "time_stepper": 3,
    "weno_order": 5,
    "weno_eps": 1.0e-16,
    "mapped_weno": "T",
    "null_weights": "F",
    "mp_weno": "F",
    "riemann_solver": 2,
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
    # Patch 1: the whole box, one pulse per unit cube (cos(pi x)^2 vanishes at every half-integer)
    "patch_icpp(1)%geometry": 9,
    "patch_icpp(1)%x_centroid": L[0] / 2,
    "patch_icpp(1)%y_centroid": L[1] / 2,
    "patch_icpp(1)%z_centroid": L[2] / 2,
    "patch_icpp(1)%length_x": float(L[0]),
    "patch_icpp(1)%length_y": float(L[1]),
    "patch_icpp(1)%length_z": float(L[2]),
    "patch_icpp(1)%vel(1)": 0.0,
    "patch_icpp(1)%vel(2)": 0.0,
    "patch_icpp(1)%vel(3)": 0.0,
    "patch_icpp(1)%alpha_rho(1)": 1.0,
    "patch_icpp(1)%alpha(1)": 1.0,
    "patch_icpp(1)%pres": "1.0 + 9.0 * exp(-(cos(pi * x)**2 + cos(pi * y)**2 + cos(pi * z)**2) / 0.15)",
    # Fluid properties
    "fluid_pp(1)%gamma": 1.0 / 0.4,
    "fluid_pp(1)%pi_inf": 0.0,
}

if args.mode != "uniform":
    case.update(
        {
            "amr": "T",
            "amr_max_level": 1,
            "amr_ref_ratio": 2,
            "amr_regrid_int": 20,
            "amr_tag_eps": 0.008,
            "amr_tag_abs": "T",
            "amr_buf": 4,
            "amr_max_grid_size": 64,
            "amr_blocking_factor": 16,
            "amr_cluster_eff": 0.9,
            "amr_max_blocks": min(512 * args.gpus, 2**22),  # bounds the replicated pool on every rank
            "amr_prolong": 1,
            "amr_place_owner": "T",
            "amr_subcycle": "T" if args.mode == "sub" else "F",
            # initial block, replaced at the first regrid
            "amr_block_beg(1)": 32,
            "amr_block_end(1)": 47,
            "amr_block_beg(2)": 32,
            "amr_block_end(2)": 47,
            "amr_block_beg(3)": 32,
            "amr_block_end(3)": 47,
        }
    )

print(json.dumps(case))
