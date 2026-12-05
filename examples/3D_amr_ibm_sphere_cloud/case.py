#!/usr/bin/env python3
# Mach 2.5 shock through a fixed cloud of immersed spheres, with AMR (see docs/documentation/amr.md).
#
# A 2 x 1 x 1 box (periodic in y and z) holds --spheres non-overlapping spheres of radius 0.025, placed by a seeded
# random draw in x in [0.4, 1.6] (about 2.6% solid for 300). A normal shock starts at x = 0.2 with the Rankine-Hugoniot
# post-shock state behind it. One 2:1 level follows the shock and the wakes (density jump tag, regrid every 4 steps).
# --mode uniform runs the coarse grid without AMR; --prolong picks the fine-ghost fill (1 linear, 2 quartic).
import argparse
import json
import math
import random

parser = argparse.ArgumentParser(prog="3D_amr_ibm_sphere_cloud", formatter_class=argparse.ArgumentDefaultsHelpFormatter)
parser.add_argument("--mfc", type=json.loads, default="{}", metavar="DICT", help="MFC's toolchain's internal state.")
parser.add_argument("--N", type=int, default=128, help="Base cells per unit length.")
parser.add_argument("--spheres", type=int, default=300, help="Spheres in the cloud.")
parser.add_argument("--mode", choices=["sub", "lock", "uniform"], default="sub", help="Subcycled AMR, lock-step AMR or no AMR.")
parser.add_argument("--prolong", type=int, choices=[1, 2], default=1, help="amr_prolong: 1 linear, 2 quartic.")
parser.add_argument("--t_stop", type=float, default=0.3, help="End time (the shock crosses the cloud by about 0.5).")
args = parser.parse_args()

N, R, gam, M = args.N, 0.025, 1.4, 2.5
# Rankine-Hugoniot state behind a Mach M shock moving into rho = p = 1, u = 0
p2 = 1 + 2 * gam / (gam + 1) * (M**2 - 1)
rho2 = (gam + 1) * M**2 / ((gam - 1) * M**2 + 2)
u2 = M * math.sqrt(gam) * (1 - 1 / rho2)

rng = random.Random(2026)
cen = []
while len(cen) < args.spheres:
    c = (rng.uniform(0.4, 1.6), rng.uniform(R, 1 - R), rng.uniform(R, 1 - R))
    if all(sum((a - b) ** 2 for a, b in zip(c, q)) > (3 * R) ** 2 for q in cen):
        cen.append(c)

case = {
    # Logistics
    "run_time_info": "T",
    "rank_time_wrt": "T",
    # Computational domain
    "x_domain%beg": 0.0,
    "x_domain%end": 2.0,
    "y_domain%beg": 0.0,
    "y_domain%end": 1.0,
    "z_domain%beg": 0.0,
    "z_domain%end": 1.0,
    "m": 2 * N - 1,
    "n": N - 1,
    "p": N - 1,
    "cfl_adap_dt": "T",
    "cfl_target": 0.3,
    "n_start": 0,
    "t_stop": args.t_stop,
    "t_save": args.t_stop,
    # Simulation algorithm
    "num_patches": 2,
    "model_eqns": 2,
    "num_fluids": 1,
    "mpp_lim": "F",
    "time_stepper": 3,
    "weno_order": 5,
    "weno_eps": 1.0e-16,
    "mapped_weno": "T",
    "riemann_solver": 2,
    "wave_speeds": 1,
    "avg_state": 2,
    "fd_order": 2,
    # supersonic inflow and outflow in x
    "bc_x%beg": -3,
    "bc_x%end": -3,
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
    # Patch 1: gas at rest; patch 2: post-shock state for x < 0.2
    "patch_icpp(1)%geometry": 9,
    "patch_icpp(1)%x_centroid": 1.0,
    "patch_icpp(1)%y_centroid": 0.5,
    "patch_icpp(1)%z_centroid": 0.5,
    "patch_icpp(1)%length_x": 2.0,
    "patch_icpp(1)%length_y": 1.0,
    "patch_icpp(1)%length_z": 1.0,
    "patch_icpp(1)%vel(1)": 0.0,
    "patch_icpp(1)%vel(2)": 0.0,
    "patch_icpp(1)%vel(3)": 0.0,
    "patch_icpp(1)%pres": 1.0,
    "patch_icpp(1)%alpha_rho(1)": 1.0,
    "patch_icpp(1)%alpha(1)": 1.0,
    "patch_icpp(2)%geometry": 9,
    "patch_icpp(2)%alter_patch(1)": "T",
    "patch_icpp(2)%x_centroid": 0.1,
    "patch_icpp(2)%y_centroid": 0.5,
    "patch_icpp(2)%z_centroid": 0.5,
    "patch_icpp(2)%length_x": 0.2,
    "patch_icpp(2)%length_y": 1.0,
    "patch_icpp(2)%length_z": 1.0,
    "patch_icpp(2)%vel(1)": u2,
    "patch_icpp(2)%vel(2)": 0.0,
    "patch_icpp(2)%vel(3)": 0.0,
    "patch_icpp(2)%pres": p2,
    "patch_icpp(2)%alpha_rho(1)": rho2,
    "patch_icpp(2)%alpha(1)": 1.0,
    # Fixed slip spheres
    "ib": "T",
    "num_ibs": len(cen),
    # Fluid properties
    "fluid_pp(1)%gamma": 1.0 / (gam - 1),
    "fluid_pp(1)%pi_inf": 0.0,
}
for i, (x, y, z) in enumerate(cen, 1):
    case.update(
        {
            f"patch_ib({i})%geometry": 8,
            f"patch_ib({i})%x_centroid": x,
            f"patch_ib({i})%y_centroid": y,
            f"patch_ib({i})%z_centroid": z,
            f"patch_ib({i})%radius": R,
            f"patch_ib({i})%slip": "T",
        }
    )

if args.mode != "uniform":
    s = int(0.2 * N)
    case.update(
        {
            "amr": "T",
            "amr_max_level": 1,
            "amr_ref_ratio": 2,
            "amr_regrid_int": 4,
            "amr_tag_abs": "T",
            "amr_tag_eps": 0.05,
            "amr_buf": 2,
            "amr_blocking_factor": 8,
            "amr_max_grid_size": 32,
            "amr_max_blocks": 16384,
            "amr_prolong": args.prolong,
            "amr_subcycle": "T" if args.mode == "sub" else "F",
            # initial block on the shock, inside the domain in y and z, replaced at the first regrid
            "amr_block_beg(1)": s - 8,
            "amr_block_end(1)": s + 7,
            "amr_block_beg(2)": N // 2 - 8,
            "amr_block_end(2)": N // 2 + 7,
            "amr_block_beg(3)": N // 2 - 8,
            "amr_block_end(3)": N // 2 + 7,
        }
    )

print(json.dumps(case))
