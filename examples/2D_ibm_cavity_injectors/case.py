#!/usr/bin/env python3
# Cold-flow cavity flameholder with a liquid jet upstream: the geometry of examples/2D_ibm_cavity_flameholder without chemistry (MFC's chemistry is
# single-fluid), with three fluids -- 1 hot O2/Ar crossflow, 2 an H2-like light gas from the two cavity-floor ports, 3 water
# from a port on top of the upstream wall, blowing up into the crossflow, which carries it over the cavity.
# Every port is an ib_flux_wall port held at its target mass flow by inj_tau; MUSCL (with 2 fluids, MUSCL-THINC + alt_soundspeed;
# a characteristic inflow is not available with MUSCL, so the inlet extrapolates, as in examples/2D_ibm_liquid_injector).
import argparse
import json
import math

parser = argparse.ArgumentParser(prog="2D_ibm_cavity_injectors")
parser.add_argument("--mfc", type=json.loads, default="{}", metavar="DICT", help="MFC toolchain state.")
parser.add_argument("--tend", type=float, default=2.0e-3, help="Physical end time [s].")
parser.add_argument("--res", type=float, default=2.0, help="Resolution multiplier: m=400*res, n=120*res.")
parser.add_argument(
    "--fluids", type=int, default=3, choices=[2, 3], help="3: O2/Ar, H2, water (MUSCL). 2: gas, water (MUSCL-THINC + alt_soundspeed); the cavity ports then inject gas 1 at H2's density."
)
parser.add_argument("--frames", type=int, default=200, help="Number of saved output frames.")
args = parser.parse_args()

p0 = 101325.0
# 1: O2:Ar 1:3 (molar) at 1200 K, cv = (0.25*5/2 + 0.75*3/2) R -> gamma = 2.75/1.75
gam_o, rho_o, u_ox = 2.75 / 1.75, 0.3855, 60.0
# 2: H2 at 300 K; 3: water (stiffened gas, as in examples/2D_ibm_liquid_injector)
gam_h, rho_h, v_h = 1.4, 0.0819, 12.0
gam_w, pinf_w, rho_w, v_w = 4.4, 6.0e8, 1000.0, 5.0
eps = 1.0e-8

Lx, Ly = 0.10, 0.03
m, n = int(400 * args.res), int(120 * args.res)
dx = Lx / m
H, x_c0, x_c1, f = 0.010, 0.030, 0.050, 0.002  # wall top, cavity ends, cavity floor
r_port = 0.0005  # every port 1 mm wide
x_w = 0.014  # water port on the upstream wall (its centroid, so the port axis is vertical)

c_w = math.sqrt(gam_w * (p0 + pinf_w) / rho_w)
dt = 0.3 * dx / (c_w + u_ox)
NT = int(round(args.tend / dt / args.frames)) * args.frames
tau = 2.0e-6

case = {
    "run_time_info": "T",
    "x_domain%beg": 0.0,
    "x_domain%end": Lx,
    "y_domain%beg": 0.0,
    "y_domain%end": Ly,
    "m": m - 1,
    "n": n - 1,
    "p": 0,
    "cyl_coord": "F",
    "dt": dt,
    "t_step_start": 0,
    "t_step_stop": NT,
    "t_step_save": NT // args.frames,
    "t_step_print": max(1, NT // 50),
    "parallel_io": "F",
    "model_eqns": 2,
    "num_fluids": args.fluids,
    "num_patches": 1,
    "mpp_lim": "F",
    "mixture_err": "T",
    "time_stepper": 3,
    "recon_type": 2,
    "muscl_order": 2,
    "muscl_lim": 4,  # int_comp (THINC) needs num_fluids = 2
    "riemann_solver": 2,
    "wave_speeds": 1,
    "avg_state": 2,
    "fd_order": 2,
    "bc_x%beg": -3,
    "bc_x%end": -3,
    "bc_y%beg": -15,
    "bc_y%end": -15,
    "ib": "T",
    "num_ibs": 4,
    "ib_flux_wall": "T",
    "format": 1,
    "precision": 2,
    "prim_vars_wrt": "F",
    "patch_icpp(1)%geometry": 3,
    "patch_icpp(1)%x_centroid": Lx / 2,
    "patch_icpp(1)%y_centroid": Ly / 2,
    "patch_icpp(1)%length_x": Lx,
    "patch_icpp(1)%length_y": Ly,
    "patch_icpp(1)%vel(1)": u_ox,
    "patch_icpp(1)%vel(2)": 0.0,
    "patch_icpp(1)%pres": p0,
}
gases = [(rho_o, gam_o), (rho_h, gam_h)][: args.fluids - 1]
fl_h, fl_w = (2, 3) if args.fluids == 3 else (1, 2)
for q, (rho, gam) in enumerate(gases + [(rho_w, gam_w)], 1):
    a = 1 - (args.fluids - 1) * eps if q == 1 else eps
    case.update({f"patch_icpp(1)%alpha_rho({q})": rho * a, f"patch_icpp(1)%alpha({q})": a, f"fluid_pp({q})%gamma": 1 / (gam - 1)})
    case[f"fluid_pp({q})%eos" if q < args.fluids else f"fluid_pp({q})%pi_inf"] = "ideal_gas" if q < args.fluids else gam_w * pinf_w / (gam_w - 1)
if args.fluids == 2:
    case.update({"int_comp": 1, "alt_soundspeed": "T"})
# (x0, x1, y0, y1, injected fluid, density, speed); the upstream block is centred on the water port
bodies = [
    (2 * x_w - x_c0, x_c0, 0.0, H, fl_w, rho_w, v_w),
    (x_c1, Lx + 0.002, 0.0, H, 0, 0, 0),
    (x_c0, 0.5 * (x_c0 + x_c1), 0.0, f, fl_h, rho_h, v_h),
    (0.5 * (x_c0 + x_c1), x_c1, 0.0, f, fl_h, rho_h, v_h),
]
for i, (x0, x1, y0, y1, fl, rho, v) in enumerate(bodies, 1):
    case.update(
        {
            f"patch_ib({i})%geometry": 3,
            f"patch_ib({i})%x_centroid": 0.5 * (x0 + x1),
            f"patch_ib({i})%y_centroid": 0.5 * (y0 + y1),
            f"patch_ib({i})%length_x": x1 - x0,
            f"patch_ib({i})%length_y": y1 - y0,
            f"patch_ib({i})%slip": "F",
        }
    )
    if fl:  # upward port at the block's centre
        case.update(
            {
                f"patch_ib({i})%v_blow": v,
                f"patch_ib({i})%inj_fluid": fl,
                f"patch_ib({i})%inj_rho": rho,
                f"patch_ib({i})%inj_radius": r_port,
                f"patch_ib({i})%inj_center(2)": 0.5 * (y1 - y0),
                f"patch_ib({i})%inj_tau": tau,
            }
        )

if __name__ == "__main__":
    print(json.dumps(case))
