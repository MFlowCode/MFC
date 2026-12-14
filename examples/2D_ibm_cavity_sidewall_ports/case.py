#!/usr/bin/env python3
# 2D cavity flame holder with the fuel ports in the cavity's side walls: a hot O2/Ar crossflow runs over a wall with a
# cavity cut into it, and a port in each side wall of the cavity blows H2 horizontally into it, the two jets facing each
# other. As in examples/2D_ibm_cavity_flameholder (ports in the floor), the freestream carries no fuel, so the flame can
# anchor only where the injected H2 meets the hot oxidizer in the cavity's recirculation.
# The walls are immersed-boundary rectangles, each side wall its own 2 mm block so its port axis (from the block's centroid
# through inj_center) is horizontal; the ports use patch_ib%v_blow, %inj_species, %inj_radius and %inj_center.
import argparse
import json
import sys

import cantera as ct

parser = argparse.ArgumentParser(prog="2D_ibm_cavity_sidewall_ports")
parser.add_argument("--mfc", type=json.loads, default="{}", metavar="DICT", help="MFC toolchain state.")
parser.add_argument("--tend", type=float, default=1.0e-3, help="Physical end time [s].")
parser.add_argument("--res", type=float, default=2.0, help="Resolution multiplier: m=400*res, n=120*res.")
parser.add_argument("--frames", type=int, default=200, help="Number of saved output frames.")
args = parser.parse_args()

ctfile = "h2o2.yaml"

# Hot oxidizer crossflow (fills the domain, enters at bc_x%beg). No fuel -> the
# freestream cannot burn on its own; T above the ~1100 K H2/O2 crossover so the
# injected fuel ignites promptly on contact.
ox = ct.Solution(ctfile)
ox.TPX = 1200.0, 101325.0, "O2:1,AR:3"
u_ox = 60.0  # crossflow velocity [m/s]
c0 = ox.sound_speed
mu0 = ox.viscosity

# Domain: 10 cm x 3 cm channel. The lower wall's top is at y = H; the cavity, between x_c0 and x_c1,
# drops to y = f. Two H2 ports in the cavity floor, a quarter and three quarters of the way along.
Lx, Ly = 0.10, 0.03
m = int(400 * args.res)
n = int(120 * args.res)
dx = Lx / m

H = 0.010  # wall top
x_c0, x_c1 = 0.030, 0.050  # cavity: 20 mm long
f = 0.002  # cavity floor: 8 mm deep
w = 0.002  # side-wall blocks: 2 mm thick, the full wall height; their ports sit at mid-height, 4 mm above the floor
r_port = 0.0005  # port half-width: 1 mm wide ports
v_blow = 12.0  # H2 injection speed [m/s] (gentle: strong injection drives an unstable ignition transient)

print(f"oxidizer: T={ox.T:.1f} K rho={ox.density:.4f} c={c0:.1f} m/s", file=sys.stderr)

# Acoustic CFL; small for explicit-chemistry stability (reacting hot spots need headroom).
cfl = 0.05
dt = cfl * dx / (u_ox + c0)
NT = int(args.tend / dt)
NS = max(1, NT // args.frames)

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
    "dt": float(dt),
    "t_step_start": 0,
    "t_step_stop": NT,
    "t_step_save": NS,
    "t_step_print": max(1, NT // 20),
    "parallel_io": "F",
    # Algorithm
    "model_eqns": 2,
    "num_fluids": 1,
    "num_patches": 1,
    "mpp_lim": "F",
    "mixture_err": "T",
    "time_stepper": 3,
    "weno_order": 5,
    "weno_eps": 1e-16,
    "mapped_weno": "T",
    "mp_weno": "T",
    "weno_avg": "T",
    "weno_Re_flux": "T",
    "null_weights": "F",
    "riemann_solver": "hllc",
    "wave_speeds": "direct",
    "avg_state": "arithmetic",
    "fd_order": 2,
    "viscous": "T",
    # BCs: characteristic inflow, extrapolated outflow, slip channel walls
    "bc_x%beg": -7,
    "bc_x%end": -3,
    "bc_y%beg": -15,
    "bc_y%end": -15,
    # Chemistry + diffusion + reactions ON (fuel/oxidizer mixing and combustion)
    "chemistry": "T",
    "chem_params%diffusion": "T",
    "chem_params%reactions": "T",
    # Operator-split alpha-QSS reactions: the H2/O2 ignition kernel is too stiff for the explicit RK3 source at coarse --res
    "chem_params%reaction_substeps": 4,
    "cantera_file": ctfile,
    "chem_wrt_T": "T",
    # Immersed boundaries: wall upstream and downstream of the cavity, the cavity floor, and the two side walls with a port each
    "ib": "T",
    "num_ibs": 5,
    # Output
    "format": "binary",
    "precision": "double",
    "prim_vars_wrt": "F",
    # Patch: hot O2/Ar oxidizer fills the domain
    "patch_icpp(1)%geometry": 3,
    "patch_icpp(1)%x_centroid": Lx / 2,
    "patch_icpp(1)%y_centroid": Ly / 2,
    "patch_icpp(1)%length_x": Lx,
    "patch_icpp(1)%length_y": Ly,
    "patch_icpp(1)%vel(1)": u_ox,
    "patch_icpp(1)%vel(2)": 0.0,
    "patch_icpp(1)%pres": ox.P,
    "patch_icpp(1)%alpha_rho(1)": ox.density,
    "patch_icpp(1)%alpha(1)": 1.0,
    # Fluid EOS (calorically perfect closure; chemistry supplies the real thermo)
    "fluid_pp(1)%gamma": 1.0 / (1.4 - 1.0),
    "fluid_pp(1)%eos": "stiffened_gas",
    "fluid_pp(1)%pi_inf": 0.0,
    "fluid_pp(1)%Re(1)": 1.0 / mu0,
}

# (x0, x1, y0, y1, port direction in x): the outer blocks run past the domain ends
bodies = [
    (-0.002, x_c0 - w, 0.0, H, 0),
    (x_c1 + w, Lx + 0.002, 0.0, H, 0),
    (x_c0 - w, x_c1 + w, 0.0, f, 0),
    (x_c0 - w, x_c0, f, H, 1),  # upstream side wall, port blowing downstream (+x)
    (x_c1, x_c1 + w, f, H, -1),  # downstream side wall, port blowing upstream (-x)
]
for i, (x0, x1, y0, y1, port) in enumerate(bodies, 1):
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
    if port:  # horizontal port at the block's mid-height, on its cavity face: inject pure H2
        case.update({f"patch_ib({i})%v_blow": v_blow, f"patch_ib({i})%inj_species": 1, f"patch_ib({i})%inj_radius": r_port, f"patch_ib({i})%inj_center(1)": 0.5 * port * (x1 - x0)})

for i in range(len(ox.Y)):
    case[f"patch_icpp(1)%Y({i + 1})"] = float(ox.Y[i])
    case[f"chem_wrt_Y({i + 1})"] = "T"

if __name__ == "__main__":
    print(json.dumps(case))
