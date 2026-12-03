#!/usr/bin/env python3
"""
2D gas injection through an orifice in the floor of a liquid tank, with the all-Mach pressure projection and the six-equation
model.
"""

import json

ppo = 16  # cells across the orifice
u_g = 0.1  # gas injection velocity [m/s]
t_stop, saves = 0.35, 175

d_o = 2.0e-3  # orifice width
W, H = 12 * d_o, 36 * d_o  # tank width and height
Hl = 20 * d_o  # liquid depth; gas fills the rest
xc = 0.5 * W
dx = d_o / ppo

rho_l, mu_l, sigma = 965.0, 0.23, 0.30
gamma_l, pi_inf_l = 6.12, 3.43e8
gamma_g, R_air, T, mu_g = 1.4, 287.0, 293.0, 1.8e-5
g, p_top = 98.1, 101325.0


def num(v):
    return f"{v:.7g}"


eps = 1.0e-8
p_l = f"({num(p_top)} + {num(rho_l * g)}*({num(Hl)} - y))"  # hydrostatic pressure of the liquid
p_floor = p_top + rho_l * g * Hl
rho_g = p_floor / (R_air * T)
rho_gs = p_top / (R_air * T)  # gas above the surface
p_g = f"({num(p_top)} - {num(rho_gs * g)}*(y - {num(Hl)}))"

print(
    json.dumps(
        {
            "run_time_info": "T",
            "x_domain%beg": 0.0,
            "x_domain%end": W,
            "y_domain%beg": 0.0,
            "y_domain%end": H,
            "m": int(round(W / dx)) - 1,
            "n": int(round(H / dx)) - 1,
            "p": 0,
            "cfl_adap_dt": "T",
            "cfl_target": 0.25,
            "n_start": 0,
            "t_stop": t_stop,
            "t_save": t_stop / saves,
            "num_patches": 3,
            "model_eqns": 3,
            "num_fluids": 2,
            "time_stepper": 3,
            "weno_order": 5,
            "weno_eps": 1.0e-16,
            "mp_weno": "T",
            "proj_method": "T",
            "bc_x%beg": -15,
            "bc_x%end": -15,
            "bc_y%beg": -16,
            "bc_y%end": -3,
            "bc_y%pres_out": p_top - rho_gs * g * (H - Hl + 0.5 * dx),
            "bc_y%vel_in_ramp": 2.0e-3,
            "num_bc_patches": 1,
            "patch_bc(1)%dir": 2,
            "patch_bc(1)%loc": -1,
            "patch_bc(1)%geometry": 1,
            "patch_bc(1)%type": -17,
            "patch_bc(1)%centroid(1)": xc,
            "patch_bc(1)%length(1)": d_o,
            "int_comp": 2,
            "ic_beta": 0.8,
            "viscous": "T",
            "fluid_pp(1)%Re(1)": 1.0 / mu_l,
            "fluid_pp(2)%Re(1)": 1.0 / mu_g,
            "surface_tension": "T",
            "sigma": sigma,
            "surface_tension_model": "well_balanced",
            "bf_y": "T",
            "g_y": -g,
            "k_y": 0.0,
            "w_y": 0.0,
            "p_y": 0.0,
            "format": 1,
            "precision": 2,
            "prim_vars_wrt": "T",
            "parallel_io": "T",
            # Patch 1: the liquid, hydrostatic
            "patch_icpp(1)%geometry": 3,
            "patch_icpp(1)%x_centroid": 0.5 * W,
            "patch_icpp(1)%y_centroid": 0.5 * H,
            "patch_icpp(1)%length_x": 4 * W,
            "patch_icpp(1)%length_y": 4 * H,
            "patch_icpp(1)%vel(1)": 0.0,
            "patch_icpp(1)%vel(2)": 0.0,
            "patch_icpp(1)%pres": p_l,
            "patch_icpp(1)%alpha_rho(1)": (1 - eps) * rho_l,
            "patch_icpp(1)%alpha_rho(2)": eps * rho_g,
            "patch_icpp(1)%alpha(1)": 1 - eps,
            "patch_icpp(1)%alpha(2)": eps,
            "patch_icpp(1)%cf_val": 0,
            # Patch 2: the injected gas.
            "patch_icpp(2)%geometry": 3,
            "patch_icpp(2)%alter_patch(1)": "T",
            "patch_icpp(2)%x_centroid": xc,
            "patch_icpp(2)%y_centroid": 0.0,
            "patch_icpp(2)%length_x": d_o,
            "patch_icpp(2)%length_y": 4 * dx,
            "patch_icpp(2)%vel(1)": 0.0,
            "patch_icpp(2)%vel(2)": u_g,
            "patch_icpp(2)%pres": p_floor,
            "patch_icpp(2)%alpha_rho(1)": eps * rho_l,
            "patch_icpp(2)%alpha_rho(2)": (1 - eps) * rho_g,
            "patch_icpp(2)%alpha(1)": eps,
            "patch_icpp(2)%alpha(2)": 1 - eps,
            "patch_icpp(2)%cf_val": 1,
            # Patch 3: the gas above the free surface
            "patch_icpp(3)%geometry": 3,
            "patch_icpp(3)%alter_patch(1)": "T",
            "patch_icpp(3)%x_centroid": 0.5 * W,
            "patch_icpp(3)%y_centroid": Hl + 0.5 * (H - Hl) + H,
            "patch_icpp(3)%length_x": 4 * W,
            "patch_icpp(3)%length_y": (H - Hl) + 2 * H,
            "patch_icpp(3)%vel(1)": 0.0,
            "patch_icpp(3)%vel(2)": 0.0,
            "patch_icpp(3)%pres": p_g,
            "patch_icpp(3)%alpha_rho(1)": eps * rho_l,
            "patch_icpp(3)%alpha_rho(2)": (1 - eps) * rho_gs,
            "patch_icpp(3)%alpha(1)": eps,
            "patch_icpp(3)%alpha(2)": 1 - eps,
            "patch_icpp(3)%cf_val": 1,
            # Fluid properties
            "fluid_pp(1)%eos": "stiffened_gas",
            "fluid_pp(1)%gamma": 1.0 / (gamma_l - 1.0),
            "fluid_pp(1)%pi_inf": gamma_l * pi_inf_l / (gamma_l - 1.0),
            "fluid_pp(2)%eos": "stiffened_gas",
            "fluid_pp(2)%gamma": 1.0 / (gamma_g - 1.0),
            "fluid_pp(2)%pi_inf": 0.0,
        }
    )
)
