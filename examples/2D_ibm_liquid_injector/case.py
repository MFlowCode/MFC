#!/usr/bin/env python3
# Liquid injector on an immersed body: water is injected out of a port on the top of a no-slip cylinder into an air crossflow.
#
#   patch_ib(1)%v_blow        -- wall-normal injection speed [m/s]
#   patch_ib(1)%inj_fluid     -- fluid that fills the port's ghost points (2 = water); the pressure comes from the flow
#   patch_ib(1)%inj_rho       -- density of the injected water [kg/m^3]
#   patch_ib(1)%inj_radius    -- port radius about patch_ib(1)%inj_center (body frame, from the centroid); 0 = whole surface
#   patch_ib(1)%inj_tau       -- relaxation time of the control that holds the port's mass flow at rho_inj v_blow A
#
# ib_flux_wall carries the water through the port faces at their HLLC velocity and keeps the rest of the cylinder impermeable.
# MUSCL-THINC with alt_soundspeed keeps the water volume fraction bounded at the jet's interface; with WENO5 it undershoots
# below 0 there and the pressure turns negative within about 1 ms (see case.md, inj_radius).
#
# Set "patch_ib(1)%slip": "T" for a slip body: the water then leaves with the crossflow's tangential speed.
import json
import math

L = 0.02  # domain side [m]
N = 200  # cells per side
R = 0.2 * L  # cylinder radius
gam_a, gam_w, pinf_w = 1.4, 4.4, 6.0e8  # stiffened-gas air and water
rho_a, rho_w, p0 = 1.2, 1000.0, 1.0e5
u_inf, v_inj = 20.0, 5.0  # crossflow and injection speeds [m/s]
eps = 1.0e-8  # trace volume fraction of water in the air

c_w = math.sqrt(gam_w * (p0 + pinf_w) / rho_w)
dt = 0.3 * (L / N) / (c_w + u_inf)

print(
    json.dumps(
        {
            "run_time_info": "T",
            "x_domain%beg": 0.0,
            "x_domain%end": L,
            "y_domain%beg": 0.0,
            "y_domain%end": L,
            "m": N - 1,
            "n": N - 1,
            "p": 0,
            "dt": dt,
            "t_step_start": 0,
            "t_step_stop": 20000,
            "t_step_save": 2000,
            "num_patches": 1,
            "model_eqns": 2,
            "alt_soundspeed": "T",
            "num_fluids": 2,
            "mixture_err": "T",
            "time_stepper": 3,
            "recon_type": 2,  # MUSCL
            "muscl_order": 2,
            "muscl_lim": 4,
            "int_comp": 1,  # THINC interface compression
            "riemann_solver": 2,  # HLLC: a diffusive solver leaks the dense injectant into the gas (see case.md, inj_radius)
            "wave_speeds": 1,
            "avg_state": 2,
            "bc_x%beg": -3,
            "bc_x%end": -3,
            "bc_y%beg": -3,
            "bc_y%end": -3,
            "ib": "T",
            "num_ibs": 1,
            "ib_flux_wall": "T",
            "fd_order": 2,
            "format": 1,
            "precision": 2,
            "prim_vars_wrt": "T",
            "parallel_io": "T",
            # Air crossflow with a trace of water
            "patch_icpp(1)%geometry": 3,
            "patch_icpp(1)%x_centroid": 0.5 * L,
            "patch_icpp(1)%y_centroid": 0.5 * L,
            "patch_icpp(1)%length_x": L,
            "patch_icpp(1)%length_y": L,
            "patch_icpp(1)%vel(1)": u_inf,
            "patch_icpp(1)%vel(2)": 0.0,
            "patch_icpp(1)%pres": p0,
            "patch_icpp(1)%alpha_rho(1)": rho_a * (1.0 - eps),
            "patch_icpp(1)%alpha_rho(2)": rho_w * eps,
            "patch_icpp(1)%alpha(1)": 1.0 - eps,
            "patch_icpp(1)%alpha(2)": eps,
            # Cylinder with a water port on top
            "patch_ib(1)%geometry": 2,
            "patch_ib(1)%x_centroid": 0.35 * L,
            "patch_ib(1)%y_centroid": 0.4 * L,
            "patch_ib(1)%radius": R,
            "patch_ib(1)%slip": "F",
            "patch_ib(1)%v_blow": v_inj,
            "patch_ib(1)%inj_fluid": 2,
            "patch_ib(1)%inj_rho": rho_w,
            "patch_ib(1)%inj_radius": 0.3 * R,
            "patch_ib(1)%inj_center(2)": R,
            "patch_ib(1)%inj_tau": 2.0e-6,  # about 110 steps
            "fluid_pp(1)%gamma": 1.0 / (gam_a - 1.0),
            "fluid_pp(1)%eos": "ideal_gas",
            "fluid_pp(2)%gamma": 1.0 / (gam_w - 1.0),
            "fluid_pp(2)%pi_inf": gam_w * pinf_w / (gam_w - 1.0),
        }
    )
)
