#!/usr/bin/env python3
"""
2D plane jet at Mach 0.01 and Re = 2000 with the all-Mach pressure projection. Lengths are in slot widths h and velocities in the
jet speed U, so time is in h/U.
"""

import json

mach = 0.01
gam = 1.4
Re = 2000.0

h = 1.0  # slot width
U = 1.0  # jet speed
rho = 1.0
p0 = rho * U**2 / (gam * mach**2)  # sound speed U/mach

Lx, Ly = 16.0 * h, 12.0 * h
Nx, Ny = 640, 480  # 40 cells across the slot

# Configuring case dictionary
print(
    json.dumps(
        {
            # Logistics
            "run_time_info": "T",
            # Computational Domain Parameters
            "x_domain%beg": 0.0,
            "x_domain%end": Lx,
            "y_domain%beg": -Ly / 2,
            "y_domain%end": Ly / 2,
            "m": Nx - 1,
            "n": Ny - 1,
            "p": 0,
            "cfl_adap_dt": "T",
            "cfl_target": 0.5,
            "n_start": 0,
            "t_stop": 32.0 * h / U,  # the starting vortex pair is still inside the domain
            "t_save": 0.5 * h / U,
            # Simulation Algorithm Parameters
            "num_patches": 2,
            "model_eqns": "5eq",
            "num_fluids": 1,
            "time_stepper": "rk3",
            "weno_order": 5,
            "weno_eps": 1e-16,
            "mapped_weno": "T",
            "mp_weno": "T",
            "weno_avg": "T",
            "viscous": "T",
            "proj_method": "T",
            "proj_max_acfl": 200,
            "bc_x%beg": -16,
            "bc_x%end": -3,
            "bc_x%pres_out": p0,
            "bc_x%vel_in_ramp": 1.0 * h / U,
            "bc_y%beg": -15,
            "bc_y%end": -15,
            "num_bc_patches": 1,
            "patch_bc(1)%dir": 1,
            "patch_bc(1)%loc": -1,
            "patch_bc(1)%geometry": 1,
            "patch_bc(1)%type": -17,
            "patch_bc(1)%centroid(2)": 0.0,
            "patch_bc(1)%length(2)": h,
            # Formatted Database Files Structure Parameters
            "format": "silo",
            "precision": "double",
            "prim_vars_wrt": "T",
            "omega_wrt(3)": "T",
            "fd_order": 4,
            "parallel_io": "T",
            # Patch 1: gas at rest
            "patch_icpp(1)%geometry": 3,
            "patch_icpp(1)%x_centroid": Lx / 2,
            "patch_icpp(1)%y_centroid": 0.0,
            "patch_icpp(1)%length_x": 4 * Lx,
            "patch_icpp(1)%length_y": 4 * Ly,
            "patch_icpp(1)%vel(1)": 0.0,
            "patch_icpp(1)%vel(2)": 0.0,
            "patch_icpp(1)%pres": p0,
            "patch_icpp(1)%alpha_rho(1)": rho,
            "patch_icpp(1)%alpha(1)": 1.0,
            # Patch 2: the inflow state.
            "patch_icpp(2)%geometry": 3,
            "patch_icpp(2)%alter_patch(1)": "T",
            "patch_icpp(2)%x_centroid": 0.0,
            "patch_icpp(2)%y_centroid": 0.0,
            "patch_icpp(2)%length_x": 4 * Lx / Nx,
            "patch_icpp(2)%length_y": h,
            "patch_icpp(2)%vel(1)": U,
            "patch_icpp(2)%vel(2)": 0.0,
            "patch_icpp(2)%pres": p0,
            "patch_icpp(2)%alpha_rho(1)": rho,
            "patch_icpp(2)%alpha(1)": 1.0,
            # Fluids Physical Parameters
            "fluid_pp(1)%gamma": 1.0 / (gam - 1.0),
            "fluid_pp(1)%eos": "ideal_gas",
            "fluid_pp(1)%Re(1)": Re / (rho * U * h),
        }
    )
)
