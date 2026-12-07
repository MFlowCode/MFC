@page validation_proj_wall_bounded Low Mach: Wall-Bounded Flows

# All-Mach projection: wall-bounded viscous flows

**Status:** validated (Couette and Poiseuille start-up against the exact transients; lid-driven cavity at Re = 5000 against benchmark data). **Code:** `allMachProjectionCore` at d7622eb1 (#2098). **Examples:** `examples/2D_couette_projection`, `examples/2D_poiseuille_projection`, `examples/2D_lid_driven_cavity_projection`. **Last run:** 2026-12-05. See also @ref validation.

## Purpose

At low Mach number the projection (`proj_method`) steps at the pace of the flow instead of the sound speed. These checks compare it with exact solutions and benchmark data for single-fluid viscous flows driven by a moving wall or a body force.

## Setup

Each case is the example run unchanged on one A100, except where noted. The fluid is a single ideal or stiffened gas with the five-equation model.

| Case | Setup | Reference |
| :--- | :--- | :--- |
| Couette start-up | fluid at rest between a fixed wall and a wall that starts moving at U; periodic along the gap; Re = 100, Mach 0.01, 64 cells across the gap | exact transient |
| Poiseuille start-up | fluid at rest between fixed walls, driven by a uniform body force (`bf_x`); Re = 100, Mach 0.01, 64 cells across the gap | exact transient |
| Lid-driven cavity | unit square, no-slip walls, lid speed 0.5; Re = 5000, lid Mach number about 0.2, 200 x 200 cells, t = 200 | centerline velocities on a 257 x 257 grid \cite Ghia1982 |

## Results

### Couette and Poiseuille start-up

Largest error in the velocity profile, \f$\max |u - u_\mathrm{exact}| / U\f$:

| t | Couette | Poiseuille |
| ---: | ---: | ---: |
| 1 | 8.0e-4 | 2.3e-4 |
| 3 | 2.6e-4 | 2.4e-4 |
| 10 | 8.1e-5 | 2.4e-4 |
| 30 | 2.3e-5 | 2.4e-4 |

The Couette error falls with the transient. The Poiseuille error is the same at every time, so the steady profile sets it.

### Lid-driven cavity

| Quantity | Value |
| :--- | ---: |
| Largest difference in u along the vertical centerline | 0.036 of the lid speed |
| Largest difference in v along the horizontal centerline | 0.030 of the lid speed |
| Largest velocity change over the last 10 time units | 0.012 of the lid speed |

## Known limitations

- **The cavity is not fully steady at t = 200.** The velocity still changes by 1.2 % of the lid speed over the last 10 time units, which is a third of the quoted difference from the reference.
- No boundary-layer or inflow-outflow case is included here.

## Reproduce

```
./mfc.sh run examples/2D_couette_projection/case.py --case-optimization
./mfc.sh run examples/2D_poiseuille_projection/case.py --case-optimization
./mfc.sh run examples/2D_lid_driven_cavity_projection/case.py --case-optimization
python3 examples/2D_couette_projection/check_couette.py examples/2D_couette_projection
python3 examples/2D_poiseuille_projection/check_poiseuille.py examples/2D_poiseuille_projection
python3 examples/2D_lid_driven_cavity_projection/check_cavity.py examples/2D_lid_driven_cavity_projection
```

Each checker prints the errors tabulated above and exits 1 above its tolerance. Each example's `README.md` shows the comparison figure. The comparison with the explicit solver is in @ref validation_proj_performance.
