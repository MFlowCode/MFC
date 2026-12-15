@page validation_proj_convergence All Mach: Convergence

# All-Mach projection: convergence

**Status:** validated (second order in space and first order in time, as designed; fifth and third order for pure advection). **Code:** `allMachProjectionCore` at d7622eb1 (#2098). **Examples:** projection copies of `examples/1D_euler_convergence`, `examples/1D_conduction_convergence` and `examples/2D_TaylorGreenVortex`. **Last run:** 2026-12-05. See also @ref validation.

## Purpose

The projection (`proj_method`) transports the state with the WENO reconstruction and the Runge-Kutta scheme of the explicit solver, and then solves an implicit pressure equation each stage with compact face operators. These checks measure the order of accuracy that results.

## Order of accuracy

| Item | Value |
| :--- | :--- |
| Cases | see the table below; all periodic and smooth |
| Numerics | WENO5 (mapped), SSP-RK3, `proj_lag_corr = 1` (default), `proj_tol = 1e-12`, one A100 |
| Spatial error | each grid against N = 1024 at the same small \f$\Delta t\f$, the reference Fourier-interpolated to the cell centres |
| Temporal error | each step count against 8 times more steps on the same N = 64 grid |
| Norm | RMS over cells at the end time |

| Set | Case |
| :--- | :--- |
| 1D base | `examples/1D_euler_convergence` at Mach 0.1: \f$\rho = 1 + 0.2 \sin 2\pi x\f$ advected at \f$u_0 = 0.1\f$, plus a right-running acoustic wave of amplitude 1 %, t = 1 |
| 1D viscous | the same with \f$\mu = 0.01\f$ |
| 1D conduction | `examples/1D_conduction_convergence` run to t = 1: \f$T = T_0 (1 + 0.1 \sin 2\pi x)\f$ at uniform pressure, k = 0.01 |
| 2D viscous | `examples/2D_TaylorGreenVortex` at Mach 0.1, \f$\nu = 0.02\f$ (Re = 50), t = 1 |
| 2D conduction | \f$T = T_0 (1 + 0.1 \sin 2\pi x \sin 2\pi y)\f$, t = 0.5 |
| 1D pure advection | the 1D base case without the acoustic wave, so \f$\nabla \cdot u = 0\f$ |

Observed orders between successive grids (N = 32, 64, 128, 256) and at the smallest time step:

| Set | Variable | Error at N = 256 | Spatial orders | Temporal order |
| :--- | :--- | ---: | :--- | ---: |
| 1D base | u | 5.71e-6 | 1.99, 2.02, 2.07 | 0.97 |
| 1D viscous | u | 4.13e-6 | 2.00, 2.02, 2.07 | 1.09 |
| 1D conduction | T | 2.29e-6 | 2.02, 2.02, 2.07 | 1.09 |
| 2D viscous | u | 6.18e-6 | 1.71, 1.88, 2.04 | 1.03 |
| 2D conduction | T | 2.11e-6 | 2.00, 2.01, 2.07 | 1.09 |
| 1D pure advection | \f$\rho\f$ | 1.32e-11 | 5.00, 5.00, 5.00 | 3.00 |

- Every flow that compresses converges at second order in space and first order in time. The space limit is the compact face operators of the pressure equation (face velocity, face pressure gradient, face divergence and face density). The time limit is the implicit pressure update of each stage.
- Pure advection, where the projection has nothing to correct, recovers the orders of WENO5 and RK3.
- RK1, RK2 and RK3 give the same temporal error to within 20 % and the same order (0.96 to 0.97), and `proj_lag_corr` = 0, 1 and 2 give the same order. Thus, the first-order term is the stage pressure update, not the Runge-Kutta scheme.
- The 1D base case approaches first order from below (0.56, 0.76, 0.89, 0.98). Its coarsest steps run at an acoustic CFL of about 5, where the implicit update damps the acoustic wave.
- The 2D viscous case has a flat temporal error (2.8e-4 in u) until the step resolves the sound speed (acoustic CFL about 1). The incompressible initial pressure is not balanced at Mach 0.1 and radiates acoustic waves, which large steps damp and the small-step reference keeps.
- Temporal orders slightly above 1 come from the reference, which is only 8 times finer than the finest run.

## Known limitations

- **Second order in space and first order in time** for any flow that compresses, whatever the WENO order or time stepper.
- Only smooth, periodic, single-fluid cases are measured. Grid refinement of the two-fluid cases is in @ref validation_proj_surface_tension and @ref validation_proj_buoyant_bubbles, and of the Taylor-Green vortex against a DNS in @ref validation_proj_taylor_green.
- The convergence cases are modified copies of the examples and are not in the repository.

## Reproduce

The convergence cases add `proj_method = T` and `proj_tol = 1e-12` to the examples named above and fix the time step. The registered tests `Projection`, `Projection -> Viscous` and `Projection -> Conduction` (1D, 2D and 3D) run a few steps of the same solver paths:

```
./mfc.sh test -o Projection
```
