@page validation_proj_taylor_green All Mach: Taylor-Green Vortex

# All-Mach projection: Taylor-Green vortex and conservation

**Status:** partially validated (energy and enstrophy at 512^3 agree with a spectral DNS to 1.4 % and 2.2 %; total energy is not conserved, cause partly unexplained). **Code:** `allMachProjectionCore` at d7622eb1 (#2098). **Examples:** `examples/3D_TaylorGreenVortex_projection`, `examples/2D_TaylorGreenVortex`. **Last run:** 2026-12-05. See also @ref validation.

## Purpose

The Taylor-Green vortex at Re = 1600 passes from a smooth start through transition to decaying turbulence. This check compares the projection (`proj_method`) at Mach 0.01 with a spectral DNS over grid refinement, and measures what the method conserves.

## Setup

| Case | Setup | Reference |
| :--- | :--- | :--- |
| Taylor-Green vortex | Re = 1600, Mach 0.01, N = 64 to 512 cells per direction, to 20 convective times with 40 outputs; 512^3 on four A100s | 512^3 spectral DNS \cite Dairay2017 |

## Results

### Comparison with the DNS

The energy E, its dissipation rate and the enstrophy are in units of \f$U_0\f$ and the convective time. Errors are relative to the DNS.

| N | Peak -dE/dt | Peak enstrophy | Time of peak enstrophy | E(10) | E(20) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 0.0108 (-15.8 %) | 3.19 (-69.0 %) | 7.84 | 0.0684 (-8.2 %) | 0.0362 (+68.0 %) |
| 128 | 0.0120 (-6.9 %) | 5.87 (-42.9 %) | 8.34 | 0.0725 (-2.7 %) | 0.0241 (+12.0 %) |
| 256 | 0.0123 (-4.0 %) | 8.75 (-14.9 %) | 8.83 | 0.0741 (-0.6 %) | 0.0222 (+3.1 %) |
| 512 | 0.0124 (-3.6 %) | 10.05 (-2.2 %) | 8.94 | 0.0746 (+0.1 %) | 0.0218 (+1.4 %) |
| DNS | 0.0129 | 10.28 | 8.98 | 0.0745 | 0.0215 |

- The run is far from resolved at 64^3, where numerical dissipation dominates and the dissipation peaks early and low.
- At 512^3 the energy and the enstrophy agree with the DNS to 1.4 % and 2.2 %.
- The peak of -dE/dt remains 3.6 % low at 512^3 because it is differenced from outputs half a convective time apart.

### Conservation

Domain totals of periodic Taylor-Green runs. The viscous runs are the 3D vortex above (Re = 1600, Mach 0.01, to 20 convective times). The inviscid runs are the 2D vortex of @ref validation_proj_convergence without viscosity, to 10 convective times, with the projection at an advective CFL of 0.5 (`proj_tol = 1e-10`) and the explicit solver (HLLC, `low_Mach = 2`) at an acoustic CFL of 0.5. Changes are relative to the initial kinetic energy.

| Run | N | Mass (relative drift) | Momentum / \f$\rho_0 U_0\f$ | Total energy change | Kinetic energy change |
| :--- | ---: | ---: | ---: | ---: | ---: |
| 3D viscous, projection | 64 | 2.2e-14 | 2.1e-18 | -0.712 | -0.711 |
| 3D viscous, projection | 512 | 1.8e-13 | 2.0e-19 | -0.826 | -0.825 |
| 2D inviscid, projection | 32 | 6.4e-15 | 4.8e-17 | -3.8e-2 | -2.1e-2 |
| 2D inviscid, projection | 64 | 1.3e-14 | 1.9e-17 | -4.9e-3 | -2.7e-3 |
| 2D inviscid, projection | 128 | 2.4e-14 | 1.0e-17 | -6.5e-4 | -3.7e-4 |
| 2D inviscid, projection | 256 | 4.6e-14 | 1.1e-17 | -8.6e-5 | -5.0e-5 |
| 2D inviscid, explicit | 256 | 5.0e-13 | 1.4e-17 | -3.4e-10 | -4.9e-7 |

- Mass and momentum are conserved to round-off by both solvers.
- Total energy is not conserved by the projection. Its energy is rebuilt from the solved pressure instead of transported, so kinetic energy that the scheme or viscosity dissipates does not become heat. With viscosity, the total falls by the dissipated kinetic energy to within 0.1 % of the initial kinetic energy.
- Without viscosity, the projection's energy error converges to zero at third order (2.98, 2.90, 2.92 between grids).
- The projection dissipates more kinetic energy than the explicit solver: 160 times as much at N = 32 and 640 times at N = 64. A rerun of N = 64 at a tenth of the step reduces the loss by a factor of 8, which is consistent with first-order time accuracy.

## Known limitations

- **Coarse grids are dissipative.** At 64^3 the vortex's late energy is 68 % high; the scheme is second order in space and first order in time (@ref validation_proj_convergence).
- **Viscous heating is missing.** Viscous dissipation does not enter the pressure equation. At Mach 0.01 the missing heat is about 1e-5 of the total energy.
- **Internal energy loss (open).** In the inviscid runs the internal energy also falls, by 0.7 to 0.8 of the kinetic energy lost, where the ideal is no change. The ratio is the same at a tenth of the time step. The cause is not identified.
- The conservation totals come from an analysis script outside the repository; `check_tgv.py` covers the comparison with the DNS.

## Reproduce

```
./mfc.sh run examples/3D_TaylorGreenVortex_projection/case.py --case-optimization
python3 examples/3D_TaylorGreenVortex_projection/check_tgv.py examples/3D_TaylorGreenVortex_projection
```

The grids other than 64^3 are set on the parameter line at the top of `case.py`. The example's `README.md` shows the comparison figure. The comparison with the explicit solver and the pressure-solve iteration counts are in @ref validation_proj_performance.
