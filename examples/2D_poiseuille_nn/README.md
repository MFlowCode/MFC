# 2D Power-Law (Shear-Thinning) Poiseuille Channel

This example validates the **power-law term** of MFC's Herschel-Bulkley non-Newtonian
viscosity by comparison with a closed-form analytic Poiseuille profile and demonstrates
the shear-thinning regime (`nn < 1`), where the velocity profile is blunter
(flatter-topped) than a parabola.

## Regime and parameters

The single Papanastasiou-regularized Herschel-Bulkley fluid of this case has **no yield
stress** (`tau0 = 0`), which makes the effective viscosity the pure power law
`mu = K*gamma_dot^(n-1)` clamped to `[mu_min, mu_max]`:

| Parameter | Value | Role |
|-----------|-------|------|
| `fluid_pp(1)%K`   | `2.0e-2` | consistency index |
| `fluid_pp(1)%nn`  | `0.7`    | flow index `< 1` -> shear-thinning |
| `fluid_pp(1)%tau0`| `0.0`    | no yield stress (pure power law) |
| `fluid_pp(1)%hb_m`| `1000.0` | Papanastasiou regularization parameter |
| `fluid_pp(1)%mu_min`/`mu_max` | `1e-6` / `10.0` | viscosity clamp |

The flow is driven by a constant body acceleration `g_x = 8e-2`, with `rho = 1` and
`pres = 10` (sound speed ~3.74), which gives `u_max ~ 0.011` and Mach ~3e-3 (effectively
incompressible). The channel has `L_y = 0.2`, half-height `H = L_y/2 = 0.1` and no-slip
walls at `y = 0, L_y`, and is periodic in `x`.

## Governing physics and analytic solution

In fully-developed steady channel flow, the body force balances the shear stress
`tau = rho*g*(H - y)`. For the power law `tau = K*|du/dy|^n`, the closed form is

    u(y) = (n/(n+1)) * (rho*g/K)^(1/n) * ( H^((n+1)/n) - |y - H|^((n+1)/n) )

(`n < 1` blunt/flat-topped; `n = 1` parabola; `n > 1` pointed). The viscosity diverges
at the shear-free centerline for `n < 1`, where any regularized solver therefore caps
it. The near-wall momentum balance `K*|du/dy|^n = rho*g*(H-y)` is the cleanest pointwise
correctness test and holds regardless of the cap.

## How to run

    ./mfc.sh run examples/2D_poiseuille_nn/case.py -n 2
    python examples/2D_poiseuille_nn/compare_analytic.py

## Validation result

Relative L2 error vs. the analytic power-law profile: **0.68%** (2-rank run, steady
state confirmed). The local momentum balance holds to ~0.1% across the channel and the
profile bluntness (mean/peak = **0.706**) matches the `n = 0.7` theory
`(n+1)/(2n+1) = 0.708`.

## References

- Papanastasiou, T. C. (1987). Flows of materials with yield. *J. Rheol.* 31, 385.
