# 2D Shear-Thinning Lid-Driven Cavity

This qualitative demonstration of MFC's Herschel-Bulkley non-Newtonian viscosity in a
recirculating flow uses a shear-thinning fluid that fills a unit square cavity driven by a
moving top lid. Unlike the Poiseuille examples,
**this case has no closed-form analytic solution** and is a qualitative demonstration of the
expected shear-thinning trend (a primary vortex center shifted toward the moving lid, with
stronger near-wall velocity gradients relative to the Newtonian case).

## Regime and parameters

Two identical Papanastasiou-regularized Herschel-Bulkley fluids (a two-fluid setup
sharing one rheology), pure power law (`tau0 = 0`):

| Parameter | Value | Role |
|-----------|-------|------|
| `fluid_pp(i)%K`   | `1.0e-2` | consistency index; `Re_eff = 1/K = 100` at unit shear rate |
| `fluid_pp(i)%nn`  | `0.5`    | flow index `< 1` -> shear-thinning |
| `fluid_pp(i)%tau0`| `0.0`    | no yield stress (pure power law) |
| `fluid_pp(i)%hb_m`| `1000.0` | Papanastasiou regularization parameter |
| `fluid_pp(i)%mu_min`/`mu_max` | `1e-6` / `1.0` | viscosity clamp |

The domain is the unit square `[0,1]^2` with `m = n = 99` (coarse smoke-run grid). All walls
are no-slip, with the top lid moving at `bc_y%ve1 = 0.5`. The effective Reynolds number is
`Re_eff = 1/K = 100` at unit shear rate. The conventional lid-based Reynolds number
is `rho*U*L/mu(1) = 0.5/1e-2 = 50` with `U = 0.5` and `mu(1) = K`.

The auto-registered CI test of this example is truncated to 50 time steps and serves as
smoke coverage only, not a physics anchor.

## Governing physics

The flow is an incompressible recirculating cavity flow with the shear-dependent power-law
viscosity `mu = K*gamma_dot^(n-1)`. For `n < 1`, the fluid thins under the strong shear
beneath the lid and in the corner boundary layers, whereas the slow cavity core stays
comparatively viscous.

**What to look for** (qualitative, no analytic match): the expected shear-thinning trend.
The primary recirculating vortex has stronger near-wall velocity gradients and a center
shifted toward the moving lid relative to a Newtonian cavity at the same Reynolds number. Do
not expect a quantitative error. The committed grid (`m = n = 99`) is intentionally coarse.
For quantitative comparison, use `m = n = 499` or finer with a longer `t_step_stop`.

## How to run

    ./mfc.sh run examples/2D_lid_driven_cavity_nn/case.py -n 2

Post-process and inspect the velocity / vorticity (`omega_wrt(3)`) fields of this
qualitative case, which has no `compare_analytic.py`.

## References

- Papanastasiou, T. C. (1987). Flows of materials with yield. *J. Rheol.* 31, 385.
