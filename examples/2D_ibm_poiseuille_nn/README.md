# 2D IBM-Walled Power-Law Poiseuille Channel

This case validates the **immersed boundary (IBM) + non-Newtonian viscosity
interaction**. Since the channel's no-slip walls are two rectangular IB slabs instead
of domain boundary conditions, the flow exercises the Herschel-Bulkley viscous fluxes
at the IB walls, which `s_accumulate_ib_face_fluxes` in `m_ibm.fpp` also sums into the
IB force. The case is a companion to `examples/2D_poiseuille_thickening_nn`, which
validates the same fluid with BC walls using the same analytic profile.

## Geometry and parameters

Domain `x in [0, 0.2]` (periodic), `y in [0, 0.3]`, grid `m = 24`, `n = 95`
(`dy = 0.003125`). Two rectangle IB slabs (`patch_ib%geometry = 3`, no-slip) bound the
flow gap `y in [0.05, 0.25]` (half-height `H = 0.1`, centerline `y_c = 0.15`, 64 cells
across the gap). The only IB surface seen by the flow is the flat gap face of each
slab, since each slab extends beyond the domain in `x` and mostly outside the domain
in `y`. The slab centroids sit just *inside* the domain (a centroid exactly on the
boundary is owned by no rank and its `ib_state` force record is never written). The
domain BCs behind the slabs are no-slip walls (`bc_y = -16`), which keep the
body-forced dead fluid inside the slabs benign. Setting `patch_ib%mass = 0` makes the
reported IB force, which `ib_state_wrt = T` writes at every save, the fluid force
alone (no `bf_x*mass` bookkeeping term).

Fluid and forcing match the BC-walled template (single Papanastasiou-regularized
Herschel-Bulkley fluid, no yield stress):

| Parameter | Value | Role |
|-----------|-------|------|
| `fluid_pp(1)%K`   | `5.0e-2` | consistency index |
| `fluid_pp(1)%nn`  | `1.5`    | flow index `> 1` -> shear-thickening |
| `fluid_pp(1)%tau0`| `0.0`    | no yield stress (pure power law) |
| `fluid_pp(1)%hb_m`| `1000.0` | Papanastasiou regularization parameter |
| `fluid_pp(1)%mu_min`/`mu_max` | `1e-6` / `0.035` | viscosity clamp (`~1.5x mu_wall = 0.0232`, clamp inactive) |

The flow, driven by `g_x = 5e-2` with `rho = 1` and `pres = 10` (Mach ~3e-3), is
advanced using `cfl_adap_dt` with `cfl_target = 0.3` to `t_stop = 0.9` (~2
wall-viscous diffusion times).

## Analytic solution

In the gap, the steady fully-developed power-law profile is

    u(y) = (n/(n+1)) * (rho*g/K)^(1/n) * ( H^((n+1)/n) - |y - y_c|^((n+1)/n) )

and the steady x-force per wall per unit depth is `tau_w * L_x` with
`tau_w = rho*g*H = 5e-3`.

## How to run

    ./mfc.sh run examples/2D_ibm_poiseuille_nn/case.py -n 2
    ./build/venv/bin/python3 examples/2D_ibm_poiseuille_nn/compare_analytic.py

(~2.5 min on 2 CPU ranks.) For the n = 1 equivalence check, run the `newtonian`
and `nn1` modes into two scratch copies and compare:

    for MODE in newtonian nn1; do
      mkdir -p build/ibm_nn_equiv/$MODE
      cp examples/2D_ibm_poiseuille_nn/case.py build/ibm_nn_equiv/$MODE/
      IBM_NN_MODE=$MODE ./mfc.sh run build/ibm_nn_equiv/$MODE/case.py -n 2
    done
    ./build/venv/bin/python3 examples/2D_ibm_poiseuille_nn/check_equivalence.py \
        build/ibm_nn_equiv/newtonian build/ibm_nn_equiv/nn1

## Validation results

**A - n = 1 Newtonian equivalence (IBM mu_eff degeneracy).** A power-law fluid with
`nn = 1, tau0 = 0, K = 0.02` is analytically the same fluid as a Newtonian one with
`mu = 0.02`. Running both modes with the same fixed `dt = 6e-5` to `t = 0.3` gives
**bitwise identical** velocity fields (max abs and rel L2 difference `0.0`) *and*
bitwise identical IB wall forces. The non-Newtonian IBM path reduces exactly to the
Newtonian one.

**B - analytic power-law profile (n = 1.5).** The relative L2 error of the steady
x-averaged gap profile vs. the analytic solution is **5.8%** with the nominal
`H = 0.1` (slab faces) and **2.6%** with `H = 0.1016` fitted from the `u -> 0`
crossings. The fitted walls sit `~dy/2 = 0.0016` outside the faces of these IBM walls,
which are sharp only to ~half a cell. The steady-state drift between the last two
saves is 2.0e-3. The profile bluntness (mean/peak) of 0.640, compared with 0.625 from
the `n = 1.5` theory (parabola 0.667), confirms the pointed shear-thickening profile.
The extra error relative to the 1.46% of the BC-walled template on the same fluid
comes from the diffuse-wall representation, not the viscosity model.

**C - IB wall force.** The IB force, which is the momentum flux that the solver
applies across the faces between slab and fluid cells, is **9.97e-4** per wall at
`t = 0.9` (both walls identical by symmetry). Its ratio to the analytic value
`tau_w*L_x = 1.0e-3` is **0.997**. The earlier volume-integration estimator, which
differenced ghost-cell states inside the body, gave 0.971.

## References

- Papanastasiou, T. C. (1987). Flows of materials with yield. *J. Rheol.* 31, 385.
