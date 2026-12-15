@page validation_proj_surface_tension All Mach: Surface Tension

# All-Mach projection: surface tension

**Status:** partially validated (Laplace jump and the n = 2 oscillation frequency agree with theory; spurious currents do not converge and the decay rate is 3.9 % high). **Code:** `allMachProjectionCore` at d7622eb1 (#2098). **Examples:** `examples/2D_oscillating_bubble_projection`. **Last run:** 2026-12-05. See also @ref validation.

## Purpose

With `proj_method` and `surface_tension_model = 2` (the balanced-force model), the capillary force acts on cell faces, where the pressure gradient of the solve balances it. These checks measure that balance for a bubble at rest and the capillary dynamics of a perturbed bubble, with the five- and six-equation models (`model_eqns = 2` and `3`).

## Setup

| Case | Setup | Reference |
| :--- | :--- | :--- |
| Static bubble | the oscillating-bubble case with a circular bubble: density ratio 1000, \f$\sigma = R = 1\f$, \f$\mu_l = 0.01\f$, one quadrant, 8, 16 and 32 cells per radius, to t = 12.8; CPU | \f$\Delta p = \sigma / R\f$ for a 2D interface |
| Oscillating bubble | gas bubble in a liquid 1000 times denser, started as an ellipse of semi-axes \f$R (1 \pm 0.05)\f$ (the n = 2 mode); one quadrant, 32 cells per radius, five periods | Lamb's frequency \f$\omega^2 = n (n^2 - 1) \sigma / ((\rho_g + \rho_l) R^3)\f$ \cite Lamb1932 and the viscous decay rate \f$\beta = 2 n (n + 1) \nu_l / R^2\f$ |

The pressure jump of the static bubble is the mean pressure inside r < R/2 minus that outside r > 2R. The oscillation frequency comes from the zero crossings of the difference of the semi-axes and the decay rate from its peaks. Interface compression (`int_comp = 2`) is on unless noted.

## Results

### Static bubble

| Cells per radius | Model | Jump error at the end | Largest jump error | Largest Ca | Final Ca |
| ---: | :--- | ---: | ---: | ---: | ---: |
| 8 | 5-equation | 1.95 % | 2.36 % | 1.5e-3 | 1.1e-4 |
| 16 | 5-equation | 0.57 % | 0.89 % | 1.6e-3 | 1.3e-4 |
| 32 | 5-equation | 0.22 % | 0.45 % | 1.2e-3 | 3.0e-4 |
| 8 | 6-equation, frozen modulus | 1.95 % | 2.00 % | 1.5e-3 | 1.1e-4 |
| 16 | 6-equation, frozen modulus | 0.57 % | 0.70 % | 1.6e-3 | 1.1e-4 |
| 32 | 6-equation, frozen modulus | 0.22 % | 0.31 % | 1.2e-3 | 2.4e-4 |
| 8 | 6-equation, Wood's modulus | 1.95 % | 2.00 % | 1.5e-3 | 1.1e-4 |
| 16 | 6-equation, Wood's modulus | 0.57 % | 0.70 % | 1.6e-3 | 1.3e-4 |
| 32 | 6-equation, Wood's modulus | 0.22 % | 0.31 % | 1.2e-3 | 3.1e-4 |

Ca is the capillary number of the spurious currents, \f$\mu_l \max |u| / \sigma\f$.

- The final jump error decreases with grid refinement at observed orders 1.8 and 1.4, the same for the three models.
- The spurious currents do not decrease with grid refinement: Ca settles at 1e-4 to 3e-4 on every grid.

### Oscillating bubble

| Model | \f$\omega\f$ (Lamb 2.448) | \f$\beta\f$ (theory 0.120) | Area change |
| :--- | ---: | ---: | ---: |
| 5-equation | 2.454 (+0.23 %) | 0.1247 (+3.9 %) | 9.2e-5 |
| 6-equation, frozen modulus | 2.454 (+0.24 %) | 0.1247 (+3.9 %) | 1.3e-4 |
| 6-equation, Wood's modulus | 2.454 (+0.24 %) | 0.1247 (+3.9 %) | 1.3e-4 |

The three models agree because the gas volume does not change in this case. A run at 16 cells per radius on 1 and on 4 MPI ranks agrees to 8e-9 (relative) in every field at every output.

## Known limitations

- **Spurious currents do not converge.** The curvature comes from gradients of the volume fraction, and its error does not vanish with grid refinement \cite Popinet2009.
- **The decay rate is 3.9 % high** in the oscillating bubble; the cause was not examined.
- The static-bubble case is an edited copy of the example and is not in the repository. `check_oscillation.py` does not measure its pressure jump.

## Reproduce

```
./mfc.sh run examples/2D_oscillating_bubble_projection/case.py -n 4
python3 examples/2D_oscillating_bubble_projection/check_oscillation.py examples/2D_oscillating_bubble_projection
```

The static bubble is the same case with the initial eccentricity set to zero. The registered tests `Projection -> model_eqns=3` and the `int_comp` variants run a few steps of these solver paths.
