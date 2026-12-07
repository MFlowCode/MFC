@page validation_proj_thermal_convection Low Mach: Thermal Convection

# All-Mach projection: Rayleigh-Benard convection

**Status:** validated (steady Nusselt number at Ra = 4e4, Pr = 7 within 1 % of a reference read from a figure). **Code:** `allMachProjectionCore` at d7622eb1 (#2098). **Examples:** `examples/2D_rayleigh_benard_projection`. **Last run:** 2026-12-05. See also @ref validation.

## Purpose

Buoyant convection between heated plates has a Mach number of about 1e-5, far out of reach of an explicit compressible step. This check compares the heat transfer the projection (`proj_method`) gives with gravity, viscosity and heat conduction against a published value.

## Setup

The example runs on one A100 with a single ideal gas and the five-equation model.

| Case | Setup | Reference |
| :--- | :--- | :--- |
| Rayleigh-Benard | air (conductivity set by Pr) between isothermal no-slip plates, periodic over two gaps; Ra = 4e4, Pr = 7, 64 cells across the gap, t = 300 s (`ny` and `tstop` edited in `case.py`) | steady Nu of about 3.7 at L/H = 2, read from Fig. 1 of \cite Waleffe2015 |

## Results

The Nusselt number is the plate-mean wall temperature gradient (second order, from the wall temperature and the first two cells) over \f$\Delta T / H\f$.

| Plate | Nu at t = 300 s | vs 3.7 |
| :--- | ---: | ---: |
| Hot | 3.68 | -0.5 % |
| Cold | 3.67 | -0.9 % |

The largest Mach number in the run is 2e-5. At the example's defaults (Ra = 1e5, Pr = 0.71, 256 x 128 cells, 20 s) the two plates give Nu = 4.97 and 4.99; no reference value is quoted for that case.

## Known limitations

- **The Rayleigh-Benard reference is read from a figure**, so the comparison is good to about 0.05 in Nu.
- One Rayleigh and Prandtl number is compared; no grid refinement is tabulated.

## Reproduce

```
./mfc.sh run examples/2D_rayleigh_benard_projection/case.py --case-optimization
python3 examples/2D_rayleigh_benard_projection/check_nusselt.py examples/2D_rayleigh_benard_projection --nu-ref 3.7
```

The reference case is set on the parameter line at the top of `case.py`; without `--nu-ref` the checker compares the two plates with each other. The example's `README.md` shows the temperature field.
