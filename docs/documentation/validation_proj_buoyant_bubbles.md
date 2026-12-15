@page validation_proj_buoyant_bubbles All Mach: Buoyant Bubbles

# All-Mach projection: buoyant bubbles and hydrostatic balance

**Status:** partially validated (rising-bubble test case 1 agrees with the benchmark to 0.4 %; test case 2, the gas expansion of a rising bubble and the 1000:1 column at rest remain unvalidated). **Code:** `allMachProjectionCore` at d7622eb1 (#2098). **Examples:** `examples/2D_rising_bubble_projection`, `examples/2D_rising_bubble_expansion`. **Last run:** 2026-12-05. See also @ref validation.

## Purpose

With `proj_method`, gravity acts on cell faces, where the pressure gradient of the solve balances it. These checks measure a buoyant bubble with viscosity and surface tension against benchmark data, the hydrostatic balance of two fluids at rest, and the gas volume change that the five- and six-equation models (`model_eqns = 2` and `3`) give as a bubble rises to lower pressure.

## Setup

| Case | Setup | Reference |
| :--- | :--- | :--- |
| Rising bubble | bubble of diameter 0.5 in a 1 x 2 box with gravity, viscosity and surface tension; test case 1 (density ratio 10, viscosity ratio 10, Eo = 10) and test case 2 (1000, 100, Eo = 125); h = 1/40 and 1/80; both fluids stiffened gases at a flow Mach number of about 2e-4 | benchmark data of \cite Hysing2009 (TP2D, finest grid) |
| Column at rest | the fluids of rising-bubble test case 2 at rest in the same box, flat interface at y = 1, hydrostatic pressure, 40 cells per unit, to t = 3 | zero velocity |
| Expanding bubble | 4 mm gas bubble rising through a 30 cm column of viscous liquid (Eo = 5, Mo = 0.01) to a pressure outlet at 1 atm; the hydrostatic pressure falls by 28 % over the column; 32 cells per diameter, t = 0.4 s | gas area on the adiabat at the bubble's height |

Interface compression (`int_comp = 2`) is on unless noted.

## Results

### Rising bubble

Test case 1:

| Quantity | h = 1/40 | h = 1/80 | Reference | Error at h = 1/80 |
| :--- | ---: | ---: | ---: | ---: |
| Minimum circularity | 0.912 | 0.903 | 0.901 | +0.2 % |
| Maximum rise velocity | 0.238 | 0.241 | 0.242 | -0.4 % |
| Centroid height at t = 3 | 1.081 | 1.081 | 1.081 | 0.0 % |

Test case 2:

| Quantity | h = 1/40 | h = 1/80 | Reference | Error at h = 1/80 |
| :--- | ---: | ---: | ---: | ---: |
| First peak of the rise velocity | 0.244 | 0.249 | 0.252 | -1.2 % |
| Centroid height at t = 3 | 1.089 | 1.104 | 1.138 | -3.0 % |

### Column at rest

| Run | Largest velocity / \f$\sqrt{g h}\f$ | Largest pressure error / \f$\rho_1 g h\f$ |
| :--- | ---: | ---: |
| Matched densities (1000 and 1000) | 2.7e-14 | 3.1e-9 |
| Density ratio 1000 | 9.7e-5 | 5.4e-5 |
| Density ratio 1000, `int_comp = 0` | 9.7e-5 | 5.4e-5 |

### Expanding bubble

Increase of the total gas area at t = 0.4 s, when the adiabat at the bubble's height gives +7.0 %:

| Model | Area increase | Fraction of the adiabatic increase |
| :--- | ---: | ---: |
| 5-equation | +3.3 % | about 47 % |
| 6-equation, Wood's modulus | +6.2 % | 89 % |
| 6-equation, frozen modulus | +6.4 % | 92 % |

The area increases are read from the figure in the example's `README.md`.

## Known limitations

- **Rising-bubble test case 2 is not converged.** The centroid is 3.0 % low at h = 1/80, the second rise-velocity peak near t = 2 is not reproduced, and the late rise velocity is about 15 % low.
- **Column at rest, density ratio 1000 (open).** Currents of 1e-4 \f$\sqrt{g h}\f$ appear next to the interface by t = 0.1 and then hold steady. They are absent for matched densities and unchanged without interface compression. Their size depends on the number of MPI ranks (1.3e-4 on 2 ranks; the table is from 1 rank). The cause is not identified.
- **Expansion deficit (open).** The six-equation model still gives 8 to 11 % less expansion than the adiabat. No grid-refinement values are tabulated here for 2D or 3D.
- The column-at-rest case is an edited copy of the example and is not in the repository.

## Reproduce

```
./mfc.sh run examples/2D_rising_bubble_projection/case.py --case-optimization -- --case 1
./mfc.sh run examples/2D_rising_bubble_projection/case.py --case-optimization -- --case 2
./mfc.sh run examples/2D_rising_bubble_expansion/case.py --case-optimization
python3 examples/2D_rising_bubble_projection/check_bubble.py examples/2D_rising_bubble_projection --case-args "--case 2"
python3 examples/2D_rising_bubble_expansion/check_expansion.py examples/2D_rising_bubble_expansion
```

`2D_rising_bubble_expansion/case.py` takes `--five` and `--wood` for the other two models. The registered tests `Projection -> Gravity` and `Projection -> model_eqns=3` run a few steps of these solver paths. Step counts against the explicit solver are in @ref validation_proj_performance.
