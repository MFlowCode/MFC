@page validation_proj_performance All Mach: Solver Performance

# All-Mach projection: cost against the explicit solver

**Status:** comparison only (no external reference; the projection is compared with MFC's explicit solver on the same cases). **Code:** `allMachProjectionCore` at d7622eb1 (#2098). **Examples:** `examples/2D_couette_projection`, `examples/3D_TaylorGreenVortex_projection`, `examples/2D_rising_bubble_projection`. **Last run:** 2026-12-05. See also @ref validation.

## Purpose

The projection (`proj_method`) exists to remove the acoustic step limit at low Mach number. These checks measure the steps and wall time it saves over the explicit solver at equal accuracy, and whether the cost of its pressure solve grows with the grid.

## Results

### Comparison with the explicit solver

`--explicit` runs each example with the explicit HLLC solver and the `low_Mach = 2` correction at the acoustic limit.

| Case | Solver | Mach | Steps | Wall time | Result |
| :--- | :--- | ---: | ---: | ---: | :--- |
| Couette, 64 x 32 | projection | 0.01 | 6,553 | 86 s | final error 2.29e-5 U |
| Couette, 64 x 32 | explicit | 0.01 | 387,839 | 1,116 s | final error 2.26e-5 U |
| Taylor-Green, 64^3 | projection | 0.1 | 407 | 13 s | E(20) = 0.0389 |
| Taylor-Green, 64^3 | projection | 0.01 | 407 | 17 s | E(20) = 0.0362 |
| Taylor-Green, 64^3 | projection | 0.001 | 407 | 17 s | E(20) = 0.0361 |
| Taylor-Green, 64^3 | explicit | 0.1 | 4,481 | 48 s | E(20) = 0.0227 |
| Taylor-Green, 64^3 | explicit | 0.01 | 41,151 | 414 s | E(20) = 0.0239 |

- The two solvers reach the same Couette error, and the projection takes 13 times less wall time.
- The projection's step count does not depend on the Mach number, and its solution at Mach 0.01 and 0.001 agrees to 0.1 % in E(20).
- At 64^3 the explicit solver is closer to the DNS late in the vortex run (E(20) 0.024 compared with 0.036; DNS 0.0215). The difference decreases with grid refinement (table above).
- Rising-bubble test case 1 at h = 1/40 (@ref validation_proj_buoyant_bubbles) takes 1,660 projection steps (35 s on one A100) and about 720,000 explicit steps (18 minutes).

### Pressure-solve iterations

Conjugate-gradient iterations per pressure solve in the Taylor-Green runs (advective CFL 0.5, acoustic CFL about 50, `proj_tol = 1e-6`):

| N | Mean | Most |
| ---: | ---: | ---: |
| 64 | 8.1 | 9.0 |
| 128 | 7.9 | 9.3 |
| 256 | 8.1 | 10.3 |
| 512 (4 ranks) | 8.1 | 10.0 |

The iteration count does not increase with the grid size.

## Known limitations

- Wall times are single runs on one A100 (four for 512^3) with other jobs on the node, and vary by tens of percent between campaigns.
- At 64^3 the explicit solver is the more accurate of the two late in the vortex run; see @ref validation_proj_taylor_green for the refinement.
- Iteration counts are for one case and one tolerance (`proj_tol = 1e-6`); no two-fluid count is tabulated.

## Reproduce

```
./mfc.sh run examples/2D_couette_projection/case.py --case-optimization -- --explicit
./mfc.sh run examples/3D_TaylorGreenVortex_projection/case.py --case-optimization -- --explicit
```

Without `-- --explicit` each example runs the projection. The iteration counts are in the "PCG its" column of `run_time.inf`.
