# Azimuthal Fourier conduction convergence (3D cylindrical)

This case is the third member of the conduction verification set, after `examples/1D_conduction_convergence` (Cartesian)
and `examples/2D_axisym_conduction_convergence` (radial, plus the axis cell). Both of those run at `p = 0` and therefore
have no azimuthal direction at all. This case covers it.

Since the third coordinate of 3D cylindrical mode (`grid_geometry == 3`) is the azimuth and `dz` is in **radians**, the
azimuthal term `(1/r^2) d2T/dtheta2` carries two metric factors, one for the gradient and one for the divergence.
The gradient-side `1/r` is in `grid_spacing` in `m_conduction.fpp`, which uses `y_cc(y) * (z_cc(z+1) - z_cc(z))` in that
direction, and the divergence-side `1/r` is in `m_rhs.fpp`, which divides the azimuthal flux difference by
`y_cc(k) * dz(l)`.

## Exact solution

For an ideal gas, `T = p / ((Gamma - 1) * rho * cv)`. Setting

    rho(r, theta) = RHO0 / (1 + A (r/R)^2 cos(theta))

at uniform pressure gives exactly

    T(r, theta) = T0 (1 + A (r/R)^2 cos(theta)),   T0 = P0 / ((Gamma - 1) RHO0 cv),

which is single-valued on the axis but only once differentiable there: `r^2 cos(theta) = y sqrt(y^2 + z^2)` in
Cartesian `(y, z)`, whose second derivatives jump across the axis. The axis cell is therefore not verified by this
field (it is also excluded from the bulk error below). Its cylindrical Laplacian splits into

    (1/r) d/dr (r dT/dr) = +4 A T0 cos(theta) / R^2      (radial half)
    (1/r^2) d2T/dtheta2  = -1 A T0 cos(theta) / R^2      (azimuthal half)

and the sum, `3 A T0 cos(theta) / R^2`, is **independent of `r`**. At `t = 0`, the velocity is zero and the pressure is
uniform, such that every Euler flux and every cylindrical geometric source vanishes and the whole right-hand side is
conduction:

    (rho E(dt) - rho E(0)) / dt = k grad^2 T + O(dt).

The discretization reproduces the radial half *exactly*. The 3D cylindrical `r`-grid is uniform (`m_grid.f90` only
half-cells the axis for `grid_geometry == 2`), `T` is quadratic in `r`, and both the two-point face gradient and the
two-point average of `F` are exact for that. Subtracting the radial half therefore isolates the azimuthal half, which
`compare_analytic.py` reports ring by ring. Dropping either metric factor multiplies the azimuthal half by `r^2`, which
no refinement removes.

Because the boundaries are periodic in `x` and in `theta`, the azimuthal direction has no boundary error at all. The
bulk error excludes cell `k = 0`, which reads the ghost across the axis (the documented non-converging axis error), as
well as the two outermost cells. Cell `k = NR-1` reads the mirrored wall ghost, where `dT/dr` is not actually zero. Cell
`k = NR-2` picks up an `O(dt)` share of that error through the later Runge-Kutta stages.

## Running

    for np_ in 32 64 128 256; do
        NP=$np_ ./mfc.sh run examples/3D_cyl_azimuthal_conduction_convergence/case.py -n 1
        NP=$np_ ./build/venv/bin/python3 examples/3D_cyl_azimuthal_conduction_convergence/compare_analytic.py
    done

## Observed results

`NR = 32`, `NX = 32`, exact `= 7.5e-01 cos(theta)`. The azimuthal truncation error of a centered second difference is
`-dtheta^2/12` of the azimuthal half (i.e. `dtheta^2/36` of the total). Nothing else contributes:

| NP  | bulk L2 rel err | order | predicted `dtheta^2/36` |
|-----|-----------------|-------|-------------------------|
| 32  | 1.070e-03       | --    | 1.071e-03               |
| 64  | 2.676e-04       | 2.00  | 2.677e-04               |
| 128 | 6.689e-05       | 2.00  | 6.693e-05               |
| 256 | 1.670e-05       | 2.00  | 1.673e-05               |

The table gives the azimuthal half recovered ring by ring, as a fraction of its exact value. For `NP = 64`, the expected
value is `1 - dtheta^2/12 = 0.999197` at every radius:

| r      | 0.094    | 0.531    | 1.031    | 1.844    |
|--------|----------|----------|----------|----------|
| got/exact | 0.999199 | 0.999197 | 0.999197 | 0.999197 |

The ratio is flat across a 20x span in `r` (i.e. a 380x span in `r^2`). Refining `NR` at fixed `NP` leaves the bulk
error unchanged (2.676e-04 at `NR = 32`, 2.656e-04 at `NR = 64`), which confirms that the radial half contributes no
error and that the table above is a pure azimuthal measurement.

Without both `1/r` factors (the one in `grid_spacing` and the one in `m_rhs.fpp`), the same `NP = 64` run gives a bulk L2 of 3.542e-01 and a ring-by-ring azimuthal
ratio of 0.0088, 0.282, 1.063, 3.397 at those four radii. This ratio is exactly `r^2` and is independent of resolution.
