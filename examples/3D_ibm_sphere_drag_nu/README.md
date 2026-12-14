# 3D Sphere, Re 20-300, Mach 0.2: Drag and Nusselt Number

This case, the 3D companion of `2D_ibm_cylinder_drag_nu`, is a fixed no-slip isothermal sphere (immersed boundary, `thermal_bc = 1`)
in dry air at Mach 0.2. It measures the mean drag coefficient and the Nusselt number of a heated wall and compares them with the
Schiller-Naumann drag correlation and the Ranz-Marshall and Whitaker Nusselt correlations. The drag is computed in two ways that
share no code. The face-flux force that MFC writes with `ib_force_wrt` (`D/ib_forces.dat`) is one, and a momentum balance on
cubes of half-width 1 and 2 diameters around the body, computed from the saved fields, is the other. Chemistry is on for the
thermodynamics and mixture transport only (`h2o2.yaml`, no fuel, reactions off). The full results and limits are on the
@ref validation_sphere_drag_nu page.

## Run

    ./mfc.sh run examples/3D_ibm_sphere_drag_nu/case.py -t pre_process simulation post_process -n 1 --gpu -- \
        --silo --Re 100 --cells_per_D 12 --xu 3 --xd 6 --hy 3 --steps 0 --tstar 40
    python3 examples/3D_ibm_sphere_drag_nu/check_sphere.py examples/3D_ibm_sphere_drag_nu [--hot <heated run>]

`--tw_ratio 1.1` gives the heated twin, whose directory goes to `--hot`. The Nusselt number uses the difference of the two runs, which removes the viscous
heating of the wall. Copy the directory for each run, since the output goes next to `case.py`. `--steps 0` selects the adaptive time step, and `--tstar`
sets the run length in `t U / D`. When run without arguments, the case is the CI-sized test with Re 20, 6 cells per diameter, a 4.2 D cube (25 x 25 x 25
cells) and 30 fixed steps. This CI-sized test runs in the suite as `3D -> Chemistry -> IBM -> Sphere Drag Nu` (golden: the force and heat histories and the
conserved fields). The test is a smoke-level body 6 cells across and not a resolved sphere.

## Results

The runs used an A100, NVHPC 25.11, double precision and `master` at 860663835. The domain is [-3 D, 6 D] x [-3 D, 3 D]^2 (2.2 % area blockage), with
`ib_ip_interp = 1`, an adaptive step, and 12 and 8 cells per diameter. Cd_IB is the face-flux force, Cd_CV is the momentum balance on the cube of
half-width 2 D (1 D in the page). SN is Schiller-Naumann (2.610 at Re 20, 1.092 at Re 100), RM is Ranz-Marshall (4.396, 7.359), and W is Whitaker (3.948, 6.621).

| Re | cells/D | Cd_IB | vs SN | Cd_CV (2 D) | L/D | Nu | vs RM | vs W |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 20 | 8 | 2.532 | -3.0 % | 2.534 | 0 | 4.083 | -7.1 % | +3.4 % |
| 20 | 12 | 2.617 | +0.3 % | 2.618 | 0 | 4.059 | -7.7 % | +2.8 % |
| 100 | 8 | 1.114 | +2.1 % | 1.102 | 0.755 | 6.939 | -5.7 % | +4.8 % |
| 100 | 12 | 1.101 | +0.9 % | 1.100 | 0.795 | 6.905 | -6.2 % | +4.3 % |

The L/D of Johnson and Patel is 0.88 at Re 100. There is no recirculation at Re 20 (below Re of about 24). The Nusselt number lies
between the two correlations, which differ by 11 % from each other. The cases not run here are Re 300 (the wake needs t U/D of about
100), 20 cells per diameter (about 8 times the cost of 12), and the Mach 0.3-2 rows. The 8-cell runs stop at t U/D 12, where the one at
Re 100 is not fully settled and Cd still decreases by 0.2 % per two time units.

## Limits

The ghost value of a no-slip wall is the wall value (first order, [#2389](https://github.com/MFlowCode/MFC/issues/2389)), which means that
the wake is short and the Nusselt number may drift with refinement. The 2.2 % blockage raises Cd slightly. The correlations are
incompressible fits of 5 % (drag) and 11 % (between the two Nusselt correlations). A 12 cells/D run takes 2 to 3 hours on one shared A100.
