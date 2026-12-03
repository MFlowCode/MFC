# Periodic Arrays of Fixed Particles: Drag, Force Spread and Nusselt Number

This case is a random array of fixed no-slip isothermal bodies (2D cylinders, or spheres with `--dim 3`) in a periodic box. The flow
is driven at a held bulk mass flux by the mean pressure gradient controller (`mean_mflux`). The case records the force on every body
(`D/ib_forces.dat`), the heat it takes (`D/ib_heat.dat`) and the controller state (`mean_dpdx.dat`). `--thermostat` adds the
thermally developed controller of Sun et al. (2015) (`mean_temp_wall`) for the Nusselt number. The gas is dry air with `h2o2.yaml`
(thermodynamics and transport only, no reactions). Results, references and limits are on the @ref validation_particle_array page.

## Run

    ./mfc.sh run examples/2D_ibm_periodic_array/case.py -n 2 --gpu
    python3 examples/2D_ibm_periodic_array/check_array.py examples/2D_ibm_periodic_array

Without arguments, the case is the CI-sized run with 12 cylinders at a solid fraction of 0.2, Re_m 20, 14 cells per
diameter (96 x 96 cells) and 200 fixed steps on 2 ranks. This run is far from steady
(`2D -> Chemistry -> IBM -> Periodic Array`; its golden holds the conserved fields, the force and the heat histories). A
drag run needs `--tstar 40` or more (about 12000 steps), and the 3D box needs
`--dim 3 --n_bodies 20 --mach 0.3 --cfl 0.2 --cells_per_D 16 --tstar 10`. The placement is a seeded random sequential
addition (`--seed`) and is identical on every Python version. `check_array.py` needs no post_process output.

## Results

These results use an NVIDIA A100 80GB, NVHPC 25.11, double precision and `master` at 0cdfdf02a. The reported values are for
20 spheres at a solid fraction of 0.2 in a cube of 3.74 diameters with `ib_ip_interp = 1`, over the last 40 % of `tW/D` = 10.
F/F_St is the total force per sphere over 3 pi mu D (1 - phi) W (Tenneti et al. 2011, Eqs. 33 and 38), for which the
reference is their Eq. 43 at the realized Re_m.

| Re_m | seed | cells/D | F/F_St | Tenneti | error | sum(F_x) / (-dp/dx V_f) |
|---:|---:|---:|---:|---:|---:|---:|
| 20 | 1 | 16 | 7.075 | 7.366 | -4.0 % | 1.0001 |
| 20 | 2 | 16 | 7.354 | 7.355 | -0.0 % | 1.0001 |
| 100 | 1 | 16 | 13.973 | 12.621 | +10.7 % | 1.0001 |
| 100 | 2 | 16 | 14.337 | 12.605 | +13.7 % | 1.0001 |
| 100 | 1 | 24 | 13.894 | 12.606 | +10.2 % | 1.0000 |

In the 2D run of the CI case to `tW/D` = 43, Q is held to 1e-6, the momentum balance closes to 1.0000 and the per-body force spread
is 0.44 of the mean.

For the Nusselt number (`--thermostat`, 20 spheres, Re_m 20, 16 cells/D, Mach 0.1, bodies at 290 K and 310 K, `tW/D` = 8), the
results are 6.11 (cold) and 5.71 (hot), compared with 5.995 from Gunn. The pair mean 5.91 is 1.4 % below Gunn and 1.7 times the Sun
et al. (2015) value on the same basis. The hot/cold asymmetry (7 %, 28 % before the thermostat removed the viscous dissipation) is
an open item. The values should therefore be treated as plus or minus 15 % (see the @ref validation_particle_array page).
