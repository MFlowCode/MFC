# 2D Circular Cylinder, Re 20-100: Drag, Wake, Shedding and Nusselt Number

The case is a fixed no-slip isothermal cylinder (immersed boundary, `thermal_bc = 1`) in dry air at Mach 0.2. Four quantities
are compared with literature values: the mean drag coefficient, the steady wake length, the Strouhal number of the shedding
wake, and the Nusselt number of a heated wall. The drag is computed in two ways that share no code, the first of which is the
face-flux force that MFC writes with `ib_force_wrt` (`D/ib_forces.dat`). The second is a momentum balance on squares of
half-width 1, 2 and 4 diameters around the body, computed from the saved fields. Chemistry is on for the thermodynamics and
mixture transport only (`h2o2.yaml`, no fuel, reactions off). The full results and limits are on the
@ref validation_cyl_drag_nu page.

## Run

    ./mfc.sh run examples/2D_ibm_cylinder_drag_nu/case.py -t pre_process simulation post_process -n 1 --gpu -- \
        --silo --Re 40 --cells_per_D 20 --xu 15 --xd 25 --hy 16 --steps 0 --tstar 50
    python3 examples/2D_ibm_cylinder_drag_nu/check_cylinder.py examples/2D_ibm_cylinder_drag_nu [--hot <heated run>]

`--tw_ratio 1.1` gives the heated twin whose directory goes to `--hot` (the Nusselt number uses the difference of the two,
which removes the viscous heating of the wall). `--steps 0` selects the adaptive time step, and `--tstar` sets the run
length in `t U / D`. Re 100 needs `--tstar 120` (periodic shedding is established by about 90). Without arguments the case is
the CI-sized test: Re 20, 16 cells per diameter, a 12 D x 8 D domain, 200 fixed steps. The suite runs this test as
`2D -> Chemistry -> IBM -> Cylinder Drag Nu` (golden: the force and heat histories and the conserved fields).

## Results

AMD MI300A, OpenMP offload, double precision, `master` at 615348a25. The runs use 20 and 10 cells per diameter, a domain of
[-15 D, 25 D] x [-16 D, 16 D] (3 % blockage), `ib_ip_interp = 1` and an adaptive step. Errors are relative to Dennis & Chang
for Re 20 and 40 and to Henderson (mean Cd 1.35) for Re 100.

| Re | cells/D | Cd_IB | Cd_CV (2 D) | L/D | Nu |
|---:|---:|---:|---:|---:|---:|
| 20 | 10 | 1.982 | 1.983 | 0.721 | not run |
| 20 | 20 | 2.029 (-1.0 %) | 2.029 | 0.818 (ref 0.94) | 2.442 (Lange +1.4 %) |
| 40 | 10 | 1.500 | 1.498 | 1.932 | not run |
| 40 | 20 | 1.521 (+0.1 %) | 1.519 | 2.064 (ref 2.35) | 3.243 (Lange -1.2 %) |
| 100 | 20 | 1.354 (+0.3 %) | 1.332 | shedding | 4.962 (Lange -3.2 %) |

Re 100 used a smaller domain ([-8 D, 16 D] x [-8 D, 8 D], 6 % blockage) and `t U / D` = 120. The run gave a Cl amplitude of
0.287 (references 0.33-0.34) and St = 0.1668 (+1.5 % relative to Williamson's 0.1643). The Re 20 and 40 wakes are steady. Nu
is the twin-corrected face-heat value at Tw/T_inf = 1.1, with the film conductivity from Cantera at Pr = 0.712. Not run: 40
cells per diameter (about 5 GPU-hours per run on this domain).

Two limits are visible in the table. L/D is first order and low (the ghost-cell wall sits up to a cell inside the surface).
For Re 100 in the smaller domain, Cd_CV depends on the box (1.344, 1.332, 1.302 for 1, 2 and 4 D).

## Lumped-temperature cooling

`--thermal_bc 3 --rho_cs <J/m^3/K>` replaces the isothermal wall by a lumped solid temperature (`thermal_bc = 3`) that starts
at `--tw_ratio` times the free-stream temperature and relaxes toward the adiabatic-wall temperature. Given the two fixed-wall
twins (`--tw_ratio 1` and `1.1`, same Re and grid),
`check_lumped_cooling.py <lumped run> --cold <cold run> --hot <hot run> --tmin <t U/D>` compares the fitted decay with the
time constant `rho_s c_s D^2 / (4 Nu k_f)` that the twins' Nusselt number implies. The script also compares the lumped body's
heat rate with the twins' law at the same wall temperature. In addition, the booking ratio m c_s dTw/dt / Q is printed with
the decay that the twins' own linear response predicts without the lumped update (Duhamel). The lumped run follows that
prediction, and the gap to the steady-Nusselt time constant is the gas's transient response, about tau_bl/tau with tau_bl
about 1 D/U at Re 20. Use `--stride 1` for the booking ratio. `--parallel_io F` is for a build without MPI. The results are
on the @ref validation_wall_thermal page.
