# 2D Cavity Flameholder: H2 Ports in the Cavity Floor

A hot O2/Ar crossflow (1:3 by mole, 1200 K, 1 atm, 60 m/s) passes over a wall with a cavity cut into it (20 mm long, 8 mm deep). Two 1 mm ports in the cavity floor blow pure H2 upward at 12 m/s. The crossflow carries no fuel, so the flame can anchor only where the cavity's recirculation mixes the injected H2 with the hot oxidizer. The walls are four immersed-boundary rectangles; the ports use `patch_ib(i)%v_blow`, `inj_species`, `inj_radius` and `inj_center`. H2/O2 chemistry (`h2o2.yaml`) with viscosity and species diffusion.

The defaults (800 x 240 cells of 125 um, 1 ms, 200 saved frames) took 80 minutes on 8 MI250X GCDs:

    ./mfc.sh run examples/2D_ibm_cavity_flameholder/case.py -t pre_process simulation -n 8

`--res`, `--tend` and `--frames` change the resolution, end time and number of saved frames.

## Result at 1 ms

H2 mass fraction (top) and OH mass fraction (bottom, the flame). The fuel stays in the cavity's recirculation, and flame sheets wrap around the fuel pockets.

<img src="result.png" height="MAX_HEIGHT"/>
