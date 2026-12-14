# 2D Cavity Flameholder: H2 Ports in the Cavity Side Walls

The cavity of `examples/2D_ibm_cavity_flameholder` with the fuel injected from the side walls instead of the floor. A hot O2/Ar crossflow (1:3 by mole, 1200 K, 1 atm, 60 m/s) passes over a wall with a cavity cut into it (20 mm long, 8 mm deep). Each side wall of the cavity is its own 2 mm immersed-boundary block with a 1 mm port at mid-height, 4 mm above the floor, blowing pure H2 horizontally into the cavity at 12 m/s; the two jets face each other. The port axis runs from the block's centroid through `inj_center`, here along x. H2/O2 chemistry (`h2o2.yaml`) with viscosity and species diffusion.

The defaults (800 x 240 cells of 125 um, 1 ms, 200 saved frames) took 75 minutes on 8 MI250X GCDs:

    ./mfc.sh run examples/2D_ibm_cavity_sidewall_ports/case.py -t pre_process simulation -n 8

`--res`, `--tend` and `--frames` change the resolution, end time and number of saved frames.

## Result at 1 ms

H2 mass fraction (top) and OH mass fraction (bottom, the flame). A flame sheet wraps around each jet. Burning pockets are shed over the downstream lip of the cavity and travel along the wall beyond it.

<img src="result.png" height="MAX_HEIGHT"/>
