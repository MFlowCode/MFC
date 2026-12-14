# 2D Cavity with a Water Jet and Gas Ports (Cold Flow)

The cavity of `examples/2D_ibm_cavity_flameholder` without chemistry (MFC's chemistry is single-fluid), with three fluids: 1, the O2/Ar crossflow at 60 m/s; 2, an H2-like light gas from the two 1 mm ports in the cavity floor (12 m/s); 3, water from a 1 mm port on top of the upstream wall (x = 14 mm, 5 m/s, about 18 times the crossflow's momentum flux). Every port is an `ib_flux_wall` port held at its target mass flow by `patch_ib(i)%inj_tau`. MUSCL; `--fluids 2` runs a two-fluid variant (gas, water) with MUSCL-THINC and `alt_soundspeed`.

The defaults (800 x 240 cells, 2 ms, 200 saved frames) took 36 minutes on one MI250X GCD:

    ./mfc.sh run examples/2D_ibm_cavity_injectors/case.py -t pre_process simulation

## Result at 2 ms

Water volume fraction (top) and H2-like gas volume fraction (bottom). The water jet bends over in the crossflow and breaks into a wake over the cavity; the gas fills the cavity and is shed downstream.

<img src="result.png" height="MAX_HEIGHT"/>
