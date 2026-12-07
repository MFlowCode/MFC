# Plane Poiseuille Flow Startup (2D, all-Mach pressure projection)

Fluid at rest between two fixed walls, periodic along the channel, is driven by a uniform body force (`bf_x`) that stands in
for the mean pressure gradient. The fluid is a stiffened gas at Mach 0.01, so the flow is nearly incompressible. `result.png` shows
the validation result: the velocity profile across the gap at several times (symbols) against the exact transient (lines).

<img src='result.png' height='MAX_HEIGHT'/>

`check_poiseuille.py` reads the finished run and prints the largest difference from the exact transient at each save, over the
centreline speed (2.4e-4 at every time on 64 cells). It exits 1 above `--tol` (default 1e-3).

    ./mfc.sh run examples/2D_poiseuille_projection/case.py
    python3 examples/2D_poiseuille_projection/check_poiseuille.py examples/2D_poiseuille_projection

For a run with `--explicit`, add `--case-args=--explicit`. The script imports `mfc.viz` (`PYTHONPATH=toolchain` and the
interpreter of `build/venv`).
