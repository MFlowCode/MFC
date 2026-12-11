# Plane Couette Flow Startup (2D, all-Mach pressure projection)

Fluid at rest between a fixed lower wall and an upper wall that starts moving at U, periodic along the gap. The fluid is a
stiffened gas at Mach 0.01. `result.png` shows the validation result: the velocity profile across the gap at several times (symbols)
against the exact transient (lines).

<img src='result.png' height='MAX_HEIGHT'/>

`check_couette.py` reads the finished run and prints the largest difference from the exact transient at each save, over the wall
speed (7.9e-4 at t = 1, falling to 2.3e-5 at t = 30 on 64 cells). It exits 1 above `--tol` (default 2e-3).

    ./mfc.sh run examples/2D_couette_projection/case.py
    python3 examples/2D_couette_projection/check_couette.py examples/2D_couette_projection

For a run with `--explicit`, add `--case-args=--explicit`. The script imports `mfc.viz` (`PYTHONPATH=toolchain` and the
interpreter of `build/venv`).
