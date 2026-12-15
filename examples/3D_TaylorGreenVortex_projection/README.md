# Taylor-Green Vortex at Low Mach Number (3D, all-Mach pressure projection)

The Re = 1600 Taylor-Green vortex of `examples/3D_TaylorGreenVortex` (hardcoded IC 380) at Mach 0.01, set through a stiffened-gas
equation of state with sound speed U0/M. Both solvers take a fixed step: the projection's is set by the flow (acoustic CFL about
50), the explicit solver's by the sound speed.

```shell
./mfc.sh run examples/3D_TaylorGreenVortex_projection/case.py --case-optimization                   # 204 steps to 10 tC
./mfc.sh run examples/3D_TaylorGreenVortex_projection/case.py --case-optimization -- --explicit     # 20,576 steps
```

`--explicit` runs the HLLC solver with the `low_Mach = 2` correction, without which its numerical dissipation grows as the Mach
number falls.

`check_tgv.py` reads the finished run and prints the kinetic energy at 10 tC (and 20 tC if the run reaches it), the peak of
-dE/dt and the peak enstrophy against the 512^3 spectral DNS of Dairay et al. (J. Comput. Phys. 337:252-274, 2017). At 64^3 the
energy at 10 tC is 8 % low; it exits 1 above `--tol` (default 0.1).

    python3 examples/3D_TaylorGreenVortex_projection/check_tgv.py examples/3D_TaylorGreenVortex_projection

For a run with `--explicit`, add `--case-args=--explicit`. The script imports `mfc.viz` (`PYTHONPATH=toolchain` and the
interpreter of `build/venv`).
