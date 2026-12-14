# Isentropic vortex problem (2D)

Reference: 
> Coralic, V., & Colonius, T. (2014). Finite-volume Weno scheme for viscous compressible multicomponent flows. Journal of Computational Physics, 274, 95-121. https://doi.org/10.1016/j.jcp.2014.06.003

## Density

<img src="alpha_rho1.png" height="MAX_HEIGHT"/>

## Density Norms

<img src="density_norms.png" height="MAX_HEIGHT"/>

## Order of accuracy (`--convect`)

`case.py --convect` translates the vortex at (1, 0.5) through a periodic box $[-5, 5]^2$ on a uniform $N \times N$ grid,
started from exact conservative cell averages (`hcid = 283`). The case takes `-N`, `--order`,
`--scheme wenojs|wenom|wenoz|teno`, `--cfl`, `--t-end` and `--time-stepper`. `check_vortex.py` prints the observed order
and the density error with respect to the exact translated vortex:

    ./mfc.sh run examples/2D_isentropicvortex/case.py -t pre_process simulation -n 1 -- --convect -N 128 --order 5
    python3 examples/2D_isentropicvortex/check_vortex.py <run N=64> <run N=128> <run N=256>

On this flow, every WENO and TENO order converges at second order (L1 1.37e-5 at N = 256 for WENO5 and WENO7 alike).
That is the expected order for MFC, which reconstructs primitive variables from cell averages and uses one point per
face in its dimension-by-dimension fluxes. Both choices limit nonlinear smooth flows to second order (#2464). Results
and limits: @ref validation_vortex_order.
