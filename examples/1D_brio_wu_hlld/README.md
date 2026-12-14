# 1D Brio-Wu MHD shock tube (HLLD)

This case is the coplanar MHD Riemann problem of Brio and Wu (1988), with left state $(\rho, p, B_y) = (1, 1, 1)$, right state
$(0.125, 0.1, -1)$, $B_x = 0.75$, $\gamma = 2$ and both states at rest. The case runs on $[0, 1]$ to t = 0.2 with WENO5-M and
HLLD (`1D_brio_wu` is the same deck with HLL). The solution has a fast rarefaction, a slow compound wave (an intermediate shock
followed by a slow rarefaction), a contact, a slow shock and a fast rarefaction. Since the Riemann problem has no unique exact
solution with the compound wave, the check has two parts:

- grid convergence relative to a fine run of the same deck (L1 errors of $\rho$, $u$, $v$, $p$, $B_y$ and the observed
  order);
- with `--gamma 5/3` (the variant of Ryu and Jones 1995, section 5), the states on both sides of the intermediate shock
  compared with the values they read from an 8192-cell calculation.

## Run

    ./mfc.sh run examples/1D_brio_wu_hlld/case.py -t pre_process simulation post_process -n 1 -- -N 1602
    python3 examples/1D_brio_wu_hlld/check_brio_wu.py --ref <run with -N 25632> <run with -N 1602> [--rj]

`case.py` takes `-N` (cells, default 801; dt scales with 801/N) and `--gamma`. The reference's cell count must be an integer
multiple of each run's. The reference is block-averaged onto the coarser grids. Results: @ref validation_mhd.
