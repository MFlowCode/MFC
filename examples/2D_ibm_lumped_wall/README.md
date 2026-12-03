# 2D Lumped Cylinder Cooling in a Gas Stream

A hot, inert cylinder (an immersed boundary with `thermal_bc = 3`) sits in a cold air stream. The body is one lumped
solid, a single temperature `Twall` that is advanced every step by the heat the gas takes from it,

    m c_s dT/dt = Q_in + P - eps sigma A (T^4 - T_rad^4)

where `Q_in` is the energy flux through the faces between the body's cells and the gas (see `thermal_bc` in the case
documentation). Here, `P` (`heat_power`) and the radiation term are zero and the surface is inert, so that the body only
cools. `ib_heat_wrt` writes the heat rate and `Twall` of every step to `D/ib_heat.dat`.

## What it shows

- `Twall` falls from 900 K toward the 300 K stream as a roughly exponential relaxation, with the heat rate largest at the start.
- The wall temperature follows the heat the faces report. `heat_balance.py` checks, step by step, that `m c_s dT` equals
  `Q dt` from the written file (with `ib_force_stride = 1`). This check verifies the bookkeeping of the update, not
  that the gas gained the same energy and not the heat-transfer coefficient.
- `thermal_layer` starts the gas in the conduction solution for the hot wall, so that the cylinder does not meet the
  cold gas as a temperature step at `t = 0`.

<img src="lumped_wall.png" height="MAX_HEIGHT"/>

Left: the wall temperature of the lumped body (solid) and the exponential estimate (dashed). Right: the heat the body
loses per unit length. The first 0.1 ms is the cylinder meeting the gas. The heat rate rises as the thermal layer and
the wake develop and then decays as the body cools. The body goes from 899.9 K to 321.8 K and loses 0.583 J/m over the 2
ms run. The step-by-step balance `m c_s dT = Q dt` closes to a largest per-step imbalance of 2.5e-10 J/m (run on an AMD
MI250X; the plot is what `heat_balance.py` writes).

## Setup

Air at 1 atm and 300 K flows at 20 m/s (Re_D about 800 at the film temperature) past a cylinder of diameter 2 mm and
initial temperature 900 K. The gas is the reduced 11-species mechanism shared with `2D_ibm_reacting_surface`, with
transport and species diffusion on and reactions off. The flow numerics are those of that example. The 20-flow-through
run takes about 11000 steps on a 168 x 120 grid.

The heat capacity is deliberately tiny. A real metal rod of this size cools over seconds (about 10^4 flow-through
times), whereas `case.py` sets `cp_solid` so that the thermal time is a quarter of the simulated 2 ms. This thermal time
is estimated with a Churchill-Bernstein Nusselt number for the film coefficient and is printed. The dashed curve in the
plot is that exponential, which is an order-of-magnitude estimate. The actual coefficient is not uniform around the
cylinder and changes as the wake develops, so that the computed curve is not expected to lie on it.

## Run

    ./mfc.sh run examples/2D_ibm_lumped_wall/case.py -t pre_process simulation -n 1 -g 0 --gpu acc
    cd examples/2D_ibm_lumped_wall && python3 heat_balance.py

Use `--gpu mp` for an OpenMP-offload build, or drop the GPU flags on a CPU build. The plot is written to
`lumped_wall.png`.

## Limitations

One temperature per body is valid only while the Biot number is small. The geometry and mass are fixed (no recession),
the update is explicit, the body must be a non-moving circle, sphere or cylinder, and the chemistry
module is required even though no reaction occurs. The balance has been compared with first-order estimates, not an analytic
solution.

## Cooling in a cross flow, against the time constant of the fixed-wall Nusselt number

`examples/2D_ibm_cylinder_drag_nu` runs the same lumped body (`--thermal_bc 3 --rho_cs <J/m^3/K>`) in the Re 20 and 40
cross flow of that example, where `check_lumped_cooling.py` compares its decay with the time constant
`rho_s c_s D^2 / (4 Nu k_f)` implied by the Nusselt number of two fixed-wall twin runs. The results are on the
@ref validation_wall_thermal page.
