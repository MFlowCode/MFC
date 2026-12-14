# 3D Flapping Flat Plate (prescribed immersed-boundary kinematics)

## Case Set Up

A rigid rectangular plate of aspect ratio 4 glides at a fixed incidence and then begins to flap. Roll is about
the streamwise axis through a hinge at the wing root. Pitch is about the body spanwise axis through the same
hinge and leads roll by a quarter cycle so that the wing feathers through stroke reversal. Half the span is
simulated with a symmetry plane at the root and a free tip.

| Quantity | Value |
|---|---|
| Chord Reynolds number | 1 000 |
| Mach number | 0.2 |
| Roll amplitude | 30 degrees |
| Pitch amplitude | 20 degrees, mean 5 degrees (the glide incidence) |
| Strouhal number | 0.3, on the peak-to-peak tip excursion |
| Onset | flapping ramps up over half a cycle after 2 convective times of glide |

The motion is set by `patch_ib(1)%kin_model = 1`, for which the body state is evaluated from the current time at
each Runge-Kutta stage instead of being integrated from analytic velocity expressions. Two consequences are
worth knowing. Because nothing about the motion is compiled in, one case-optimized binary serves every Strouhal
number and every ensemble member. Restarts also reproduce the trajectory exactly because nothing is integrated.

Note that the plate is defined to extend 0.5 c **past** the symmetry plane. Because an immersed boundary marks
only cells inside the body, a plate ending exactly on the plane would have fluid on the far side of its root.
The root would then be reconstructed as a no-slip face instead of the middle of a continuous wing.

## Numerics

The case uses WENO5 with the HLLC Riemann solver and the Thornber low-Mach velocity correction, with `mp_weno`
off because the flow is smooth and the monotonicity clipping only costs accuracy here. Inflow and outflow are
characteristic with the generalized relaxation treatment. The immersed boundary uses fourth-order finite
differences.

The section is deliberately set to four cells thick. An immersed body, which reconstructs its interior cells
from the fluid outside, has no real interior left with fewer than about four cells across. For a 2D pitching
plate, the lift through a ramp was 30 to 40 percent high at two cells and converged by four. Keep that ratio if
you change `dx`.

## Verifying it

Because the prescribed motion has a closed form, this case can be checked without any reference data. Read
`D/ib1_forces.dat`, which has one line per time step. Compare columns `ax, ay` (roll and pitch angles),
`xc, yc, zc` (centroid), `vx, vy, vz` (centroid velocity) and `wx, wy, wz` (lab-frame angular velocity) with

```
phi(t)   = A(tau) phi_0 sin(2 pi f tau),        tau = t - t_0
theta(t) = theta_m + A(tau) theta_0 sin(2 pi f tau + pi/2)
centroid = hinge + Rx(phi) Ry(theta) offset
omega    = phi' e_x + theta' Rx(phi) e_y
```

Here, `A` is the raised-cosine onset envelope. All of these quantities agree to round-off (1e-15) at every step.

The angular velocity, which is the interesting one, is **not** the vector of Euler-angle rates. For the rotation
composed as `R = Rx(phi) Ry(theta)`, the lab-frame angular velocity is `phi' e_x + theta' Rx(phi) e_y`. Because
the analytic-expression path advances the angles componentwise and then uses the same array as a vector, it
effectively uses `(phi', theta', 0)`, which is wrong once both angles are moving. The two vectors can be
distinguished by sampling the velocity carried by the body cells adjacent to the fluid and comparing it with the
rigid-body velocity. For roll angles near 30 degrees, this comparison gives 8e-13 with the correct vector and
4e-3 to 1e-1 with the Euler rates.

Because they need no reference either, two physical checks are worth running as well:

- During the glide, before flapping starts, the wing should carry the lift of a finite wing at its incidence.
  Lifting-line theory gives `C_L = 2 pi alpha / (1 + 2/AR)` = 0.37 at 5 degrees and AR 4. The case measures 0.33.
- Drag during the glide must be positive.

## A caution on the forces

The lift from `D/ib1_forces.dat` behaves sensibly here, but **the streamwise force on a thin inclined plate
was unreliable** (see issue #1849). Because #1849 was closed when #2162 replaced the volume-integral IB force
with the face-flux force, the force path described here no longer exists. The numbers below were measured with
the old force and have not been re-measured. The transverse component is unaffected. If you need drag or thrust
from a case like this one, cross-check it with a control-volume momentum balance instead of taking the volume
integral at face value.

## Running

```bash
./mfc.sh run examples/3D_ibm_flapping_plate/case.py -n 8 --gpu
```

The run has 0.48 M cells and 1 750 steps over three quarters of a flapping cycle, which is enough to see the
leading-edge and tip vortices form after onset, and to check the kinematics. Raise `t_end` for the approach to a
periodic state.

## References

Prescribed kinematics of this form, and the Strouhal range, follow the animal-cruise literature. The canonical
pitch-ramp companion case is `examples/3D_ibm_pitchup_plate`.
