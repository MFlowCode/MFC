# 3D Canonical Pitch-Up Plate (validation against published DNS)

## Case Set Up

A rectangular flat plate of aspect ratio 4 pitches about its **leading edge** from 0 to 45 degrees. The motion follows
the smoothed linear ramp that the AIAA Fluid Dynamics Technical Committee's Low Reynolds Number Discussion Group adopted
as a canonical maneuver. The plate, half of whose span is simulated with a symmetry plane at the root and a free tip,
holds at 45 degrees after the ramp.

| Quantity | Value |
|---|---|
| Chord Reynolds number | 300 |
| Mach number | 0.2 |
| Reduced pitch rate `K = Omega c / 2 U` | pi/8 - the plate pitches over one chord of travel (case *C1*) |
| Eldredge smoothing `a` | 21 |
| Pivot | leading edge |

The pitch angle follows

```
alpha(t) = (Omega / 2a) log[ cosh(a(t - t1)) / cosh(a(t - t2)) ] + alpha_max / 2
```

which is Eq. (1) of Jantzen et al. (2014). Since the setting `patch_ib(1)%kin_model = 2` supplies this angle, the ramp
is set at run time from `kin_pitch_rate`, `kin_smooth`, `kin_theta0` and `kin_t0` and is not compiled into the case. As
a result, the same binary runs the whole `C1`/`C2`/`C4`/`C6` family, whose members differ only in pitch rate and
smoothing.

Because the plate is defined to extend 0.5 c past the symmetry plane, its root is a continuation of the wing and not a
no-slip face. Under an immersed boundary, which marks only cells inside the body, a plate ending exactly on the plane
would see fluid on the far side of its root.

## Numerics

Along with WENO5, HLLC and the Thornber low-Mach velocity correction (`mp_weno` off), the case uses characteristic
inflow and outflow with the generalized relaxation treatment. The immersed boundary uses fourth-order finite
differences. On the grid of 80 cells per chord, the section is 0.05 c thick and thus holds four cells across.

**The four-cell rule matters and is the reason for those numbers.** An immersed body, which reconstructs its interior
from the fluid outside, has no interior left when there are too few cells across it. A companion 2D study of this same
maneuver held the physical thickness fixed at 2.5 percent of chord and varied only the mesh. It found the lift through
the ramp 30 to 40 percent high at two cells across and converged by four cells. Two cells *appeared*
to agree better with the reference than four did, because two errors cancelled. Thus, do not tune this by the agreement.

## Validation

Reference: Jantzen, Taira, Granlund & Ol (2014), Fig. 10, AR 4 panel, curve C1, which comes from an immersed-boundary
projection DNS at the same Reynolds number with a plate of zero thickness.

**What agrees.** The pitch history matches the closed-form ramp to 1e-11. The lift reaches 76 percent
of the reference after the ramp. The residual is consistent with the 2D study, which found a converged offset of about 25 percent that
it attributes to the finite, square-edged section modelled here, in contrast to the reference's infinitely thin plate.

**What does not.** The streamwise force is wrong. A plate held at 45 degrees experiences a force essentially normal to
its surface, which implies that `C_D / C_L` should be about 1. The ratio has this value at the instant the rotation
stops and then collapses:

| time after ramp start | C_D / C_L |
|---|---|
| 1.0 (ramp end) | 1.04 |
| 2.0 | 0.11 |
| 4.0 | 0.10 |

A control-volume momentum balance on the saved fields is evaluated on grid planes away from the body, which makes it
independent of the immersed-boundary reconstruction. This balance gives `C_D = 1.04` where the volume integral reports
0.12, whereas the two agree on lift. For half this resolution, the reported drag is negative, which is impossible. This
was a defect in the force diagnostic for thin inclined plates, reported as issue #1849. The `C_D / C_L` ratio after the
ramp is a reproducer that needs no reference data at all.

Thus, **use this case to validate lift and kinematics. Do not take its drag at face value** from runs before #2162.
#1849 was closed when #2162 replaced the volume-integral IB force with the face-flux force, so the force path described here no longer exists; the numbers below were measured with the old force and have not been re-measured.

## Running

```bash
./mfc.sh run examples/3D_ibm_pitchup_plate/case.py -n 8 --gpu
```

The run of 34 M cells and 9 600 steps takes roughly 40 minutes on eight MI250X GCDs. The case sets
`ib_neighborhood_radius` explicitly because the plate spans more than one rank's subdomain at larger decompositions,
where leaving the radius automatic faults.

To run the rest of the family, change `K` and the matching smoothing `a` (21, 16, 11, 4 for C1, C2, C4, C6). No rebuild
is needed.

## References

Jantzen, R. T., Taira, K., Granlund, K. and Ol, M. V., "Vortex dynamics around pitching plates,"
*Physics of Fluids* **26**, 053606 (2014). doi:10.1063/1.4879035

Eldredge, J. D., Wang, C. and Ol, M. V., "A computational study of a canonical pitch-up, pitch-down wing
maneuver," AIAA Paper 2009-3687 (2009). doi:10.2514/6.2009-3687

Ol, M. V., Altman, A., Eldredge, J. D., Garmann, D. J. and Lian, Y., "Resume of the AIAA FDTC Low Reynolds
Number Discussion Group's canonical cases," AIAA Paper 2010-1085 (2010). doi:10.2514/6.2010-1085
