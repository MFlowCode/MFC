@page validation Validation

These pages record what MFC has been checked against: exact solutions, reference data and conservation laws.
Each page covers one family of checks and gives its status, the code version, the setup, the reference, the measured values with signed errors, and the limits.
Every family has an example in `examples/` (with a checker script and a README) whose small version runs in the test suite (`./mfc.sh test`).

Status words: **validated** (agrees with the reference within the stated error), **partially validated** (agrees where measured; a regime or quantity is open), **open discrepancy** (disagrees, cause known or not), **comparison only** (reference data are qualitative).
Errors are (MFC - reference)/reference.

- @subpage validation-gas-dynamics
- @subpage validation-ib-particles
- @subpage validation-chemistry-transport
- @subpage validation-multiphase
- @subpage validation-other-physics
- @subpage validation-low-mach

To add a family, see [How to Add a Validation Family](@ref how-to-add-a-validation-family).
