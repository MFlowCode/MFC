# 2D Blast Wave Through a Particle Half-Ring

A Mach 10 cylindrical blast wave, released from a high-pressure driver at the origin, hits a half-ring of 1612 magnesium particles (radius 50 um) in air. The case uses the Euler-Lagrange solid-particle solver (`particles_lagrange`) with two-way coupling, Osnes quasi-steady drag, pressure-gradient force and added mass.

`gen_particles.py` writes the particles (seeded random placement without overlaps, radius 11.05-12.65 mm) to `input/particles.dat`. `case.py` calls it when pre_process runs. Alternatively, run it yourself with `python3 gen_particles.py`.


## Result

Density-gradient schlieren |\f$\nabla \rho\f$|/\f$\rho\f$ with the particles (white) at t = 50 us.

<img src="result.png"/>
