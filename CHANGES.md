# Changes

## 0.10

- `install.sh`: installs for one user, with programs that are ready for Ubuntu 24.04 on
  x86-64 and ARM, and compiles elsewhere. `Dockerfile` for Mac and other systems.
- `boltzmannRun` (`app/`): from a named shape, an STL file or a plane line and a few numbers to
  mesh, velocity grid, run, loads and pictures.
- `boltzmannStudio` (`app/`): the same from a page in the browser, served on the own computer.
- Tutorials: they run with the OpenFOAM packages of Ubuntu and Debian. `decomposeParDict` no
  longer needs the scotch library, and the shell functions for `Allrun` and `Allclean`, which
  those packages lack, come along in `tools/openfoam` (from OpenFOAM v1912).
- New tutorial `cavityCube`: the lid-driven cavity in three dimensions.
- The solver and its numbers are those of 0.9.

## 0.9

- `oneSidedFluxes corrected` acts on the jump of f at a wall only, for walls in any
  direction, and is the default (`VelocityJumps.H`). In 0.8 it changed the velocities of
  the nodes next to zero, for walls normal to an axis, and lowered the pressure of a
  cold smooth gas. Couette, Fourier and the tilted duct of `twoKernels` have
  `oneSidedFluxes plain` to repeat the numbers of HS 0.7.
- `HardSphere`: stress and heat flux of the scattered molecules are those that hard
  spheres give for the same f (`exactMoments`), whatever the number of modes. In a cold
  beam that relaxes in a warm gas, the difference of the temperatures along and across
  the beam was 10 % off before, 0.6 % now.
- `HardSphere`: collisions with a beam narrower than the spacing of the nodes come from
  plane integrals (`addBeamGain`). The wider stand-in for the beam and its entry
  `proxyWidth` are gone.
- `HardSphere`: the negative half of the ripples of a gain is taken from its neighbours
  (`fillNegative`). Cut off without that, it left a source of fast molecules, which
  carried up to a quarter too much heat to the cold plate of case C.
- `HardSphere`: a cell whose treatment changed more than four times between runs with
  and without a separate beam keeps the beam (`collisionRecord::switches`). In case F a
  mirror pair of cells had gone back and forth without end.
- `tests/freePlate.py` turns the plate against the nodes; `tests/Alltest` has a limit
  for its errors.
- `twoKernels/plateB`: lattice of 12^3 instead of 9^3 nodes.

## 0.8

- One program out of boltzmannFoam 0.3 (fast spectral method) and boltzmannFoam HS 0.7
  (Carleman form): `CarlemanHardSphere`, `velocityGrid { type lattice; }`,
  `scheme limitedLinear`, oblique specular walls, audit of the residual, balance of mass,
  tables of the loads, `tools/fromKineticProperties.py`.
- Moments of the gas on a wall count the nodes close to the plane of the jump with
  their part on each side: smooth velocity slip and temperature jump on curved walls.
