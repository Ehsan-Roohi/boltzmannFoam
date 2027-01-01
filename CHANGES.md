# Changes

## 0.16.2

The layers of thin cells at a cold wall grow more slowly from the wall outwards, and they reach sharp edges, in the
plane meshes of `boltzmannRun` and `boltzmannStudio`. The solver, its library and the meshes of bodies in space are
those of 0.16.1. See the [checks and limits](docs/release-0162.md).

- With the qualities normal and fine each layer is 1.3 times as thick as the one below it. Until now it was 1.6 times.
  There are up to 23 and 25 of them, and up to a tenth more cells.
- Circular cylinder of 0.3048 m at Mach 10 (argon, wall at 500 K, quality normal, Shakhov model): error of the heat flux
  at the stagnation point, against the same model on meshes that follow the wall and the shock.

  | Kn | 0.16.0 | 0.16.1 | 0.16.2 | cells of one half |
  |---|---|---|---|---|
  | 0.05 | +1.9 % | +1.2 % | +0.4 % | 2819 |
  | 0.01 | +10.8 % | +3.0 % | +0.1 % | 5370 |
  | 0.002 | +48.7 % | +3.5 % | +0.2 % | 5234 |

  The full collision integral gives +0.2 % at Kn 0.01 and +0.1 % at Kn 0.002, where 0.16.1 gave +3.0 and +3.7 %.
- The notes of 0.16.1 put its last 3 % down to the shock, which these meshes do not follow. That was wrong. With half the
  cell size and a growth of 1.6 the error is still 2.9 % at Kn 0.01, and with a growth of 1.3 on the usual cells 0.1 %.
- The layers now go up to sharp edges, and around the corners of a square also with the quality fast. The mesh generator
  used to take them away there. Wedge of 10 degrees half angle in the same gas, against meshes that follow the wall:
  the heat to the body is 4 % too high at Kn 0.01 and 8 % at Kn 0.002, where it was 6 and 26 %, and the drag 3 and 4 %,
  where it was 5 and 14 %. The quality fine gives 1 and 7 % for the heat and 1 and 4 % for the drag. What is behind the
  rest at Kn 0.002 is not known yet.
- Square cylinder at Kn 0.002: the heat to the body is 22.4 kW per metre with the quality normal and 21.0 kW with fine.
  0.16.1 gave 23.9 and 22.3 kW. So normal is still 7 % above fine on this body.
- `tests/wallLayers.py` checks the growth of the layers and the meshes of all plane bodies.

## 0.16.1

Thinner cells at cold walls in the plane meshes of `boltzmannRun` and `boltzmannStudio`, and a solver that no longer
stops where a cell empties at the start. Meshes of bodies in space are those of 0.16.0. See the
[checks and limits](docs/release-0161.md).

- Up to 6, 13 and 14 layers of thin cells at a cold wall with the qualities fast, normal and fine, in place of
  3, 4 and 5. With normal and fine the first cell is then at most two mean free paths of the gas in front of a
  blunt nose thick. Where the old number of layers was enough, the mesh is the same as before.
- Circular cylinder of 0.3048 m at Mach 10 (argon, wall at 500 K, quality normal): error of the heat flux at the
  stagnation point, against the same collision term on meshes that follow the wall and the shock.

  | Kn | first cell, 0.16.0 | 0.16.1 | Shakhov, 0.16.0 | 0.16.1 | full integral, 0.16.0 | 0.16.1 | cells of one half |
  |---|---|---|---|---|---|---|---|
  | 0.25 | 1.6 mm | 1.6 mm | +0.3 % | +0.3 % | | | 904 |
  | 0.05 | 0.98 mm | 0.38 mm | +1.9 % | +1.2 % | not run | +1.0 % | 2623 |
  | 0.01 | 0.98 mm | 0.059 mm | +10.8 % | +3.0 % | +10.6 % | +3.0 % | 5076 |
  | 0.002 | 0.98 mm | 0.014 mm | +48.7 % | +3.5 % | not run | +3.7 % | 4793 |

- The layers go around sharp corners. With that many layers the limits on the mesh quality took them away at the
  corners of a square, and then one more from each face to the next. Meshes with more than five layers have wider
  limits. Square cylinder in the same gas, Shakhov model, heat to the body against meshes with 1.7 and 1.6 times smaller
  cells: 2.5 % too high at Kn 0.01 and 4 % at Kn 0.002. It was 10.5 and 36 %.
- A body with a sharp corner at a blunt front, such as the square, has at most ten layers. With cells that are
  longer and thinner than that the one at the corner did not come to rest at Kn 0.002.
- The solver goes on where a cell loses nearly all its gas in one step at the start, as behind the flat back of a body.
  The small values below zero that one update lets through outweighed what was left there, the temperature came out
  negative, and the run stopped. They are dropped now in such a cell. 0.16.0 stopped this way too, for instance with
  `boltzmannRun square --mach 10 --kn 0.003 --wall 500 --quality normal --method Shakhov --velocity-refinement 0.5`.
  A run that did not stop gives the same numbers as before. `tests/emptyCell.py`, now part of `tests/Alltest`, fails without it.
- `tests/wallLayers.py` checks the plan for all plane bodies and the meshes of the cylinder and the square.
- The note in the summary of a run now quotes errors that were measured with the thickness it prints.

## 0.16.0

- Ship 21 finite-volume transport choices for Ubuntu 24.04 on x86-64, AVX2/FMA and ARM64.
  Sixteen experimental reconstructions require nearly uniform interior lines in steady flows.
  The default remains van Albada.
- Compare four [hard-sphere settings](docs/hard-sphere-016.md). Set velocity refinement
  and a steady tolerance in Studio or on the command line. Macroscopic acceleration is unchanged.
- Add a separate [one-dimensional modal DG solver](docs/dg.md) with P0 through P3,
  a discrete elastic lattice, a shock tube, a periodic wave and CSV output.
- See the [release checks and limitations](docs/release-016.md).

## 0.15.1

The native CPU solver now supports three more elastic collision laws. The command line, Studio
and OpenFOAM dictionaries accept VariableSoftSphere, GeneralizedSoftSphere and LennardJones.
See [collision parameters and examples](docs/collision-models.md) and [the validation notes](docs/release-0151.md).

The startup diagnostic caps the perturbation so the trial distribution stays positive in the tails.
The physical time step and acceptance thresholds are unchanged. Rebuild the native library and the
applications together if compiling from source. The Ubuntu installer checks for version 0.15.1.

## 0.15

Four corrections of the native solver, each with a check in `tests/Alltest` that fails without it: planes of symmetry, a gas at
rest that is read from a file, corners in layers of stretched cells, and flows that take a long way to the steady state. The
installer brings programs with all four. What the build checks and what stays open is in
[the notes on this version](docs/release-015.md).

### Planes of symmetry

- Behind every face of a plane of symmetry now lies the mirror image of the cell in front of it, f with the velocity normal to the
  plane reversed. The image takes part in the gradient and in the limiter like a cell of the other half of the gas. Until now the face
  value of the molecules that arrive at such a plane was extrapolated from one side, while every other face has a cell on both.
  Total loads hardly notice it, the stagnation point does. Cylinder at Mach 10 and Kn 0.01, Shakhov model, 60 x 64 cells for one
  half: heat to the wall face next to the plane 4.1 % too low and to the second one 0.8 % too high against the whole circle without a
  plane; with the images both differ by less than 0.05 %.
- This holds for planes normal to an axis whose nodes map onto each other and for the schemes with gradients (`vanAlbada`, `vanLeer`,
  `linearUpwind`). `imageCells no` in `solution` gives the scheme as it was. A run needs the memory of one more layer of cells at these planes.
- Loads of the Mach 10 cylinder of Lofthouse (argon, VHS, full integral) on meshes that start with one mean free path of the gas at the
  wall, against DSMC with SPARTA:

  | Kn | cells of one half | first cell | drag | stagnation heat flux |
  |---|---|---|---|---|
  | 0.25 | 2376 | 0.7 mm | 0.0 % | -0.4 % |
  | 0.05 | 3360 | 0.15 mm | +0.4 % | -0.4 % |
  | 0.01 | 4352 | 0.055 mm | +1.2 % | +0.1 % |
  | 0.002 | 5120 | 0.012 mm | +1.1 % | +1.0 % |

- The mesh of `boltzmannRun` does not follow the gas at the wall that far. With quality `normal` its first cell is 1 mm thick at each of
  these Knudsen numbers. At Kn 0.01 and 0.002 that gave 7 and 38 % too much heat at the stagnation point in 0.14, and gives 11 and
  49 % now that the face value at the plane of symmetry no longer lowers it. The summary of a run now
  names the thickness of the first cell in mean free paths of the gas in front of a blunt nose.

### A gas at rest that is read from a file

- A gas at rest that starts from a file of `boltzmannInitialise` starts right. The momentum of such a gas is not zero but the rounding of
  zero; it moved the centre of the velocity grid in its last digits, the order of nodes with equal components changed, and the values of the
  file went to other nodes. Case A of `scanlon2010` started from 378 K in place of 273 K. Whether it happened depended on the rounding
  of a build: the packaged programs of 0.12.1 and 0.14 both did it, the build of the published run of case A (`results/logs-0.12.1`)
  did not. A gas that moves, or a uniform start, was not touched by this.

### Corners in layers of stretched cells

- At a corner of the wall the layers of cells next to it bend, and the next cell of a layer lies off the straight line through the
  last two. The gradient took that for a change of f along the layer. At the end of the ramp in the tutorial `rampMach3.2`
  (10 degrees, cells of 33 mm x 2 mm at the wall) the heat to the last cell before the corner was 11 % too high, and so was the
  shear stress behind it. Where layers of stretched cells bend at a corner, the upwind difference of `vanAlbada` and `vanLeer` now
  comes from the cell behind on the same layer. `cornerLayers no` in `solution` gives the scheme as it was.
- Errors on the two faces at the corner, the one before it and the one behind it, in %. Reference: cells of 1 mm there, averaged over
  the same faces; Shakhov model, 0.5 Pa.

  | cells at the corner | | heat | shear stress | normal stress |
  |---|---|---|---|---|
  | 33 mm x 2 mm | before the change | +11.4, +2.0 | +6.9, +11.1 | +2.0, -3.1 |
  | | now | +7.3, -1.6 | -0.9, +5.8 | +2.5, -2.8 |
  | 26 mm x 0.5 mm | before the change | +9.3, -0.5 | +6.4, +10.3 | +2.4, -2.5 |
  | | now | +4.9, -4.4 | -0.9, +4.7 | +3.0, -2.2 |
  | 3.5 mm x 0.5 mm | before the change | +3.4, +0.2 | +3.4, +4.9 | +0.8, -0.9 |
  | | now | +1.5, -1.9 | +0.1, +1.7 | +0.9, -0.9 |

  What is left is the turn of the flow itself within one cell. Loads next to a corner need short cells on both sides of it.
- Nothing else changes. The log tells how many sides of faces take the new difference (`Corners of stretched layers`), and without any
  the scheme is the old one. For the cylinders of case D at Kn 0.01 and 0.25, the sphere, the plates of case B and at Mach 20 and
  the cavity every file that the solver writes is the same to the last byte (Shakhov model).
- The loads agree within 2e-5 on one and on two processes, with the cut between them at the corner or beside it. Twenty time steps from
  the steady solution move the loads by 0.3 % at most, as they do without the change, with and without `positiveTimeStep`.
  `tests/Alltest` checks the corner of the ramp; without the change that check fails.

### Flows that take a long way to the steady state

- The macroscopic acceleration starts with short steps and finds their length by itself. A new entry
  `macroCFLStart` (10) of `solution` is the CFL number of the first step. A step that asks for more than a cell may take
  (30 % of density and temperature, half a thermal speed) is computed again with a smaller number, and after one that asks
  for less than half of it the number grows by a half, up to `macroCFL` (1000, as before). The log and a new last column of
  `iterations.csv` show the number. With `macroCFLStart 1000` the steps and the rules below are those of 0.14.
- The acceleration is not given up while more than 1 % of the gas that enters does not leave. Such a flow is still on its
  way. If it swings meanwhile the longest step is shortened, and only if it still swings with the shortest the acceleration ends.
- In that time the full integral does not start either because the change has stopped falling or after `surrogateStart` steps.
- A run ends only with the acceleration at its full step, because short steps make small changes too.
- Case for this: a channel that is contracted by 1.7 at Mach 3.23 and 0.5 Pa (A. Divazi, `ramp-0.5pa-fine`), new tutorial
  `rampMach3.2`. It chokes, and the shock runs up to the inlet. With the default settings of 0.14 the change in a step grew
  to 19 at step 30, inflow and outflow differed by up to 51 %, the acceleration was given up, and the fields were still patchy
  at step 100. Now it converges in 235 steps; by hand (`macroCFL` 10, then 30) it had taken 609. With the full integral for
  variable hard spheres it takes 251 steps from the same start; the first full evaluation is step 228. A coarser version
  is among the tests.
- Steps to convergence of other flows, 0.14 and now, with the Shakhov model: flat plate (case B, coarser) 22 and 22, lid-driven cavity 21
  and 21. Two flows do not come to rest under the acceleration, and it is given up at some step: free-standing shock 59 and 115,
  plate at Mach 20 (coarser) 70 and 121; their tutorials use `acceleration none`. The loads agree to 0.01 %.

## 0.14

- Integrated [Bijan Goshayeshi's three contributions](https://github.com/BijanGithub/boltzmannFoam/tree/f6ee25b) while preserving their original Git authorship.
- Added stored-moment and positivity checks, failure handling for coupled sweeps and a 0.5 relaxation default for limited fluxes only.
- Added time-zero diagnostics, multidimensional tests and the steady launcher options described in [the guide](docs/conservation-014.md).
- Added [grid-check](docs/grid-check.md) for comparisons of D1, wedge and X-38 runs. It rejects incomplete runs and mixed grid changes.
- Rebuilt the OpenFOAM v1912 library and programs for Ubuntu 24.04 on x86-64, AVX2/FMA and ARM64. The installer checks the release marker and SHA-256 hashes.
- The optional CUDA D1 implementation is unchanged from v0.13. See the [tested configurations and limitations](docs/release-014.md).

## 0.13

- Added the optional `boltzmannRun cavity-d1` CUDA application for the square hard-sphere
  cavity. It uses a spherical velocity rule, characteristic transport, a conservative gain
  correction and a two-history iteration in double precision.
- Added CPU verification of stored fields, a display mesh for ParaView, physical wall fluxes
  and a restart option. See [D1 inputs, tests and limitations](docs/cavity-d1.md).
- Preserved the native solver and Ubuntu binaries from v0.12.1. The Python field reader
  now closes mesh and field streams as soon as it has read them.

## After v0.12.1: results and texts, the program is the same

- The six cases of Scanlon et al. have been repeated with 0.12.1: tables in `README.md`; settings, histories, wall
  sums and complete logs in `results/logs-0.12.1`. The heat of case C is 4.1 % from DSMC (12.0 % before), of case D
  at Kn 0.01 4.8 % (6.0 %), of the side in case F 2.6 % (3.6 %). Case D at Kn 0.01 needed a second start, see
  `README.md`.
- Three flows over curved walls with the released source against 0.12.1 before the limit on grazing velocities: the
  same loads within 0.05 % (`results/logs-0.12.1/limiter.csv`).
- `x38Vehicle`: the authors of arXiv:2310.05182 are W. Long, Y. Wei and K. Xu; other names stood there.

## 0.12.1

### Transport and convergence checks

- Corrected one-sided fluxes now limit grazing first-node jumps and transfer the missing
  leading flux to the next node up to its remaining capacity. The limiter can change local
  quadrature accuracy. See [the wedge checks](docs/wedge-verification.md).
- With `refreshStalledCells`, cells that fail the full residual check get freshly computed
  collisions until the next check. In these cells HS and VHS use the finest configured
  spectral level without a beam split or equilibrium shortcut at later full evaluations
  in that run. A nonfinite residual stops the run.
- The Ubuntu build compiles all three programs and the library together in double precision.
  The Mach 10 wedge verification used a separate OpenFOAM v2512 source build.

### Collision operator and diagnostics

- The collision update corrects the sums for mass, the three components of momentum
  and energy in each cell. In 0.12 the lower bound on loss frequency could leave a
  part of the correction unapplied. The gain now takes the remainder. In a Mach 10
  Shakhov wedge test at Kn = 0.25, 5% of cells reached this bound. The change in
  integrated drag was 0.04%, and the heat change rounded to 0.00%. See
  [the derivation and measurements](docs/conservation.md).
- Steps between two full evaluations end with the same correction, always. It used to be left out
  where the defect was below 1e-6, and the log did not show it. Codex found the same by tracing every
  collision call of a wedge.
- `HardSphere`, `VariableHardSphere`: `exactMoments` also sets the fourth moment of the scattered
  molecules, sum f |C|^4, to what even scattering of all pairs gives. On coarse velocity nodes the
  spectral operator lets it relax too slowly: at 54 % of the right rate for a spacing of 0.88 sqrt(R T), at
  89 % for 0.71 and at 99 % for 0.57; now within 0.3 %. No more transforms are needed for it. Drag of
  wedge and cylinder at Mach 10 against DSMC: -0.1 and 0.0 % instead of -0.7 and -0.1 %.
- `Shakhov`: new entry `keepFluxes`, off by default. The gain of this model is negative for some molecules
  and is cut off there; at a heat flux of p sqrt(R T) it has lost 12 % of its heat flux, at twice that 26 %. With
  the entry the parameters of the formula are chosen so that the positive gain has the thirteen moments
  of the model. Wedge at Mach 10: drag +2.3 % instead of +3.1 %, heat +3.2 % instead of +4.0 %, in the same
  time. The question came from Codex: do five moments, once they are kept, spoil the next ones?
- Defects that are no more than the rounding of the transforms are left where they are, in the tail of
  f, and not made good in the bulk of the gas. In single precision the audit of a steady run ends at
  5e-6 at the lowest (`auditTolerance`); its rounding is 1e-6 to 3e-6.
- The log has the five sums of every step before and after the correction ("Defect of the
  invariants"), counts the cells in which the loss frequency is at its limit, and says so if a
  correction should fail. At the end of a steady run it gives the sums over all boundaries of mass,
  force and energy.
- Steady runs with a full integral: a cell that each evaluation throws to the other side, and that the cheap
  steps in between take back, no longer goes on like that for ever. It takes a mean of the new gain and the last
  one, with a share that follows from how much of the last change came back (`gainDamping`, default yes). A
  coarse wedge at Mach 10, one cell of which went to and fro by 0.4 % of its pressure without end, now converges.
- Three options for steady runs, off by default. They come from the branch that Codex has tested on the Unity
  cluster, with the same names, so that its cases run with this version:
  `steadyFluxTolerance` (`boltzmannRun --conservative`) lets a run end only when the sums of mass, momentum and
  energy over all boundaries are closed; `positiveDistribution` (`--positive`) keeps f from falling below zero at
  every node, with the same mass, momentum and energy; `refreshStalledCells` (`--refresh-stalled`) evaluates the
  full integral in every step, and takes shorter steps, in cells that do not come to rest. The entries
  `enforceFiveMoments` and `fiveMomentSummary` of that branch are not needed: the collisions keep the five sums
  in any case.
- `boltzmannRun`: the summary says how well mass, momentum and energy are kept, and `loads.json` tells a
  converged run (`converged`) from one that ended because the loads stood still (`loadsSteady`).
- Compiles with OpenFOAM after v2412, which needs C++17 (`BOLTZMANN_STD`), as found by Codex with v2512.
- Steady runs with a full integral: the start with the relaxation model also ends when it gets no further. A
  single cell that did not come to rest used to hold it up for all 80 steps.
- New case `x38Vehicle`: argon over an X-38 like body, after Li et al. (2021), against their DSMC.
- `tests/conservation.py`: gas in a periodic box, all models and all ways through the collisions, limits
  for each of the five moments. `tests/testFastSpectral.C` looks at the five moments one by one.

## 0.12

- New collision model `VariableHardSphere`: the full Boltzmann integral for molecules whose
  viscosity goes with a power of the temperature, with the names of dsmcFoam (`omega`, `diameter`,
  `VariableHardSphereCoeffs { Tref }`). Until now only the relaxation models could have another
  viscosity than hard spheres. Wedge at Mach 10 and Kn 0.25 against a DSMC with the same
  molecule: drag -0.7 %, heat 0.0 %; Shakhov with the same viscosity +3.1 and +4.0 %. Cylinder:
  -0.1 and +0.5 %; Shakhov +1.1 and +1.5 %.
- Sharp edges. The gradient in a cell next to a wall used the foot of the normal from the
  centre of the cell in place of the centre of the wall face, as `leastSquares` of OpenFOAM
  does. The two differ where layers of cells run out at a sharp edge: the value extrapolated
  to the wall then turned the gradient, and the gradient that value. At the tip of a wedge of
  10 degrees half angle (Mach 10, Kn 0.25) the first wall cell got 16 % too much heat, the
  second 8 % too little, and the run took 96 steps. Now they lie on one smooth curve and it
  takes 22. Drag and heat of the whole body change by less than 0.1 % (`docs/wedge_tip.md`).
- What the walls and openings let out no longer enters the gradient that it was
  extrapolated with.
- A cell whose state swings to and fro from step to step without coming to rest takes a
  smaller part of its changes (`cellDamping`, default yes). On two meshes of the wedge with small
  cells at the tip the run does not end within 200 steps without it, and in 25 with it.
- Relaxation models and free molecules store no gain and loss terms: these are formed for the
  velocities that are being moved, in blocks of 512 (`blockNodes`). About 6 bytes for each cell
  and node instead of 13 to 16, and a step is some 10 % shorter. Three-dimensional runs use 24
  groups of directions (`refineBins`).
- `boltzmannRun`: `--omega`, `--diameter` and `--tref` set the viscosity of variable hard
  spheres for the relaxation models; `--start` takes the state of an earlier run, on another
  mesh or in a similar flow; cells at sharp leading edges are halved twice more in plane flows
  and once more in three dimensions.
- `boltzmannRun`: the points of the wall are moved exactly onto the body after snappyHexMesh,
  which leaves them beside it by up to a fiftieth of a cell. Single faces were tilted by several
  degrees, and pressure, shear stress and heat flux went up and down from face to face.
- `boltzmannRun --accuracy 1` repeats a run on finer and finer meshes, each started from the last
  one, until the numerical error of drag, lift and heat is below 1 %, and prints them with that error.
- `boltzmannRun`: where only half of a body is computed, the force across the plane of
  symmetry no longer has to stand still before the run ends; the other half takes it away.
- `boltzmannInitialise` keeps one distribution function instead of one for each cell. Before, it
  needed as much memory as the solver, on one processor, and stopped above 2^31 unknowns.
- The sources compile with OpenFOAM v2412 as well.
- New tutorial `orionCapsule`: capsule at Mach 8 and Knudsen number 0.00275.

## 0.11

- New inflow model `SubsonicPressure`: openings with a given pressure, and a temperature
  where gas is let in, for flows driven by a pressure difference (`SubsonicPressure.H`).
- The acceleration of the steady iteration is given up when the change in a step has not
  fallen by a fifth for 25 steps (`accelerationPatience`). It kept the edge of the shock
  layer of a plate at Mach 20 in motion without end.
- `HardSphere`: between two evaluations the collisions inside a cold beam are kept apart
  from the others when the last gain is brought up to date, and the rest gets its mass,
  momentum and energy back by a factor instead of an amount that is added (`matchGain`).
  Before, amounts had to be cut off at zero where the gain is small. In a stream much
  colder than the spacing of the nodes that did not converge, single cells of the stream
  jumped, and drag and heat of a plate at Mach 20 swung by 7 % before they settled. In
  the converged solution this step adds nothing, before and now.
- The weight that restores the collision invariants is never narrower than the nodes can
  resolve (`BinaryCollisionModel::wide`).
- `boltzmannRun`: the velocity nodes are never further apart than two thermal speeds of the
  free stream. For streams of a few kelvin, as in hypersonic wind tunnels, the spacing
  followed the warm wall alone; too many molecules drifted sideways to the body and the run
  could end with a negative temperature.
- Tutorials `white2018`: the cases of the dsmcFoam+ paper.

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
