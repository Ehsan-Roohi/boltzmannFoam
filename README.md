# boltzmannFoam

Rarefied gas flow around bodies of any shape, from the Boltzmann equation itself, on an ordinary computer.

![The page boltzmannStudio with a satellite at Mach 3.8](docs/boltzmannStudio.png)

boltzmannFoam is a deterministic solver of the Boltzmann equation for a single monatomic gas
on arbitrary three-dimensional OpenFOAM meshes. It is organised like dsmcFoam: a case gives the geometry and
the mesh, the patch types, the molecule and the free stream, and the solver returns the same
fields. Instead of simulated molecules it solves for the velocity distribution function in every
cell, so there is no statistical noise and nothing to average. The native OpenFOAM solver runs on the CPU.

**Version 0.16.2.** Developed by Ehsan Roohi, University of Massachusetts Amherst,
with the AI assistants Claude and Codex. Bijan Goshayeshi contributed the initial-moment fit,
the steady jump-flux limiter and the positive time-step algorithm.

The native solver now offers **ten collision choices**. The new models are Variable Soft Sphere
(VSS), Generalized Soft Sphere (GSS) for nonpolar gases and classical Lennard–Jones 12–6.
Choose a model in boltzmannStudio, with the command line or in an OpenFOAM case.
The [model guide](docs/collision-models.md) explains the parameters and gives three argon examples.
Version 0.16.0 brought **21 finite-volume transport choices** in all three CPU packages.
Its [release notes](docs/release-016.md) cover the new hard-sphere diagnostics
and a separate [one-dimensional DG solver](docs/dg.md) for shock tubes and waves.

Versions 0.16.1 and 0.16.2 give the plane meshes of boltzmannRun and boltzmannStudio thin cells at cold walls.
The heat flux to a cylinder at Mach 10 and Kn 0.01 is now right within half a per cent. It was 11 % too high.
[What changed and what stays open](docs/release-0162.md).

Version 0.15 improved the heat flux on symmetry planes and the loads near wall corners.
Choked flows converge with the default settings, and a gas at rest starts from a file. What changed
and by how much is in [CHANGES.md](CHANGES.md).

[Compare cavity accuracy and timing with the Perspective](https://ehsan-roohi.github.io/Boltzmann-SI/boltzmannFoam/results-0.14/#perspective)
or [inspect grid sensitivity for the wedge, cavity and X-38](https://ehsan-roohi.github.io/Boltzmann-SI/boltzmannFoam/results-0.14/).
The [grid-check command](docs/grid-check.md) checks convergence and reports changes in
local profiles separately from changes in total loads.

[Read the conservation guide](docs/conservation-014.md) for setup, acceptance tests and limitations.
These options apply to the native OpenFOAM solver and are off by default.

**Optional CUDA benchmark** — [D1 lid-driven cavity](docs/cavity-d1.md). The optional command
`boltzmannRun cavity-d1` solves a fixed two-dimensional hard-sphere benchmark on an NVIDIA GPU.
You can also [download the computed fields](https://github.com/Ehsan-Roohi/boltzmannFoam/releases/tag/v0.13)
and check them on a CPU. The D1 CUDA implementation is unchanged from v0.13.

See [the wedge checks](docs/wedge-verification.md) for the inputs, acceptance criteria and limits.

Read the [conservation analysis](docs/conservation.md) and the
[validation results and data](https://ehsan-roohi.github.io/Boltzmann-SI/boltzmannFoam/results-0.12.1/).
The X-38 results are preliminary. The fine 2 mm mesh at Kn = 2.75 has shown
large local changes in a stricter convergence study. Grid independence remains open.

## Start

On Ubuntu 24.04 or WSL with Ubuntu 24.04, extract the
[release ZIP](https://github.com/Ehsan-Roohi/boltzmannFoam/archive/refs/tags/v0.16.2.zip).
Run these commands from the extracted directory. A separate prefix keeps your previous installation.

```sh
bash install.sh --prefix "$HOME/boltzmannFoam-0162"
export PATH="$HOME/boltzmannFoam-0162/bin-links:$PATH"
boltzmannRun --version
boltzmannRun grid-check --help
boltzmannStudio
```

The version command prints `0.16.2`. The installer selects and verifies the x86-64 generic,
AVX2/FMA or ARM64 build for OpenFOAM v1912. Each has all 21 choices. Pass `--compile`
to rebuild from source. See the [installation guide](LAPTOP.md) for more platforms.

### Extended spatial transport (experimental)

```sh
boltzmannRun cylinder --method Shakhov --mach 1.5 --kn 1 --quality fast --cores 1 --scheme TENO7 --case cylinder_teno7
```

Open **Quality → Spatial transport**. The extra steady-flow choices are
`eno2`, `minmod`, `superbee`, `MC`, `THINCBVD`, `CWENO3`, `CWENO5`,
`WENO3JS`, `WENO3Z`, `WENO5JS`, `WENO5Z`, `WENO7JS`, `TENO3`, `TENO5`,
`TENO6` and `TENO7`. Names are case insensitive in boltzmannRun. The solver
dictionary uses the exact spellings above. TENO3 and TENO7 use inverse
smoothness cutoff weights. TENO5 uses the difference of the outer indicators.
TENO6 uses the signed full six-cell indicator and a four-candidate stencil.

These are scalar reconstructions per discrete velocity. They use uniform
coefficients on eligible interior lines. The launcher mesh can be slightly
distorted even in the far field. The relative geometry tolerance is 0.005
for cell spacing, face centring, orthogonality and volumes. For a stricter
selection set `lineTolerance 1e-6;` in `solution`. On perturbed lines these
coefficients are an approximation with no formal high-order guarantee.
TENO7 needs seven cell means per direction, eight cells for the two directions
together. Check the **Extended transport** line in `log.boltzmannFoam` for the
number of qualifying faces. At other faces the solver follows the van Albada
path, including its existing boundary treatment. Processor boundaries can
change coverage. Start with one core. With no usable line the run stops.
The steady startup defaults to ten upwind steps. Time-dependent runs and
`--limited-fluxes` are excluded from these experimental options.

Each face uses one shared flux. A negative or non-finite reconstructed value
falls back to a nonnegative donor value. This check alone does not guarantee
positive cell averages. The nominal order concerns smooth interpolation on
uniform stencils. Check grid refinement and velocity resolution for each case.

### Hard-sphere convergence and DG

Use `--hs-mode` to compare adaptive and direct collision evaluation with or without beam detection.
The default is still `standard`. See the [fixed-mesh study](docs/hard-sphere-016.md)
before using unsplit diagnostics. Studio offers the same settings under **Quality**.

For an independent kinetic DG experiment, open **Open 1D DG experiments** in Studio or run

```sh
boltzmannRun dg shock-tube --degree 2 --cells 32 --nodes 5 --time 0.04 --case tube-dg
```

This [DG solver](docs/dg.md) uses a discrete elastic collision model in one spatial dimension.
The 3D OpenFOAM solver uses finite volumes.

### Standard launcher

In the same shell, try the following commands.

```sh
boltzmannStudio         # a page in the browser: body, Mach and Knudsen number, method, Run
boltzmannRun cylinder --mach 10 --kn 0.25 --wall 500
boltzmannRun mybody.stl --unit mm --mach 8 --kn 0.1
```

Open **boltzmannStudio → Quality → Spatial
transport**. Choose **Second order
(van Albada)** for less numerical diffusion in smooth flow, or **First order
(upwind)** for a comparison. The default remains van Albada. The transport
choice applies independently of the Fast, Normal and Fine grid presets.
The same selector also offers `vanLeer`, `limitedLinear` and `linearUpwind`.
Linear upwind needs care near sharp gradients. Check for overshoots.
To compare on the same grid, use separate case directories.

```sh
boltzmannRun cylinder --scheme vanAlbada --case cylinder_second
boltzmannRun cylinder --scheme upwind --case cylinder_first
```

In an existing OpenFOAM case, set `scheme vanAlbada;` or `scheme upwind;`
inside the existing `solution` block of `constant/boltzmannProperties`.
The steady solver can start with upwind steps before switching to the
selected reconstruction. Check sensitivity to mesh and velocity resolution
before assigning an error to a result.

To try Docker, run these commands in the extracted directory with the Dockerfile.

```sh
docker build -t boltzmannfoam .
docker run --rm -p 127.0.0.1:8765:8765 -v "$HOME/boltzmannRuns:/root/boltzmannRuns" boltzmannfoam
```

and open <http://localhost:8765>.

[LAPTOP.md](LAPTOP.md) has every step, says what has been tried and what not, and how good the
automatic grids are. Ten methods can be chosen for the same body.

| `BinaryCollisionModel` | collisions |
|---|---|
| `HardSphere` | full Boltzmann integral, fast spectral method |
| `VariableHardSphere` | the same for a viscosity that goes with a power of the temperature, as most DSMC programs have it |
| `VariableSoftSphere` | VSS with a scattering exponent and a power-law total cross section |
| `GeneralizedSoftSphere` | nonpolar Fan GSS with two energy powers |
| `LennardJones` | classical scattering from the 12–6 potential at finite impact cutoff |
| `CarlemanHardSphere` | full Boltzmann integral, pairs of discrete velocities |
| `Shakhov`, `EllipsoidalBGK`, `BGK` | relaxation models |
| `NoBinaryCollision` | none, free-molecular flow |

What follows is for those who set up their own cases, or change the code.

## The same steps as in dsmcFoam

| step | dsmcFoam | boltzmannFoam |
|---|---|---|
| mesh | blockMesh, snappyHexMesh, any converter | the same |
| properties | constant/dsmcProperties | constant/boltzmannProperties |
| start | dsmcInitialise, system/dsmcInitialiseDict | boltzmannInitialise, system/boltzmannInitialiseDict |
| boundary data | boundaryT, boundaryU | the same, and optionally boundaryRhoN |
| solver | dsmcFoam | boltzmannFoam |
| collisions | BinaryCollisionModel | BinaryCollisionModel: HardSphere, VariableHardSphere, VariableSoftSphere, GeneralizedSoftSphere, LennardJones, CarlemanHardSphere, Shakhov, EllipsoidalBGK, BGK, NoBinaryCollision |
| walls | WallInteractionModel | MaxwellianThermal, SpecularReflection, MixedDiffuseSpecular; other models on single patches with patchWallInteractionModels |
| inflow | InflowBoundaryModel FreeStream | the same, face by face if wanted |
| openings with a pressure | dsmcFoam+: dsmcWangPressureInlet and others | InflowBoundaryModel SubsonicPressure |
| fields | rhoN, rhoM, momentum, linearKE, q, fD | the same, and stress and heatFlux in the gas |
| post-processing | dsmcFieldsCalc | boltzmannFieldsCalc |

## Build

Run `./install.sh --compile` to force a rebuild for Ubuntu's packaged OpenFOAM v1912.
The research tests used OpenFOAM v2512 (C++17) and FFTW 3.
For an existing OpenFOAM build, load its environment and make
both precision variants of the FFTW libraries available. The following commands build the
double-precision solver used for the wedge checks.

```sh
source /path/to/OpenFOAM/etc/bashrc
export BOLTZMANN_PRECISION=DP
./Allwmake
```

This makes `libBoltzmann.so`, `boltzmannFoam`, `boltzmannInitialise` and
`boltzmannFieldsCalc`. Three environment variables change the build: with
`BOLTZMANN_OPT="-O3 -march=x86-64-v3"` the code runs on different processors of a
cluster (the default is `-O3 -march=native`), `BOLTZMANN_FFT_LIBS` names another
library with the FFTW 3 interface, for example `"-L$MKLROOT/lib -lmkl_rt"`, and
`BOLTZMANN_PRECISION=DP` selects double precision for the phase space.

`tests/testFastSpectral.C` checks the collision operator without OpenFOAM, and
`tests/conservation.py` mass, momentum and energy of a gas in a periodic box for every
collision model.

## Run

```sh
cd tutorials/discreteMethods/boltzmannFoam/scanlon2010/caseB_flatPlate
./Allrun            # blockMesh, boltzmannInitialise, boltzmannFoam
```

In parallel: `decomposePar`, `mpirun -np N boltzmannFoam -parallel`.

### Two kernels, each with its own velocity grid

```
// constant/boltzmannProperties, all in SI units

BinaryCollisionModel    HardSphere;             // or CarlemanHardSphere

HardSphereCoeffs                    // full integral, fast spectral method
{
    velocityGrid                    // f at the nodes of a ball
    {
        type        ball;
        centre      (500 0 0);
        radius      2800;           // 4.5 to 5.5 sqrt(R T), see below
        spacing     270;            // 0.5 to 0.7 sqrt(R T) of the coldest wall
        halfWidth   4620;           // box of the collision integral, 1.65 radii
    }
}

CarlemanHardSphereCoeffs            // full integral, discrete velocities
{
    velocityGrid                    // populations f h^3 on all nodes of a cube
    {
        type        lattice;
        nodes       12;             // per direction; even: no node at zero
        spacing     342.43;
        shift       0;              // of the centre, in x
    }
}
```

| | HardSphere | CarlemanHardSphere |
|---|---|---|
| nodes | in a ball, half a spacing away from zero | all of a cube |
| weights | h^3, the same for all | h^3 inside the populations |
| Maxwellians | sampled; matched moments if the gas is colder than the grid | largest entropy with the exact density, velocity and temperature on the nodes |
| rates | d^2/m in the kernel | sqrt(2) pi d^2 times the plane sums |
| conservation | restored after each evaluation | exact pair by pair |
| directions | Lebedev, 50 points or more | 13 lines of the 26-point rule |
| cost for a cell | 2 to 10 ms | 0.1 ms with 9^3 nodes, 2.5 ms with 17^3, 70 ms with 33^3 |

A run uses one grid. Nothing is transferred from one to the other; compare the two
kernels through loads and moments. A `velocityGrid` at the top level of the file
is used by a model that has none of its own. The ball has defaults for every entry
that follow from the free stream and the walls. The log prints the grid and an
audit of the kernel on it: stress and heat-flux relaxation rates against the exact
ones of hard spheres.

At a wall the distribution function jumps where the velocity normal to it is zero.
The sums over the nodes then have an error that has nothing to do with collisions:
the flux of a gas at rest onto a wall normal to an axis is wrong by about
+ h^2/(24 R T) if the nodes lie half a spacing h off zero and - h^2/(12 R T) with a
node at zero, and by either sign for oblique walls. `oneSidedFluxes corrected;` in the
velocityGrid, the default, adds the missing term of the Euler-Maclaurin series line by
line where f jumps (`VelocityJumps.H`); the fluxes of a smooth f are not touched. For a
plate without collisions the errors fall from up to 4.3 % to less than 0.5 % at
h = 0.9 sqrt(R T), whatever the angle between plate and nodes, and from 1.9 % to
0.2 % at 0.67 (`tests/freePlate.py`). So a grid can be about twice as coarse for the
same loads. A node on the plane of the jump makes the correction less exact: use an
even number of nodes on a lattice. `plain` gives the sums of HS 0.7. In a steady run
`limited` keeps the correction from taking more from a node than it has, which some meshes need
to converge ([limited fluxes](docs/limited-fluxes.md)).

The ball has to hold the tail of f, since fast molecules carry the heat. Cut off at
4.2 sqrt(R T) from the mean velocity it changes the heat conduction by 4 %, at 5 by
less than 1 %. Look at the audit in the log: it does this for the gas at the wall
temperature and for the hottest gas. In case C a wall of 300 K next to a stream of
725 m/s needs a radius of 1500 m/s about (150 0 0). The heat to a plate can be a small
difference between friction and conduction, and then ten times as sensitive as these.

The mesh has to resolve the mean free path where the gradients are large: next
to walls about half the local mean free path. The scheme is of second order, but
a cell of two or three mean free paths at a wall raises shear stress and heat
flux noticeably (see case E below). Along a wall the cells can be longer, but not
at a corner: next to it loads change within a few mean free paths, so let the
cells shrink towards it from both sides.

A steady run stops when three things hold: the largest change of density, momentum
and pressure in a step, in units of the free stream, is below `solution/tolerance`
right after an evaluation of the full collision integral; the balance of mass over
all boundaries is closed to the same tolerance; and an independent audit agrees,
which evaluates the full integral in every cell for an f that is not changed and
sums the residual of the whole equation (`BoltzmannCloudAudit.C`). None of these is
an estimate of the error of the solution. With `steadyFluxTolerance 1e-4` in `solution`
(`boltzmannRun --conservative`) the sums of momentum and energy over all boundaries have to
be closed to that share of what crosses them, too. `boltzmannRun` also ends a run whose loads
have stood still for 20 steps, and says so; a single cell in a near vacuum can go on moving
long after that.

Two more entries of `solution` are for runs that need them: `positiveDistribution yes`
(`--positive`) sets f to zero at nodes where the limiter of the second-order scheme has left it
below, 1e-10 of the density in the tests, with the same mass, momentum and energy;
`refreshStalledCells yes` (`--refresh-stalled`) evaluates the full integral in every step, and
takes shorter steps, in cells that change as much at one evaluation as at the one before.

`initialMoments { mode audit; }` compares density, velocity and temperature of the sampled
start with the fields, and `mode match` makes them equal in every cell or stops the run. Off by
default: [docs/initial-moments.md](docs/initial-moments.md).

`positiveTimeStep yes` requests the experimental positive implicit Euler update.
Large time steps can still distort a transient. See
[docs/positive-time-steps.md](docs/positive-time-steps.md).

Loads: fields `fD` and `q` as in dsmcFoam, and tables in
`postProcessing/boltzmannFoam`: `surfaceFlux.csv` with every boundary face,
`patchFlux.csv` with the sums, `iterations.csv` with the history. A run on several
processors writes the faces processor by processor; their centres are in the table.
`tools/compareProfiles.py` compares the loads of several runs along a plate.

Entries of the sub-dictionary `solution` and of the models are described in the
headers `BoltzmannCloud.H`, `VelocityGrid.H` and `HardSphere.H`.

## Method

- **Unknown.** f at the nodes of a uniform velocity grid inside a ball, in every
  cell, in single precision. In a plane flow only half of the nodes is stored.
- **Transport.** Finite volumes on any mesh, second-order upwind. `scheme
  vanAlbada` (default): least-squares gradients and a smooth bounded limiter; at
  a corner in layers of stretched cells the difference to the cell behind on the
  same layer in place of the gradient (`cornerLayers no` leaves that out);
  `limitedLinear`: the limited face values of HS 0.7, van Leer on rows of cells and
  least squares limited to the neighbours elsewhere. Implicit upwind sweeps, one
  order of cells for each of 8 or 24 bins of directions.
- **Reflection.** Diffuse walls with zero net flux on the nodes of the case.
  Specular walls and symmetry planes in any direction: exact on a normal along an
  axis, otherwise by interpolation with the fluxes of mass, energy and tangential
  momentum restored (HS 0.7).
  Behind a symmetry plane normal to an axis lies the mirror image of the cell in
  front of it, in the gradient and in the limiter (`imageCells no` leaves that out).
  The heat at a stagnation point on the plane needs it.
- **Collisions, HardSphere.** The full hard-sphere integral by the fast spectral
  method (Mouhot and Pareschi 2006), with a kernel fixed by diameter and mass. The
  number of Fourier modes is chosen cell by cell from the local temperature and
  raised where the discrete operator misses the collision invariants. Mass,
  momentum and energy are then restored exactly, to rounding, in every cell and
  every step: proof and measurements in [docs/conservation.md](docs/conservation.md).
- **Other molecules, VariableHardSphere.** The cross-section falls with a power of the
  relative speed, as in dsmcFoam with `VariableHardSphere`; diameter, `omega` and `Tref`
  mean the same. The kernel of the spectral method becomes a product of powers (Wu et al.,
  J. Comput. Phys. 250 (2013) 27), with the exact frequency of the collisions at every
  relative speed; stress, heat flux and fourth moment of the scattered molecules are set to
  those of even scattering, as for hard spheres. A gain costs the same.
- **Collisions, CarlemanHardSphere.** Pairs of nodes collide into pairs of nodes on
  the lattice, over planes normal to 13 lines (`elasticHS.hpp`).
- **Moments of the gain (HardSphere).** The scattered molecules get exactly the mass,
  momentum, energy, stress, heat flux and fourth moment that isotropic scattering of all pairs gives.
  The sums over pairs are convolutions and cost a tenth of a gain. Viscosity and heat
  conduction then do not depend on the number of modes.
- **Cold beams (HardSphere).** A hypersonic free stream can be narrower than the
  spacing of the nodes. It is split off. For hard spheres the gain of its collisions
  with the other molecules is an integral over a plane for every node (Carleman), and
  no node has to resolve the beam; see `HardSphere.H`.
- **Steady iteration for power-law kernels.** Start with the Shakhov model, then full evaluations only in
  cells whose f has changed, cheap steps in between (for the Carleman kernel the
  predictor of HS 0.7, `surrogate Shakhov` and `fullInterval`), and an implicit step
  of the conservation laws that removes the slow modes at small Knudsen number. None
  of this changes the solution, only the way to it.
- **Unsteady runs.** `steady no`, implicit Euler or a centred second-order step.

## Results

<!-- results -->
All runs with hard spheres where nothing else is said. Loads as numbers: `results/loads.csv`; figures, logs and
the input of the references: `results/`.

### The six cases of the paper

Scanlon, Roohi, White, Darbandi and Reese, Comput. Fluids 39 (2010) 2078, with the
spectral kernel. The references are DSMC runs with the same molecule: SPARTA, with
finer cells than in the paper.

Case A, relaxation of two beams of argon: Tx/T within 0.0012 of DSMC with 4 million
molecules at all times.

| case | cells x nodes of v | load | boltzmannFoam | DSMC (error of the mean) | difference |
|---|---|---|---|---|---|
| B, flat plate | 24000 x 3832 | drag [mN] | 2.91 | 2.886 (0.002) | +0.8 % |
|  |  | heat [W] | 1.683 | 1.676 (0.003) | +0.4 % |
| C, plate behind a non-uniform inflow | 4292 x 24520 | drag [uN] | 5.837 | 5.815 (0.008) | +0.4 % |
|  |  | normal force [uN] | 12.09 | 12.08 (0.01) | 0.0 % |
|  |  | heat [mW] | 0.1535 | 0.1475 (0.002) | +4.1 % |
| D, cylinder, Kn 0.25, both halves | 3072 x 30284 | drag [N/m] | 1.918 | 1.919 (0.001) | 0.0 % |
|  |  | heat [W/m] | 1350 | 1352 (0.8) | -0.2 % |
| D, cylinder, Kn 0.01, both halves | 5760 x 21460 | drag [N/m] | 38.61 | 38.74 (0.02) | -0.3 % |
|  |  | heat [W/m] | 8156 | 8564 (16) | -4.8 % |
| E, corner of two walls | 21312 x 8552 | drag of one wall [mN] | 46.41 | 45.77 (0.05) | +1.4 % |
|  |  | normal force [mN] | 82.12 | 81.46 (0.04) | +0.8 % |
|  |  | heat [W] | 37.87 | 37.4 (0.04) | +1.2 % |
| F, flat-nosed cylinder, 3-D mesh of snappyHexMesh | 25326 x 6488 | drag of the nose [mN] | 17.28 | 17.32 (0.01) | -0.3 % |
|  |  | heat to the nose [W] | 1.89 | 1.87 (0.004) | +1.1 % |
|  |  | drag of the side [mN] | 2.598 | 2.537 (0.004) | +2.4 % |
|  |  | heat to the side [W] | 0.9028 | 0.8799 (0.003) | +2.6 % |

- **C, heat.** On this plate the heat is the small difference between the work of the
  shear stress and the conduction away from the wall. It is 4.5 % of the energy that the
  molecules bring to the plate, so that the difference in the table is 0.2 % of that
  energy. For a plate that is set in motion in the same gas, the analogue in time, runs
  with 88 and 66 m/s are within 3 % in shear stress and 4 % in heat of a DSMC with 22
  million molecules in one dimension (`results/figures/beam.png`). The settings of the
  reference of case C, tried on the same problem, agree with it within 0.3 and 1.5 %.
- **D at Kn 0.01, heat.** The reference is too coarse for the cold wall. The mean free
  path there is 0.05 mm at the stagnation point, the cells of the DSMC are 0.5 mm. In a
  gas layer between walls of 500 and 5000 K at the same pressure, SPARTA with these cells
  and molecules gives 21.4 kW/m^2; with ten times as many molecules in cells of 0.125 mm
  it gives 19.4. A one-dimensional DSMC with cells of 0.02 mm gives 19.1, and so does
  boltzmannFoam on the mesh of the cylinder. The whole cylinder has not been repeated
  with a finer DSMC.
- **D at Kn 0.01, two parts.** From a uniform gas this case did not become steady with
  0.12.1 within 300 iterations: mass in and out differed by 5 % or more, and the drag
  swung by 5 %. Started again from the density, velocity and temperature of that last
  state, it was steady after 70 iterations, with a mass balance of 2e-5. The start is
  `run.start` in `app/boltzmannapp/run.py`, the option `--start` of `boltzmannRun`. The
  table counts both parts. The reason has not been looked for.
- **D at Kn 0.25 with 0.15.** Repeated on the same mesh with the images of the cells behind the plane of symmetry
  (`results/logs-0.15`): drag and heat stay within 0.02 % of the table. The heat flux next to the stagnation point
  rises by 0.6 % and is now the largest of the body; before, that cell was a little below its neighbour.
- **D, cell weights.** Earlier references used `global weight cell volume` of SPARTA.
  At Kn 0.25 that raised drag and heat by 2 to 3 %; the runs in the table do without.
- **F.** The side of the cylinder gets 2.4 % more shear stress and 2.6 % more heat than
  in the DSMC. The cells are 0.3 mm at the nose and the edge and 0.6 mm along the side. For a
  plane flat-nosed body with the same sizes, cells of half the size lower drag and heat
  of the side by 1.5 and 1.3 %, and velocity nodes at 130 instead of 190 m/s by 0.4 and
  0.3 %. So a large part of the difference comes from the grids.
- **E.** The mesh has cells of about one mean free path of the free stream, two to three
  at the walls. That raises shear stress and heat a little.

| case | steps | evaluations of the full integral per cell | balance of mass | residual (diagonal) | end of the run | time on two cores |
|---|---|---|---|---|---|---|
| B, flat plate | 51 | 3.3 | 5e-06 | 1.0e-03 | converged | 19 min |
| C, plate behind a non-uniform inflow | 57 | 5.2 | 3e-05 | 5.9e-03 | converged | 24 min |
| D, cylinder, Kn 0.25 | 65 | 5.4 | 2e-05 | 1.2e-02 | converged | 27 min |
| D, cylinder, Kn 0.01, two parts | 300 + 80 | 10.5 | 2e-05 | - | loads steady | 72 min |
| E, corner of two walls | 46 | 4.3 | 2e-05 | 4.6e-03 | converged | 28 min |
| F, flat-nosed cylinder | 99 | 4.3 | 9e-06 | 1.7e-02 | converged | 46 min |

The residual is the largest one over all cells in units of the loss term. The time is the computing
time of each of two processes on a cloud machine (Xeon, 2.3 GHz). Settings, histories and wall sums of
these runs, with their complete logs: `results/logs-0.12.1`. `results/logs` keeps those of earlier versions.

These runs were made with 0.12.1 before its last change of the transport, the limit on jumps at grazing
velocities (`docs/wedge-verification.md`). The limit has nothing to act on in case A, which has no
transport, and in cases B, C and E, whose walls lie along the axes. At curved walls it can act: case D at
Kn 0.25, started from its earlier solution, and a sphere at Mach 2 and a cylinder of argon at Mach 10, both
from the start, were repeated with the released source and gave the same drag and heat within 0.05 %
(`results/logs-0.12.1/limiter.csv`). Case D at Kn 0.01 and case F have not been repeated. With 0.15 only case D at Kn 0.25 has.

### The cases of the dsmcFoam+ paper

White, Borg, Scanlon, Longshaw, John, Emerson and Reese, Comput. Phys. Commun. 224 (2018) 22.
Set-up, results and what is not possible: `tutorials/discreteMethods/boltzmannFoam/white2018`.

| case | load | difference |
|---|---|---|
| argon in a cube | temperature after 1000 steps | 4e-6 K, exact |
| collision rate, 3000 to 20000 K | rate | within 0.0003 %, exact |
| cylinder without collisions, S = 0.4 to 3 | drag | within 0.04 %, exact |
| cylinder, Kn 50, S = 1 and 3 | drag | -0.2, -0.3 % from DSMC |
| plate at Mach 20, 13 K | drag, heat | -0.4, -0.1 % from DSMC |
| channel, pressure ratio 3, delta_m = 0.03 to 1.6 | mass flow | 0 to +0.7 % from the paper |

### Argon with the viscosity law of variable hard spheres

Wedge of 10 degrees half angle and circular cylinder at Mach 10, Kn 0.25, viscosity with the power 0.734 of
the temperature, `boltzmannRun`. The reference is a DSMC with the same molecule (SPARTA). More on it, and the
six cases of A. J. Lofthouse's thesis: `docs/wedge_tip.md`.

| `BinaryCollisionModel` | wedge: drag | heat | cylinder: drag | heat |
|---|---|---|---|---|
| `VariableHardSphere`, quality normal | -0.1 % | 0.0 % | 0.0 % | +0.6 % |
| `VariableHardSphere`, `--accuracy 1`, version 0.12 | -0.5 % | +0.2 % | +0.1 % | +0.5 % |
| `Shakhov`, same viscosity | +3.1 % | +4.0 % | +1.2 % | +1.5 % |
| `Shakhov` with `keepFluxes yes` | +2.3 % | +3.2 % | +0.7 % | +1.8 % |
| `EllipsoidalBGK`, same viscosity | +5.8 % | +7.7 % | | |
| `HardSphere` | -17.4 % | -19.5 % | | |

The same gas around the cylinder at Mach 10 down to Kn 0.002, `VariableHardSphere`, 19 209 velocity nodes, half of the
flow on meshes whose first cell is one mean free path of the gas at the wall thick. The reference is SPARTA.
[Profiles, all numbers and the comparison with Lofthouse's thesis](https://ehsan-roohi.github.io/Boltzmann-SI/boltzmannFoam/).

| Kn | cells | first cell | drag [N/m] | SPARTA | difference | stagnation heat flux [kW/m^2] | SPARTA | difference |
|---|---|---|---|---|---|---|---|---|
| 0.25 | 2376 | 0.7 mm | 2.061 | 2.062 | 0.0 % | 5.77 | 5.80 | -0.4 % |
| 0.05 | 3360 | 0.15 mm | 8.809 | 8.775 | +0.4 % | 15.55 | 15.62 | -0.4 % |
| 0.01 | 4352 | 0.055 mm | 39.57 | 39.1 | +1.2 % | 37.65 | 37.6 | +0.1 % |
| 0.002 | 5120 | 0.012 mm | 186.2 | 184.2 | +1.1 % | 87.28 | 86.4 | +1.0 % |

The plane meshes of `boltzmannRun` do not follow the shock, but they have thin cells at the wall too. With version 0.16.2 and
quality `normal` the first cell for this body is 0.38, 0.079 and 0.016 mm thick at Kn 0.05, 0.01 and 0.002. The stagnation heat
flux is then 0.4, 0.1 and 0.2 % higher than on the meshes of the table, for the Shakhov model on both, and 0.2 and 0.1 % at the
two lower Knudsen numbers with the full integral. The drag agrees within 0.5 %. Up to version 0.16.0 the first cell was 1 mm
thick and the heat flux 2, 11 and 49 % too high.

The kernel of `VariableHardSphere` scatters a little less evenly than the molecule. With `kernelTerms 5`, which
takes that away, drag and heat of a cylinder at Mach 3 and Kn 0.5 change by 0.05 and 0.02 %.

### X-38 like vehicle at Mach 8, Kn 2.75 to 0.00275

`tutorials/discreteMethods/boltzmannFoam/x38Vehicle`: argon at 20 degrees angle of attack, half of the space, about 25 000
cells and 6 600 velocity nodes, against the DSMC of Li, Jiang, Geng and Chen (2021). The body is rebuilt from their
drawings.

| Kn | drag, DSMC | UGKS | `Shakhov` | `VariableHardSphere` |
|---|---|---|---|---|
| 2.75 | 1.187 | 1.209 | 1.235 (+4.0 %) | 1.227 (+3.4 %) |
| 0.275 | 0.979 | 1.002 | 1.010 (+3.1 %) | 1.002 (+2.4 %) |
| 0.0275 | 0.536 | 0.556 | 0.558 (+4.1 %) | 0.557 (+4.0 %) |
| 0.00275 | 0.297 | 0.289 | 0.298 (+0.2 %), finer mesh | |

In the plane of symmetry, where the outline of the body is known, pressure and heat flux lie on the symbols of the DSMC: mean distance
0.3 to 0.7 % and 0.6 to 1.0 % of the largest value.

![Pressure and heat flux in the plane of symmetry of the X-38 like vehicle](docs/x38_vehicle.png)

### Capsule at Mach 8, Kn 0.00275

`tutorials/discreteMethods/boltzmannFoam/orionCapsule`: 112 320 cells with 6 704 velocity nodes on two
cores, three meshes, beside a run of another group with 1.3e11 unknowns.

### Both kernels on case B

100 x 60 cells of 10 mm, `scheme limitedLinear`. The reference is dsmcFoam with the
same hard spheres on the same coarse mesh, so it is a comparison and not a measure of
accuracy. With 2.5 mm cells SPARTA gives 2.886 mN and 1.676 W.

| run | velocity grid | steps (evaluations per cell) | mass balance | residual (diagonal) | drag [mN] | heat [W] | L1 over the 90 faces, shear / heat | first face, shear / heat |
|---|---|---|---|---|---|---|---|---|
| dsmcFoam, 10 mm cells (reference) | | | | | 2.9568 | 1.7149 | | |
| CarlemanHardSphere | 9^3 nodes, 470.8 m/s, one at zero (set-up of HS 0.7) | 35 (35) | 6e-09 | 9.5e-06 | 2.9318 (-0.85 %) | 1.6843 (-1.78 %) | 4.0 / 4.7 % | -23.6 / -23.5 % |
| CarlemanHardSphere | 12^3 nodes, 342.4 m/s, half a spacing off zero | 37 (37) | 7e-08 | 5.5e-06 | 2.9716 (+0.50 %) | 1.7120 (-0.17 %) | 2.8 / 3.9 % | -1.1 / -0.9 % |
| CarlemanHardSphere | 16^3 nodes, 300 m/s, centre at 500 m/s | 35 (35) | 2e-07 | 7.3e-06 | 2.9493 (-0.26 %) | 1.7081 (-0.40 %) | 2.9 / 3.7 % | -2.1 / -2.3 % |
| HardSphere | ball of 3300 m/s about 500 m/s, 270 m/s | 59 (4.21) | 6e-06 | 5.6e-04 | 2.9552 (-0.06 %) | 1.7108 (-0.24 %) | 3.0 / 3.8 % | -2.3 / -2.5 % |

The first cell of the plate lies in nearly collisionless flow. With 9^3 nodes, one of
them at zero, its load is 24 % low, exactly like that of a plate without collisions on
the same nodes. With corrected fluxes the two kernels agree within 0.2 % in drag and
heat.

### Smaller tests

| test | kernel and grid | result | compared with |
|---|---|---|---|
| equilibrium in polyhedral cells, oblique specular walls | both | residual 4e-8 | zero |
| Couette, Kn 0.02; heat conduction, Kn 0.1; tilted duct of tetrahedra | Carleman, 9^3 nodes, plain fluxes | loads within 4e-4, 2e-5 and 5e-6 | stored results of HS 0.7 |
| tilted duct | spectral, 158 m/s | force 0.05 %, heat 0.19 % | Carleman kernel on 25^3 nodes |
| plate without collisions, 0 to 45 degrees to the nodes | ball, 270 m/s = 0.9 sqrt(R T) | shear stress within 0.5 %, plain fluxes up to 4.3 % | exact solution |
| lid-driven cavity, rarefaction 1 and 10, lid force | spectral, 0.31 sqrt(R T) | +0.09 %, +0.2 % | another deterministic solver |
| lid-driven cavity in a cube, rarefaction 1, lid force, 20 and 32 cells per side | spectral, 0.4 sqrt(R T) | +0.7 %, +0.3 % | another deterministic solver |
| tilted duct on one and two processes | both | loads within 3e-7 and 4e-6 | each other |
| normal shock, Mach 3 (version 0.3) | spectral | density, velocity, temperature within 0.5 % | DSMC |
| sphere, Mach 2, rarefaction 1 (version 0.3) | spectral | drag +0.6 %, heat +1.2 % | DSMC |
<!-- end of results -->

## Limits

- One monatomic gas. No mixtures, internal energy or reactions. The full integral is there
  for hard spheres and variable hard spheres, not for other potentials.
- Tested with OpenFOAM v1912, on CPUs. With v2412 only the checks of a gas at rest and of a plane of symmetry have been run
  with this version.
- The plane meshes of `boltzmannRun` and `boltzmannStudio` follow the thin layer of dense gas at a cold wall with the
  qualities normal and fine, but not the shock. On a blunt nose the heat is right within half a per cent, see the cylinder at
  Mach 10 above. Slender bodies are further off: on a wedge of 10 degrees half angle at Mach 10 the heat to the body is 4 %
  too high at Kn 0.01 and 8 % at Kn 0.002, and with the quality fine still 1 and 7 %. On a square cylinder at Kn 0.002 the
  quality normal gives 7 % more heat than fine. In space, with the quality fast and at the sharp corners of a blunt front
  the first cell is thicker. The summary of a run says how thick it is. For a slender body make a mesh that starts with one
  mean free path of the gas at the wall and follows the shock.
- Oblique specular walls keep the fluxes exactly but the shape of f only
  approximately. The one-sided fluxes at oblique walls that are partly specular are
  not corrected. Coupled patches: processor and translational cyclic.
- One velocity grid for the whole domain. Memory is about 13 bytes for each cell
  and node with the full collision integral and 6 with a relaxation model, and the
  cost grows with the third power of the ratio of the highest to the lowest
  thermal speed.
- Where the free stream is colder than the nodes can resolve, collisions inside
  the beam follow the Shakhov model with the viscosity of the gas.
- A standing shock wave in an open domain needs `acceleration none`.
- A channel that chokes takes some hundred steps, because the shock has to run through it, a part of a cell in every step.
  Such a run is not finished while `Mass balance` in the log is above 0.01.
- The scheme does not turn into a Navier-Stokes scheme at small Knudsen number.

## Origin

From boltzmannFoam HS 0.7: `elasticHS.hpp` and `shakhov.hpp` (unchanged), `muscl.hpp`
and `mirror.hpp` (the same formulas for any node set and precision, changes at the
top of each file), and, written anew for the common classes, the residual audit, the
mass balance and the tables of `steadyDVM.hpp`. New in the merged code:
`VelocityJumps`. `tools/fromKineticProperties.py`
turns a case of HS 0.7 into the common format.

Structure and names follow the DSMC library of OpenFOAM (dsmcFoam: Scanlon,
Roohi, White, Darbandi and Reese, Comput. Fluids 39 (2010) 2078-2089). The
collision operator is that of C. Mouhot and L. Pareschi, Math. Comput. 75 (2006)
1833-1852. OpenFOAM and FFTW are distributed under the GNU GPL, and so is this
code (version 3 or later). See [LICENSE](LICENSE).

OpenFOAM is a registered trade mark of OpenCFD Limited, producer and distributor of the OpenFOAM
software via www.openfoam.com. boltzmannFoam is neither approved nor endorsed by OpenCFD Limited.
