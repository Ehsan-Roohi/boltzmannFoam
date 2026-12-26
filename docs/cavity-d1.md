# D1 lid-driven cavity

Version 0.13 adds an experimental command for one two-dimensional, monatomic hard-sphere flow.
It takes an initial field from boltzmannFoam, solves the steady Boltzmann equation along characteristics
on a CUDA GPU and exports volume fields on an OpenFOAM mesh. The native CPU solver and its arbitrary
geometry workflow remain available as before.

## Inspect the result on a CPU

Download [D1-fields-0.13.zip](https://github.com/Ehsan-Roohi/boltzmannFoam/releases/download/v0.13/D1-fields-0.13.zip)
and extract it. Open `D1/foam/D1.foam` in ParaView at time 1. Select `heatFlux`, `rhoM`, `U`,
`T` or `stressXY`. The view uses zero-gradient patches for display. Use `D1/wall.csv` for the
physical boundary fluxes. Its four side indices are left, right, bottom and lid, in that order.
Positive energy and heat flux point into the gas.

From the release source directory, with Python 3 and NumPy, run the following command with
the path to the extracted `D1` directory. It reads existing data only.

```sh
python3 app/boltzmannRun cavity-d1 --case /path/to/D1 --verify
```

## Reproduce the solve

Use Linux or WSL with an NVIDIA GPU and a CUDA-enabled Python environment containing NumPy,
PyTorch and Triton. The standard CPU installer leaves the CUDA environment to the user.
The following commands run from the release source directory, with that environment active.
Choose a fresh directory for each run.

```sh
python3 app/boltzmannRun cavity-d1 --help
python3 app/boltzmannRun cavity-d1 --case D1-run --checkpoint
python3 app/boltzmannRun cavity-d1 --case D1-run --verify
```

With the standard installer, set `BOLTZMANN_CUDA_PYTHON` to the absolute path to the CUDA
Python interpreter. The installed `boltzmannRun` can then start the solver as a child process.
The launcher uses NumPy to check the result and export the fields.

```sh
export BOLTZMANN_CUDA_PYTHON=/path/to/cuda-env/bin/python3
boltzmannRun cavity-d1 --case D1-run --checkpoint
```

The optional checkpoint uses about 1.8 GB of disk space. Steps 6, 12, 24 and 40 replace a single
file if the solve is still running. Use an intact checkpoint from this grid in a new directory.
The restart resets the iteration history.

```sh
python3 app/boltzmannRun cavity-d1 --case D1-restarted --restart D1-run/checkpoint.npy
```

The low-memory configuration allocated 10.23 GB of PyTorch GPU tensors at peak on an RTX Spark N1X
in WSL. Allow additional headroom for the CUDA context, workspace and other applications.
That test took about 55 minutes including verification and export, starting from the bundled fields.
The downloadable fields come from a fresh run on an NVIDIA A100 PCIe 40 GB with PyTorch
2.15.0+cu132. The solver recorded 216 seconds for 16 iterations and final sampling, with
10.20 GB peak allocated and 10.25 GB reserved. That timer excludes CPU verification and export.
Both timings exclude the earlier finite-volume solve. They measure different parts of the workflow.

## Problem and discretization

The unit square has diffuse walls at unit temperature. The top wall moves at
`u(x) = 0.05 sqrt(2) sin²(π x)`. The other three walls are stationary.
The velocity unit is the square root of the specific gas constant times the wall temperature.
The mean density and side length are unity. The rarefaction parameter is δ = 1 and
Kn = 0.8884578012905178 in these units.

* The initial Maxwellian uses only density, two velocity components and temperature from
  the clustered 128 × 128 finite-volume solution in `data/start.csv.gz`. Its other columns
  are x, y and cell volume. The iteration does not read the RaySpec heat flux.
* The characteristic solver has 36 spatial intervals per axis. It evaluates the collision
  sources on a 37 × 37 grid with the four corner values supplied by adjacent nodes.
  The output mesh has 128 × 128 cells. These two grids serve different purposes.
* All three molecular velocity components participate. The speed cutoff is six. Angular
  panels split at corner directions. The rule has 128 directions, 64 in-plane speeds and
  20 positive out-of-plane velocities, with the other sign included by symmetry.
* A 48³ Fourier cube and a 4 × 8 collision rule evaluate the hard-sphere integral.
  A twelfth-order exponential filter acts on the departure of the gain from local equilibrium.
  A positive gain floor and a projection impose zero moments of the discrete collision term
  at the source stations. Out-of-plane momentum cancels by symmetry. The projection checks
  mass, both in-plane momenta and the scaled energy basis `(|v|² − 3)/sqrt(6)`.
* The solver integrates transport with an exponential midpoint rule over 44 segments.
  A linear system enforces diffuse wall mass balance at 64 nodes per side. Each fixed-point
  step normalizes the total mass. The two-history iteration recomputes the streaming image
  in batches to reduce peak memory. The arithmetic is double precision.

## Reading the checks

The field of interest is the **gas heat-flux vector**. For each region the reported percentage
is 100 times the L2 norm of the difference in both components divided by the L2 norm of the
archived RaySpec vector. All 6,400 samples are on a uniform 80 × 80 cell-centre grid.
The upper strip includes all 960 points with y > 0.85. The last row is at y = 0.99375.

| D1 calculation | Upper strip | Whole domain | Last row |
|---|---:|---:|---:|
| Finite volume, 128² cells, 80³ Fourier modes | 8.256% | 3.042% | 14.176% |
| Finite volume, 128² cells, 120³ Fourier modes | 4.363% | 1.603% | 14.014% |
| Finite volume, 192² cells, 80³ Fourier modes | 8.475% | 3.129% | 14.644% |
| D1 characteristics, direct sampling | 0.208% | 0.112% | 0.958% |
| D1 characteristics, interpolated from 128² cells | 0.217% | 0.116% | 0.982% |

The finite-volume controls used the development D1 case, a radius-six velocity ball and
van Albada reconstruction. They illustrate sensitivity to separate changes in physical and
velocity resolution. Both cell-based comparisons use bilinear interpolation.
The characteristic results are from the low-memory run. The upper-strip normal component
alone differed by 0.862%. The integral wall energy imbalance was about 0.028% of net wall heat.
The A100 run reached a final residual of 1.36 × 10⁻⁸. The largest corrected collision
invariant defect was 1.72 × 10⁻¹⁷ or less.

RaySpec shares the characteristic formulation and the hard-sphere spectral kernel.
Agreement measures numerical consistency within that family. Independent physical validation
requires a separate reference. The strip criterion applies to the vector norm on that strip.
Individual points, rows, components, surface fluxes and other geometries can have larger differences.

* `summary.json` records the scores and wall imbalance. `direct.csv` and `cells.csv` give
  the fixed points and the OpenFOAM cell centres. `more_angles.csv` and `more_segments.csv`
  repeat the final evaluation with the same collision sources.
* `iteration.csv` records the residual before Anderson mixing, distribution change,
  pre-normalization mass, wall mass defect and minimum distribution. The last two iterations
  must each have a maximum normalized moment change below 4 × 10⁻⁸ and a maximum distribution
  change below 10⁻⁸. The iteration limit is 55.
* `collisions.csv` records the defects before and after the gain floor and projection.
  `collision-stations.csv` gives the final spatial distribution. Wall energy balance measures
  the complete transport solution separately from local collision conservation.
* Verification also checks nonnegative sampled distributions, the corrected invariant
  defect below 10⁻¹¹, wall mass flux below 10⁻¹⁰ and both upper-strip vector scores
  below 0.5%. Wall energy imbalance uses the trapezoidal rule with constant endpoint extension.
  It is reported separately.

Run `python3 tests/testCavityD1.py` for the small CPU tests of the metric, cell mapping,
OpenFOAM round trip and command-line error handling.
