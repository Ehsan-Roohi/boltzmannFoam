# Version 0.15 verification

## Installation

`programs/` holds the native solver, initializer, field calculator and library in double precision
for Ubuntu 24.04 and its OpenFOAM v1912, compiled with g++ 13.3 by the installer of this version. The files for ARM64
come from the cross-compiler of the same version. Each package carries its source commit, compiler flags, version and
checksums, and the installer verifies the files before copying them. Use `--compile` for a local build from source.

GitHub's machines have checked this version twice, on x86-64 and on ARM64:

- the [build from source](https://github.com/Ehsan-Roohi/boltzmannFoam/actions/runs/52797484440) compiles the same commit for the
  three targets below and runs the whole regression suite;
- the [installation](https://github.com/Ehsan-Roohi/boltzmannFoam/actions/runs/52800814305) installs the packaged files, runs the
  whole suite with each of them, and builds the Docker image.

| Target | Selection |
|---|---|
| x86-64 | Generic build for x86-64 CPUs |
| x86-64 AVX2 | Requires both AVX2 and FMA |
| ARM64 | AArch64, ARMv8-A |

Run `boltzmannRun --version` to check for `0.15`. The
[installation guide](../LAPTOP.md) describes a separate installation prefix.
The optional CUDA cavity code and the [v0.13 example fields](cavity-d1.md) are unchanged.

## What the tests cover

Both run everything that the [0.14 build](release-014.md) ran, and four new checks of `tests/Alltest`.
Each of them fails with the program that it was written for.

| Check | What has to hold | 0.15 | Without the correction |
|---|---|---|---|
| `gasAtRest.py` | mass, momentum and energy of case A after one step, against the fields at the start | 7 × 10⁻¹⁴ | 0.39, with the packages of 0.12.1 and 0.14 |
| `symmetryPlane.py` | heat to every wall face of one half of a cylinder with a plane of symmetry, against the whole circle | 1.3 × 10⁻⁶ of the largest | 7.3 % |
| ramp, default settings | the channel that chokes converges | 1 % of stored loads | 0.14: not converged in 600 steps |
| ramp, corner | shear stress in the last cell before the corner over that in the one before it | within 4 % of a fine mesh | +8 % |

Measurements with these sources in double precision, OpenFOAM v1912, x86-64:

- A flow without a plane of symmetry does not change. All files that the solver writes for the lid-driven cavity (Shakhov model) are
  the same to the last byte as before the last two corrections.
- Sphere at Mach 2, a quarter of the space behind two planes of symmetry, Shakhov model: drag +0.03 %, heat +0.04 %, at single
  faces up to 0.6 % of the largest heat flux.
- Case D of Scanlon et al. at Kn 0.25, full hard-sphere integral, the mesh and settings of the README: drag and heat change by 0.02 %
  and stay within 0.2 % of DSMC. The heat flux next to the stagnation point rises by 0.6 % and is now the largest of the body
  (`results/logs-0.15`).
- The two new Python checks pass with OpenFOAM v2412 too. Nothing else has been run with it, and nothing with v2512.

## What stays open

- **Heat at a cold wall.** `boltzmannRun` and `boltzmannStudio` make a first wall cell of a fixed share of the body. Below Kn 0.05 it is
  many mean free paths of the gas at the wall thick and the heat to a blunt nose comes out too high: at the stagnation point of the
  cylinder at Mach 10 by 2 % at Kn 0.05, 11 % at Kn 0.01 and 49 % at Kn 0.002 (quality `normal`, Shakhov model, against the same model on
  fitted meshes; drag within 2 %). The 7 and 38 % that stood here were measured with 0.14, where the one-sided face value at the plane of
  symmetry lowered the heat to that point. The [table in the README](../README.md) shows the same cylinder on
  meshes that start with one mean free path there. The summary of a run names the thickness of the first cell.
- **Planes of symmetry that are not normal to an axis** have no images. Their face values are extrapolated from one side, as before.
- **Older results.** The six cases of Scanlon et al. in the README were run with 0.12.1. Case D at Kn 0.25 has been repeated with 0.15. The grid study of
  [results-0.14](https://ehsan-roohi.github.io/Boltzmann-SI/boltzmannFoam/results-0.14/) belongs to 0.14. Total loads hardly depend on
  the images; heat fluxes within two cells of a plane of symmetry do.
- **X-38.** Grid independence remains open.

[Limits of the solver](../README.md#limits), [conservation and positivity](conservation-014.md), [comparison of grids](grid-check.md).
