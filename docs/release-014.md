# Version 0.14 verification

## Installation

The [0.14 build workflow](https://github.com/Ehsan-Roohi/boltzmannFoam/actions/runs/52178289510)
compiles the native solver, initializer, field calculator and library in double precision
against the Ubuntu 24.04 distribution of OpenFOAM v1912. Each CPU package in
`programs/` carries its source commit, compiler flags, version, checksums and
regression log. The installer verifies the files before copying them.
Use `--compile` for a local build from source.

| Target | Selection |
|---|---|
| x86-64 | Generic build for x86-64 CPUs |
| x86-64 AVX2 | Requires both AVX2 and FMA |
| ARM64 | AArch64, ARMv8-A |

Run `boltzmannRun --version` to check for `0.14`. The
[installation guide](../LAPTOP.md) describes a separate installation prefix.
The optional CUDA cavity code and the [v0.13 example fields](cavity-d1.md) are unchanged.

## What the tests cover

The build runs the native regression suite and 17 Python tests across conservation
options, time stepping, D1 field handling and grid comparisons. The native suite covers
the collision kernels, periodic conservation, initial moment matching, limited fluxes,
positive time stepping, steady load comparisons and free-molecular transport.
The steady limiter test allows negative mass below one part per million in
the worst cell. For example, the generic x86-64 package recorded fractions of
1.3 × 10⁻⁷ with one rank and 2.7 × 10⁻⁷ with two ranks. The separate transient
option checks that stored populations are nonnegative.
The [conservation guide](conservation-014.md) gives commands for reproducing the checks.

The following measurements used the same native sources on Linux with OpenFOAM
v2512 and double precision. They are specific to the cases indicated.

- In a closed eight-cell temperature wave, truncating the velocity domain left the
  sampled energy 0.265% below the prescribed value. After fitting, the maximum
  normalized deviation across the five conserved totals was 3.3 × 10⁻¹⁵ over 40 steps.
- In the two-step, two-dimensional hard-sphere periodic test, the maximum relative
  energy change from the prescribed input was 1.36 × 10⁻¹². The two-step Shakhov
  test in 2D kept positive populations but differed from a 64-step calculation by
  12.62% in density (relative L1). Check time-step sensitivity separately.
- In the Mach 10 hard-sphere wedge study, the last spatial refinement changed the
  heating profile by 0.424%. The last molecular velocity refinement changed it by
  0.640%. A tighter stopping test reached its limit at 210 iterations. Its loads are
  excluded. Grid independence of the X-38 remains open.

Use [grid-check](grid-check.md) for single-axis comparisons. The
[study tables and exclusions](https://ehsan-roohi.github.io/Boltzmann-SI/boltzmannFoam/results-0.14/)
report the original grid study, including differences above the 0.5% target.
Agreement with RaySpec tests numerical consistency for the D1 benchmark. It does
not establish an accuracy bound for other methods or geometries.
