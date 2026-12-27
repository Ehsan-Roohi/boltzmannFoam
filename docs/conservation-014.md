# Conservation and positivity in boltzmannFoam 0.14

Version 0.14 integrates [Bijan Goshayeshi's branch](https://github.com/BijanGithub/boltzmannFoam/tree/f6ee25b) into version 0.13. His original commits are `cdfccea`, `bd66e8e` and `f6ee25b`. The three features are optional. The native solver continues to use the v0.12.1 collision correction. The CUDA D1 application follows a separate code path.

## What to measure

1. **At initialization**, compare the requested gas with the sampled distribution and with the distribution after mass normalization. These can have different energy even before the first collision.
2. **At collision**, check the weighted moments of the collision term locally. In the absence of internal energy they represent mass, all three components of momentum and translational energy. A conservative collision preserves an existing quadrature offset.
3. **At transport**, measure the full equation residual and each boundary balance separately. In an open steady calculation monitor all surface fluxes. In a periodic transient compare every saved step with the realized initial state. Diffuse walls exchange energy and momentum with the gas.
4. **For accuracy**, refine the time step and both grids independently. Positive populations and small balance errors alone do not certify loads or transient profiles.

## Steady external flow

The steady launcher can write the relevant entries. Use a fresh case directory.

```sh
boltzmannRun cylinder --method HardSphere --mach 5 --kn 0.25 --initial-moments audit --limited-fluxes --conservative --case cylinder-audit
boltzmannRun cylinder --method Shakhov --mach 5 --kn 0.25 --initial-moments audit --limited-fluxes --keep-fluxes --conservative --case cylinder-shakhov
```

The limited-flux launcher disables the early exit based on steady loads. If the step limit is reached before the solver reports convergence it returns status 2 after writing the results. `--keep-fluxes` selects the existing Shakhov correction and only applies to that model.

For manual cases, edit the existing dictionaries in `constant/boltzmannProperties`. Retain all entries for the gas and velocity grid. Model-specific velocity grids take precedence over the global grid.

```text
velocityGrid
{
    // retain grid settings
    oneSidedFluxes limited;
}
solution
{
    steady yes;
    tolerance 1e-4;
    steadyFluxTolerance 1e-7;
    initialMoments { mode audit; }
}
```

The limited scheme defaults to relaxation 0.5. An explicit `relaxation` overrides it. The previous 0.7 default continues to apply to other schemes. Compare runs at a common relaxation if isolating the limiter. The limiter bounds selected internal jump fluxes. It cannot guarantee nonnegative populations for every boundary condition or reconstruction.

## Initial fields and time stepping

`initialMoments` has three modes. `off` is the default, `audit` measures the bias without fitting, and `match` requests a positive exponential fit in double precision. Review `postProcessing/boltzmannFoam/initialMoments.csv`. Its rows distinguish the raw quadrature, stored fit and realized moments. A saved distribution restart bypasses fitting. If a target lies outside the velocity support, change the radius or spacing before retrying. A large fourth-moment defect can remain after matching five invariants.

Use the following in an existing transient case with an appropriate physical `deltaT`. Leave `oneSidedFluxes` at its normal setting. The steady-only limiter is incompatible with transient mode.

```text
solution
{
    steady no;
    timeScheme Euler;
    scheme vanAlbada;
    initialMoments { mode match; }
    positiveTimeStep yes;
    maxTimeStepPasses 200;
}
```

The positive step requires Euler and excludes the limitedLinear reconstruction. A failed weight solve now signals failure to the iteration. New distributions must pass explicit checks of finiteness, sign and the five normalized moments before acceptance. Failed coupled-boundary agreement and exhausted repeat passes stop the calculation. Reduce the time step and check resolution if this happens. A failed solve can still prevent completion. There is no general convergence proof for these repetitions.

## Reproduce the checks

Use the double-precision OpenFOAM executables on PATH with the matching shared library. In a source checkout run

```sh
bash tests/Alltest "$PWD/check-014"
python3 tests/testConservationOptions.py
python3 tests/testPositiveControls.py
python3 tests/testCavityD1.py
python3 tests/test_grid_check.py
```

The suite uses fresh subdirectories. In each subdirectory of the long-step test, `totals.csv` reports the input mismatch, the first update relative to the realized distribution, and the largest drifts relative to initialization and step one. All five totals are normalized. The wall test evaluates mass only. For the multidimensional controls, choose empty output directories and run each command once.

```sh
src="$PWD"
mkdir box2d box3d boxhs
(cd box2d && python3 "$src/tests/periodicMoments.py" 2 Shakhov)
(cd box3d && python3 "$src/tests/periodicMoments.py" 3 Shakhov)
(cd boxhs && python3 "$src/tests/periodicMoments.py" 2 HardSphere)
```

The disabled controls deliberately include cases that stop with negative density. Only interpret measurements in a row with `complete=True`. The Shakhov density comparison uses the 64-step run on the same grid. It measures sensitivity to the time step. The 2D hard-sphere control checks positivity and conservation only.

The original branch notes give useful background on [initial fitting](initial-moments.md), [jump fluxes](limited-fluxes.md) and [transient positivity](positive-time-steps.md). Their numerical tables describe the original branch. The [0.14 verification notes](release-014.md) cover the integrated changes. Only `TimeStep.lean` is included. No independent Lean compilation is claimed.
