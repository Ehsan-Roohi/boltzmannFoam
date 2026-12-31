# Hard-sphere convergence on a fixed cylinder mesh

**Result.** For a Mach 1.5, Kn = 1 argon cylinder, disabling beam detection restored equation convergence on all three velocity grids in both adaptive and direct evaluation. Retaining the adaptive predictor was faster in each paired measurement. This identifies sensitivity to the beam path in this case. It leaves open which part of the switch or collision approximation produces the stall. The production default and macroscopic acceleration are unchanged.

## Inputs and stopping condition

The spatial mesh has 403 cells, with the fast preset, van Albada transport and one CPU. The velocity refinement factor changes the spacing and extent of the velocity grid. All cases use the same 120-step limit and requested steady tolerance of 10⁻⁵. A pass requires the solver's convergence message and all three recorded checks below that threshold, including the maximum of density, momentum and pressure changes, the mass imbalance, and the diagonal audit. A small change by itself can be misleading. At 1,664 velocities the standard run had a change of 5.84 × 10⁻⁶ but an audit of 5.48 × 10⁻⁴.

| HardSphere mode | Adaptive predictor and near-equilibrium shortcut | Beam detection | 456 velocities | 868 | 1,664 |
| --- | --- | --- | ---: | ---: | ---: |
| `standard` (default) | Enabled | Enabled | Limit | Limit | Limit |
| `direct` | Disabled | Enabled | Limit | Limit | Limit |
| `standard-unsplit` | Enabled | Disabled | 65 | 64 | 64 |
| `direct-unsplit` | Disabled | Disabled | 34 | 33 | 33 |

Numbers are accepted iteration counts. **Limit** means the solver had not accepted the case after 120 iterations. The direct modes set `surrogate none` and `equilibriumTolerance 0`. The unsplit modes set `beamLimit 0`, disabling both ordinary and noise-triggered beam detection. They do not change the macroscopic flux Jacobian or force the finest spectral modes.

## Paired timings and field differences

We timed the solver process once per mode on the same GitHub-hosted Ubuntu 24.04 runner for each row. The second study repeated the direct-unsplit case to allow this pairing. The three rows ran on different hosts. Compare columns within a row. Times exclude meshing, initialization and compilation.

| Refinement | Adaptive unsplit (s) | Direct unsplit (s) | Direct / adaptive | Density | Velocity | Temperature |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1.00 | 5.033 | 10.239 | 2.03 | 4.94e−6 | 8.49e−6 | 5.47e−6 |
| 1.25 | 16.453 | 40.126 | 2.44 | 5.01e−6 | 8.89e−6 | 1.22e−5 |
| 1.50 | 16.450 | 38.756 | 2.36 | 5.79e−6 | 1.05e−5 | 7.54e−6 |

The last three columns are ratios. For each field the numerator is the largest absolute difference over cells and components, and the denominator is the largest absolute direct-unsplit reference value. The two modes agree closely on a given grid. Physical resolution remains a separate issue. For adaptive unsplit, the change from 868 to 1,664 velocities was 0.0096% in streamwise force and 0.481% in heat relative to the 868-velocity result. Heat varied non-monotonically over the three grids. No spatial grid study, independent DSMC comparison or high-Mach validation is implied here. Cold, narrow beams may require the normal treatment.

## Run the diagnostic

```sh
boltzmannRun cylinder --method HardSphere --hs-mode standard-unsplit \
  --mach 1.5 --kn 1 --scheme vanAlbada --quality fast --cores 1 \
  --velocity-refinement 1.5 --steps 120 --tolerance 1e-5 --case hs-adaptive
```

Choose a new case directory for each comparison. With an explicit tolerance or a nondefault HS mode the launcher disables the early stop on steady loads. In Studio choose **Hard spheres** and open **Quality**. For a full comparison put the native programs and launcher on PATH, then use `python3 tests/hsConvergence.py 1.5` and repeat with 1 and 1.25.

[Initial comparison](https://github.com/Ehsan-Roohi/boltzmannFoam/actions/runs/53019946163) · [Paired unsplit runs](https://github.com/Ehsan-Roohi/boltzmannFoam/actions/runs/53020978943) · [Measurements](hs-016.csv) · [Field differences](hs-fields-016.csv)

The studies used double precision and -O2. The released programs use -O3. The CSV includes both runs of the direct-unsplit reference. A missing final audit is recorded as `nan`. A dash indicates that the macro CFL column never went blank. Loads from runs that hit the limit are diagnostic values only.
