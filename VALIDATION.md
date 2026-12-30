# Validation of the v0.14-models.1 collision models

Unity CPU, OpenFOAM v2512, DP, FFTW 3.3.10. The linked library and programs were built under a separate prefix. No existing installation is needed apart from OpenFOAM and its dependencies.

## Measured results

The two-step unsteady check loaded each of the ten registered models in boltzmannFoam. The new models used an argon ball of radius 1431 m/s and spacing 119.25 m/s in a 40³ velocity cube. The initial temperature was approximately 273.15 K. The numbers below are the ratios reported by the startup linear response audit. The last column is the largest residual reported for the five projected collision invariants over two steps. Audit targets are derived from each model's transport law.

| Model | Stress ratio | Heat flux ratio | Max residual |
|---|---:|---:|---:|
| VariableSoftSphere | 0.99999469 | 0.99996656 | 1.08e-17 |
| GeneralizedSoftSphere | 1.00000150 | 1.00015803 | 8.39e-18 |
| LennardJones | 0.99995167 | 1.00026089 | 5.04e-18 |

The VSS velocity grid permits adaptive spectral truncation. The log records 32 modes in each direction for the two time steps. Both pair models use all 40 modes and two spectral evaluations per cell, including the equilibrium subtraction.

For VSS, the separate 320-step, one-cell calculation at 273.15 K, 88415 Pa, alpha 1.4, diameter 4.11e-10 m and omega 0.81 gave 2.1205868332e-5 Pa s from integrated deviatoric stress. This differs by +0.21677% from the supplied 2.116e-5 Pa s reference. The first-Sonine estimate inferred from the initial stress slope was 2.11599955e-5 Pa s. These two observables differ. Maximum relative mass and energy drifts were 1.71e-14 and 1.68e-14. No negative mass was measured. The 80-step alpha 1 run is a VHS limit check at a different resolution. It is excluded from the alpha 1.4 acceptance criterion.

## Independent checks and limitations

- The VSS kernel test compares the alpha 1 and VHS paths bitwise. At alpha 1.4 and 1.8 it checks rates before moment correction for omega 0.5, 0.81 and 1.
- The GSS temperature integral agrees with the rounded nonpolar Fan fit within 0.036% at five reduced temperatures. The LJ momentum-transfer cross section at five published energies differs by at most 0.041% from [Khrapak, Table I](https://arxiv.org/pdf/1404.5476#page=2) with bMaxSigma 6, 320 impact nodes and 160 orbit nodes. The standard solver uses bMaxSigma 3.5, 112 and 80 respectively. The refined result is a scattering check, not a bound on default flow errors.
- Before projection the 40³ spectral test at reduced temperatures 1, 2.28005 and 5 compared the mean frequency and stress and heat-flux relaxation with Maxwellian averages. The largest absolute LJ heat-rate discrepancy was 0.05591%. The LJ rate reference shares the scattering implementation. At 32³ the raw full-cube LJ heat-rate error was about 3.15% at reduced temperature 1. The native finite-ball check at 273.15 K on 32³ had a different error of −1.22%.
- The CLI and Studio request parser generated inputs for all ten models. Invalid combinations were rejected. The final app grid defaults passed the input tests. The original conservation option, positive control and grid-check suites passed 14 tests in total. Visual interaction with Studio was not tested.
- Steady startup was checked over two steps. VSS retained the default Shakhov warm start with the adjusted viscosity. Set surrogate none for full VSS from the first step. GSS and LJ used their full integrals directly.
- These checks cover elastic single-species collision physics and startup. They do not establish accuracy for a complete hypersonic flow, mixtures, reaction rates, or agreement with DSMC. No GPU model was added.

## Reproducing the checks

Follow the [build instructions](README.md) and execute tests/test-models.sh on a fresh allocation. The driver generates the kernel tests, the ten unsteady startup cases and the two VSS relaxation histories. The separate steady startup and coarse-resolution observations above are supplementary checks.
