# boltzmannFoam 0.15.1 verification

Version 0.15.1 adds three elastic, single-species collision models to the [0.15 solver](release-015.md). The changes to the native solver, CLI and Studio build on commit [a285581](https://github.com/Ehsan-Roohi/boltzmannFoam/commit/a285581739ff6259ea8e055c9183941a3c0cdb14). The [collision model guide](collision-models.md) contains input examples and numerical limits.

## Reproducing the tests

For the new models, follow the source build instructions in the model guide and run `bash tests/test-models.sh`. The test driver needs Python 3, NumPy, SciPy, a C++ compiler and FFTW. It checks the VSS limit, the pair cross sections, the spectral integrals before projection, CLI and Studio inputs, and the homogeneous cases below. The collision tests are CPU runs in double precision.

The [Ubuntu workflow](https://github.com/Ehsan-Roohi/boltzmannFoam/actions/runs/52845100461) builds the generic x86-64, AVX2/FMA and ARM64 packages with OpenFOAM v1912. It runs the original test suite plus case generation and two time steps for each registered model. The installer checks VERSION and SHA256SUMS for each native package. The build record identifies the source commit and compiler flags.

## Native solver on Unity

The OpenFOAM v2512 build used FFTW 3.3.10. All ten models completed two time steps on a single argon cell. For the three new models the velocity ball had radius 1431 m/s and spacing 119.25 m/s on a 40³ cube. The diagnostic compares the initial relaxation rate with the first-Sonine prediction for the same collision law, at approximately 273.15 K.

| Model | Stress rate / target | Heat-flux rate / target | Largest post-projection residual |
|---|---:|---:|---:|
| VariableSoftSphere | 0.99999469 | 0.99996656 | 3.69e-18 |
| GeneralizedSoftSphere | 1.00000150 | 1.00015803 | 6.91e-18 |
| LennardJones | 0.99995167 | 1.00026089 | 5.04e-18 |

The independent VSS relaxation case used a homogeneous gas at 273.15 K and 88415 Pa, diameter 4.11e-10 m, omega 0.81, alpha 1.4 and 7,208 velocity nodes. Integration of the normalized deviatoric stress over 320 time steps gave 2.12058683e-5 Pa s. This is 0.21677% above the 2.116e-5 Pa s benchmark target, within the 0.5% test criterion. The initial stress slope implies 2.11599955e-5 Pa s. The maximum mass and energy drifts were 1.71e-14 and 1.68e-14. No negative mass was measured.

The gas-at-rest check measured 6.6e-14 for the largest normalized discrepancy in mass, momentum and energy relative to the starting fields. The symmetry-plane regression compared the heat flux at 24 wall faces of a half cylinder with the corresponding faces in a full cylinder. The maximum difference was 0.034% of peak flux. Suppressing the image cells reduced the stagnation heat flux by 7.3% in this diagnostic. The conservation options, positive controls and grid-check suites passed 14 Python tests.

## Cross sections and limits

- At alpha 1, the uncorrected VSS operator reproduces the corresponding one-term VHS result bit for bit. The kernel test also covers alpha 1.4 and 1.8 with omega 0.5, 0.81 and 1.
- The analytical nonpolar GSS transport integral agrees with the [rounded Fan fit](https://paperzz.com/doc/7564312/366_1.pdf) to within 0.036% at the five sampled temperatures.
- At five energies the classical LJ momentum-transfer cross section agreed with [Khrapak, Table I](https://arxiv.org/pdf/1404.5476#page=2) to within 0.041% using bMaxSigma 6, 320 impact nodes and 160 orbit nodes. These settings refine the default scattering quadrature. The result applies to the cross sections only.
- On the 40³ cube the raw pair test compared stress and heat-flux relaxation with Maxwellian averages at reduced temperatures 1, 2.28005 and 5. The largest measured LJ heat-rate error was 0.05591%. The transport reference uses the same trajectory integrator. The agreement depends on velocity resolution and the impact cutoff.
- No new full-flow DSMC comparison is claimed for VSS, GSS or LJ. The cylinder comparisons in the main README use earlier VHS runs. The separate GPU cavity benchmark is unchanged.
