# boltzmannFoam 0.14 with VSS, GSS and Lennard–Jones

Experimental source release v0.14-models.1 for the native OpenFOAM CPU solver. This release builds on v0.14. For the stable v0.15 release, see [GitHub releases](https://github.com/Ehsan-Roohi/boltzmannFoam/releases/tag/v0.15). The runtime table now has ten entries. The original seven names are preserved. The separate CUDA cavity-d1 benchmark remains hard-sphere only. This package has no precompiled release binaries or installer. The upstream README in README-upstream.md describes the unmodified 0.14 release.

## Build in an allocated Linux environment

Use an OpenFOAM development environment with wmake, FFTW3 headers and the double and single libraries. The tests use Python 3, NumPy and SciPy. The tested configuration used OpenFOAM v2512, FFTW 3.3.10 and double phase-space precision. Build the library and applications together in a fresh tree because the collision model interface changed. Source model-env.sh again in a new shell after loading OpenFOAM.

~~~bash
source ./model-env.sh
export WM_NCOMPPROCS=1
bash ./Allwmake
ldd "$FOAM_USER_APPBIN/boltzmannFoam" | grep libBoltzmann
python3 app/boltzmannRun --help
bash tests/test-models.sh
~~~

The linked library should be under this tree's local/lib. To start the optional user interface in a graphical session use `python3 app/boltzmannStudio`. The following commands are alternative case examples. Use an allocated compute node with enough memory. Mesh and velocity convergence must be checked for the selected flow.

~~~bash
python3 app/boltzmannRun sphere --mach 1 --gas Ar --method VariableSoftSphere --diameter 4.11e-10 --omega 0.81 --tref 273.15 --scattering-alpha 1.4
python3 app/boltzmannRun sphere --mach 1 --gas Ar --method GeneralizedSoftSphere --diameter 3.405e-10 --epsilon-over-k 119.8 --scattering-alpha 1.5
python3 app/boltzmannRun sphere --mach 1 --gas Ar --method LennardJones --diameter 3.405e-10 --epsilon-over-k 119.8 --b-max-sigma 3.5
~~~

In the app, `--alpha` is the angle of attack in degrees. `--scattering-alpha` is the soft-sphere exponent. The new options also appear in Studio. Changing gas or method clears the molecular entries. The air and N2 options of the older application supply effective masses only. No mixture, internal-energy exchange or reaction mechanism is implemented here.

| Runtime name | Model |
|---|---|
| HardSphere | spectral hard spheres |
| VariableHardSphere | spectral VHS |
| VariableSoftSphere | spectral VSS |
| GeneralizedSoftSphere | spectral nonpolar Fan GSS |
| LennardJones | spectral classical 12–6 pair scattering |
| CarlemanHardSphere | discrete velocity hard spheres |
| Shakhov | relaxation |
| EllipsoidalBGK | relaxation |
| BGK | relaxation |
| NoBinaryCollision | collisionless transport |

## Native case dictionaries

Select one model at a time in constant/boltzmannProperties. The snippets assume an existing single-species case with a spectral ball grid. For the VSS check the argon entry in moleculeProperties has mass 6.63e-26 kg, diameter 4.11e-10 m, omega 0.81 and zero internal degrees of freedom. This diameter and reference temperature must be supplied to reproduce the test. The app's older gas table has a different default argon diameter.

~~~
BinaryCollisionModel VariableSoftSphere;
VariableSoftSphereCoeffs
{
    Tref 273.15;
    scatteringAlpha 1.4;
    kernelTerms 12;
    angularRule 50;
}
~~~

The VSS total area is the Bird VHS area. At uniform u on [0,1] the angle obeys cos(chi) = 2 u^(1/alpha) − 1. The spectral gain uses the corresponding angular density in the Carleman variables. The second angular moment gives a transport multiplier 6 alpha / ((alpha+1)(alpha+2)). The implementation carries it through the stress, heat flux, fourth moment, beam split and viscosity of a relaxation surrogate. The temperature dependence of viscosity retains the existing power-law approximation. Exponents from 1 to 2 are supported. At alpha = 1 omit kernelTerms to recover the original one-term VHS defaults. At other values the Gaussian expansion uses 12 terms by default and accepts 2 through 24.

For both pair models, set diameter to the potential length sigma in metres. Use omega 0.5 as the neutral entry in the shared molecular dictionary. The pair collision integral and the first Chapman–Enskog viscosity use the pair law with the specified energy scale. Do not copy a VHS reference diameter. The app defaults for Ar are sigma = 3.405e-10 m and epsilon/k = 119.8 K. For other species supply both values. For pair potentials the app defines nominal Kn from 1/(sqrt(2) pi sigma^2 n L). For comparisons at the same density set `--density` explicitly in kg/m³.

~~~
BinaryCollisionModel GeneralizedSoftSphere;
GeneralizedSoftSphereCoeffs
{
    epsilonOverK 119.8;
    scatteringAlpha 1.5;
    angularRule 50;
}
~~~

For identical molecules define E* = m g²/(4 epsilon). The nonpolar GSS model uses total area divided by sigma² equal to 3.962 E*^(-0.133) + 4.558 E*^(-1.25). The angular law has the same form as VSS. The default exponent 1.5 belongs to this fit. Other exponents alter its transport coefficients. Polar Stockmayer terms are outside this implementation.

~~~
BinaryCollisionModel LennardJones;
LennardJonesCoeffs
{
    epsilonOverK 119.8;
    bMaxSigma 3.5;
    angularRule 50;
    radialNodes 36;
    speedNodes 96;
    impactNodes 112;
    orbitNodes 80;
}
~~~

The Lennard–Jones potential is 4 epsilon [(sigma/r)^12 − (sigma/r)^6]. The classical trajectory integral uses the outer turning point, removes its square-root singularity and splits the impact quadrature around orbiting when present. The impact cutoff is finite. Check convergence in bMaxSigma, impactNodes, orbitNodes and speedNodes, especially for cold cases. The default bMaxSigma of 3.5 is adjustable from 1 to 20. Higher cutoffs make the loss larger and near-forward cancellation more sensitive to velocity resolution.

## Numerical limits

- Both pair models integrate over relative speed and differential cross section. The orthogonal flight lengths are g cos(chi/2) and g sin(chi/2). Interpolation in squared lengths, symmetrization for identical molecules and cosine and Bessel multipliers give a separated spectral gain and the associated loss. The same quadrature sets the first-Sonine viscosity for LJ through a reduced-energy table. GSS uses the analytical temperature integral.
- A second spectral evaluation subtracts the local discrete equilibrium residual. The solver applies its original five-invariant projection and positivity controls. The startup audit now reduces its trial perturbation if necessary to keep the test distribution positive. This changes the diagnostic amplitude across models, with no change to acceptance tolerances or physical time stepping.
- Pair cases use no Shakhov surrogate, including mesh studies. They do not use the VHS split-beam acceleration. Use `surrogate none` or leave it unset. Validate cold beams, wall layers and high Mach flows separately. Use a Lebedev rule such as 50. The pair default cutoff is 1.5 times the velocity ball radius. collisionModes defaults to the velocity cube width. An explicit value must be even and at most the cube width.
- Pair radialNodes accepts 12 to 128. Increasing the cube size can require increasing this order too. The two main tables use about 16 × radialNodes × directions × N² × (N/2+1) bytes per MPI rank in DP, before other storage. At N=40, 36 radial nodes and 25 directions this is about 484 MB. The application's time and memory figures are rough estimates.
- On a coarse 32³ cube the LJ heat-flux audit was about 1.22% low even with a positive test distribution. In the same homogeneous test at 40³ it was about 0.026% high. The app limits the base spacing to 0.50 (LJ) or 0.625 (GSS) times the colder reference thermal speed before the requested refinement. Convergence remains a per-case check.

## References

- [VSS scattering convention](https://www.mdpi.com/2072-666X/11/9/784)
- [Fan, generalized soft spheres, Eqs. 19–24](https://paperzz.com/doc/7564312/366_1.pdf)
- [Khrapak, Lennard–Jones momentum-transfer cross sections, Table I](https://arxiv.org/pdf/1404.5476#page=2)
- [Argon potential parameters, CCP5 newsletter](https://www.ccp5.ac.uk/wp-content/uploads/2023/03/CCP5_Newsletter_1986_09_22.pdf#page=30)

See [VALIDATION.md](VALIDATION.md) for measured results and the reproducible checks in [tests](tests). The source remains under the included GPL license.
