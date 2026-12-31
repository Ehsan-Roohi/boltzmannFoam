# One-dimensional kinetic DG experiments

The separate `boltzmannRun dg` command advances populations on a uniform interval in space and a three-dimensional velocity lattice. It works with Python and NumPy, independently of OpenFOAM. In Studio select **Open 1D DG experiments** to run a small case, plot density, velocity or temperature, and export a CSV. All variables are dimensionless.

## Reproduce the checks

Choose a new output directory for each case.

```sh
boltzmannRun dg wave --degree 3 --cells 32 --nodes 3 --rate 0 --time .08 --case wave-p3
boltzmannRun dg shock-tube --degree 2 --cells 16 --nodes 3 --rate 1 --time .06 --case tube-p2
python3 tests/testDG.py
```

The CLI saves cell-average moments in `profile.csv`, a balance report in `summary.json` and Legendre coefficients, velocities and element centres in `modes.npz`. The coefficient axes are cell, mode and velocity. The zeroth mode gives the cell mean population. The balance vector contains mass, the three momentum components and kinetic energy, in that order. It subtracts both the initial integral and the time-integrated net inflow from the final integral.

## What is being solved

For each velocity, the coefficients represent a polynomial of degree 0 to 3 in each cell. Testing the kinetic equation with a Legendre basis gives a volume derivative term, an upwind flux shared by the two traces of each interface, and a projected collision term. P0 reduces to piecewise constant upwinding. The higher degrees evolve independent internal modes. This is a separate spatial discretization from the 21 finite-volume reconstructions.

The domain is [0, 1]. The wave starts with density 1 + 0.15 sin(2πx), zero mean velocity and unit temperature. Periodic free flight transports each population at its own velocity. The exact reference shifts x by −vₓt in the initial wave. The shock tube starts from equilibrium states (ρ, uₓ, T) of (1, 0, 1) and (0.125, 0, 0.8) separated at x = 0.5. Incoming populations at the ends stay fixed to their respective reservoir states.

The velocity cube spans [−3, 3] on each axis, with 3, 5 or 7 nodes per axis in the CLI. For elastic collisions, unordered velocity pairs with the same momentum and energy exchange population products toward their group average. The factor is the relative speed times `--rate`. A zero rate means free flight. The discrete model conserves the five invariants, but the lattice restricts scattering angles. It does not implement the native fast spectral integral or arbitrary 3D spatial meshes. A shock profile from this experiment alone cannot validate a physical hard-sphere gas.

The free wave uses RK4. Collisional runs and shock tubes use SSPRK3. Both use matching weights to integrate boundary fluxes. The shock limiter rescales nonconstant modes at quadrature nodes and endpoints while preserving cell means. Negative means stop the calculation. Positivity between the sampled points is not guaranteed. The time step decreases roughly as (degree + 1)⁻² at fixed cell count. Collisions can dominate cost because the number of velocity pairs grows quadratically in the number of velocities.

## Measured checks

For a smooth collisionless wave at t = 0.08 with 27 velocities, the table reports the quadrature approximation of the absolute population error summed over velocities and integrated over x. The last column uses log₂ of the 16-cell error divided by the 32-cell error.

| Degree | 8 cells | 16 cells | 32 cells | Observed order |
| --- | ---: | ---: | ---: | ---: |
| P0 | 2.27347e−2 | 1.16418e−2 | 5.92177e−3 | 0.975 |
| P1 | 2.21043e−3 | 5.43674e−4 | 1.34779e−4 | 2.012 |
| P2 | 1.52346e−4 | 1.87253e−5 | 2.33035e−6 | 3.006 |
| P3 | 7.47593e−6 | 4.60319e−7 | 2.87504e−8 | 4.001 |

In the 16-cell shock tube at t = 0.06 with 27 velocities and unit collision rate, the largest absolute balance defect over all four degrees and five moments was 5.56 × 10⁻¹⁶ or less. The minimum cell temperature stayed above 0.73. Balance measures conservation. The smooth-wave convergence orders do not apply at the shock.

[Read the numerical and Studio checks](https://github.com/Ehsan-Roohi/boltzmannFoam/actions/runs/53020783112) or [inspect the tests](../tests/testDG.py).
