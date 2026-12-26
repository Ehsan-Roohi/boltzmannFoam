# Mach 10 wedge checks for 0.12.1

The verification used OpenFOAM v2512, FFTW 3, MPI and double-precision phase-space arrays on the Unity cluster. It covers a monatomic argon wedge and the packaged regression suite. The runs in `results/` and the X-38 tutorial are separate, earlier measurements. The X-38 geometry is approximate and its smallest Kn case uses Shakhov only.

## Why the velocity grid matters

The original refined grid places an entire layer just 1.068535 m/s from zero streamwise velocity. Its spacing is 217.95431 m/s and its centre is (328 0 0) m/s. A finite correction for a jump across an aligned plane can then be large relative to the first node's own flux. The original Shakhov runs with and without `keepFluxes` reached 210 steps with a failed local residual check. Reducing relaxation to 0.25 did not resolve it.

Let z be the signed distance of the first node from the cut, in grid spacings. Write the first correction as h(k₀ J + W₀ Jₗ), with |Jₗ| ≤ |J|. The new bound is applied on lines with |k₀| + |W₀| > |z|/2. On the carrying side it limits |J| to |z| max(f₁,0) / (2 (|k₀| + |W₀|)) and restricts |Jₗ| correspondingly. On these lines the magnitude of the first correction along the grid line is at most h |z| max(f₁,0)/2. This is a bound on a single line contribution. It does not imply positivity of the complete discrete transport step.

Clipping the jump alone increased the absolute heat-flux error of the 5° free-molecular plate to 1.008%. Restricting the change to aligned families recovered plate accuracy but the full HS wedge then failed the residual check after 210 steps.

The new rule also transfers a portion of the missing leading flux to the next node on the same side. For nonnegative populations u on the carrying side and v across the cut, set r = (u − v)/(u + v) for u > v and zero otherwise. In units of h, the amount requested is r⁴ k₀(Jold − Jnew). This uses the same power of the contrast that suppresses the common slope in the reconstruction. The magnitude of the transfer is limited to max(0, (1 + |z|) f₂ / 2 − |W₁ Jₗ,new|). The transfer is zero when the second node is missing or the sign is inconsistent. For a completely one-sided jump this restores the leading line sum when there is sufficient budget. For a weak contrast it deliberately suppresses the transfer. It can change the momentum and energy quadrature, even when the leading sum is fully restored. Internal faces still use equal and opposite fluxes, and wall mass balance uses the same rule as transport. The unmodified high-order estimate does not apply where the limiter acts.

The corrected 5° plate in the current build gave −0.503% heat-flux error and −0.524% shear error. Both meet the original limit of 0.6%. All packaged regression tests passed. The periodic-box tests reported at most 3.7 × 10⁻¹⁴ after collision correction and a peak relative energy drift of 2.8 × 10⁻¹⁴.

With `refreshStalledCells yes`, the full solver also revisits cells with a failing equation audit, even if their drift is small relative to the free stream. The affected cells use a fresh gain until the next audit. A new nonfinite residual check fails explicitly. In HS and VHS cells that failed an audit, later full evaluations in the same run use the largest configured spectral level and bypass both the equilibrium shortcut and the cold-beam split. The independent audit uses this same direct evaluation for those cells. The wedge used 70 modes per axis at the finest level. The HS diagonal residual went from 0.024768 to 0.010191 and then 0.006434 on step 97. With the same transport limiter and the preceding adaptive collision path the last audit was 0.023469 at step 205, and that run reached the 210-step limit. This test does not isolate the effects of the mode count, beam split and equilibrium shortcut individually.

## Reproducible settings

For the symmetric half-domain, the wedge coordinates in metres are (0,0), (0.8643,−0.1524) and (0.8643,0.1524). The flow speed is 2624 m/s, density 1.127×10⁻⁶ kg/m³, free-stream temperature 200 K and diffuse wall temperature 500 K. The nominal Kn is 0.25. The reference length is 0.3048 m. The VHS mean free path used by the solver gives Kn = 0.23065. The mesh and decompositions were retained from the earlier checks.

```text
velocityGrid
{
    type ball;
    centre (328 0 0);
    radius 5383.4998;
    spacing 217.95431;
    oneSidedFluxes corrected;
}
ShakhovCoeffs { Tref 1000; keepFluxes yes; }
solution
{
    steady yes;
    tolerance 0.01;
    fullInterval 6;
    surrogateStart 0;
    surrogateTolerance 0.0025;
    steadyFluxTolerance 1e-4;
    positiveDistribution yes;
    refreshStalledCells yes;
}
```

This excerpt is for the fine velocity test. The other Shakhov calculation changes only `keepFluxes` to `no`. The base and spatially refined meshes use a spacing of 257.18608 m/s. Full-integral runs use `surrogateStart 80`, angular rule 26 and equilibrium tolerance 0.001. HS uses a diameter of 4.17×10⁻¹⁰ m. VHS and Shakhov use 3.595×10⁻¹⁰ m at 1000 K and a viscosity exponent of 0.734.

## Acceptance and loads

The solver must declare convergence with a final diagonal residual below 0.01. The integrated mass, momentum and energy imbalances must each be at most 0.0001. Each imbalance uses the magnitude of the net flux divided by half the sum of the magnitudes of the face fluxes. The independent check sums the saved surface data, compares the result to the log and recomputes the wall loads. The largest logged post-correction collision defect must stay below 10⁻¹⁰. The two tolerances for the flow and the separate collision check measure different errors.

The [SPARTA comparisons](../results/references/wedge/README) use a matching molecular law. The reference drag and heat per unit span are 1.7096 N/m and 1932.7 W/m for VHS and 1.4189 N/m and 1550.5 W/m for HS.

| Case | Cells | Velocity nodes | Steps | Residual | Mass | Momentum | Energy | Drag (N/m) | Heat (W/m) | Drag error | Heat error |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| HS | 1540 | 19176 | 97 | 0.006434 | 1.24E-006 | 6.50E-007 | 1.11E-007 | 1.417901 | 1553.007 | -0.070% | +0.162% |
| VHS | 1540 | 19176 | 63 | 0.008892 | 2.96E-006 | 2.03E-006 | 8.45E-007 | 1.707325 | 1933.351 | -0.133% | +0.034% |
| Shakhov off | 1540 | 19176 | 25 | 0.006328 | 5.07E-006 | 4.74E-006 | 5.29E-006 | 1.763516 | 2009.198 | +3.154% | +3.958% |
| Shakhov on | 1540 | 19176 | 25 | 0.006272 | 5.37E-006 | 2.30E-006 | 2.80E-006 | 1.749849 | 1994.917 | +2.354% | +3.219% |
| Shakhov off | 2461 | 19176 | 27 | 0.005886 | 5.33E-006 | 3.13E-006 | 3.43E-006 | 1.762384 | 2007.456 | +3.088% | +3.868% |
| Shakhov on | 2461 | 19176 | 25 | 0.006135 | 2.38E-006 | 2.32E-006 | 1.05E-006 | 1.748868 | 1993.355 | +2.297% | +3.138% |
| Shakhov off | 1540 | 31616 | 23 | 0.002463 | 2.08E-005 | 1.19E-005 | 1.07E-005 | 1.763447 | 2009.252 | +3.150% | +3.961% |
| Shakhov on | 1540 | 31616 | 23 | 0.003902 | 2.23E-005 | 1.78E-005 | 1.79E-005 | 1.749760 | 1995.026 | +2.349% | +3.225% |

The six Shakhov runs compare identical inputs within each pair apart from `keepFluxes`. On the finest velocity grid, both calculations reached the residual and flux criteria in 23 steps. A change in integrated drag does not establish local heat-flux accuracy or a grid-convergence order. Solver wall times on heterogeneous nodes do not establish a speedup.

## Isolating the fourth moment

On the same 1,540-cell mesh, a diagnostic calculation on the supplied pre-limiter source omitted only the fourth-moment condition from the active basis. It gave 1.69859 N/m. Retaining the condition gave 1.70714 N/m. The constraint targets the evolution of the fourth moment during collisions. The five invariants remain mass, three momentum components and energy. This diagnostic variant is excluded from the solver.
