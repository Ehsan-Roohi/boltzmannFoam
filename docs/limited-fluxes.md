# One-sided fluxes that leave f positive

In a steady run the update of f has a guard: a node that would fall below zero keeps a tenth of its value instead
(`sweepBin` in `BoltzmannCloudMove.C`). It is meant for the first steps. On some meshes it still acts at the end. Then
f does not change any more, but the equation is not satisfied at these nodes, and what is missing is a source of
mass, momentum and energy. The log does not show it unless the audit is stricter than the residual that stays.

`oneSidedFluxes limited` removes the cause. It is off by default, and a run without it is what it was.

## Use

```
velocityGrid                        // in constant/boltzmannProperties
{
    ...
    oneSidedFluxes  limited;        // corrected (default), plain or limited
}
```

For steady runs, all collision models, one or more ranks. Time steps are refused: the guard does not act there.
The audit prints one more line, the number of nodes where the limit acts and the number that the guard still holds. The
second number should be 0 at the end, or a few nodes where the tolerance is loose.

## The cause

At a wall f jumps where c.n = 0. `corrected`, the default, adds the part of the flux that the sum over the nodes misses
there (`VelocityJumps.H`). Through a face between two cells goes the mean of the corrections of both. Where f falls
steeply from one cell to the next, as at the edge of a wake, the correction of the full cell takes more from a node of
the empty one than arrives there. The steady f of this node is negative, and the guard holds it at zero.

Wedge at Mach 10, Kn 0.25, Shakhov model, 995 cells, step 70:

| | nodes held by the guard | mass over all boundaries |
|---|---|---|
| `corrected` | 739 in 110 cells, the same since step 30 | 3.6e-6, constant |
| `corrected`, guard switched off in a test build | 0, but f is negative by up to 7 % of the density of a cell | 2e-9, falling |
| `plain` | 0 | 1e-9, falling |

So neither the guard alone nor the second-order scheme is the cause. Without the guard the sums close, but f is negative.

## The limit

The flux itself is limited, on both sides of the face, as in flux-corrected transport (S. T. Zalesak, J. Comput. Phys. 31
(1979) 335). For cell c and node k let

    B    = V G + what arrives - what leaves beyond the upwind flux of f       without the jumps
    T    = sum over the faces of what the jumps take from the node
    s    = min(1, max(B, 0)/T)

Each face multiplies what its jump takes from a node by the s of the cell that gives. Three things follow:

- What one cell loses the other one gains, node by node. The sums of mass, momentum and energy over the cells do not
  change, whatever s is.
- The update of a node is not negative as long as B is not and the neighbours do not change: B - sT >= 0.
- Where no node lacks anything s = 1, and the flux is that of `corrected`.

A second pass adds to B what the jumps are certain to bring, computed with the s of the first pass. The s can only grow
by that, so the bound holds. At coupled faces both sides use the s of the giving cell.

The fluxes through walls and open boundaries stay those of `corrected`, since the balance of mass at the wall uses them.
They count in B. The bound is therefore not a proof that f >= 0 at every node. In the runs below the negative part of f is
at most 2.4e-7 of the density of a cell.

## Measured

Double precision, December 2026. "Sums" is the largest of mass, momentum and energy over all boundaries, in units of
half the sum of the magnitudes of all faces, as for `steadyFluxTolerance`. "Residual" is the diagonal norm of the audit.

| case | cells | fluxes | steps | residual | sums | drag, N/m | heat, W/m |
|---|---|---|---|---|---|---|---|
| wedge, slope 0.2, Shakhov | 995 | `corrected` | 90, not converged | 1.4e-2 | 3.6e-6 | 0.805137 | 954.413 |
| | | `limited` | 83 | 9.9e-7 | 4.5e-10 | 0.805129 | 954.404 |
| the same, no collisions | 1652 | `corrected` | 60, not converged | 1.9e-2 | 4.0e-6 | 0.912202 | 1124.966 |
| | | `limited` | 52 | 8.5e-5 | 3.4e-9 | 0.912201 | 1124.966 |
| the same, full integral (VHS) | 995 | `corrected` | 90, not converged | 3.4e-2 | 3.9e-6 | 0.773704 | 908.25 |
| | | `limited` | 52 | 3.7e-3 | 1.1e-5 | 0.773675 | 908.42 |
| wedge of 10 degrees, `wedge-verification.md`, Shakhov | 1543 | `corrected` | 80, not converged | 6.2e-3 | 8.0e-7 | 1.763309 | 2009.060 |
| | | `limited` | 65 | 7.8e-6 | 2.2e-9 | 1.763305 | 2009.057 |
| the same, full integral (VHS) | 1540 | `corrected`, published | 63 | 8.9e-3 | 3.0e-6 | 1.707325 | 1933.351 |
| | 1543 | `limited` | 56 | 8.8e-3 | 6.2e-6 | 1.707203 | 1933.211 |
| cylinder, Shakhov | 904 | `corrected` | 80, end of the run | | 1.1e-8 | 2.085912 | 1741.673 |
| | | `limited` | 80, end of the run | | 2.1e-8 | 2.085912 | 1741.673 |

The runs with VHS have the options of the wedge runs in `wedge-verification.md`: tolerance 0.01, `positiveDistribution` and
`refreshStalledCells`. That is why their sums are larger. The others have `steadyFluxTolerance` 1e-7 (1e-8 without
collisions) and the tolerance 1e-5 (first pair), 0.01 (no collisions) or 1e-4. Sums and loads are those of the last
results on disk. For the cylinder and for `corrected` on 1543 cells that is step 50. The meshes of 1543 and 904 cells
are those that `boltzmannRun` makes for the published runs. The loads agree with the published ones, 1.7631 N/m and
2009.1 W/m for the wedge and 1741.8 W/m for the cylinder, to 1e-4.

- With the Shakhov model or without collisions `corrected` meets none of the stricter tolerances on a wedge: one or a few
  cells behind the trailing edge keep a residual. On 1543 cells it is 6.2e-3, just below a tolerance of 0.01, so a run
  with this tolerance ends normally. With VHS on 995 cells it stays above 0.01, and the run does not end.
- With VHS on 1543 cells the tolerance of 0.01 is met with both, and the sums are those of the iteration, not of the
  fluxes. The values for `corrected` are the published ones on 1540 cells: this run was not repeated here.
- The number of nodes held at the end is 0, or 3 and 4 in the runs with VHS.
- The cylinder does not have the fault, and nothing changes. It did not reach 1e-4 in 80 steps with either.
- Drag and heat change by less than 2e-4 in all pairs of the table. Against DSMC the Shakhov wedge stays at +3.1 % in drag and
  +4.0 % in heat: that is the collision model.
- Without collisions the heating coefficient of the first faces is 0.1901, the exact value 0.1904, with both.

The 400 cells of the test are a harder case. With `corrected` the pressure still changes by 4 to 27 % of that of the free
stream in every step up to step 300, and the sums stay near 1e-4. With `limited` the run converges in 53 steps, with sums
of 7e-10.

## Cost

With the Shakhov model a step takes about 25 % longer, because nearly all of its time goes into transport. With the full
integral (VHS, 995 cells) it was 6 % over 52 steps.

## Limits

- It does not make the correction more accurate. Where the limit acts, a part of it is missing.
- It does not touch time steps. There `conserveTimeStep` can still make f negative at large
  Courant numbers; see [positive-time-steps.md](positive-time-steps.md).
- Loads that were converged before do not improve: the error that it removes is small against that of the mesh, the
  velocity grid and the collision model.

## Test

    tests/limitedFluxes.py              part of tests/Alltest

A wedge of 400 cells that shows the fault, on one and two ranks.
