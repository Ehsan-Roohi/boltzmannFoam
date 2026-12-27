# Time steps that leave f positive

A time step takes the loss of the collisions with the new f and the gain with the old one. What a cell loses by that is
given back at the end of the step (`conserveTimeStep`), with mass, momentum and energy right to rounding. In long steps
this makes f negative at some nodes, and then the run stops with a negative density or temperature.

`positiveTimeStep yes` keeps f >= 0 and the sums, for steps of any length that were tried (Courant numbers up to 200). It
is off by default, and a run without it is what it was.

## Use

```
solution                            // in constant/boltzmannProperties
{
    steady              no;
    positiveTimeStep    yes;        // default no
    maxTimeStepPasses   200;        // default; the run stops if a step needs more
}
```

For `timeScheme Euler`, all collision models, single and double precision, one or more ranks, and all schemes but
`limitedLinear`. Steady runs and `CrankNicolson` are refused. The log has one more line in each step:

    Positive time step              = 5 passes, 12 cells repeated, fluxes cut at 446 nodes

## When f becomes negative

Let b = dt nu and l = Courant number of what leaves the cell. Names in brackets are theorems in
[lean/TimeStep.lean](lean/TimeStep.lean).

**The sign at a node** (`restore_nonneg_iff`). The step gives back W p with W = f M/(f + M), M the Maxwellian of the
cell and p = L0 + L.c + L4 c^2/2. A node with f > 0 becomes negative if and only if p < -(1 + f/M). Where energy is
taken out, L4 < 0, and p falls below every bound far enough in the tail (`tail_negative`).

**When no other correction can help** (`emptying_iff`). A cell with gain = loss runs empty and nothing arrives. The
density that the fluxes leave is

    (1 + b - l b)/(1 + b + l)

of the old one, because what leaves contains gain whose loss has not been taken. A nonnegative f with this density
exists if and only if **l b <= 1 + b**. For l <= 1 that is always so (`courant_one`), and in a thin gas, b -> 0, at
every l. In a dense gas the bound is l <= 1 + 1/b, that of an explicit scheme (`dense_iff`).

**When the step is unstable** (`alternating_iff`). A ripple that changes its sign from cell to cell is multiplied in
each step by

    (1 + b)^2/(1 + b + 2 l) - b

which is within [-1, 1] if and only if **l (b - 1) <= 1 + b**. Beyond, it grows out of rounding, in uniform gas.

Both formulas against the solver without the option, BGK, a stream of 2500 m/s at 300 K, summed over the nodes:

| b | l | l b/(1 + b) | density left, formula | solver | with the option |
|---|---|---|---|---|---|
| 1 | 0.9 | 0.45 | 0.381 | 0.381 | 0.381, same step |
| 1 | 1.6 | 0.80 | 0.116 | 0.116 | 0.116 |
| 2 | 1.6 | 1.07 | -0.038 | -0.037, stops | 0.309 |
| 4 | 8 | 6.4 | -1.68 | -1.68, stops | 0.064 |
| 16 | 3.2 | 3.0 | -1.57 | -1.57, stops | 0.162 |

(the formula with what comes round the ring of 12 cells)

| b | l | l (b - 1)/(1 + b) | factor per step, formula | solver | with the option, first step |
|---|---|---|---|---|---|
| 1 | 8 | 0 | -0.776 | 0.775 | 0.06 |
| 2 | 2.9 | 0.97 | -0.973 | 0.976 | 0.15 |
| 2 | 3.2 | 1.07 | -1.038 | 1.040 | 0.14 |
| 4 | 4 | 2.4 | -2.070 | 2.073, stops in step 10 | 0.14 |
| 16 | 1.3 | 1.15 | -1.253 | 1.282, stops in step 19 | 0.18 |

## What the option does

1. **The change is only of the wrong shape.** If f + W p is negative somewhere, f exp(L.psi), psi = 1, c, c^2, with the
   same five moments takes its place (`addPositive`, `rescale`). It is positive, there is only one (`rescale_unique`), and
   of all f >= 0 with these moments it is the closest in relative entropy (`rescale_entropy`). L is the minimum of a
   convex function, found by Newton steps.
2. **There is no f >= 0**, or l b > 1 + b, with |u| + speed of sound in l. The step is repeated from the same f, with the
   gain G exp(L.psi) that has the mass, momentum and energy of what the last pass has lost to collisions. The collision
   integral is not evaluated again. Each pass is nonnegative on every mesh and for every step (`sweep_nonneg`), and the
   sums are right after each (`step_conserves`). The passes end when the amount to give back is below a fifth of the change
   of the cell in the step. Then the step damps what the original one amplifies, and a steady state stays one.
3. **The explicit parts of the fluxes**, second order and jumps at c.n = 0 between cells, are limited as in flux-corrected
   transport (S. T. Zalesak, J. Comput. Phys. 31 (1979) 335), so that no node gives away more than it has (`fct_nonneg`,
   `sweep_ge`). What leaves one cell still arrives in the next.
4. Periodic and processor boundaries are swept until they agree to 1e-10 instead of 1e-5, because mass is lost with the
   difference.

If none of 1 to 3 has anything to do, the step is the one without the option, bit by bit.

## Tests

`tests/positiveTimeStep.py`, part of `tests/Alltest`, ten seconds: lines of 12 cells, double precision.

| | steps done without, before the run stops | with the option | largest change of a sum | most passes |
|---|---|---|---|---|
| emptying: a dense cell in a fast stream, l = b = 4 | 0 of 6 | 6 of 6 | 2e-14 | 3 |
| ripple of 0.1 % in uniform gas, l = b = 4 | 9 of 12, f negative by 13 % | 12 of 12, damped | 7e-15 | 2 |
| beams of 2500 m/s against each other, Shakhov, Courant 40 | 0 of 6 | 6 of 6 | 2e-14 | 18 |
| the same, hard spheres, Courant 10 | 0 of 2 | 2 of 2 | 1e-14 | 11 |
| blast: a cell of 5000 K in 300 K, Shakhov, Courant 40 | 0 of 6 | 6 of 6 | 3e-14 | 12 |
| release into 1e-5 of the density, ellipsoidal BGK, vanAlbada, Courant 20 | 0 of 6 | 6 of 6 | 6e-15 | 10 |
| walls at 300 and 600 K, gas at 3000 K, Shakhov, Courant 40 | 0 of 8 | 8 of 8 | 6e-15 (mass) | 14 |

Courant numbers of the last five: with the fastest molecules, |u| + 6 sqrt(R T). f >= 0 at all nodes after all steps.
On two ranks the fields differ from those on one by 2e-11.

In 49 runs of a periodic box of 8 cells (BGK, ellipsoidal BGK, Shakhov, hard spheres, VHS, Carleman; upwind, vanAlbada, vanLeer,
linearUpwind; Courant 0.2 to 200) all ended with f >= 0 and the sums within 2e-10. Of 39 of them that were also run without
the option 26 stopped, and 11 of the others had negative f.

**Accuracy.** Error of the density at a fixed time against steps of Courant 0.1, mean over the cells, by the mean density:

| Courant | wave, without | with | beams of 1500 m/s, without | with | blast, without | with |
|---|---|---|---|---|---|---|
| 0.4 | 0.0015 | 0.0015 | 0.013 | 0.012 | 0.0038 | 0.0038 |
| 1.6 | 0.019 | 0.019 | 0.014 | 0.018 | 0.011 | 0.011 |
| 3.2 | 0.061 | 0.062 | stops | 0.11 | 0.015 | 0.015 |
| 6.4 | stops | 0.037 | stops | 0.17 | 0.031 | 0.049 |
| 12.8 | stops | 0.087 | stops | 0.39 | stops | 0.14 |

So the option makes long steps possible, not accurate: they are of first order. It is not more accurate where the original step works.

**A steady state.** Gas between walls at 300 and 600 K, n = 2e22 1/m3, heat flux in W/m2. The steady solver gives 3965.0;
3000 steps at Courant 0.5 give 3965.0 in 4.7 s; 60 steps at Courant 40 give 3965.6 in 0.5 s, and 40 at Courant 200 give 3966.2 in
0.7 s. The difference, 3e-4 at most, stays. It comes from the limit of item 3, which depends on dt: with first-order fluxes,
where nothing is cut, Courant 40 gives 5085.142 and the steady solver 5085.141.

## Limits

- That the passes end is not proved. In the tests they did, with 45 at most. If not, the run stops and says so.
- f >= 0 next to a diffuse wall is not proved with `oneSidedFluxes corrected`, because the jumps at walls belong to the mass
  balance of the wall and are not limited. In the tests there was no negative node.
- Force and heat in the log are those of f at the end of the step, not the mean of the step. That is so without the option
  too. In long steps they differ from what the gas gains.
- Memory for one more copy of f and work arrays. A pass costs a sweep of the transport.
- `positiveDistribution` looks at f after the step and does not help where no f >= 0 exists; it is not needed with this option.
