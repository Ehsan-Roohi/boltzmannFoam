# The gas at the start of a run

A run starts from the fields `rhoN`, `momentum` and `linearKE`. In every cell the solver samples a Maxwellian
with their density, velocity and temperature on the nodes of the velocity grid. The sums over the nodes are not
exactly those of the gas that was asked for: the tails outside the ball are missing, and a sum is not an integral.
In a closed domain `fixMass()` then scales all of f, so that the mass is right. The temperature is not touched by
that, because f changes by the same factor everywhere.

Collisions conserve what they are given ([conservation.md](conservation.md)). So a gas that starts with the wrong
energy keeps it, and `tests/conservation.py`, which looks at changes after the first step, does not see it.

`initialMoments` measures this difference and can remove it. It is off by default, and a run without it is what it
was.

## Use

```
solution                            // in constant/boltzmannProperties
{
    initialMoments
    {
        mode        match;          // off (default), audit or match
        cellTable   no;             // default; yes: all numbers of every cell
    }
}
```

| mode | what it does |
|---|---|
| `off` | nothing |
| `audit` | measures mass, momentum and energy of every cell against the fields and reports them; f stays as it is |
| `match` | the same, and changes f of every cell so that the five moments are exact; stops the run if that is impossible |

`match` needs a build in double precision (`BOLTZMANN_PRECISION=DP`). `audit` works in both.

A run that continues from a written f is left alone, because its f need not be a Maxwellian.

The log has the result for the whole domain and for the worst cell at three stages: `sampled`, `stored` (after the
fit) and `realized` (after the mass of a closed domain has been set). `postProcessing/boltzmannFoam/initialMoments.csv`
has the same with more digits, and `initialMomentsCells.csv` one line for every cell. All numbers are relative: mass to
the mass of the fields, energy to their energy with the bulk motion, momentum to mass times sqrt(R T). 0.01 is 1 %.

## The fit

With q_k = w f_k/rho, the share of node k in the mass, and C = (v - U)/sqrt(R T) of the gas asked for, five sums have
to be right:

    sum_k p_k psi_k = (1, 0, 0, 0, 0),    psi = (1, C, (|C|^2 - 3)/2)

Of all p that satisfy this, `match` takes the one with the smallest relative entropy
sum_k (p_k log(p_k/q_k) - p_k + q_k). It has the form p_k = q_k exp(lambda . psi_k). No node becomes negative, and an
empty node stays empty. The five numbers lambda come from a Newton iteration with step halving, to 1e-13. The cell
is changed only after the numbers have been checked as they will be stored, to 1e-12. Where one half of f is stored,
the momentum in that direction is zero by symmetry, and its equation is left out. The exponential form is that of the
discrete equilibria of L. Mieussens, Math. Models Methods Appl. Sci. 10 (2000) 1121.

## When it stops

| in the message | meaning |
|---|---|
| `outside_support` | no f >= 0 on these nodes has this velocity and temperature |
| `boundary_support` | only an f that leaves nodes empty has |
| `rank_deficient` | the nodes cannot tell the five moments apart, for instance all in one plane |
| `symmetry_mismatch` | the gas moves in a direction in which one half of f is stored |
| `invalid_input` | negative or not finite f, no density, no temperature |
| `iteration_limit`, `line_search`, `storage` | the iteration has not converged, or the result cannot be stored |

All ranks stop together before a time step is written.

The first one can happen on the grid that the solver chooses itself. For a gas at rest and nodes at +-h/2, +-3h/2, ...
no distribution is colder than R T = h^2/4, and the grid follows the mean temperature of the start, not the coldest
cell. In a box with T = T0 (1 + 0.9 cos x) the coldest cell has 0.168 T0 and the nodes hold no less than 0.202 T0. Without
`match` the box starts with 1.2 % too much energy. A smaller `spacing` of the `velocityGrid` cures it.

## What it does not do

Five right moments do not make a small grid a good one. On a ball of 2.5 sqrt(R T) the fit is exact to rounding, and the
fourth moment is still 18 % too small. The log therefore has a line of its own if the fourth moment of a cell is more
than 1 % off, or if the fit has moved more than 1 % of the mass. These limits are for a first look only.

The fit acts once, at the start. It does not change inflow, walls, collisions or transport.

## Measured

Double precision, 40 steps of the box of eight cells of `tests/conservation.py`; T = T0 (1 + 0.3 cos x), gas at rest,
spacing 0.83 sqrt(R T0), collisions of hard spheres. With `NoBinaryCollision` the error of the start is the same.

| radius, sqrt(R T0) | energy of the start | largest error of the five totals in 40 steps with `match` |
|---|---|---|
| 4.5 | -2.65e-3 | 3.1e-15 |
| 6 | -1.27e-5 | 4.0e-15 |
| 7.5 | +7.1e-9 | 1.1e-15 |
| chosen by the solver, gas in motion | -1.33e-6 | 5.9e-16 |

In the wedge at Mach 10 (995 cells, 9328 nodes, quality fast) the free stream is colder than the spacing of the nodes, and
`VelocityGrid` already matches its moments on each axis. There all cells are right to 5e-16, `match` changes nothing, and the
measurement takes 0.1 s.

## Tests

    tests/checkInitialMoments.cpp       the fit alone: known answers and every way to fail
    tests/initialMoments.py             the solver, with starts from the fields and from files, on one and two ranks

Both are part of `tests/Alltest`. Runs with the full collision integral agree in the last digits only, with or without
this option, because FFTW chooses its algorithm by the clock. With the other models the files of `off` and `audit` are
equal byte by byte.
