# Mass, momentum and energy

Does the collision term of boltzmannFoam conserve mass, momentum and energy? The fast spectral
operator alone does not: it misses momentum and energy by 1e-5 to 1e-3 of what collides. The term that
the solver uses does, in every cell and every step, to rounding. This page has the proof, the
measurements, a fault that the question has brought to light (mended in 0.12.1), and what holds for the
moments beyond these five.

The question, the five separate moments of the operator, the effect of the gain that is cut off at zero, the
counterexample with the limit of the loss frequency and the identity that splits what is left in two come from
three review notes on versions 0.11 and 0.12.

## What happens in a cell

The unknown is f at the nodes v_k of a velocity grid with weight w. A collision model gives a gain G_k
and a loss frequency nu_k, by the spectral method, a relaxation model or node pairs. Then, for every model:

1. A gain below zero is set to zero. With the loss as it is, this can only add energy:
   w sum_k |v_k|²/2 max(-G_k, 0). Where the operator has lost energy, that can even bring the sum closer to zero.
2. The five sums that should vanish are taken, with psi = (1, C, |C|²/2 - 3/2) and C the velocity
   relative to the gas in units of its thermal speed:

       d_i = w sum_k psi_i(v_k) (G_k - nu_k f_k)

3. With the weights W_k = f_k M_k/(f_k + M_k), M the local Maxwellian, and W_k = 0 where f_k is not
   positive, five numbers L follow from

       sum_i A_ij L_i = d_j,      A_ij = w sum_k W_k psi_i(v_k) psi_j(v_k)

4. The collision term becomes

       G_k - nu_k f_k - W_k p_k,   p_k = sum_i L_i psi_i(v_k)

   as a change of the frequency, nu'_k = nu_k + W_k p_k/f_k, where that leaves at least nu_k/10. Where it
   does not, nu'_k = nu_k/10 and the gain takes the rest, G'_k = G_k + (nu'_k - nu_k) f_k - W_k p_k.

## Proof

**The five sums vanish.** Whichever way step 4 is done, G'_k - nu'_k f_k = G_k - nu_k f_k - W_k p_k. So

    w sum_k psi_j (G'_k - nu'_k f_k) = d_j - sum_i A_ij L_i = 0.

This is algebra. It holds for every G and nu, right or wrong, for every number of nodes and modes, for
every cross-section and for relaxation models. The functions psi span the same space as (1, v, |v|²), so
mass, momentum and energy are kept in any frame.

**L exists.** For any numbers x, sum_ij x_i A_ij x_j = w sum_k W_k (x.psi(v_k))². No term is negative, and the
sum is zero only if x.psi vanishes at every node with f_k > 0. x.psi = 0 is the equation of a sphere or
a plane, so A can only be singular if all nodes that hold molecules lie on one sphere or in one plane.

**Nothing becomes negative.** nu' is at least nu/10. Where the gain is changed, W_k p_k < -0.9 nu_k f_k, and
G'_k - G_k = -0.9 nu_k f_k - W_k p_k > 0. With G' >= 0 and nu' > 0 the implicit first-order step
f = (inflow + G')/(outflow + nu') is positive.

**A lattice is no obstacle.** One molecule with a velocity v between the nodes cannot be put on them without
adding energy, if no share is negative: the shares p_i that keep mass and momentum add
m/2 sum_i p_i |v_i - v|², at least m d²/2 with d the distance to the nearest node. No number of nodes helps. That
is a theorem about one molecule. A cell holds a whole population, and its correction takes a little from some nodes and
gives it to others, all of them together: 600 to 30 000 numbers for five equations. The kernel
`CarlemanHardSphere` keeps the invariants even without any correction: there pairs of nodes collide into pairs of
nodes, and each such event keeps them.

**The rest of a step.** Transport takes one flux for each face, with both signs, so that the sum over the
cells leaves only the boundaries. A diffuse wall sends back as many molecules as arrive, summed over
the same nodes. In a time step the loss is taken with the new f; the difference is given back with the same
five equations (`addConserved`). In a steady flow all terms refer to one f, and what comes in through the
boundaries is what goes out, up to the change that the last iteration still makes.

In exact rational arithmetic, 20 cells of 216 nodes with random f, G and nu, 477 of whose nodes reach
the limit of the frequency: all 100 sums are the number zero.

## Measured

All numbers in this section are the largest of the five sums, in units of the collisions w sum_k nu_k f_k
in the cell, if nothing else is said. They are formed in extended precision from the gain and the loss that
the solver works with.

**One step of a temperature wave.** The case of the second review note: eight cells, T = 1 + 0.3 cos, velocity
grid of radius 4.5 and spacing 0.83, rule with 50 directions, time step 0.01. Change of the energy of the
cell by its collisions, in millionths of that energy:

| cell | T | operator alone | negative gain cut off | used, single precision | used, double precision |
|---|---|---|---|---|---|
| 0, hot | 1.27 | -702.6 | -702.6 | 2e-4 | 8e-13 |
| 1 | 1.11 | -283.2 | -283.2 | 1e-3 | 9e-14 |
| 2 | 0.89 | -14.1 | -14.1 | 2e-5 | 3e-12 |
| 3, cold | 0.72 | +124.7 | +156.7 | -2e-4 | 8e-13 |

The note has 1.93 and 2944 for cell 3, for the operator on all nodes of the cube. The solver has nodes inside
the ball only. Most of the energy that the cut adds belongs to nodes outside; on the other hand hot gas
loses what is scattered out of the ball. The correction does not ask where a defect comes from.

**Every way through the collisions**, box with a gas in motion, 10 to 160 steps:

| way | before the correction | after it, single | double |
|---|---|---|---|
| full integral | 6.0e-6 | 1.6e-8 | 3.7e-17 |
| gas close to equilibrium, Shakhov form | 7.4e-7 | 1.0e-8 | 1.4e-17 |
| cold beam in a gas, Maxwellian beam and pairs apart | 1.5e-3 | 2.3e-8 | 9.9e-16 |
| steps between two full evaluations | 5.7e-6 | 3.0e-8 | 3.4e-17 |
| Shakhov model, two streams, loss frequency at its limit | 0.44 | 1.5e-8 | 1.6e-14 |

**The two parts of what is left.** With q the collision term after step 1, c = W p the correction that is meant,
c' the one that is made, and A the five sums:

    A (q - c') = (A q - A c) + A (c - c')

The first part is the error of the five equations, the second that of any change to the correction, such as a limit. Both,
largest of the five sums and of all cells and steps, on every path through `collide` and `follow`, from boxes, a
duct and a wedge at Mach 10 (`VariableHardSphere`, quality fast):

| path | before | A q - A c | A (c - c'), single | double | A (c - c') by the rule of 0.12 |
|---|---|---|---|---|---|
| `collide`, full integral | 6.0e-6 | 1.4e-16 | 9e-9 | 6e-17 | 2e-17 |
| `collide`, close to equilibrium | 7.1e-4 | 2e-16 | 2.6e-8 | 2e-17 | 5e-17 |
| `collide`, beam apart | 1.5e-3 | 1.0e-14 | 2.4e-8 | 5e-17 | 6e-17 |
| `follow`, full integral | 1.0e-6 | 1.4e-16 | 2.3e-8 | 1e-17 | **1.0e-6** |
| `follow`, beam apart (`matchGain`) | 5.2e-4 | 1.5e-14 | 3.1e-8 | | 9e-17 |
| Shakhov | 9.0e-6 | 3e-16 | 2.1e-8 | 1e-17 | 1e-17 |
| Shakhov, two streams, 25 of 326 with the frequency at its limit | 0.44 | 4e-14 | 2.7e-8 | 5e-17 | **4.7e-2** |
| ellipsoidal BGK, BGK | 6.3e-6 | 3e-16 | 2.4e-8 | 2e-17 | 2e-17 |

The equations are solved to rounding everywhere. In two places 0.12 did not make the correction that was meant: at the limit of
the frequency, and in `follow`, which left it out where the defect was already below 1e-6. In a tilted duct that was so in
each of 4175 calls, and the log, written by `conserve`, did not show it. `matchGain` cuts numbers off too, but `conserve`
comes after it and has the last word. The sums of the first three columns are formed in double precision; the last column is without the rounding of the stored
numbers.

How large can the rounding be? A gain and a loss that are stored with a relative error e each leave at most
e w sum_k (G_k + nu_k f_k) |psi_i(v_k)|, a few times e of what collides: some 1e-7 with e = 6e-8 in single precision, some 1e-16
in double. In a plane flow half of the nodes are stored, for v_z > 0. The sum of the momentum along z vanishes because the other half is the
mirror image, and four equations are left.

**A long run.** The same box, 5000 time steps with the full integral in every step. From the first step to the
last the momentum changes by 4e-8 of n m sqrt(R T) and the energy by 6e-8 in single precision. In double precision all 12
digits in the log stay the same. The mass of a closed box is set back to its first value after every step; what that
takes away is at most 6e-8 and 8e-16.

**Negative f.** The loss is implicit and the gain is not negative, so a step of first order keeps f positive. The limiter of
the second-order scheme does not quite: in the same box the negative part of f holds at most 3e-10 of the mass.

**Hypersonic flow.** Wedge of 10 degrees and cylinder, Mach 10, Kn 0.25, full integral for argon
(`VariableHardSphere`), `boltzmannRun`, quality normal:

| | wedge | cylinder |
|---|---|---|
| cells; velocity nodes in each | 1543; 19 176 | 904; 19 176 |
| cells with a beam apart; full integral; close to equilibrium | 1457; 53; 33 | 806; 98; 0 |
| before the correction, worst cell at the end of the run | 1.8e-4 | 9.1e-5 |
| the same, worst cell of all evaluations | 5.1e-4 | 7.2e-4 |
| after it, worst cell of all steps | 2.8e-8 | 2.4e-8 |
| the gain and loss that the sweep has used, worst cell of all steps | 3.4e-8 | 2.9e-8 |
| force along the stream, sum over all boundaries, in units of the force on the body | 2.8e-6 | 1.9e-4 |
| energy, sum over all boundaries, in units of the heat to the body | 3.5e-5 | 2.2e-4 |

The sums over the boundaries are those of all faces, walls and openings. In a steady flow they show how far the
iteration has come and not what collisions do; the stop tolerance was 1e-2. With `boltzmannRun --conservative` a run
ends only when these sums, too, are closed to 1e-4.

**Shock waves**, the largest cell of all steps: Mach 3, hard spheres, 8.1e-2 before the correction and 4.3e-8 after it;
Mach 8, Shakhov model, 0.44 and 2.3e-8, with the loss frequency at its limit in up to 35 cells.

## A fault that this has brought to light

Up to 0.12, nu' = max(nu + W p/f, nu/10) and nothing else: a node that reached the limit lost the rest of its
correction, and the five sums were no longer zero. The full integral never gets there in the flows above. The
Shakhov model does. Its gain has a factor 1 + q.C (|C|²/5 - 1) .../p that becomes negative in the foot of a strong
shock, a large part of the gain is cut off, and the correction has to be large.

| wedge, Mach 10, Kn 0.25, Shakhov model, 1543 cells | 0.12 | 0.12.1 |
|---|---|---|
| before the correction, worst cell | 0.33 | 0.33 |
| after it, worst cell | 1.3e-2 | 2.7e-8 |
| cells with more than 1e-6 | 74 | 0 |
| force along the stream, sum over all boundaries, in units of the force on the wedge | -1.6e-3 | -3e-6 |
| energy, sum over all boundaries, in units of the heat to the wedge | -1.4e-3 | 5e-11 |
| drag (N/m) | 1.7625 | 1.7631 |
| heat (W/m) | 2009.0 | 2009.1 |
| steps | 28 | 28 |

![What collisions miss of the conserved moments](conservation.png)

(a) Energy that the full integral misses in the eight cells of a temperature wave after 100 steps, stage by stage.
(b) Largest of the five sums in every cell of the wedge with the Shakhov model, 0.12 and 0.12.1.

In a box where two streams of 2500 m/s run into each other, 0.12 changes the momentum of the gas by 2e-3 of n m sqrt(R T)
and its energy by 2e-4 within 40 steps; 0.12.1 by 8e-8 and 2e-8 (`tests/conservation.py`).

Ellipsoidal BGK and BGK never have a negative gain and did not reach the limit in any run; their results are the same
in both versions.

The second fault, the correction that `follow` left out below 1e-6, was found by Codex, too: it traced every collision call of a
wedge at Mach 10, and all 4416 calls with too much energy left had taken this path. It is ten thousand times smaller than
the first; forces and heat in the duct change by 3e-8 of their size.

## Higher moments

Only five moments are invariants. The next ones must change, and the question is whether they change at the
right rate. The exact rate follows from f by sums over all pairs of nodes, without the operator
(`fastSpectralHardSphere::pairSums`). Rate of the operator over the exact one, for a gas whose fourth moment is 4 to 5 %
above that of a Maxwellian:

| spacing of the nodes, sqrt(R T) | stress, heat flux | fourth moment, 0.12 | 0.12.1 | sixth moment, 0.12 | 0.12.1 |
|---|---|---|---|---|---|
| 0.88 | 1.00 | 0.54 | 0.997 | 0.27 | 0.78 |
| 0.71 | 1.00 | 0.89 | 0.999 | 0.73 | 0.88 |
| 0.57 | 1.00 | 0.988 | 1.000 | 0.97 | 0.98 |
| 0.44 | 1.00 | 0.996 | | 0.99 | |

So the mismatch in the higher moments goes away with finer nodes, for hard spheres and for variable hard spheres
alike. It is a matter of resolution and not of a grid of velocities as such. Stress and heat flux have been set to
their exact rates since 0.9 (`exactMoments`); 0.12.1 adds the fourth moment. Quality normal has a spacing of
0.8 sqrt(R T) of the wall, and hot gas behind a shock is resolved much better.

**What the correction does to stress and heat flux.** Five sums can be right while the rates of the next moments are
spoilt. Production of stress and heat flux, w sum_k (G_k - nu_k f_k) times C_i C_j and C_i |C|²/2, wedge at Mach 10, quality fast,
summed over all cells:

| | stress | heat flux |
|---|---|---|
| full integral, change that the correction makes | 0.002 % | 0.003 % |
| the same in the worst cell | 0.03 % | 0.4 % |
| Shakhov, distance from the rate of the model itself, negative gain cut off | 2.3 % | 7.1 % |
| the same after the correction | 1.9 % | 10.3 % |
| the same with `keepFluxes` (below) | 0.06 % | 1.1 % |

For the full integral the correction is far too small to matter. In the Shakhov model the loss is in the model itself. Its gain is
negative for some molecules, and what is left after the cut carries too little heat, the less the larger the heat flux:

| q/(p sqrt(R T)) | 0.5 | 1 | 1.5 | 2 | 3 | 4 | 6 |
|---|---|---|---|---|---|---|---|
| heat flux of the gain, of what the model wants | 97 % | 88 % | 80 % | 74 % | 66 % | 60 % | 56 % |

In half of the cells of the wedge above q is larger than p sqrt(R T). Five equations cannot bring that back, and what they do may
even make it worse. The model can be mended at its root: other values of density, velocity, temperature and heat flux in its formula, and a
sixth term for the stress, so that the gain *without* its negative part has all thirteen moments of the model. They depend on
q/(p sqrt(R T)) alone and come from a table of 14 lines; up to 3.4 there is a solution. This is new in 0.12.1 and off by default:
`ShakhovCoeffs { keepFluxes yes; }`. The table is made by `tests/shakhovTable.py`. Mach 10, quality normal, difference from DSMC
(same molecule at Kn 0.25, the thesis in `wedge_tip.md` otherwise):

| | Shakhov | with `keepFluxes` |
|---|---|---|
| wedge, Kn 0.25, drag and heat | +3.1 %, +4.0 % | +2.3 %, +3.2 % |
| cylinder, Kn 0.25, drag and heat | +1.2 %, +1.5 % | +0.7 %, +1.8 % |
| wedge, Kn 0.05, drag | +2.1 % | +1.2 % |
| cylinder, Kn 0.05, drag | +0.3 % | -0.1 % |
| wedge, Kn 0.01, drag | +6.3 % | +6.1 % |
| cylinder, Kn 0.01, drag | -0.5 % | -0.6 % |

The runs take the same number of steps, 23 to 44, and the same time. So a part of the error of the model, a quarter at the wedge, is
not the model but the cut. The full integral needs none of this and is within 0.1 % in drag.

DSMC has a continuous velocity space and keeps the invariants pair by pair. Its higher moments have the right rate in the
mean, with the scatter of the sample. Here there is no scatter, and an error of the grid instead. That error can be
measured: `boltzmannRun --accuracy 1`.

## See it in your own run

- The log has one line for every step:

      Defect of the invariants        = 6.0e-06 before the correction, 1.6e-08 after it

  The largest cell and the largest of the five sums count. In single precision the second number should be below 1e-7, in double
  precision below 1e-13. Two more lines appear only if there is something to tell: in how many cells the loss
  frequency is at its limit, and in how many the correction has failed.
- A steady run ends with the sums over all boundaries of mass, force and energy.
- `python3 tests/conservation.py` runs ten small boxes, all models and all ways, in about ten seconds.
- `projection none;` in the coefficients of a collision model switches the correction off.

## What others have done

A correction of spectral methods with Lagrange multipliers goes back to Gamba and Tharkabhushanam,
[J. Comput. Phys. 228, 2012 (2009)](https://doi.org/10.1016/j.jcp.2008.09.033); Alonso, Gamba and Tharkabhushanam proved that the scheme with it converges,
[SIAM J. Numer. Anal. 56, 3534 (2018)](https://doi.org/10.1137/18M1173332). Pareschi and Rey treat the same question for Fourier methods,
[arXiv:2105.13158](https://arxiv.org/abs/2105.13158), and Cai, Lin and Lin a filter that keeps f positive as well, [arXiv:2304.11847](https://arxiv.org/abs/2304.11847). Here the correction goes into the loss
frequency as far as it can, because the steady sweep needs a gain and a frequency that are not negative.

For relaxation models, Titarev discretises the Shakhov model so that its conditions, that for the heat flux among them, hold for the
sums over the velocity nodes, [Comput. Fluids 36, 1446 (2007)](https://doi.org/10.1016/j.compfluid.2007.01.009). A Shakhov model with
a target that stays positive was used for the structure of shocks by Fan, Zhao, Jiang and Chen,
[Int. J. Comput. Fluid Dyn. 36, 44 (2022)](https://doi.org/10.1080/10618562.2022.2082418). `keepFluxes` has the same aim; it was made without
knowledge of that paper, and the two have not been compared.
