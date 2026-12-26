# Orion-like capsule at Mach 8, Knudsen number 0.00275

After section 3.6 of Z. Zhuang, Y. Wang, X. Guo, X. Ji, X. Wang and K. Xu, J. Comput. Phys. (2026)
115692, https://doi.org/10.1016/j.jcp.2026.115692, where this flow shows what a gas-kinetic scheme can
do on 4096 accelerators.

![Temperature, place of the shock, temperature ahead of the nose and loads](../../../../docs/orion_capsule.png)

## Conditions

| | value | from |
|---|---|---|
| Mach number, Knudsen number | 8, 0.00275 | the paper, for the capsule |
| gas, stream | argon, 1115.31 m/s, 56 K, 1.11e-4 kg/m3 | the paper, for its X38-like vehicle |
| angle of attack, wall | 20 degrees, 300 K | the same |
| viscosity | power 0.81 of the temperature, 2.117e-5 Pa s at 273 K | gives the Reynolds number 5937 of the paper |
| length of Kn and Re | diameter, 0.28 m | taken here; the paper says "characteristic length" |
| shape | heat shield of radius 1.2 D, shoulder 0.05 D, back shell 32.5 degrees, length 0.656 D | published shape of Orion; fits the outline in figure 21 within 0.2 % of D |

The paper gives no angle, wall temperature or gas for the capsule itself.

## Run

```sh
python3 makeCase.py coarse --size coarse --run 2
python3 makeCase.py medium --size medium --start coarse --run 2
python3 makeCase.py fine --size fine --start medium --run 2
python3 compare.py coarse medium fine
```

`--size paper` has as many cells as the paper, 1.64 million for half of the space, and needs a cluster:
1.1e10 unknowns, some 90 GB. Its mesh and its start state from the fine run have been made and checked here,
the run itself has not been done. `job_orion.slurm` does all four.

## Results

Shakhov model, steady state, half of the space, two cores of a cloud machine, no graphics card.
Coefficients with pi D^2/4 and both halves. Those that `makeCase.py` prints during a run have the area of
the capsule as the stream sees it and are 5.8 % higher.

| cells x velocities | C_D | C_L | C_H | steps | time | memory |
|---|---|---|---|---|---|---|
| 12 960 x 6 704 | 1.2479 | -0.3367 | 0.06211 | 59, from the free stream | 4 min | 0.8 GB |
| 41 184 x 6 704 | 1.2545 | -0.3440 | 0.06097 | 49, from the first | 9 min | 2.4 GB |
| 112 320 x 6 704 | 1.2579 | -0.3473 | 0.06059 | 26, from the second | 13 min | 6.0 GB |
| limit of fine meshes, second order | 1.261 | -0.351 | 0.0602 | | | |
| 12 960 x 19 208 | 1.2480 | -0.3367 | 0.06211 | 38, from the first | | 1.8 GB |

- The number of velocities of the paper, 19 563, changes nothing here: loads within 0.01 %.
- Highest pressure coefficient 1.748; the pitot pressure behind a normal shock gives 1.752. Highest
  temperature 1239 K; the total temperature is 1251 K.
- Collision model, on the medium mesh with the argon of the paper: the full Boltzmann integral
  (`--method VariableHardSphere --start medium`, version 0.12.1) gives 1.2566, -0.3448, 0.06065 beside 1.2545, -0.3440,
  0.06097 of the Shakhov model. That is +0.2 % in drag, +0.2 % in lift and -0.5 % in heat. It takes 74 steps and 35
  minutes of computing on two cores, against 8, and 4.5 GB. On the coarse mesh with hard spheres the two differ
  by the same: 1.2402, -0.3428, 0.04817 beside 1.2379, -0.3420, 0.04847. At this Knudsen number the model is good enough
  for the loads. The fine mesh would need some 10 GB with the full integral and has not been run.
- The viscosity law matters much more: with hard spheres (power 0.5) the heat is 22 % lower than with
  power 0.81.
- The heat flux has a small dip at the nose, where the mesh has prisms around its axis.

## Beside figure 21 of the paper

The paper prints no loads, only that picture, and says that the snapshot is not to be read as a steady
state. `shock_fig21.csv` holds the line of the shock read off it.

- With argon the shock lies 0.212 D ahead of the nose, in the figure 0.172 D. A Navier-Stokes solution
  (rhoCentralFoam) on the same mesh has it at 0.210 D.
- Time does not explain it. Started from a uniform stream, that solution has its shock within 0.003 D of
  the final place after five diameters of flight.
- A gas with one internal degree of freedom, ratio of specific heats 3/2, does. In the same stream it
  puts the shock on the line of the figure, 0.004 D rms from it, against 0.04 D for argon, and its
  highest temperature is 1055 K. The scale of figure 21 ends at 1.1e+03 K, that of the X38-like vehicle
  at 1.2e+03 K. With a Reynolds number about 18 times as large, the temperature ahead of the nose agrees
  as well, up to the wall layer. The hot wake of the figure is not found in any of these solutions.

So figure 21 seems to show another gas than argon, and no number of it should be compared with a run
for argon. This is read off a picture; the paper does not say so. It does give one internal degree of freedom, K = 1, for the
cavity of its section 3.3. For argon there is DSMC with drag coefficients for the X38-like vehicle in the same stream:
`../x38Vehicle`. Whoever wants the comparison needs
from the authors: the internal degrees of freedom, the length in Kn, the wall temperature and the
loads.

The effort is not comparable either. The paper follows the flow in time on 3.4 million cells with
19 563 velocities and two distribution functions, 1.33e11 unknowns, to show how the program scales;
here an implicit iteration goes straight to the steady state on much smaller grids.
