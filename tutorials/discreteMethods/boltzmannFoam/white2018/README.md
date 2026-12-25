# The cases of the dsmcFoam+ paper

C. White, M. K. Borg, T. J. Scanlon, S. M. Longshaw, B. John, D. R. Emerson and J. M. Reese,
dsmcFoam+: An OpenFOAM based direct simulation Monte Carlo solver, Comput. Phys. Commun. 224
(2018) 22-43, https://doi.org/10.1016/j.cpc.2017.09.030 (open access, CC BY 4.0).

| in the paper | here | gas in the paper | gas here |
|---|---|---|---|
| 4, example: argon in a cube | `argonBox` | argon, VHS | argon, hard spheres |
| 5.1, collision rates | `collisionRate` | oxygen, and a mixture, VHS | oxygen as hard spheres; no mixture |
| 5.2, free-molecular flow over a cylinder | `cylinderFreeMolecular` | argon, VHS | argon, hard spheres |
| 5.3, flat plate at Mach 20 | `flatPlateMach20` | nitrogen with rotation, VHS | the same mass and diameter, hard spheres, no rotation |
| 5.4, micro-channel | `microChannel` | not stated | hard spheres |
| 2.8, flat-nosed cylinder, for the load balancing | `../scanlon2010/caseF_flatNosedCylinder` | argon, VHS | argon, hard spheres |
| tutorial supersonicCorner, speed ratio 5.5 | `../scanlon2010/caseE_corner`, speed ratio 5.0 | argon, VHS | hard spheres |

Not possible with boltzmannFoam: rotational, vibrational and electronic energy, mixtures and
chemical reactions. The strong and weak scaling with a lid-driven cavity gives no conditions
of the flow; `../cavity` and `../cavityCube` are such cavities.

## Results

DSMC: SPARTA with the same hard spheres. dsmcFoam+: read from the figures of the paper.
Figures and the numbers behind them: `results/white2018`.

| case | result | compared with |
|---|---|---|
| argon in a cube, 1000 steps | temperature 299.9957 K throughout, pressure 1.24257 Pa | exact, 1.24258 Pa |
| collision rate of oxygen as hard spheres, 3000 to 20000 K | within 0.0003 % | exact; the paper: 0.0035 to 0.069 % |
| the same, 30000 K, where the velocity grid cuts off the tail | -0.045 % | exact |
| cylinder, no collisions, S = 0.4 to 3 | drag within 0.04 % | exact |
| cylinder, Kn = 50, S = 1 and 3 | drag -0.2 and -0.3 % | DSMC, 4.859 and 3.110 (error 0.009 and 0.002) |
| the same, S = 0.4 to 3 | drag -0.1 to +0.7 % | dsmcFoam+ |
| plate at Mach 20 | drag 0.4221 mN per mm of width, -0.4 % | DSMC, 0.4238 |
|  | heat 0.2043 W per mm, -0.1 % | DSMC, 0.2047 |
|  | pressure along the plate -1.7 to -2.9 %, shear stress and heat flux within 2 % | DSMC |
| channel, delta_m = 0.03 to 1.6 | mass flow 0 to +0.7 % | dsmcFoam+ |
| channel, delta_m = 3, 6 and 12, nitrogen in delta_m | +1.2, +3.5 and +8.4 % | dsmcFoam+ |
| the same, argon in delta_m | -0.4, +0.6 and +4.0 % | dsmcFoam+ |
| channel, gas at rest behind both openings, delta = 0.79 and 4.94 | +0.5 and +0.8 % | DSMC, 1.3038 and 1.7731 |

- **Plate.** The paper has nitrogen with rotation. SPARTA with that gas gives the drag of the
  paper, 0.4382 against 0.4381 mN per mm. Hard spheres without rotation have a pressure on the
  plate that is up to a third higher, so the two curves of the paper and of this case are not
  the same flow. The run stops at a change of 0.3 in units of the stream, whose pressure is only
  0.068 Pa; drag and heat then still move by about 0.5 %.
- **The same plate with one command**, automatic mesh of 2282 cells and velocity grid of 24094
  nodes: C_D 4.370 and C_H 1.416, +0.6 and +1.5 % from the DSMC, half an hour of computing
  time on one core.

      boltzmannRun flatPlateMach20/plate.txt --gas N2 --speed 1503 --temperature 13.32 \
          --wall 290 --density 1.72794e-5 --length 0.1 --lref 0.1

- **Channel.** delta_m contains the mean free path of the variable hard-sphere model, which
  differs from gas to gas at the same viscosity. The paper does not name the gas. With the
  exponent of argon, 0.81, the points at 3 and 6 fall on those of the paper; with that of
  nitrogen, 0.74, those at 6 and 12 lie above. `makeCase.py` uses nitrogen.
