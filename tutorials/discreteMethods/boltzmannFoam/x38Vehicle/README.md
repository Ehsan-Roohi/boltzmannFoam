# X-38 like vehicle at Mach 8 in argon, Knudsen numbers 2.75 to 0.00275

A three-dimensional case with a published DSMC for the same gas: J. Li, D. Jiang, X. Geng and J. Chen,
Adv. Aerodyn. 3, 10 (2021), https://doi.org/10.1186/s42774-021-00063-0. They solved it with DSMC and with a unified
gas-kinetic scheme (UGKS). Their numbers are taken from W. Long, Y. Wei and K. Xu, AIAA J. 62, 1411 (2024),
[arXiv:2310.05182](https://arxiv.org/abs/2310.05182), who print them beside their own wave-particle scheme (UGKWP): drag in
table 6, pressure, heat flux and shear stress in the plane of symmetry in figures 19 to 21.

![Pressure and heat flux in the plane of symmetry](../../../../docs/x38_vehicle.png)

## Conditions

| | value |
|---|---|
| gas | argon, variable hard spheres, 4.17e-10 m at 273 K, viscosity with the power 0.81 of the temperature |
| stream | 1115.31 m/s, 56 K, Mach 8; density 1.11e-4 kg/m3 at Kn 0.00275, less in proportion to 1/Kn |
| angle of attack, wall | 20 degrees; 300 K, diffuse reflection |
| length of Kn | 0.28 m, with the mean free path of hard spheres |
| area of the coefficients | 0.012 m2 for half of the body |

**The body is not theirs.** No paper prints its coordinates. `makeCase.py` builds it from the three views in figure 9 of
arXiv:2310.05182. The outlines lie on the drawings within about 1 mm; the sections between them are drawn by eye. Without
collisions its drag coefficient is 1.286 by integration over the surface, each part facing the free stream, and 1.263 with
this solver, which knows the shadows.

## Run

```sh
python3 makeCase.py s0.275 --kn 0.275 --run 2
python3 makeCase.py f0.275 --kn 0.275 --method VariableHardSphere --start s0.275 --run 2
```

The first line is the Shakhov model, the second the full Boltzmann integral, started from it. `--size medium` and `fine` have
smaller cells, `--alpha 0` is the other angle of the papers.

## Results

These earlier results used half the domain and two CPU cores. The original estimate was
6,586 velocities. With the default spacing, the 0.12.1 solver logs 6,704 active nodes.
Local convergence and grid independence remain under investigation. In particular, the
2 mm grid at Kn = 2.75 showed large changes near the aft body in a stricter repeat.
Use the local residual and integrated flux checks before accepting a new result.

`--size coarse` has cells of 4 mm at the wall and
smaller ones at the nose, `--size medium` 2.8 mm.

Drag coefficient, and its difference from DSMC:

| Kn | DSMC | UGKS | UGKWP | Shakhov, coarse | Shakhov, medium | full integral, coarse |
|---|---|---|---|---|---|---|
| 2.75 | 1.187 | 1.209 (+1.9 %) | 1.209 (+1.9 %) | 1.235 (+4.0 %) | | 1.227 (+3.4 %) |
| 0.275 | 0.979 | 1.002 (+2.3 %) | 0.989 (+1.0 %) | 1.010 (+3.1 %) | | 1.002 (+2.4 %) |
| 0.0275 | 0.536 | 0.556 (+3.7 %) | 0.520 (-3.0 %) | 0.558 (+4.1 %) | 0.557 (+4.0 %) | 0.557 (+4.0 %) |
| 0.00275 | 0.297 | 0.289 (-2.7 %) | 0.294 (-1.0 %) | 0.308 (+3.8 %) | 0.298 (+0.2 %) | |

In the plane of symmetry: mean distance of the DSMC symbols from our line, in units of the largest DSMC value. In brackets that of
UGKWP in the same figures.

| Kn | run | pressure | heat flux | shear stress |
|---|---|---|---|---|
| 2.75 | full integral, coarse | 0.6 % (0.7 %) | 0.8 % (1.2 %) | 1.4 % (2.1 %) |
| 0.275 | full integral, coarse | 0.4 % (0.7 %) | 0.6 % (2.0 %) | 1.2 % (4.1 %) |
| 0.0275 | full integral, coarse | 0.3 % (0.2 %) | 0.9 % (0.9 %) | 1.6 % (1.2 %) |
| 0.00275 | Shakhov, medium | 0.7 % (0.8 %) | 1.0 % (1.6 %) | 1.9 % (3.6 %) |

- **The lines agree better than the drag.** In the plane of symmetry the outline of the body is known, and the pressure is within 1 % of
  DSMC there. The drag is 2 to 4 % higher at the three larger Knudsen numbers. So most of that seems to come from the parts of the body between the outlines,
  which had to be drawn by eye.
- **Full integral or model.** At Kn 0.275 the windward heat flux of the full Boltzmann integral is 1.6 % above DSMC, that of the Shakhov model
  4.2 %; shear stress 1.5 and 3.1 %, pressure -0.6 and +0.6 %. At Kn 2.75 the two differ by 0.6 % in drag and 0.9 % in heat, at Kn 0.0275 by 0.2 and
  0.9 %. At Kn 0.00275 the full integral has not been run here; for the capsule at that Knudsen number (`../orionCapsule`) it changes the drag by 0.2 %.
- **Mesh.** At Kn 0.00275 the coarse mesh does not do: 3.8 % too much drag and 11.7 % too much heat on the windward side of the plane of symmetry,
  against 0.2 and 1.4 % on the medium one. At Kn 0.0275 the medium mesh changes the drag by 0.2 %.
- **What does not fit.** At Kn 0.0275 heat flux and shear stress on the windward side are 8 % above DSMC, with both models and on both meshes. UGKS has
  3.7 % more drag than DSMC there, and between DSMC, UGKS and UGKWP there are up to 7 %. At Kn 0.00275 the pressure peak at the nose is 15 % too low and the
  heat flux at its tip too high, 0.44 for 0.26: the nose needs finer cells still, and its shape is a guess.
- Lift, for which arXiv:2310.05182 prints no numbers: 0.171, 0.201, 0.194 and, on the medium mesh, 0.197, Shakhov model. Heat with the same area:
  0.471, 0.366, 0.164, 0.062.

The symbols were read from the vector drawing, with the tick marks as the scale. A check on that: on the lee side at Kn 2.75 they give a
pressure coefficient of -0.0188, and a vacuum has -0.0187. The pressure of UGKWP is without the pressure of the stream there; it has been taken off for the
comparison.

| Kn | cells | steps, Shakhov | computing time | steps, full integral | computing time | memory |
|---|---|---|---|---|---|---|
| 2.75 | 28 388 | 41 | 6 min | 43 | 19 min | 3.4 GB |
| 0.275 | 19 652 | 42 | 4 min | 52 | 18 min | 2.5 GB |
| 0.0275 | 24 353 | 43 | 5 min | 51 | 22 min | 3 GB |
| 0.0275, medium | 51 786 | 30 | 7 min | | | 3 GB |
| 0.00275 | 25 478 | 30 | 3 min | | | |
| 0.00275, medium | 57 987 | 33 | 7 min | | | 3 GB |

Loads that stand still end most of these runs: a few cells go on changing by some hundredths of the free-stream pressure
beside a drag that is constant to four digits.
