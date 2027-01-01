# Three bodies in space on finer meshes

Inputs of runs of 31 December 2026 with boltzmannFoam 0.15. The cases in `../scanlon2010` and `../x38Vehicle` are smaller and
quicker; these are for loads and fields that should no longer depend on the mesh.

| folder | flow | what is finer |
|---|---|---|
| `caseE_corner` | case E of Scanlon et al. 2010: nitrogen, hard spheres | first cells at the walls 1.1 mm thick, a twelfth of the mean free path of the stream (3.0 mm in `../scanlon2010`) |
| `caseF_flatNosedCylinder` | case F: argon, hard spheres | blocks round the body; first cell at the side wall 0.15 mm, an eighth of the mean free path (0.6 mm) |
| `x38Vehicle_Kn2.75` | the vehicle of `../x38Vehicle` at Mach 8 and Kn 2.75: argon, variable hard spheres | velocity spacing 86 m/s, 0.8 sqrt(RT) of the stream (199 m/s); cells above the body split twice in height |
| `sparta` | the corner and the vehicle | inputs for SPARTA with the same molecules |

## Run

```sh
cd x38Vehicle_Kn2.75
./Allrun
```

`Allrun` makes the mesh, runs the solver in two processes and puts the last step together. The number of processes is in
`system/decomposeParDict`. The body of the vehicle comes from `../x38Vehicle/makeCase.py`, so keep the folders side by side.

The times below are for single precision, which needs half of the memory of the Ubuntu programs:

```sh
BOLTZMANN_PRECISION=SP ./install.sh --compile --prefix ~/boltzmannFoam-sp
. ~/boltzmannFoam-sp/env.sh
```

| case | cells | velocity nodes | steps | evaluations per cell | memory | time, two Xeon cores at 2.1 GHz |
|---|---|---|---|---|---|---|
| corner | 64 000 | 6272 | 46 | 3.8 | 5.6 GB | 52 min |
| flat-nosed cylinder | 21 528 | 6488 | 50 | 4.0 | 2.1 GB | 24 min |
| vehicle | 47 762 | 16 176 | 33 | 2.0 | 10.7 GB | 1.1 h |

The run of the vehicle was started with density, velocity and temperature of a solution on a coarser mesh (`mapFields`); from the uniform
stream it takes some steps more. It was stopped by hand after the second evaluation of the full integral, when the loads
stood still to 0.03 %. Left alone, the solver goes on to the limit `tolerance`.

`checkMesh` finds 37 skew faces in the mesh of the vehicle, where the split cells meet the others.

## Loads to check a repeat

| case | load | value |
|---|---|---|
| corner, one wall | drag, normal force, heat | 46.03 mN, 81.70 mN, 37.56 W |
| flat-nosed cylinder, whole body | nose: drag, heat | 17.25 mN, 1.860 W |
| | side: drag, heat | 2.561 mN, 0.886 W |
| vehicle, with 0.012 m2 for half of the body | C_D, C_L, C_H | 1.2295, 0.1692, 0.4680 |

The mesh of case F is a quarter of the flow, so the loads in `postProcessing` are a quarter of those of the body.

## SPARTA

Version of 27 August 2026. Every run after the first goes on from `s.restart`; it can be stopped at any time and called again
with a new seed.

```sh
cd sparta/corner                # 3.9 million molecules, 622 080 cells of 2.5 mm
python3 walls.py
spa_mpi -in in.new    -var seed 4811 -var fnum 2.5e11 -var dt 6e-7 -var n 150
spa_mpi -in in.sample -var seed 4828 -var dt 6e-7 -var sample 0       # until the flow is steady, step 5400
spa_mpi -in in.sample -var seed 4845 -var dt 6e-7 -var sample 1       # means over 100 steps each; 2200 steps were used

cd sparta/x38                   # 3.8 million molecules, half a molecule per cell of 4.9 mm
python3 ../../x38Vehicle_Kn2.75/body.py --sparta
spa_mpi -in in.new    -var seed 911 -var fnum 4e11 -var dt 3e-6 -var n 200
spa_mpi -in in.sample -var seed 928 -var dt 3e-6 -var sample 0        # until the flow is steady, 4000 steps
spa_mpi -in in.sample -var seed 945 -var dt 3e-6 -var sample 1        # 34 900 steps were used
```

`remain no` in `collide_modify` matters for the vehicle. With half a molecule per cell a cell waits some hundred steps for a collision, and
SPARTA by default carries the fraction of an attempt that has built up from step to step. It is lost when a run goes on
from a file. In runs of 500 to 2500 steps 3 to 12 % of the collisions were missing that way, and drag and heat came out 0.2 to 0.9 % too high.
