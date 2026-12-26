# Heating at the tip of the wedge

Reply to the review notes on "boltzmannFoam vs Lofthouse (2008): Mach 10 argon cylinder and wedge",
which was made with version 0.10. December 2026.

**The notes are right: the spike at the tip at Kn 0.25 is numerical.** It came from the gradient in
the cells next to the wall where the layers of cells run out at the sharp edge. Version 0.12 does not
have it any more. What the report put down to the Shakhov model at the tip was mostly this. The
collision model does count in the loads of the whole wedge, by about 4 % in drag and heat. With the
full collision integral for Lofthouse's molecule, new in 0.12, drag and heat of wedge and cylinder agree
with DSMC within 0.7 %, and the heating of the tip within 0.1 %.

![Heating near the tip, and loads by collision model](wedge_tip.png)

## Reference

Three DSMC runs were made for this with SPARTA, in the free stream of the report at Kn 0.25 (argon,
2624 m/s, 200 K, 1.127e-6 kg/m3, diffuse wall at 500 K): the wedge with Lofthouse's variable hard spheres
and with hard spheres, and the cylinder with the former. So there is a reference with exactly the molecule
of the solver in every comparison. Inputs: `results/references`.

| DSMC | drag (N/m) | heat to the body (W/m) | heating of the tip or of the stagnation point |
|---|---|---|---|
| wedge, variable hard spheres | 1.7096 +- 0.0005 | 1932.7 +- 0.3 | Ch 0.1826, mean to S/L 0.01 |
| the same, Lofthouse | 1.709 | | Ch 0.185 |
| wedge, hard spheres | 1.4189 +- 0.0008 | 1550.5 +- 1.3 | Ch 0.1825 |
| cylinder, variable hard spheres | 2.0616 +- 0.0019 | 1715.5 +- 2.3 | 5.80 +- 0.03 kW/m2, mean to 5 degrees |
| the same, Lofthouse | 2.092 | | 5.926 kW/m2 |

For the cylinder the thesis is 1.5 % higher in drag and 2.2 % in heating than this run.

## The four tests

"Report mesh" is the one that `boltzmannRun` 0.10 and 0.11 make for this wedge with `--quality normal`,
1469 cells. All with Lofthouse's viscosity unless it says hard spheres. Ch is given for the wall faces
one after the other from the tip.

**1. Without collisions.** Exact: Ch 0.1687, Cp 0.1139, Cf 0.3427 all along the surface.

| version, mesh | steps | Ch |
|---|---|---|
| 0.11, report mesh | 25, stopped because the loads stood still | 0.1631 0.1684 0.1684 0.1684 |
| the same, going on | 50 | 0.1055 0.1971 0.1720 0.1667 |
| 0.12, report mesh | converged | 0.1640 0.1683 0.1683 0.1683 |
| 0.12, its own mesh | converged | 0.1682 to 0.1688 on all faces |

So the trouble at the tip is there without any collisions, and the collision model is not its cause. In
0.11 the two cells at the tip start to swing when the run goes on. The first face of the report mesh has a
slope of 9.74 instead of 10 degrees, since snappyHexMesh does not put its points exactly onto the body.
The exact value for that slope is 0.1644, which explains the first face in the third row. 0.12 moves the
points onto the body.

**2. Finer cells at the tip**, Shakhov model.

| cells at the tip | 0.11: steps, Ch | 0.12: steps, Ch |
|---|---|---|
| report mesh | 96; 0.2097 0.1680 0.1775 0.1804 | 22; 0.1802 0.1830 0.1814 0.1804 |
| 2 times finer | 53; 0.2216 0.1661 0.1767 0.1849 | 22; 0.1831 0.1885 0.1883 0.1877 |
| 4 times finer | 63; 0.2249 0.1679 0.1793 0.1882 | 25; 0.1847 0.1905 0.1909 0.1911 |
| 8 times finer | 85; 0.2233 0.1698 0.1807 0.1889 | 25; 0.1843 0.1905 0.1911 0.1916 |

In 0.11 the spike does not shrink with the cells. It stays on the first two faces, whatever their size: an
error of the scheme and not of the resolution.

**3. Finer and wider velocity grid**, report mesh, 0.12.

| spacing (m/s) | radius (m/s) | drag (N/m) | heat (W/m) | Ch, first two faces |
|---|---|---|---|---|
| 257 | 5383 | 1.7618 | 2008.4 | 0.1802 0.1830 |
| 180 | 5383 | 1.7626 | 2009.1 | 0.1787 0.1817 |
| 130 | 5383 | 1.7627 | 2009.1 | 0.1776 0.1806 |
| 257 | 6500 | 1.7618 | 2008.4 | 0.1802 0.1830 |

0.05 % in the loads, 1.4 % at the tip.

**4. Viscosity law and collision model one at a time**, 0.12, differences from the DSMC with the same
molecule. The first line on the report mesh, the others on the mesh of 0.12, 1543 cells.

| molecule | collisions | drag (N/m) | heat (W/m) | drag | heat |
|---|---|---|---|---|---|
| hard spheres | full integral | 1.4125 | 1555.9 | -0.5 % | +0.3 % |
| hard spheres | Shakhov | 1.4480 | 1588.7 | +2.1 % | +2.5 % |
| variable hard spheres | Shakhov | 1.7625 | 2009.0 | +3.1 % | +4.0 % |
| variable hard spheres | ellipsoidal BGK | 1.8088 | 2081.4 | +5.8 % | +7.7 % |
| variable hard spheres | full integral | 1.6983 | 1932.6 | -0.7 % | 0.0 % |

Between the two runs of the report the viscosity law made the big step: with the full integral 20 % in
drag and 24 % in heat. The Shakhov model adds 4 % to that, along the whole surface and not at the tip.
Ellipsoidal BGK, which the report wanted to try as a bound, is further off.

The cylinder at Kn 0.25 says the same: full integral 2.0592 N/m and 1724.9 W/m, -0.1 and +0.5 % from the
DSMC; Shakhov 2.0841 and 1741.7, +1.1 and +1.5 %.

`boltzmannRun ... --method VariableHardSphere --accuracy 1` refines mesh and velocity grid by itself. For the
wedge it gives 1.701 N/m and 1937 W/m with an estimated numerical error of 0.1 %, -0.5 and +0.2 % from the DSMC;
for the cylinder 2.064 N/m and 1725 W/m with 0.2 %, +0.1 and +0.5 % from the DSMC.

Heat flux along the slant on the mesh of the table, mean values of Ch:

| S/L | 0 to 0.01 | 0.01 to 0.05 | 0.05 to 0.2 | 0.2 to 0.5 | 0.5 to 0.9 | 0.9 to 1 |
|---|---|---|---|---|---|---|
| DSMC | 0.1826 | 0.1782 | 0.1506 | 0.1139 | 0.0877 | 0.0739 |
| full integral | 0.1828 | 0.1768 | 0.1483 | 0.1138 | 0.0883 | 0.0747 |
| difference | +0.1 % | -0.7 % | -1.6 % | -0.1 % | +0.6 % | +1.1 % |
| Shakhov, difference | +2.8 % | +2.5 % | +3.1 % | +5.0 % | +3.8 % | +2.8 % |

## The cause

The gradient in a cell comes from least squares over its neighbours and, at a wall, over the values
at the wall face, which are extrapolated from the cell itself for the molecules that leave the gas.
OpenFOAM's `leastSquares` puts the wall value at the foot of the normal from the centre of the cell.
In a regular layer that is the centre of the face. At the tip the layers run out in a point, and there the
two are far apart compared with the height of the cell. The value went in at one place and came out at another, so
the gradient fed itself: too much heat on the first face, too little on the second, and a change that
went to and fro from step to step.

Three changes in 0.12: the wall value is taken at the centre of the face, what the wall lets out no longer
enters the gradient that it was extrapolated with, and a cell that swings takes a smaller part of its
changes. Drag and heat of the whole wedge change by less than 0.1 %.

## Table 4 again, version 0.12

Against the DSMC of the thesis. "0.12, Shakhov" is `boltzmannRun ... --quality normal --method Shakhov --omega
0.734 --tref 1000 --diameter 3.595e-10`; the finer mesh has cells 1.5 times smaller everywhere.

| | Kn | DSMC | report, Shakhov | 0.12, Shakhov | 0.12, finer mesh | 0.12, full integral |
|---|---|---|---|---|---|---|
| cylinder, drag (N/m) | 0.01 | 40.02 | 39.79 (-0.6 %) | 39.80 (-0.6 %) | 39.73 (-0.7 %) | |
| | 0.05 | 8.866 | 8.882 (+0.2 %) | 8.889 (+0.3 %) | | |
| | 0.25 | 2.092 | 2.082 (-0.5 %) | 2.084 (-0.4 %) | | 2.059 (-1.6 %) |
| cylinder, peak heating (kW/m2) | 0.01 | 39.13 | 41.25 (+5.4 %) | 40.44 (+3.3 %) | 38.96 (-0.4 %) | |
| | 0.05 | 15.85 | 15.99 (+0.9 %) | 15.81 (-0.2 %) | | |
| | 0.25 | 5.926 | 5.761 (-2.8 %) | 5.764 (-2.7 %) | | 5.775 (-2.5 %) |
| wedge, drag (N/m) | 0.01 | 13.66 | 14.53 (+6.4 %) | 14.52 (+6.3 %) | 14.16 (+3.7 %) | |
| | 0.05 | 5.091 | 5.230 (+2.7 %) | 5.197 (+2.1 %) | | |
| | 0.25 | 1.709 | 1.759 (+2.9 %) | 1.762 (+3.1 %) | | 1.698 (-0.6 %) |
| wedge, tip heating (kW/m2) | 0.01 | 47.48 | 45.20 (-4.8 %) | 45.75 (-3.6 %) | 45.83 (-3.5 %) | |
| | 0.05 | 9.451 | 9.233 (-2.3 %) | 9.489 (+0.4 %) | | |
| | 0.25 | 1.902 | 2.138 (+12.4 %) | 1.903 (0.0 %) | | 1.854 (-2.5 %) |

The mean error without its sign falls from 3.5 to 1.9 % on the normal meshes. Peak and tip heating are
those of the wall face next to the stagnation point or to the tip. The full integral looks worse than the
Shakhov model for the drag of the cylinder, but only against the thesis: see the DSMC above. In the last line
that DSMC gives 1.86 as the mean over the first hundredth of the wedge, and so does the full integral.

**Version 0.12.1** sets the fourth moment of the scattered molecules to its exact value, too, and keeps mass, momentum
and energy where the Shakhov model meets the limit of the loss frequency (`conservation.md`). Against the DSMC with the
same molecule the full integral on the normal mesh now gives

| | drag (N/m) | heat (W/m) | 0.12 |
|---|---|---|---|
| wedge | 1.7071 (-0.1 %) | 1933.3 (0.0 %) | 1.6983 (-0.7 %), 1932.6 (0.0 %) |
| cylinder | 2.0615 (0.0 %) | 1725.6 (+0.6 %) | 2.0592 (-0.1 %), 1724.9 (+0.5 %) |

The numbers of the Shakhov model in the table above change by at most 0.1 %. All of them: `results/lofthouse2008/loads.csv`.

## The smaller points

- **Velocity grid, cells, stopping**, for the method section. The nodes are those of a cubic grid inside a
  ball. Quality normal: 19 176 nodes, 257 m/s apart (0.80 sqrt(R Tw)), radius 5383 m/s (4.5 sqrt(R T0)), centre at
  328 m/s in the direction of the stream. Quality fine: about 42 200 nodes, 215 m/s, 5860 m/s. Test 3 is the check of
  convergence. Cells at Kn 0.25, 0.05 and 0.01: cylinder 927, 2604, 4836 (normal) and 1425, 6640, 12 872
  (fine); wedge 1469, 6740, 11 649, all for half of the flow. The cells on the cylinder are 9.0 mm (normal) or
  5.4 mm (fine) wide, on the wedge 7.5 to 8.1 mm, with two to five thin layers at the wall. A run ends when no
  cell changes its density, momentum or pressure in a step by more than 0.01 of the free-stream values, or
  when drag, lift and heat have stood still within 0.05 % for 20 steps.
- **"The molecular model, not the numerical method".** Shown now by test 4.
- **Cylinder on the fine grid at Kn 0.01.** Right: it was the mesh. With cells 1.5 times smaller, 10 611 of
  them, the stagnation heating falls from +3.3 to -0.4 %, and the drag stays at -0.7 %. The same holds for
  the drag of the wedge: +6.3 % on 11 635 cells, +3.7 % on 25 868, and still falling. `boltzmannRun
  --accuracy 1` makes such a study by itself and prints the loads with their numerical error.
- **Same mean free path.** Right. With d = 3.595e-10 m at 1000 K and the exponent 0.734 the mean free path
  at 200 K is 8 % shorter than that of the hard spheres that define Kn.
- **CFD "at the tip".** Right: at Kn 0.25 the CFD is near zero at the tip and its peak is at the shoulder.
- **+5.4 % and +7 %, and the ranges of the summaries.** Right; the numbers of Table 4 hold.
