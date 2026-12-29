# Ramp channel at Mach 3.2 that chokes

Argon, 0.5 Pa, 150 K, 736.5 m/s, in a channel of 1 m height whose lower wall rises to 0.41 m. Geometry, gas and conditions are
those of the case `ramp-0.5pa-fine` of [A. Divazi](https://github.com/A-Divazi/dsmcFoamPlus-v2406/tree/main/cases). The contraction
of 1.7 is beyond what a stream of this Mach number can pass once a shock stands in the channel (1.3), so the steady flow is
subsonic nearly everywhere, with 3.9 times the density of the stream on average, and the shock stands at the inlet.

    ./Allrun            # 235 steps, 8 minutes on one core with 0.14 and the change of its acceleration

The way there is long, because the shock has to run through the whole channel. Look at `Mass balance` in the log: while
it is above 0.01 the channel still fills up, and the fields are no solution. A DSMC run from the same uniform start
needs more than 0.1 s of flow time for this; at 0.02 s it still shows the supersonic flow of the start.

For loads take `BinaryCollisionModel VariableHardSphere` and a finer mesh, started from this solution with `mapFields`. At the end
of the ramp, x = 2.5 m, the cells of that mesh should be short along the wall, 3.5 mm on both sides and not 33 mm: the loads change
there within a few mean free paths. In `blockMeshDict` the grading of a block along x can have parts, for the last two blocks for
instance

    hex (2 3 8 7 12 13 18 17) (63 120 1) simpleGrading (((1.0 37 1) (0.3 26 0.13)) ((0.5 0.5 40) (0.5 0.5 0.025)) 1)
    hex (3 4 9 8 13 14 19 18) (65 120 1) simpleGrading (((0.3 26 7.7) (0.7 39 0.41)) ((0.5 0.5 40) (0.5 0.5 0.025)) 1)
