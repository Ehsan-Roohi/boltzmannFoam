# Ramp channel at Mach 3.2 that chokes

Argon, 0.5 Pa, 150 K, 736.5 m/s, in a channel of 1 m height whose lower wall rises to 0.41 m. Geometry, gas and conditions are
those of the case `ramp-0.5pa-fine` of [A. Divazi](https://github.com/A-Divazi/dsmcFoamPlus-v2406/tree/main/cases). The contraction
of 1.7 is beyond what a stream of this Mach number can pass once a shock stands in the channel (1.3), so the steady flow is
subsonic nearly everywhere, with 3.9 times the density of the stream on average, and the shock stands at the inlet.

    ./Allrun            # 235 steps, 8 minutes on one core with 0.14 and the change of its acceleration

The way there is long, because the shock has to run through the whole channel. Look at `Mass balance` in the log: while
it is above 0.01 the channel still fills up, and the fields are no solution. A DSMC run from the same uniform start
needs more than 0.1 s of flow time for this; at 0.02 s it still shows the supersonic flow of the start.

For loads take `BinaryCollisionModel VariableHardSphere` and a finer mesh, started from this solution with `mapFields`.
