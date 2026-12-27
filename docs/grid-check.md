# Check a pair of grids

This read-only postprocessor checks one refinement at a time. It needs Python 3 and NumPy.
Use the original case folders, ordered coarse to fine, on the same physical problem.

```bash
app/boltzmannRun grid-check d1 runs/n24 runs/n36 --limit 0.5
app/boltzmannRun grid-check wedge runs/HS-base runs/HS-space
app/boltzmannRun grid-check x38 runs/medium-v0 runs/medium-v1
python3 tests/test_grid_check.py
```

The output is JSON. The change is 100 times the L2 norm of the difference divided
by the L2 norm of the finer result. The default limit is 0.5 percent. Exit code 0
means that all entries of change_pct fit the limit. Code 1 means a larger
change. Code 2 rejects missing data or incomparable cases. An individual pair
does not establish convergence order, extrapolated error or agreement with experiment.

## D1

Supply the solver output directory containing settings.json, complete and all
original diagnostic tables. Each run is checked against the packaged D1 controls.
Change only n (source intervals), N (Fourier grid), order (directions), cr
(radial speed) or zr (out-of-plane speed). The 128 by 128 display mesh stays fixed.
The two-component heat-flux comparison uses the original direct samples on the
80 by 80 grid. It reports the full field, y > 0.85 and y > 0.9875 independently.
The last row contains 80 interior samples. It is distinct from wall heat flux.

The stored D1 reference discrepancy, energy imbalance at walls and the original
lid-strip pass field are separate diagnostics. A small mesh change can coexist
with a large reference discrepancy or a common bias.

## Wedge and X38

Use the steady MPI verification cases with rank.0, rank logs, original mesh,
boundaryT, boundaryU, a self-contained boltzmannProperties and final surfaceFlux,
patchFlux and iterations tables. The wedge requires geometry.json with the study's
span and symmetry fraction. X38 requires study.json with mesh hashes, geometry
identifier and nominal Kn. This mode is specific to the Mach 8, 20 degree X38
study with speed 1115.31 m/s, projected area 0.012 m² and density
1.11e-4 times 0.00275 / Kn in kg/m³. Do not use these coefficients for other flows.

The checker reads the velocity count from the log and spacing from the solver
dictionary. It checks the terminal equation audit, reported collision defects,
independent boundary mass, momentum and energy integrals and body patch loads.
Spacing and node count must remain fixed for a spatial pair. The spatial mesh
must remain identical for a velocity pair. A velocity warning means the solver
flagged the free-stream sampling. Keep the same solver build, gas model, shape
and boundary data. The checker compares metadata and dictionaries but cannot
prove that arbitrary external inputs or the executable are identical.

X38 tests integrated drag and heat only. The verification wedge also tests
heat flux and x traction along the inclined face using 2,001 equally spaced
common positions and linear interpolation. The vertical base contributes to
total loads only. Peak differences divided by the finer profile peak are
diagnostic. The limit applies to relative L2 changes and integrated loads.
For D1 the fine-grid comparison against RaySpec has a separate Boolean field.
Check the absolute tolerances before drawing conclusions about accuracy.
