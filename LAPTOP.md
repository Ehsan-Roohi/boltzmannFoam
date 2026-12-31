# boltzmannFoam on a laptop

No graphics card is needed. The solver runs on the processor and uses all its cores.
A computer with 8 GB of memory does plane bodies up to Mach 20 and simple solid ones up to Mach
10. The memory grows with the third power of the Mach number, and every run says beforehand how
much it needs. Inside Windows, Ubuntu gets half of the memory unless it is told otherwise.

## Install

**Windows 10 or 11.** Open PowerShell as administrator, type

    wsl --install -d Ubuntu-24.04

restart, open "Ubuntu" from the start menu and choose a name and a password. Then go on as
under Ubuntu. Files of Windows are in `/mnt/c/Users/<you>/`.

**Ubuntu 24.04.** For the spatial transport selector, download and extract the
[main branch ZIP](https://github.com/Ehsan-Roohi/boltzmannFoam/archive/refs/heads/main.zip).
In the extracted directory, run

    bash install.sh --prefix "$HOME/boltzmannFoam-main"
    export PATH="$HOME/boltzmannFoam-main/bin-links:$PATH"
    boltzmannRun --help

Check that the help lists `--scheme`. The launcher in the
[v0.15.1 release](https://github.com/Ehsan-Roohi/boltzmannFoam/releases/tag/v0.15.1)
predates this option. To install that release separately, run these commands
from its extracted directory.

    bash install.sh --prefix "$HOME/boltzmannFoam-0151"
    export PATH="$HOME/boltzmannFoam-0151/bin-links:$PATH"

Run `boltzmannRun --version` to check that the output is `0.15.1`.
The installer gets OpenFOAM v1912 from Ubuntu and verifies the matching double-precision
programs. Use `--compile` to rebuild the programs and library from source.
Installing missing system packages requires administrator access.

**Other Linux systems.** The installer expects a distribution package for OpenFOAM v1912.
For an existing OpenFOAM environment, use the build instructions in README.md.

**Mac.** Open a terminal in the extracted directory with the Dockerfile.

    docker build -t boltzmannfoam .
    docker run --rm -p 127.0.0.1:8765:8765 -v "$HOME/boltzmannRuns:/root/boltzmannRuns" boltzmannfoam

and open <http://localhost:8765>.

The source build for the new wedge checks used OpenFOAM v2512 on Linux x86-64.
The Ubuntu packages target OpenFOAM v1912. See the [release notes](https://github.com/Ehsan-Roohi/boltzmannFoam/releases/tag/v0.15.1) for the platforms tested.

## Use

With the mouse:

    boltzmannStudio

opens a page in the browser. Choose a body or load an STL file, set Mach and Knudsen number,
choose the method, press Run. Everything happens on your own computer; the page works without
a connection to the internet.

In the terminal:

    boltzmannRun cylinder --mach 10 --kn 0.25 --wall 500
    boltzmannRun naca2412 --mach 2 --kn 0.05 --alpha 10 --method Shakhov
    boltzmannRun mybody.stl --unit mm --mach 8 --density 1e-5 --wall 400
    boltzmannRun cylinder --mach 10 --kn 0.25 --wall 500 --method VariableHardSphere
    boltzmannRun cylinder --mach 10 --kn 0.25 --wall 500 --accuracy 1
    boltzmannRun --help

The **Spatial transport** selector under **Quality** controls how the solver
reconstructs values at cell faces. The default is second-order van Albada
(`--scheme vanAlbada`). First-order upwind (`--scheme upwind`) usually adds
more numerical diffusion. The other options are `vanLeer`, `limitedLinear`
and `linearUpwind`. To check the effect, change only this selector and
keep the same grid and collision model. The selected scheme is recorded in
`results/summary.txt` and `results/loads.json`. Opening an older result without
a recorded scheme resets the selector to the default for the next run.

Both make the mesh, choose the velocity grid, run the solver and write a folder `results` with
the loads, tables and pictures. The folder of the run is an ordinary OpenFOAM case.

The solver itself is there too, for cases that you change or set up yourself:

    . ~/.local/share/boltzmannFoam/env.sh
    cd tutorials/discreteMethods/boltzmannFoam/cavityCube
    ./Allrun

With Docker, start a shell in the folder with the case and load `/opt/boltzmannFoam/env.sh` instead:

    docker run --rm -it -v "$PWD:/work" -w /work boltzmannfoam bash

| choice | what is there |
|---|---|
| bodies | 7 solids, 6 plane shapes, every four-digit NACA aerofoil, any closed STL file, any closed line of x y points |
| methods | `HardSphere`, `VariableHardSphere`, `VariableSoftSphere`, `GeneralizedSoftSphere`, `LennardJones` and `CarlemanHardSphere` (full Boltzmann integral), `Shakhov`, `EllipsoidalBGK`, `BGK` (models), `NoBinaryCollision` (free molecules) |
| gas | Ar, He, Ne, Kr, Xe; N2 and air as gases without rotation |
| walls | one temperature, diffuse or partly specular (`--accommodation`) |
| flow | from the side of x, any speed, any angle of attack |

The page and `boltzmannRun` are for flow around a body. Flow inside channels, several walls at
different temperatures, unsteady runs and everything else that `boltzmannFoam` can do need a
case of their own; start from `tutorials/`.

Use the [collision model guide](docs/collision-models.md) to select VSS, GSS or Lennard–Jones in Studio or on the command line.
For the pair potentials, the diameter is the potential length σ. Use `--density` to compare cases at the same density.

Which method? `VariableHardSphere` has the viscosity of the gas (for argon it goes with the power
0.81 of the temperature) in the full Boltzmann integral: take it to compare with measurements or
with DSMC, which mostly uses variable hard spheres too. `HardSphere` has the power 0.5; in a hot
shock layer that is far too little viscosity. `Shakhov` is many times faster and takes the
same viscosity with `--omega 0.81`: good for trying things out, and at low Knudsen numbers for the result.

`--accuracy 1` repeats the run on finer and finer meshes until the numerical error of drag, lift
and heat is below 1 %, and prints them with that error. The table that it writes is what a
paper needs to show that a result does not depend on the grid.

## How good, how long

Automatic grids against DSMC with the same hard spheres, and against the exact free-molecular
loads. The times are for one core of a 2.1 GHz server processor.

| test | method | quality | cells x velocities | time | drag | heat |
|---|---|---|---|---|---|---|
| cylinder, Mach 10, Kn 0.25 | HardSphere | fast | 397 x 9427 | 3 min | -0.2 % | +0.8 % |
| | HardSphere | normal | 927 x 19512 | 17 min | -0.3 % | +0.1 % |
| sphere, Mach 2, Kn 0.44 | HardSphere | fast | 5232 x 1908 | 3 min | +1.0 % | +3.6 % |
| | HardSphere | normal | 5837 x 3995 | 10 min | +0.8 % | +2.7 % |
| sphere, Mach 5, Kn 0.44, wall 200 K | HardSphere | fast | 4977 x 11267 | 18 min | -1.1 % | +0.3 % |
| flat-nosed cylinder, Mach 5.4, Kn 0.043, the nose | HardSphere | fast | 3772 x 2597 | 5 min | +3.9 % | +19 % |
| | Shakhov | fast | 3772 x 2597 | 1 min | +4.1 % | +21 % |
| | Shakhov | normal | 16150 x 5365 | 6 min | +1.3 % | +8 % |
| the same, the side | HardSphere | fast | | | +0.6 % | +1.3 % |
| sphere, Mach 5, free molecules, exact | NoBinaryCollision | fast | 5246 x 6133 | 1 min | -0.8 % | -0.8 % |
| | NoBinaryCollision | normal | 5986 x 12672 | 1 min | -0.4 % | -0.3 % |
| NACA 0012 at 15 degrees, Mach 4, Kn 0.05 | HardSphere | fast | 2387 x 1790 | 3 min | +0.5 % | +0.3 % |
| | HardSphere | normal | 4239 x 3706 | 9 min | +0.7 % | +0.2 % |
| capsule at 20 degrees, Mach 6, Kn 0.2 | HardSphere | fast | 3662 x 9829 | 20 min | +0.4 % | +2.6 % |

The last two bodies were compared for the first time after all settings had been fixed. Their lift
differs by +0.4 % (normal: +1.4 %) and -2.5 %.

So "fast" is good to a few percent where the mean free path is not much shorter than a tenth
of the body. Below that the shock layer in front of a blunt nose gets too few cells and its heat
comes out too high; the summary of such a run says so.

One body with all six methods, `boltzmannRun satellite --mach 3.8 --kn 0.05 --method ...`, on the
same mesh of 9823 cells (8589 without collisions):

| method | C_D | C_L | C_H | time |
|---|---|---|---|---|
| HardSphere, full integral | 1.885 | -0.558 | 0.500 | 8 min on 2 cores |
| CarlemanHardSphere, full integral | 1.881 | -0.559 | 0.500 | 32 min on 1 core |
| Shakhov | 1.891 | -0.558 | 0.502 | 5 min on 1 core |
| EllipsoidalBGK | 1.885 | -0.552 | 0.496 | 5 min on 1 core |
| BGK | 1.887 | -0.558 | 0.481 | 4 min on 1 core |
| NoBinaryCollision | 2.780 | -0.250 | 1.047 | 1 min on 1 core |

What to expect of other runs, roughly: memory and time on one core for HardSphere, quality "fast",
Kn 0.2. Four cores take about a third of the time, the models about a quarter.

| body | Mach 5 | Mach 10 | Mach 20 |
|---|---|---|---|
| cylinder | 0.3 GB, 1 min | 0.5 GB, 6 min | 1.5 GB, 45 min |
| sphere | 0.5 GB, 8 min | 2 GB, 1 h | 12 GB, 7 h |
| satellite | 1.4 GB, 40 min | 7 GB, 4 h | too large |

Compare two qualities before you trust a number. Low Knudsen numbers are the hard ones: below
about 0.02 a laptop has too little memory for a mesh that resolves the mean free path.
