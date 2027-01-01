## boltzmannFoam 0.16.1

The plane meshes of **boltzmannRun** and **boltzmannStudio** now start with cells that are thin enough for the dense gas at a cold wall. The heat flux at small Knudsen numbers is much closer to that on meshes made by hand. The solver no longer stops where a cell empties at the start of a run.

**Circular cylinder at Mach 10**, argon, wall at 500 K, quality normal. Error of the heat flux at the stagnation point, against the same model on meshes that follow the wall and the shock:

| Kn | first cell, 0.16.0 | 0.16.1 | heat flux, 0.16.0 | 0.16.1 |
|---|---|---|---|---|
| 0.05 | 0.98 mm | 0.38 mm | +1.9 % | +1.2 % |
| 0.01 | 0.98 mm | 0.059 mm | +10.8 % | +3.0 % |
| 0.002 | 0.98 mm | 0.014 mm | +48.7 % | +3.5 % |

These are runs with the Shakhov model. The full collision integral gives +1.0, +3.0 and +3.7 %. With 0.16.0 it gave +10.6 % at Kn 0.01. Drag agrees within 0.2 %. Such a run takes up to a quarter longer.

**Sharp corners.** The thin layers go around the corners of a square too. Its total heat is now 2.5 % above the value on a mesh with 1.7 times smaller cells at Kn 0.01, and 4 % on one with 1.6 times smaller cells at Kn 0.002. It was 10.5 and 36 %. A body with a sharp corner at a blunt front has at most ten layers, because with longer and thinner cells the one at the corner did not come to rest at Kn 0.002.

**Start of a run.** Behind the flat back of a body a cell can lose nearly all its gas in one step. The solver then stopped with a negative temperature, in 0.16.0 too. Now the run goes on. Runs that did not stop give the same numbers as before.

**Correction, 1 January 2027.** The 3 % that stay on the cylinder do not come from the shock, as the next paragraph says. They come from layers that grow too fast from the wall outwards. [Version 0.16.2](release-0162.md) corrects that.

**What stays open.** The meshes do not follow the shock. That leaves the 3 % above, and more on slender bodies: on a wedge of 10° half angle at Mach 10 the heat to the body is 6 % too high at Kn 0.01 and 26 % at Kn 0.002, where 0.16.0 gave 7 and 33 %. Bodies in space keep their meshes of 0.16.0, with 3, 4 or 5 layers. The summary of each run names the thickness of the first cell. [All changes](https://github.com/Ehsan-Roohi/boltzmannFoam/blob/v0.16.1/CHANGES.md).

### Install

Download [the source code with the programs (ZIP)](https://github.com/Ehsan-Roohi/boltzmannFoam/archive/refs/tags/v0.16.1.zip), extract it and run these commands inside the extracted folder. It brings verified x86-64 generic, AVX2/FMA and ARM64 programs for Ubuntu 24.04 with OpenFOAM v1912.

```sh
bash install.sh --prefix "$HOME/boltzmannFoam-0161"
export PATH="$HOME/boltzmannFoam-0161/bin-links:$PATH"
boltzmannRun --version
boltzmannRun cylinder --mach 10 --kn 0.01 --wall 500 --method Shakhov --quality normal
boltzmannStudio
```

Use `--compile` for a source rebuild.

[Installation guide](https://github.com/Ehsan-Roohi/boltzmannFoam/blob/v0.16.1/LAPTOP.md) · [Package checks](https://github.com/Ehsan-Roohi/boltzmannFoam/actions/workflows/ubuntu.yml) · [What came with 0.16.0](https://github.com/Ehsan-Roohi/boltzmannFoam/blob/v0.16.1/docs/release-016.md)
