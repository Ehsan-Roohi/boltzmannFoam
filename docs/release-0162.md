## boltzmannFoam 0.16.2

The heat flux to a cold body is right within half a per cent of that on meshes made by hand, for a cylinder at Mach 10 down to Kn 0.002 and with the quality normal of **boltzmannRun** and **boltzmannStudio**. With 0.16.1 it was 3 % too high. The solver and the meshes of bodies in space are those of 0.16.1.

**What was wrong.** At a cold wall the meshes have layers of thin cells. Each of them was 1.6 times as thick as the one below it, and that is too much. Now it is 1.3 times. Our notes on 0.16.1 put the 3 % down to the shock, which these meshes do not follow. That was a mistake: with cells half as large and the old growth the error is still 2.9 %.

**Circular cylinder at Mach 10**, argon, wall at 500 K, quality normal, Shakhov model. Error of the heat flux at the stagnation point, against the same model on meshes that follow the wall and the shock:

| Kn | 0.16.0 | 0.16.1 | 0.16.2 |
|---|---|---|---|
| 0.05 | +1.9 % | +1.2 % | +0.4 % |
| 0.01 | +10.8 % | +3.0 % | +0.1 % |
| 0.002 | +48.7 % | +3.5 % | +0.2 % |

The full collision integral gives +0.2 % at Kn 0.01 and +0.1 % at Kn 0.002, where 0.16.1 gave +3.0 and +3.7 %. Drag agrees within 0.5 %. The meshes have up to a tenth more cells.

**Sharp edges.** The layers now go up to the edges of wedges, plates and airfoils. On a wedge of 10° half angle at Mach 10 the heat to the body is 4 % too high at Kn 0.01 and 8 % at Kn 0.002. It was 6 and 26 %. With the quality fast the layers now go around the corners of a square too.

**What stays open.** With the quality fine the heat to the wedge is still 1 and 7 % too high. We do not know yet what is behind the rest at Kn 0.002. On a square cylinder at Kn 0.002 the quality normal gives 7 % more heat than fine. Bodies in space keep their meshes with 3, 4 or 5 layers that grow by 1.6. [All changes](https://github.com/Ehsan-Roohi/boltzmannFoam/blob/v0.16.2/CHANGES.md).

### Install

Download [the source code with the programs (ZIP)](https://github.com/Ehsan-Roohi/boltzmannFoam/archive/refs/tags/v0.16.2.zip), extract it and run these commands inside the extracted folder. It brings verified x86-64 generic, AVX2/FMA and ARM64 programs for Ubuntu 24.04 with OpenFOAM v1912.

```sh
bash install.sh --prefix "$HOME/boltzmannFoam-0162"
export PATH="$HOME/boltzmannFoam-0162/bin-links:$PATH"
boltzmannRun --version
boltzmannRun cylinder --mach 10 --kn 0.01 --wall 500 --method Shakhov --quality normal
boltzmannStudio
```

Use `--compile` for a source rebuild.

[Installation guide](https://github.com/Ehsan-Roohi/boltzmannFoam/blob/v0.16.2/LAPTOP.md) · [Package checks](https://github.com/Ehsan-Roohi/boltzmannFoam/actions/workflows/ubuntu.yml) · [What came with 0.16.1](https://github.com/Ehsan-Roohi/boltzmannFoam/blob/v0.16.2/docs/release-0161.md)
