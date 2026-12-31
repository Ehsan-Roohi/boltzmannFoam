## boltzmannFoam 0.16.0

All three Ubuntu 24.04 CPU packages now include **21 finite-volume transport schemes**. Select one in **boltzmannStudio → Quality → Spatial transport** or use `--scheme`. The default remains van Albada. The 16 experimental options include WENO, CWENO, THINC-BVD and TENO up to TENO7. They require suitable nearly uniform interior lines in steady flow. Other faces follow the van Albada path. Check the reported face coverage before interpreting the order of accuracy.

**Hard spheres.** The launcher and Studio now expose velocity refinement, a steady tolerance and four collision evaluation settings. For one Mach 1.5, Kn = 1 cylinder, both modes with beam detection disabled converged on three velocity grids. The two modes with detection enabled reached the 120-step limit. Unsplit evaluation is diagnostic. The production default and macroscopic acceleration are unchanged. [Study, timings and data](https://github.com/Ehsan-Roohi/boltzmannFoam/blob/v0.16.0/docs/hard-sphere-016.md).

**Independent DG experiment.** Run a one-dimensional shock tube or periodic wave in Studio or with `boltzmannRun dg`. Modal degrees P0–P3 gave observed smooth free-flight orders of 0.98, 2.01, 3.01 and 4.00. This separate solver uses a discrete elastic velocity lattice. The native OpenFOAM solver remains a finite-volume solver. [Equations, checks and limitations](https://github.com/Ehsan-Roohi/boltzmannFoam/blob/v0.16.0/docs/dg.md).

### Install

The Ubuntu archive includes the source and verified x86-64 generic, AVX2/FMA and ARM64 programs for OpenFOAM v1912. Verify the downloaded archive with the attached SHA256SUMS file, extract it and run these commands inside the extracted folder.

```sh
bash install.sh --prefix "$HOME/boltzmannFoam-0160"
export PATH="$HOME/boltzmannFoam-0160/bin-links:$PATH"
boltzmannRun --version
boltzmannRun dg shock-tube --degree 2 --cells 32 --nodes 5 --case tube-dg
boltzmannStudio
```

The standard GitHub ZIP includes the same programs and the historical results. Use `--compile` for a source rebuild. The optional CUDA D1 benchmark remains separate.

[Installation guide](https://github.com/Ehsan-Roohi/boltzmannFoam/blob/v0.16.0/LAPTOP.md) · [Package checks](https://github.com/Ehsan-Roohi/boltzmannFoam/actions/workflows/ubuntu.yml) · [DG and Studio checks](https://github.com/Ehsan-Roohi/boltzmannFoam/actions/workflows/dg.yml) · [Transport costs](https://ehsan-roohi.github.io/Boltzmann-SI/boltzmannFoam/#all-costs)
