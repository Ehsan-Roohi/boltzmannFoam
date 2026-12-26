"""D1 diagnostics and OpenFOAM volume export. No CUDA dependency."""

import gzip
import json
from pathlib import Path
import shutil

import numpy as np
from ..post import Mesh, field

DATA = Path(__file__).with_name("data")
FIELDS = ("x", "y", "rho", "ux", "uy", "T", "qx", "qy", "sxy")


def _table(file, columns, rows):
    a = np.loadtxt(file, delimiter=",", skiprows=1, ndmin=2)
    if a.shape != (rows, columns) or not np.isfinite(a).all():
        raise ValueError(f"invalid values or dimensions in {file.name}")
    return a


def _volume_values(file, points):
    data = _table(file, len(FIELDS), len(points))
    if not np.allclose(data[:, :2], points, atol=1.0e-12, rtol=0.0):
        raise ValueError(f"unexpected sampling coordinates in {file.name}")
    if (data[:, [2, 5]] <= 0.0).any():
        raise ValueError(f"nonpositive density or temperature in {file.name}")
    return data


def _interpolate(cells, xy):
    """Bilinear interpolation in y-major order at fixed, in-domain points."""
    coords = cells[:128, 0]
    if not np.all(np.diff(coords) > 0) or xy.min() < coords[0] or xy.max() > coords[-1]:
        raise ValueError("coordinates outside the comparison grid")
    indices = np.searchsorted(coords, xy).clip(1, len(coords) - 1)
    weights = (xy - coords[indices - 1]) / (coords[indices] - coords[indices - 1])
    i, j = indices.T
    x, y = weights.T[:, :, None]
    values = cells[:, 6:8].reshape(128, 128, 2)
    low = (1 - x) * values[j - 1, i - 1] + x * values[j - 1, i]
    high = (1 - x) * values[j, i - 1] + x * values[j, i]
    return (1 - y) * low + y * high


def _scores(q, ref):
    regions = {"lid": ref[:, 1] > 0.85, "all": ref[:, 1] > 0.0, "last": ref[:, 1] > 0.9875}
    if [int(m.sum()) for m in regions.values()] != [960, 6400, 80]:
        raise ValueError("incorrect D1 reference coordinates")
    return {
        name: float(100 * np.linalg.norm(q[mask] - ref[mask, 2:]) / np.linalg.norm(ref[mask, 2:]))
        for name, mask in regions.items()
    }


def check(case):
    """Recompute scores and check both consecutive unmixed steps and the station diagnostics."""
    steps = int((case / "complete").read_text())
    if not 2 <= steps <= 55:
        raise ValueError("missing or invalid D1 completion record")
    hist = _table(case / "iteration.csv", 10, steps)
    coll = _table(case / "collisions.csv", 5, steps)
    if not np.array_equal(hist[:, 0], np.arange(1, steps + 1)):
        raise ValueError("inconsistent iteration numbers")
    good = (
        np.all(hist[-2:, 1] < 4.0e-8)
        and np.all(hist[-2:, 3] < 1.0e-8)
        and np.max(hist[:, 7]) < 1.0e-24
        and np.min(hist[:, 8]) >= 0.0
        and np.max(np.abs(hist[:, 5] - 1.0)) < 1.0e-10
        and np.max(coll[:, 2]) < 1.0e-11
        and np.min(coll[:, 3]) > 0.0
        and np.min(coll[:, 4]) >= 0.0
    )
    if not good:
        raise ValueError("D1 residual, mass, positivity or collision invariant check failed")

    ref = _table(DATA / "reference.csv.gz", 4, 6400)
    initial = _table(DATA / "start.csv.gz", 7, 16384)
    cells = _volume_values(case / "cells.csv", initial[:, :2])
    scores = {
        "direct": _scores(_volume_values(case / "direct.csv", ref[:, :2])[:, 6:8], ref),
        "cells": _scores(_interpolate(cells, ref[:, :2]), ref),
    }
    for key in ("more_angles", "more_segments"):
        scores[key] = _scores(_volume_values(case / (key + ".csv"), ref[:, :2])[:, 6:8], ref)

    wall = _table(case / "wall.csv", 7, 256).reshape(4, 64, 7)
    nodes = np.r_[0.0, wall[0, :, 2], 1.0]
    if not np.all(np.diff(nodes) > 0):
        raise ValueError("invalid wall nodes")
    # Constant extension to the corner followed by the composite trapezoidal rule.
    flux = np.pad(wall[:, :, 4:6], ((0, 0), (1, 1), (0, 0)), mode="edge")
    energy, heat = (0.5 * (flux[:, 1:] + flux[:, :-1]) * np.diff(nodes)[None, :, None]).sum((0, 1))
    if abs(heat) < 1.0e-15:
        raise ValueError("invalid wall heat")
    wall_mass = float(np.max(np.abs(wall[:, :, 3])))
    return dict(
        steps=steps,
        heat_flux_pct=scores,
        max_collision_defect=float(coll[:, 2].max()),
        final_residual=float(hist[-1, 1]),
        wall_energy_pct=float(abs(100 * energy / heat)),
        max_wall_mass=wall_mass,
        mass_before_normalization=float(hist[-1, 4]),
        passed=bool(wall_mass < 1.0e-10 and max(scores[k]["lid"] for k in ("cells", "direct")) < 0.5),
    )


def _write_volumes(case, mesh, vals):
    rho, ux, uy, T, qx, qy, sxy = vals
    zeros = np.zeros_like(T)
    dst = case / "1"
    dst.mkdir()
    for name, arr, dim in (
        ("rhoM", rho, "1 -3 0"),
        ("U", np.c_[ux, uy, zeros], "0 1 -1"),
        ("T", T, "0 0 0 1"),
        ("heatFlux", np.c_[qx, qy, zeros], "1 0 -3"),
        ("stressXY", sxy, "1 -1 -2"),
    ):
        scalar = arr.ndim == 1
        kind = "scalar" if scalar else "vector"
        dims = dim.split() + ["0"] * (7 - len(dim.split()))
        with (dst / name).open("w") as f:
            f.write("FoamFile\n{\n version 2.0;\n format ascii;\n")
            f.write(f" class vol{kind.title()}Field;\n object {name};\n}}\n")
            f.write(
                f"dimensions [{' '.join(dims)}];\ninternalField nonuniform List<{kind}>\n{mesh.cells}\n(\n"
            )
            np.savetxt(f, arr, fmt="%.16g" if scalar else "(%.16g %.16g %.16g)")
            f.write(
                ")\n;\nboundaryField\n{\n lid { type zeroGradient; }\n"
                " walls { type zeroGradient; }\n sides { type empty; }\n}\n"
            )


def export_case(case):
    """Create a view-only time directory and check its fields with the standard reader."""
    dest = case / "foam"
    dest.mkdir()
    poly = dest / "constant" / "polyMesh"
    poly.mkdir(parents=True)
    for name in ("boundary", "owner", "neighbour", "faces", "points"):
        with gzip.open(DATA / (name + ".gz"), "rb") as src, (poly / name).open("wb") as dst:
            shutil.copyfileobj(src, dst)
    (dest / "system").mkdir()
    for name in ("controlDict", "blockMeshDict", "fvSchemes", "fvSolution"):
        shutil.copyfile(DATA / name, dest / "system" / name)
    mesh = Mesh(dest)
    order = np.lexsort((mesh.C[:, 0], mesh.C[:, 1].round(10)))
    data = _volume_values(case / "cells.csv", mesh.C[order, :2])[np.argsort(order)]
    _write_volumes(dest, mesh, data[:, 2:].T)

    def get(name):
        return field(dest / "1" / name, mesh.cells)

    check_fields = np.c_[
        get("rhoM"), get("U")[:, :2], get("T"), get("heatFlux")[:, :2], get("stressXY")
    ]
    if not np.allclose(check_fields, data[:, 2:], atol=1.0e-12, rtol=0.0):
        raise ValueError("OpenFOAM field round-trip failed")
    (dest / "ABOUT.txt").write_text(
        "Display fields at time 1. For physical wall fluxes see ../wall.csv. "
        "Patches use zeroGradient for display. This case is for viewing only.\n"
    )
    (dest / "D1.foam").touch()
