"""Read-only checks for one-at-a-time refinements. Only documented study formats."""
import argparse
import csv
import hashlib
import json
import math
import re
from pathlib import Path

import numpy as np


def require(ok, message):
    if not ok:
        raise ValueError(message)


def fraction_percent(a, b):
    """L2 change of a vector (or scalar), relative to the finer solution b."""
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    require(a.shape == b.shape and b.size, "inconsistent or empty samples")
    scale = np.linalg.norm(b)
    require(np.isfinite(scale) and scale > 0, "invalid finer reference norm")
    result = 100.0 * np.linalg.norm(a - b) / scale
    require(np.isfinite(result), "invalid relative change")
    return float(result)


def d1(case):
    from .cavity_d1.results import check
    settings = json.loads((case / "settings.json").read_text())
    summary = check(case)
    require(summary["max_wall_mass"] < 1e-10, "nonzero wall mass flux")
    table = np.loadtxt(case / "direct.csv", delimiter=",", skiprows=1)
    return dict(settings=settings, **summary), table


def cavity_pair(a, b):
    left, right = a[0]["settings"], b[0]["settings"]
    changes = [key for key in left if left[key] != right.get(key)]
    require(left.keys() == right.keys() and len(changes) == 1,
            "expected a single D1 setting to change")
    key = changes[0]
    require(key in ("n", "N", "order", "cr", "zr") and 0 < left[key] < right[key],
            "expected coarse then fine on one D1 grid axis")
    x, y = a[1], b[1]
    require(np.array_equal(x[:, :2], y[:, :2]), "D1 positions differ")
    masks = {"whole": y[:, 1] > 0, "lid_strip": y[:, 1] > .85,
             "last_row": y[:, 1] > .9875}
    changes = {k: fraction_percent(x[m, 6:8], y[m, 6:8]) for k, m in masks.items()}
    return key, changes


def rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def column(data, name):
    v = np.asarray([float(r[name]) for r in data])
    require(v.size and np.isfinite(v).all(), "invalid " + name)
    return v


def integrate(folder):
    """Independent of the solver's patch reduction. Use all boundaries for balances."""
    faces = rows(folder / "surfaceFlux.csv")
    area = column(faces, "area")
    require(np.min(area) > 0, "bad face area")
    force = np.column_stack([column(faces, "traction" + k) for k in "XYZ"]) * area[:, None]

    def balance(flux):
        norm = np.linalg.norm if flux.ndim == 2 else np.abs
        den = np.sum(np.linalg.norm(flux, axis=-1) if flux.ndim == 2 else np.abs(flux))
        require(den > 0, "zero gross flux")
        return float(2 * norm(flux.sum(axis=0)) / den)

    ratios = [balance(column(faces, "massFlux") * area), balance(force),
              balance(column(faces, "labEnergyFlux") * area)]
    mask = np.array([r["patch"] == "body" for r in faces])
    body = [r for r in faces if r["patch"] == "body"]
    patch, = [p for p in rows(folder / "patchFlux.csv") if p["patch"] == "body"]
    require(len(body) == int(patch["faces"]) > 0, "body face count mismatch")
    loads = np.r_[force[mask].sum(axis=0), column(body, "heatIntoWall") @ area[mask]]
    ref = [float(patch[k]) for k in ("Fx_N", "Fy_N", "Fz_N", "heatIntoWall_W")]
    require(np.allclose(loads, ref, atol=1e-12, rtol=1e-7), "face and patch loads disagree")
    return ratios, loads, body


def slope(body):
    """The inclined wall of this wedge, excluding the vertical base."""
    face = sorted((r for r in body if abs(float(r["nx"])) < .9),
                  key=lambda r: float(r["x"]))
    x = column(face, "x")
    require(np.all(np.diff(x) > 0) and 0 <= x[0] < .003 and .85 < x[-1] <= .86431,
            "unexpected slope coordinates for the verification wedge")
    return x, column(face, "heatIntoWall"), column(face, "tractionX")


def profiles(a, b):
    """Interpolate on the shared interval only. No smoothing or extrapolation."""
    lo, hi = max(a[0][0], b[0][0]), min(a[0][-1], b[0][-1])
    require(lo < hi, "no common wall interval")
    x = np.linspace(lo, hi, 2001)
    change = {}
    peaks = {}
    for i, key in enumerate(("slant_heat_L2", "slant_tractionX_L2"), start=1):
        coarse, fine = (np.interp(x, s[0], s[i]) for s in (a, b))
        change[key] = fraction_percent(coarse, fine)
        delta = np.abs(coarse - fine)
        peaks[key] = dict(max_scaled_pct=float(100 * delta.max() / np.max(abs(fine))),
                          location_m=float(x[delta.argmax()]))
    return change, dict(min_x_m=float(lo), max_x_m=float(hi), samples=len(x), peaks=peaks)


def dictionary(path):
    text = re.sub(r"/\*.*?\*/|//[^\n]*", "", path.read_text(), flags=re.S)
    require("#" not in text and "$" not in text, "expected a self-contained dictionary")
    return " ".join(text.split())


def token(text, name, default=None):
    hit = re.search(r"\b" + name + r"\s+([^;{}]+);", text)
    require(hit or default is not None, "missing " + name)
    return hit[1].strip() if hit else default


def load_case(path, kind):
    """Steady MPI study with a body patch and a complete solver audit."""
    log = (path / "rank.0").read_text(errors="replace")
    require(log.splitlines().count("Converged") == 1 and "\nEnd\n" in log,
            "missing clean convergence")
    for rank in path.glob("rank.*"):
        msg = rank.read_text(errors="replace")
        require("FOAM FATAL" not in msg and "Correction has failed" not in msg,
                "solver error in " + rank.name)
    n, nv = map(int, re.findall(r"(\d+) cells x (\d+) parcels", log)[0])
    props = dictionary(path / "constant/boltzmannProperties")
    sig, count = re.subn(r"\bspacing\s+[^;]+;", "spacing DV;", props)
    require(count == 1, "expected one velocity spacing")
    bc = [dictionary(path / "0" / f) for f in ("boundaryT", "boundaryU")]
    mesh = {k: hashlib.sha256((path / "constant/polyMesh" / k).read_bytes()).hexdigest()
            for k in ("points", "faces", "owner", "neighbour", "boundary")}
    tol = float(token(props, "tolerance"))
    lim = float(token(props, "steadyFluxTolerance"))
    audit_tol = float(token(props, "auditTolerance", str(tol)))
    pp = path / "postProcessing/boltzmannFoam"
    h = rows(pp / "iterations.csv")[-1]
    require(h["time"] == re.findall(r"^Time = (\S+)", log, re.M)[-1], "wrong final step")
    updates = [float(h[k]) for k in ("changeRhoN", "changeMomentum", "changeP")]
    require(np.isfinite(updates).all(), "invalid terminal change")
    change = max(map(abs, updates))
    audit = float(h["auditDiagonal"])
    require(change <= tol and 0 <= audit <= audit_tol, "terminal change or audit too large")
    last = [l for l in log.splitlines() if "Balance over all boundaries" in l][-1]
    require(", within " in last, "boundary balance rejected")
    m, p, e, threshold = map(float, re.findall(
        r"= (\S+) \(mass\) (\S+) \(momentum\) (\S+) \(energy\), within (\S+)", last)[0])
    require(threshold == lim and max(map(abs, (m, p, e))) <= lim, "boundary tolerance mismatch")
    ratios, (fx, fy, fz, heat), body = integrate(pp / h["time"])
    require(max(ratios) <= lim + 5e-10 and
            np.allclose(ratios, [m, p, e], rtol=1e-6, atol=5e-10),
            "independent mass, momentum or energy check failed")
    defects = [abs(float(x)) for x in re.findall(
        r"Defect of the invariants.*? (\S+) after it", log)]
    require(defects and all(x < 1e-10 for x in defects), "collision correction failed or absent")
    if kind == "wedge":
        g = json.loads((path / "geometry.json").read_text())
        span = g["thickness"] * g["fraction"]
        require(span > 0 and n == g["cells"], "invalid wedge metadata")
        geometry = [g["input"][k] for k in ("length", "lref", "symmetry", "alpha")]
        loads = dict(drag_N_m=fx / span, heat_W_m=heat / span)
    else:
        g = json.loads((path / "study.json").read_text())
        require(n == g["cells"] and mesh == g["mesh"], "X38 mesh mismatch")
        geometry = [g["stl"], g["kn"]]
        alpha = math.radians(20)
        qA = .5 * (1.11e-4 * .00275 / g["kn"]) * 1115.31**2 * .012
        loads = dict(CD=(fx * math.cos(alpha) + fz * math.sin(alpha)) / qA,
                     CH=heat / (qA * 1115.31))
    report = dict(cells=n, nodes=nv, spacing=float(token(props, "spacing")),
                  model=token(props, "BinaryCollisionModel"), step=int(h["step"]),
                  max_change=change, audit=audit, max_collision_defect=max(defects),
                  balances=dict(zip(("mass", "momentum", "energy"), ratios)),
                  loads=loads, velocity_warning="nodes hold its temperature poorly" in log)
    return report, (sig, bc, geometry), mesh, slope(body) if kind == "wedge" else None


def load_pair(a, b):
    x, y = a[0], b[0]
    require(a[1] == b[1], "geometry metadata, conditions or solver settings differ")
    space = a[2] != b[2] and x["cells"] < y["cells"]
    speed = x["nodes"] < y["nodes"] and x["spacing"] > y["spacing"]
    if space and x["nodes"] == y["nodes"] and x["spacing"] == y["spacing"]:
        axis = "space"
    elif speed and x["cells"] == y["cells"] and a[2] == b[2]:
        axis = "velocity"
    else:
        raise ValueError("expected a single spatial or velocity refinement")
    return axis, {k: fraction_percent(v, y["loads"][k]) for k, v in x["loads"].items()}


def compare(kind, a, b, limit):
    require(math.isfinite(limit) and limit > 0, "limit must be finite and positive")
    key, changes = (cavity_pair if kind == "d1" else load_pair)(a, b)
    details = {}
    if kind == "wedge":
        local, details["profile"] = profiles(a[3], b[3])
        details["integrated_within_limit"] = max(changes.values()) <= limit
        changes.update(local)
    if kind == "d1":
        details["fine_direct_reference_within_limit"] = all(
            v <= limit for v in b[0]["heat_flux_pct"]["direct"].values())
    return dict(case=kind, refined=key, change_pct=changes, limit_pct=limit,
                within_limit=max(changes.values()) <= limit,
                coarse=a[0], fine=b[0], **details)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=["d1", "wedge", "x38"])
    parser.add_argument("coarse", type=Path)
    parser.add_argument("fine", type=Path)
    parser.add_argument("--limit", default=.5, type=float, help="pairwise change in percent")
    args = parser.parse_args(argv)
    try:
        read = d1 if args.case == "d1" else lambda p: load_case(p, args.case)
        result = compare(args.case, read(args.coarse), read(args.fine), args.limit)
        print(json.dumps(result, indent=2, allow_nan=False))
        return 0 if result["within_limit"] else 1
    except (ValueError, OSError, KeyError, TypeError, IndexError, ArithmeticError) as exc:
        parser.error("no valid comparison: " + str(exc))
