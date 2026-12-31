"""Compare only the macroscopic preconditioner, with one fixed discretization per case."""
import csv
import os
from pathlib import Path
import re
import shutil
import statistics
import subprocess
import sys
import tempfile
import time

import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "app"))
from boltzmannapp.post import field

VARIANTS = ["original", "product", "lagged", "shared", "off"]
TOL = 1e-5
CAP = 350


def execute(args, path, limit=65):
    proc = subprocess.run(args, cwd=path, env=dict(os.environ, PWD=str(path)), timeout=limit,
                          text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if proc.returncode:
        print(proc.stdout[-1500:])
        raise RuntimeError(args[0] + " returned " + str(proc.returncode) + " " + proc.stdout[-240:])
    return proc.stdout


def fields(folder, n):
    N, rho, m, E = [field(str(folder / k), n) for k in ("rhoN", "rhoM", "momentum", "linearKE")]
    u = m / rho[:, None]
    T = 2 * (E - .5*rho*(u*u).sum(axis=1)) / (3*1.380649e-23*N)
    if not (np.all(T > 0) and np.all(rho > 0) and np.all(np.isfinite(u))):
        raise ValueError("invalid final fields")
    return rho, u, T


def run(base, name, n, direct):
    with tempfile.TemporaryDirectory(dir=base.parent) as d:
        p = Path(d) / "run"
        shutil.copytree(base, p)
        props = p / "constant/boltzmannProperties"
        v = VARIANTS.index(name)
        mode = "none" if name == "off" else "macroscopic"
        extra = (f"    tolerance {TOL};\n    massTolerance {TOL};\n    audit yes;\n"
                 f"    auditTolerance {TOL};\n    acceleration {mode};\n    macroVariant {v % 4};")
        text, count = re.subn(r"(?m)^ +tolerance +[^;]+;", extra, props.read_text())
        if count != 1:
            raise ValueError("invalid tolerance key count "+str(count))
        if direct:
            # Re-evaluate the full collision integral on every iteration, even
            # near equilibrium. Use the same settings in both Jacobian runs.
            coeff = "equilibriumTolerance 0;"
            if os.environ.get("MACRO_BEAM") == "off":
                coeff += " beamLimit 0;"
            text, count = re.subn(r"equilibriumTolerance\s+[^;]+;", coeff, text)
            if count != 1:
                raise ValueError("expected one near-equilibrium shortcut")
            text = text.replace("macroVariant ", "surrogate none;\n    macroVariant ")
        props.write_text(text)
        ctl = p / "system/controlDict"
        ctl.write_text(re.sub(r"writePrecision\s+\d+;", "writePrecision 15;", ctl.read_text()))
        execute(["boltzmannInitialise"], p)
        start = time.perf_counter()
        log = execute(["boltzmannFoam"], p, 150 if direct else 65)
        elapsed = round((time.perf_counter()-start)*1000, 2)
        if ("scheme vanAlbada, acceleration "+mode) not in log:
            raise ValueError("incorrect scheme/accelerator")
        if v < 4 and ("MACRO_VARIANT="+str(v)) not in log:
            raise ValueError("wrong or inactive macro branch")
        history = list(csv.DictReader((p/"postProcessing/boltzmannFoam/iterations.csv").open()))
        last = history[-1]
        ok = bool(re.search(r"(?m)^\s*Converged\b", log))
        it = int(last["step"])
        inner = sum(map(int, re.findall(r"Acceleration \(steps, size\)\s*=\s*(\d+)", log)))
        audit = float(last["auditDiagonal"] or "nan")
        mass = float(last["massBalance"])
        fallback = "without the acceleration" in log or (v < 4 and not last["macroCFL"])
        if not ok or fallback or not (audit <= TOL and mass <= TOL):
            print(log[-1200:])
            changes = [float(last[z]) for z in ("changeRhoN","changeMomentum","changeP")]
            audits = [float(h["auditDiagonal"]) for h in history if h["auditDiagonal"]]
            lost = next((h["step"] for h in history if not h["macroCFL"]), "-")
            raise ValueError(f"step={it} converged={ok} fallback={fallback} audit={audit} mass={mass} "
                             f"maxChange={max(changes)} bestAudit={min(audits,default=None)} lostAt={lost}")
        result = fields(p/str(it), n)
        return (it, inner, audit, mass), elapsed, result


def compare(root, mach, kn, collision, repeats):
    direct = collision == "HardSphere"
    variants = VARIANTS[:2] if direct else VARIANTS
    label = f"{collision}-M{mach}-K{kn}"
    output = execute(["boltzmannRun", "cylinder", "--case", "base", "--mesh-only",
                      "--method", collision, "--mach", mach, "--kn", kn, "--quality", "fast",
                      "--steps", str(CAP), "--cores", "1", "--scheme", "vanAlbada"], root)
    n, vel = map(int,re.search(r"(\d+) cells x (\d+) velocity nodes",output).groups())
    print(f"::notice title=Case::{label} {n} {vel} tol={TOL} steps={CAP}")
    if direct:
        print("::notice title=Hard-sphere setup::surrogate none, equilibriumTolerance 0, beam "
              + os.environ.get("MACRO_BEAM", "default"))
    stats, samples, dropped = {}, {}, {}
    ref = None
    for rep in range(repeats+1):
        order = variants[rep % len(variants):]+variants[:rep % len(variants)]
        for name in order:
            if name in dropped:
                continue
            try:
                data, elapsed, solution = run(root/"base", name, n, direct)
                if ref is None:
                    if name != "original":
                        print(f"::notice title=Unpaired::{label} {name} converged {data} {elapsed} ms")
                        raise ValueError("no converged reference, paired timing excluded")
                    ref = solution
                    print(f"::notice title=Warmup::{label} first solve {data} {elapsed} ms",flush=True)
                diff = tuple(float(np.max(np.abs(f-g))/np.max(np.abs(g))) for f,g in zip(solution,ref))
                if rep == 0:
                    stats[name] = data+diff
                    samples[name] = []
                else:
                    if stats[name] != data+diff:
                        raise ValueError("non-reproducible steps or fields")
                    samples[name].append(elapsed)
                print(name, rep, data, diff, elapsed, flush=True)
            except Exception as e:
                msg = str(e).replace("\n"," ")[:350]
                print(f"::notice title=Excluded::{label} {name} {msg}",flush=True)
                dropped[name] = msg
        if "original" in dropped:
            raise RuntimeError("No converged original after paired trials")
    for name, series in samples.items():
        if name in dropped:
            continue
        vals = [label, name, *stats[name], statistics.median(series), *series]
        print("::notice title=Run::"+",".join(str(x) for x in vals), flush=True)
    if "product" in dropped:
        raise RuntimeError("failed product comparison")


if __name__ == "__main__":
    if sys.argv[3] == "HardSphere":
        CAP = 120
    if len(sys.argv) > 5:
        TOL = float(sys.argv[5])
    if hasattr(os, "sched_getaffinity"):
        os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
    with tempfile.TemporaryDirectory() as folder:
        try:
            compare(Path(folder), *sys.argv[1:4], int(sys.argv[4]))
        except Exception as err:
            print("::error title=Benchmark::"+str(err).replace("\n"," ")[:400])
            raise
