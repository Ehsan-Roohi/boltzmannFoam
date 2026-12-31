"""Fixed-mesh hard sphere ablation. Run with boltzmannRun and the native tools on PATH."""
import csv
import os
import re
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "app"))
from boltzmannapp.post import field

TOL = 1e-5


def run(args, cwd):
    proc = subprocess.run(args, cwd=cwd, env=dict(os.environ, PWD=str(cwd)), timeout=330,
                          text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if proc.returncode:
        raise RuntimeError(str(args[0])+" "+proc.stdout[-450:].replace("\n", " "))
    return proc.stdout


def solve(base, mode, refine):
    case = base / f"{mode}-{refine}"
    out = run(["boltzmannRun", "cylinder", "--case", case.name, "--mach", "1.5", "--kn", "1",
               "--scheme", "vanAlbada", "--method", "HardSphere", "--quality", "fast",
               "--hs-mode", mode, "--tolerance", str(TOL), "--velocity-refinement", str(refine),
               "--mesh-only", "--steps", "120", "--cores", "1"], base)
    n = int(re.search(r"(\d+) cells x", out)[1])
    props = (case/"constant/boltzmannProperties").read_text()
    assert ("beamLimit" in props) == mode.endswith("-unsplit")
    assert bool(re.search(r"surrogate\s+none;", props)) == mode.startswith("direct")
    run(["boltzmannInitialise"], case)
    start = time.monotonic()
    log = run(["boltzmannFoam"], case)
    elapsed = time.monotonic()-start
    count = int(float(re.search(r"Number of parcels\s*=\s*([\d.+eE-]+)",log)[1]))//n
    hist = list(csv.DictReader((case/"postProcessing/boltzmannFoam/iterations.csv").open()))
    last = hist[-1]
    step = int(last["step"])
    lost = next((h["step"] for h in hist if not h["macroCFL"]),"-")
    change = max(float(last[z]) for z in ("changeRhoN","changeMomentum","changeP"))
    audit = float(last["auditDiagonal"] or "nan")
    ok = bool(re.search(r"(?m)^\s*Converged\b", log))
    if ok:
        assert max(audit,change,float(last["massBalance"])) < TOL
    forces = re.findall(r": force\s+\(\s*([-\d.eE+]+)[^)]*\)\s+heat\s+([-\d.eE+]+)",log)
    if not forces:
        raise ValueError("no wall force")
    fx,heat = map(float, forces[-1])
    print(f"::notice title=HS::{mode},{refine},{n},{count},{step},{ok},{lost},{change:.8g},"
          f"{last['massBalance']},{audit:.8g},{fx:.10g},{heat:.10g},{elapsed:.3f}",flush=True)
    if not ok:
        return None
    N,rho,m,E = [field(str(case/str(step)/k),n) for k in ("rhoN","rhoM","momentum","linearKE")]
    U = m/rho[:,None]
    temp = (E - .5*rho*np.sum(U**2,axis=1))/N
    return (rho,U,temp)


def study(folder, factor):
    if hasattr(os,"sched_getaffinity"):
        os.sched_setaffinity(0,{min(os.sched_getaffinity(0))})
    solutions = {}
    modes = ("direct-unsplit", "standard-unsplit", "direct", "standard")
    if "--unsplit-only" in sys.argv:
        modes = modes[:2]
    for mode in modes:
        solutions[mode] = solve(folder,mode,factor)
    base = solutions["direct-unsplit"]
    if base is None:
        raise ValueError("controlled unsplit run did not converge")
    if base is not None:
        for mode in modes[1:]:
            if solutions[mode] is not None:
                rel = [np.max(np.abs(x-y))/np.max(np.abs(y)) for x,y in zip(solutions[mode],base)]
                print(f"::notice title=Field::{mode},{factor},"+",".join("%.8g"%v for v in rel))


if __name__=="__main__":
    with tempfile.TemporaryDirectory() as root:
        try:
            study(Path(root),float(sys.argv[1]))
        except Exception as err:
            print("::error title=HS study::"+str(err).replace("\n"," ")[:500])
            raise
