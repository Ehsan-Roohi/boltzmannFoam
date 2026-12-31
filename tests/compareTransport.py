"""Repeated steady cylinder solves on the same mesh using the matching native build."""
import os
from pathlib import Path
import re
import shutil
import statistics
import subprocess
import sys
import tempfile
import time

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'app'))
from boltzmannapp import setup


def tool(args, folder):
    res = subprocess.run(args, cwd=folder, text=True, stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT, env=dict(os.environ, PWD=str(folder)))
    if res.returncode:
        print(res.stdout[-1800:])
        reasons = ('No complete uniform stencils', 'Unknown', 'FOAM FATAL', 'Cannot find',
                   'not found', 'unrecognized arguments', 'Floating point', 'Segmentation fault')
        reason = next((q for q in reasons if q in res.stdout), 'nonzero exit')
        raise RuntimeError(f'{args[0]} exit {res.returncode} ({reason})')
    return res.stdout


def trial(root, scheme, rep):
    case = root/(scheme+'-'+str(rep))
    shutil.copytree(root/'base', case)
    props = case/'constant'/'boltzmannProperties'
    updated, n = re.subn(r'(?m)^( *scheme +)vanAlbada;', r'\g<1>'+scheme+';', props.read_text())
    if n != 1:
        raise RuntimeError('No unique scheme entry')
    props.write_text(updated)
    tool(['boltzmannInitialise'],case)
    start=time.perf_counter()
    log = tool(['boltzmannFoam'],case)
    elapsed=(time.perf_counter()-start)*1000
    if 'Steady run: scheme '+scheme+',' not in log or not re.search(r'(?m)^\s*Converged\b',log):
        print(log[-850:])
        raise RuntimeError('scheme not logged' if 'Steady run: scheme '+scheme+',' not in log else 'did not converge')
    steps = int(re.findall(r'^Time = (\d+)',log,re.M)[-1])
    eligible = total = 0
    if scheme in setup.EXTENDED:
        key = 'Extended transport: '+scheme+r' on (\d+) of (\d+) internal faces'
        eligible, total = map(int,re.search(key,log).groups())
        if not (steps > 10 and 0 < eligible <= total):
            raise RuntimeError('did not reach spatial reconstruction')
    return steps, eligible, total, round(elapsed,2)


def compare(root):
    if hasattr(os,'sched_getaffinity'):
        os.sched_setaffinity(0,{min(os.sched_getaffinity(0))})
    run = tool(['boltzmannRun', 'cylinder', '--case', 'base', '--mesh-only', '--method', 'Shakhov',
                '--mach', '1.5', '--kn', '1', '--quality', 'fast', '--steps', '120', '--cores', '1'], root)
    dims=re.search(r'(\d+) cells x (\d+) velocity nodes',run)
    if dims:print('::notice title=Mesh::Grid '+dims.group(1)+' '+dims.group(2),flush=True)
    schemes=list(setup.SCHEMES)
    data={s:[] for s in schemes}
    failed=set()
    repeats=int(os.getenv('TRANSPORT_REPEATS','1'))
    if not 1<=repeats<=20:
        raise ValueError('Require 1 to 20 measured repetitions')
    # One untimed warm-up per scheme, then rotate and alternate the order.
    for rep in range(repeats+1):
        keys=schemes if rep%2==0 else schemes[::-1]
        j=5*rep%len(keys)
        for s in keys[j:]+keys[:j]:
            if s in failed: continue
            try:
                result=trial(root,s,rep)
                if rep:
                    data[s].append(result)
            except Exception as exc:
                print(f'::error title=Transport {s}::{s} {type(exc).__name__} {exc}',flush=True)
                failed.add(s)
    summary=[]
    for s in schemes:
        if s in failed: continue
        states=set(row[:3] for row in data[s])
        if len(states)!=1:raise RuntimeError('inconsistent step counts or coverage for '+s)
        steps,n,total=states.pop()
        times=[row[-1] for row in data[s]]
        summary.append(','.join(map(str,[s,steps,n,total,statistics.median(times),*times])))
    for j in range(0,len(summary),5):
        print('::notice title=Solver metrics::'+' | '.join(summary[j:j+5]),flush=True)
    if failed:
        raise SystemExit('Failed schemes: '+', '.join(sorted(failed)))
    print('All '+str(len(schemes))+' transport choices converged')


if __name__ == '__main__':
    with tempfile.TemporaryDirectory() as folder:
        try:
            compare(Path(folder))
        except RuntimeError as error:
            print(f'::error title=Setup failure::{error}')
            raise
