"""One mesh, freshly initialized per scheme. Requires the matching native build."""
import csv
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'app'))
from boltzmannapp import setup


def tool(args, folder):
    res = subprocess.run(args, cwd=folder, text=True, stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT, env=dict(os.environ, PWD=str(folder)))
    if res.returncode:
        print(res.stdout[-1800:])
        raise RuntimeError(args[0])
    return res.stdout


def compare(root):
    tool(['boltzmannRun', 'cylinder', '--case', 'base', '--mesh-only', '--method', 'Shakhov',
          '--mach', '1.5', '--kn', '1', '--quality', 'fast', '--steps', '120', '--cores', '1'], root)
    fail = []
    print('scheme,steps,eligible,internal,seconds',flush=True)
    for scheme in setup.SCHEMES:
        try:
            case = root/scheme
            shutil.copytree(root/'base', case)
            props = case/'constant'/'boltzmannProperties'
            updated, n = re.subn(r'(?m)^( *scheme +)vanAlbada;', r'\g<1>'+scheme+';', props.read_text())
            if n != 1:
                raise RuntimeError('No unique scheme entry')
            props.write_text(updated)
            tool(['boltzmannInitialise'],case)
            t0 = time.perf_counter()
            log = tool(['boltzmannFoam'],case)
            elapsed = time.perf_counter()-t0
            if 'Steady run: scheme '+scheme+',' not in log or '\nConverged' not in log:
                print(log[-850:])
                raise RuntimeError('scheme or convergence')
            steps = int(re.findall(r'^Time = (\d+)',log,re.M)[-1])
            eligible = total = ''
            if scheme in setup.EXTENDED:
                key = 'Extended transport: '+scheme+r' on (\d+) of (\d+) internal faces'
                eligible, total = map(int,re.search(key,log).groups())
                if not (steps > 10 and 0 < eligible <= total):
                    raise RuntimeError('did not reach spatial reconstruction')
            print(f'{scheme},{steps},{eligible},{total},{elapsed:.5f}',flush=True)
        except Exception as exc:
            print(f'{scheme} failed: {exc}',flush=True)
            fail.append(scheme)
    if fail:
        raise SystemExit('Failed schemes: '+', '.join(fail))
    print('All '+str(len(setup.SCHEMES))+' transport choices converged')


if __name__ == '__main__':
    with tempfile.TemporaryDirectory() as folder:
        compare(Path(folder))
