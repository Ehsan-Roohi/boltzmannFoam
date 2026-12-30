#!/usr/bin/env python3
"""A gas at rest that is read from a file: the run has to put every value on the velocity node it was written for.

    tests/gasAtRest.py [--work folder]        boltzmannFoam and OpenFOAM in the path

boltzmannInitialise writes the distribution function node by node and boltzmannFoam sets up the same nodes again.
In a gas at rest the momentum of the start is not zero but the rounding of zero. Up to 0.14 it moved the centre
of the grid in the last digits, the order of equal components changed with it, and case A of the tutorials started
from a wrong distribution: 378 K in place of 273 K. Here that case runs for two steps. Number, momentum and energy of
its one cell have to be those of the fields at time 0.

Exit code 1 if a check has failed or could not be run.
"""
import argparse, math, os, re, shutil, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
CASE = HERE + '/../tutorials/discreteMethods/boltzmannFoam/scanlon2010/caseA_relaxation'


def mean(path):
    """mean of the internal field of a file in ascii"""
    s = open(path).read()
    vector = 'nonuniform List<vector>' in s or re.search(r'internalField\s+uniform\s*\(', s)
    m = re.search(r'internalField\s+uniform\s+(\([^)]*\)|\S+);', s)
    if m: x = [float(v) for v in m.group(1).strip('()').split()]; return x if vector else x[0]
    body = s[s.index('internalField'):s.index('boundaryField')]
    if vector:
        v = [[float(a) for a in t.split()] for t in re.findall(r'\(([-\d.eE+ ]+)\)', body)]
        return [math.fsum(c)/len(v) for c in zip(*v)]
    v = [float(a) for a in body[body.index('(') + 1:body.rindex(')')].split()]
    return math.fsum(v)/len(v)


def main():
    a = argparse.ArgumentParser(); a.add_argument('--work'); a = a.parse_args()
    if a.work: os.makedirs(a.work, exist_ok=True)
    d = os.path.abspath(tempfile.mkdtemp(prefix='gasAtRest.', dir=a.work)) + '/caseA'
    print('Fresh test directory', os.path.dirname(d))
    shutil.copytree(CASE, d)
    p = d + '/system/controlDict'; s = open(p).read()
    for k, v in (('endTime', '2e-11'), ('writeInterval', '1'), ('writePrecision', '14')):
        s, n = re.subn(r'(?m)^(%s\s+)\S+;' % k, r'\g<1>%s;' % v, s)
        if n != 1: sys.exit('no %s in %s' % (k, p))
    with open(p, 'w') as f: f.write(s)
    for command in ('blockMesh', 'boltzmannInitialise', 'boltzmannFoam'):
        with open('%s/log.%s' % (d, command), 'w') as log:
            if subprocess.run((command, '-case', d), cwd=d, stdout=log, stderr=subprocess.STDOUT).returncode:
                print('  FAILED: %s of %s' % (command, d)); return 1
    times = sorted((t for t in os.listdir(d) if re.fullmatch(r'[\d.]+(e-?\d+)?', t)), key=float)
    if len(times) < 3: print('  FAILED: only the times', times); return 1
    get = lambda t: (mean('%s/%s/rhoM' % (d, t)), mean('%s/%s/momentum' % (d, t)), mean('%s/%s/linearKE' % (d, t)))
    m0, p0, e0 = get(times[0]); unit = math.sqrt(2*m0*e0); bad = 0
    for t in times[1:]:
        m, p, e = get(t)
        x = max(abs(m/m0 - 1), abs(e/e0 - 1), math.sqrt(sum(v*v for v in p))/unit)
        ok = x < 1e-6; bad += not ok
        print('  %-86s %9.1e  %s' % ('mass, momentum and energy at %s s against the fields at the start' % t, x, 'ok' if ok else 'FAILED'))
    return bad


if __name__ == '__main__': sys.exit(bool(main()))
