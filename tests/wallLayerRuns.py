"""One run of the launcher on its own mesh. Loads, wall cells and heat flux in strips of the wall as notices.

usage: wallLayerRuns.py name installation refinement quality body density [arguments of boltzmannRun]"""
import csv
import os
import re
import sys
import time
import numpy as np

name, home, refine, quality, body, density = sys.argv[1:7]
sys.path.insert(0, home + '/app')
os.environ['BOLTZMANN_HOME'] = home
from boltzmannapp import cli, post, run, setup

work = os.environ.get('RUNNER_TEMP', '/tmp')
if body == 'thesisWedge':
    body = work + '/wedge10.txt'
    open(body, 'w').write('0 0\n0.8643 -0.1524\n0.8643 0.1524\n')
length = {'cylinder': ['--length', '0.3048'], body if body.endswith('.txt') else 'wedge10': []}.get(body, ['--length', '0.3048'])
if name.endswith('-br'):        # the limits of the mesh generator as in the branch launcher-wall-layers
    plain = setup.Problem.write
    def write(self, case):
        plain(self, case)
        f = os.path.join(case, 'system/snappyHexMeshDict')
        d = open(f).read()
        assert 'minTwist 0.001;' in d
        open(f, 'w').write(d.replace('minTwist 0.001;', 'minTwist 0.02;').replace('minFaceWeight 0.01;', 'minFaceWeight 0.05;'))
        return self
    setup.Problem.write = write
edit = os.environ.get('VARIANT', '')
if edit:                        # layN: N layers; solution entries: key=value
    plain2 = setup.Problem.write
    def write2(self, case):
        plain2(self, case)
        for e in edit.split('+'):
            if re.match(r'g[0-9.]+x\d+$', e):        # gR xN: layers that grow by R, N of them
                f = os.path.join(case, 'system/snappyHexMeshDict')
                d = open(f).read()
                g, n = e[1:].split('x')
                assert 'expansionRatio 1.6;' in d
                d = d.replace('expansionRatio 1.6;', 'expansionRatio %s;' % g)
                open(f, 'w').write(re.sub(r'nSurfaceLayers \d+;', 'nSurfaceLayers %d;' % int(n), d))
            elif e.startswith('last'):              # thickness of the last layer in parts of a cell
                f = os.path.join(case, 'system/snappyHexMeshDict')
                d = open(f).read()
                assert 'finalLayerThickness 0.45;' in d
                open(f, 'w').write(d.replace('finalLayerThickness 0.45;', 'finalLayerThickness %s;' % e[4:]))
            elif e.startswith('between'):
                f = os.path.join(case, 'system/snappyHexMeshDict')
                d = open(f).read()
                assert re.search(r'nCellsBetweenLevels \d+;', d)
                open(f, 'w').write(re.sub(r'nCellsBetweenLevels \d+;', 'nCellsBetweenLevels %d;' % int(e[7:]), d))
            elif e.startswith('lay'):
                f = os.path.join(case, 'system/snappyHexMeshDict')
                d = open(f).read()
                open(f, 'w').write(re.sub(r'nSurfaceLayers \d+;', 'nSurfaceLayers %d;' % int(e[3:]), d))
            else:
                k, v = e.split('=')
                f = os.path.join(case, 'constant/boltzmannProperties')
                d = open(f).read()
                d = re.sub(r'(?m)^    %s\s+\S+;\n' % k, '', d)
                open(f, 'w').write(d.replace('    steady          yes;\n', '    steady          yes;\n    %s %s;\n' % (k, v)))
        return self
    setup.Problem.write = write2
if refine != '1':
    setup.DEFAULTS['refine'] = float(refine)
case = os.path.join(work, name)
args = [body, *length, '--speed', '2624', '--temperature', '200', '--wall', '500', '--gas', 'Ar', '--omega', '0.734', '--tref', '1000',
        '--diameter', '3.595e-10', '--density', density, '--quality', quality, '--case', case, '--yes', *sys.argv[7:]]
t = time.time()
code = cli.main(args)
minutes = (time.time() - t)/60
p = cli.problem(vars(cli.parser().parse_args(args)))
m = post.Mesh(case)
f = np.concatenate([np.arange(a, a + n) for w, (a, n) in m.patches.items() if w in ('body',)])
A = np.linalg.norm(m.S[f], axis=1)
th = m.V[m.own[f]]/A/p.lamw
o = np.argsort(th)
c = np.cumsum(A[o])/A.sum()
g = lambda x: th[o][min(np.searchsorted(c, x), len(o) - 1)]
s = open(case + '/results/summary.txt').read()
tot = [l.split() for l in s.splitlines() if l.startswith('all ')][0]
it = re.search(r'iteration\s+(.*)', s).group(1)
rows = list(csv.DictReader(open(case + '/results/surface.csv')))
x, y, a, q, tau = (np.array([float(r[k]) for r in rows]) for k in ('x_m', 'y_m', 'area_m2', 'heat_W_m2', 'shear_Pa'))
print('::notice title=%s loads::cells %d, layers %d, first %.3g mfp planned, wall share below: half %.3g 90%% %.3g 99%% %.3g; %s; %.1f min; drag %s heat %s; exit %s' % (
    name, m.cells, p.layers, p.first/p.lamw, g(.5), g(.9), g(.99), it, minutes, tot[1], tot[3], code))
# arc length from the foremost point along the upper half, strips with equal shares of it
if p.cut:
    k = np.argsort(x + 1e-9*abs(y)) if False else None
yy = abs(y)
L = np.ptp(p.body[:, 0])
H = abs(p.body[:, 1]).max()
front = x < p.body[:, 0].min() + 1e-6*L if sys.argv[5] == 'square' else None
if front is not None:
    e = np.array([0, .1, .2, .3, .4, .5, .6, .7, .8, .9, 1.])*H
    bins = [(front & (yy >= u) & (yy < v)) for u, v in zip(e[:-1], e[1:])]
    out = ['%.0f' % (np.sum(q[b]*a[b])/a[b].sum()) if b.any() else '-' for b in bins]
    print('::notice title=%s front::strips of y/H by 0.1: %s' % (name, ' '.join(out)))
    side = ~front & (x < p.body[:, 0].max() - 1e-6*L)
    e = np.array([0, .1, .2, .4, .6, .8, 1.])*L
    bins = [(side & (x >= u) & (x < v)) for u, v in zip(e[:-1], e[1:])]
    print('::notice title=%s side::strips of x/L 0 .1 .2 .4 .6 .8 1: %s' % (name, ' '.join('%.0f' % (np.sum(q[b]*a[b])/a[b].sum()) if b.any() else '-' for b in bins)))
else:
    e = np.array([0, .005, .01, .02, .05, .1, .2, .4, .6, .8, 1.0001])*L + p.body[:, 0].min()
    for w, sel in ((('lower', y < 0), ('upper', y >= 0)) if not p.cut else (('wall', yy >= 0),)):
        bins = [(sel & (x >= u) & (x < v)) for u, v in zip(e[:-1], e[1:])]
        print('::notice title=%s %s::strips of x/L 0 .005 .01 .02 .05 .1 .2 .4 .6 .8 1: %s' % (name, w, ' '.join('%.0f' % (np.sum(q[b]*a[b])/a[b].sum()) if b.any() else '-' for b in bins)))
    i = np.argsort(x)[:3]
    print('::notice title=%s first faces::%s' % (name, ' '.join('%.5f:%.0f' % (x[j], q[j]) for j in i)))

h = list(csv.DictReader(open(case + '/postProcessing/boltzmannFoam/iterations.csv')))
pick = sorted(set([0] + [int(k*(len(h) - 1)/9) for k in range(10)]))
num = lambda v: '%.2g' % float(v) if v else '-'
print('::notice title=%s history::step rhoN p balance CFL: %s' % (name, ' | '.join(' '.join([h[j]['step'], num(h[j]['changeRhoN']), num(h[j]['changeP']), num(h[j]['massBalance']), num(h[j]['macroCFL'])]) for j in pick)))
log = open(case + '/log.boltzmannFoam').read()
at = re.findall(r'largest at \((\S+) (\S+) \S+\)', log)
print('::notice title=%s largest change at::%s' % (name, ' | '.join('%.4f %.4f' % (float(u), float(v)) for u, v in (at[len(at)//4], at[len(at)//2], at[-1]))))
if front is not None:
    i = np.where(front)[0]; i = i[np.argsort(yy[i])][-5:]
    j = np.where(~front & (x < p.body[:, 0].max() - 1e-6*L))[0]; j = j[np.argsort(x[j])][:5]
    print('::notice title=%s corner::front y:q %s, side x:q %s' % (name, ' '.join('%.4f:%.0f' % (yy[k], q[k]) for k in i), ' '.join('%.4f:%.0f' % (x[k], q[k]) for k in j)))

e = re.findall(r'Emptied in this step\s+= (\d+)', log)
print('::notice title=%s emptied::%d times, at most %s cells' % (name, len(e), max([int(v) for v in e], default=0)))
