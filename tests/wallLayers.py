"""The layers of thin cells that the launcher puts at a cold wall.

The plan is checked for all bodies without OpenFOAM. Where snappyHexMesh is there, the meshes of all plane
bodies are made too, and the cells at their walls are compared with the plan, also at edges and corners.

usage: python3 tests/wallLayers.py
"""
import os
import shutil
import sys
import tempfile
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'app'))
from boltzmannapp import post, run, setup, shapes

bad = 0


def check(ok, text):
    global bad
    bad += not ok
    print('%s: %s' % ('ok' if ok else 'FAILED', text))


def problem(body, quality, kn):
    return setup.Problem(shape=body, mach=10, kn=kn, wall=500, quality=quality, method='Shakhov')


# In plane flows the first cell is at most two mean free paths of the gas at the wall thick. Bodies with a sharp
# corner at a blunt front have cells that are at most 155 times as long as thin: with longer and thinner ones
# that at the corner does not come to rest
worst, blunt = 0, 0
for body in shapes.PLANE:
    for quality in ('normal', 'fine'):
        for kn in (.2, .05, .01, .002):
            p = problem(body, quality, kn)
            if shapes.shoulder(p.body, p.dirn[:2]):
                blunt = max(blunt, p.h/p.first)
                worst = max(worst, 0 if p.h/p.first > 155/p.grow else p.first/p.lamw)
            else:
                worst = max(worst, p.first/p.lamw)
check(worst <= 2.0001, 'plane flows, normal and fine, Kn 0.2 to 0.002: first cell at most %.2f mean free paths of the gas at the wall' % worst)
check(blunt < 155, 'square and plate: wall cells at most %.0f times as long as thin' % blunt)

octagon = np.array([(np.cos(a), np.sin(a)) for a in np.radians(22.5 + 45*np.arange(8))])
for name, line, flow, want in (('square', shapes.square(), (1, 0), True), ('the same points the other way round', shapes.square()[::-1], (1, 0), True),
                               ('square with the edge in front', shapes.square(), (1, 1), True), ('wedge', shapes.wedge(), (1, 0), False),
                               ('wedge, base in front', shapes.wedge(), (-1, 0), True), ('cylinder', shapes.cylinder(), (1, 0), False),
                               ('octagon', octagon, (1, 0), False), ('NACA 0012', shapes.naca0012(), (1, 0), False)):
    check(shapes.shoulder(line, flow) == want, '%s: %s sharp corner at a blunt front' % (name, 'a' if want else 'no'))

most = {q: max(problem(b, q, kn).layers for b in shapes.PLANE for kn in (.05, .002)) for q in setup.QUALITY}
check(most['fast'] == 6 and 18 < most['normal'] <= 23 and 18 < most['fine'] <= 25, 'layers in plane flows: at most %(fast)d, %(normal)d and %(fine)d with fast, normal and fine' % most)
most = {q: problem('sphere', q, .002).layers for q in setup.QUALITY}
check(most == {'fast': 3, 'normal': 4, 'fine': 5}, 'layers in space: %(fast)d, %(normal)d and %(fine)d' % most)

# From one layer to the next the cells grow by 1.3 in plane flows with normal and fine: with 1.6 the heat flux to a
# cylinder is 3 % too high however small the other cells are
for body, quality, want in (('cylinder', 'normal', 1.3), ('cylinder', 'fine', 1.3), ('cylinder', 'fast', 1.6), ('sphere', 'fine', 1.6)):
    p = problem(body, quality, .01)
    with tempfile.TemporaryDirectory() as folder:
        p.write(folder)
        t = open(os.path.join(folder, 'system/snappyHexMeshDict')).read()
    check(p.grow == want and 'expansionRatio %g;' % want in t and abs(p.first*want**(p.layers - 1)/p.h - .45) < 1e-9,
          '%s, %s: %d layers that grow by %g' % (body, quality, p.layers, want))

# Only meshes with flat cells use the wider limits of the mesh generator
with tempfile.TemporaryDirectory() as folder:
    for body, quality, kn in (('cylinder', 'normal', .002), ('cylinder', 'normal', .2), ('sphere', 'fine', .002)):
        p = problem(body, quality, kn)
        p.write(os.path.join(folder, body + str(kn)))
        t = open(os.path.join(folder, body + str(kn), 'system/snappyHexMeshDict')).read()
        flat = all(s in t for s in ('minTwist 0.001;', 'minFaceWeight 0.002;', 'minDeterminant 1e-6;', 'minVolRatio 0.001;', 'maxNonOrtho 80;', 'minTetQuality -1e30;'))
        usual = all(s in t for s in ('minTwist 0.02;', 'minFaceWeight 0.05;', 'minDeterminant 0.001;', 'minVolRatio 0.01;', 'maxNonOrtho 65;', 'minTetQuality 1e-30;'))
        check(flat and not usual if p.first < .065*p.h else usual and not flat, '%s, Kn %g, %d layers: %s limits' % (body, kn, p.layers, 'wider' if flat else 'usual'))

if not shutil.which('snappyHexMesh'):
    print('no snappyHexMesh here: meshes not checked')
else:
    with tempfile.TemporaryDirectory() as folder:
        for body, quality, kn, least in (('cylinder', 'normal', .002, 99), ('square', 'normal', .002, 99), ('square', 'fast', .01, 99),
                                         ('plate', 'normal', .002, 99), ('wedge', 'normal', .01, 99), ('diamond', 'normal', .01, 80),
                                         ('naca0012', 'normal', .01, 90)):
            p = problem(body, quality, kn)
            case = os.path.join(folder, body + quality)
            p.write(case)
            n = run.mesh(p, case, lambda text: None)
            m = post.Mesh(case)
            a, k = m.patches['body']
            f = np.arange(a, a + k)
            area = np.linalg.norm(m.S[f], axis=1)
            thick = m.V[m.own[f]]/area
            share = 100*area[thick < 1.1*p.first].sum()/area.sum()
            check(share > least, '%s, %s, Kn %g, %d cells: the first cell is as thin as planned on %.1f %% of the wall' % (body, quality, kn, n, share))
            check(m.V.min() > 0, '%s, %s, Kn %g: no cell with a volume below zero' % (body, quality, kn))

print('all passed' if not bad else 'THERE ARE FAILURES')
sys.exit(bool(bad))
