#!/usr/bin/env python3
"""Loads and shock position of a capsule run, beside the figure of the paper.

    compare.py <folder of the run> [another ...]

shock_fig21.csv holds the line ahead of the body where the colour of the temperature is neutral in figure 21
of Zhuang et al., which is 0.49 of the way from the coldest to the hottest gas; the outline of the capsule
there gives the camera (perspective, turned by 19.5 degrees). Uncertainty about 0.005 D along the axis.
The gas of that figure seems not to be argon, see README.md.
"""
import csv
import math
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from makeCase import ALPHA, D, PARTS, SIZES  # noqa: E402
from boltzmannapp import post, setup  # noqa: E402

M, U, T, RHO = 6.63e-26, 1115.31, 56., 1.11e-4
R = setup.KB/M
LEVEL = .4905                               # of the range of the temperature: neutral colour


def last(folder):
    t = [x for x in os.listdir(folder) if re.fullmatch(r'\d+(\.\d+)?', x) and float(x) > 0]
    if not t:
        raise SystemExit('%s holds no result' % folder)
    return max(t, key=float)


def loads(case):
    """coefficients of drag, lift and heat with the area of the heat shield, pi D^2/4; both halves"""
    a = math.radians(ALPHA)
    F, Q = np.zeros(3), 0.
    d = os.path.join(case, 'postProcessing/boltzmannFoam')
    for r in csv.DictReader(open(os.path.join(d, last(d), 'patchFlux.csv'))):
        if r['patch'] in PARTS:
            F += [float(r[k]) for k in ('Fx_N', 'Fy_N', 'Fz_N')]
            Q += float(r['heatIntoWall_W'])
    q = .5*RHO*U**2*math.pi*D**2/4
    return 2*(F[0]*math.cos(a) + F[2]*math.sin(a))/q, 2*(F[2]*math.cos(a) - F[0]*math.sin(a))/q, 2*Q/q/U


def temperature(case, shape):
    n, t = int(np.prod(shape)), last(case)
    f = lambda q: np.asarray(post.field(os.path.join(case, t, q), n))
    rho = M*f('rhoN')
    u = f('momentum').reshape(n, 3)/rho[:, None]
    return ((2*f('linearKE')/rho - (u**2).sum(1))/3/R).reshape(shape), post.Mesh(case).C.reshape(tuple(shape) + (3,))/D


def shock(T, C):
    """points x, z in the plane of symmetry where T passes LEVEL on the way out"""
    out, level = [], 56. + LEVEL*(T.max() - 56.)
    for j in (T.shape[1] - 1, 0):
        for i in range(T.shape[0]):
            t, c = T[i, j], C[i, j]
            k = np.where((t[:-1] >= level) & (t[1:] < level))[0]
            if len(k):
                k = k[-1]
                p = c[k] + (t[k] - level)/(t[k] - t[k + 1])*(c[k + 1] - c[k])
                if p[0] < .4:
                    out.append((p[0], math.copysign(math.hypot(p[1], p[2]), p[2])))
    out = np.array(out)
    return out[out[:, 1].argsort()]


def main():
    paper = np.array([[float(x) for x in r] for r in list(csv.reader(l for l in open(os.path.join(HERE, 'shock_fig21.csv')) if l[0] != '#'))[1:]])
    paper = paper[paper[:, 1].argsort()]
    lines = []
    for case in sys.argv[1:]:
        n = int(re.search(r'nCells:(\d+)', open(os.path.join(case, 'constant/polyMesh/owner')).read(2000)).group(1))
        shape = next(s for s, _, _ in SIZES.values() if np.prod(s) == n)
        t, c = temperature(case, shape)
        lines.append(shock(t, c))
        print('%s: %d cells, C_D %.4f, C_L %.4f, C_H %.5f, largest temperature %.0f K' % ((case, n) + loads(case) + (t.max(),)))
    print('\nx/D of the shock in the plane of symmetry\n   z/D   figure 21' + ''.join('%12s' % os.path.basename(os.path.normpath(c))[:11] for c in sys.argv[1:]))
    for z in np.arange(-.5, .61, .1):
        print('%6.1f %11.3f' % (z, np.interp(z, paper[:, 1], paper[:, 0])) + ''.join('%12.3f' % np.interp(z, l[:, 1], l[:, 0]) for l in lines))


if __name__ == '__main__':
    main()
