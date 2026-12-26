#!/usr/bin/env python3
"""X38-like vehicle at Mach 8 in argon, 20 degrees angle of attack: body, mesh and case for boltzmannFoam.

    makeCase.py <folder> --kn 0.0275 [--alpha 20] [--size coarse|medium|fine] [--start <earlier run>]
                [--method Shakhov] [--velocities N] [--run <cores>]

The flow of J. Li, D. Jiang, X. Geng and J. Chen, Adv. Aerodyn. 3:10 (2021), who solved it with DSMC and with a
gas-kinetic scheme (BGK-Shakhov): argon, 56 K, 1115.31 m/s, wall at 300 K, variable hard spheres with 4.17e-10 m
at 273 K and the power 0.81. Their Knudsen numbers 0.00275 to 2.75 are those of the hard-sphere formula with the
length 0.28 m, so the density is 1.11e-4 kg/m3 * 0.00275/Kn. Drag is given with 0.012 m2 for half of the body.

The papers print no coordinates. The body here is made from the three views in figure 9 of Y. Wei, J. Cao, X. Ji
and K. Xu, arXiv:2310.05182, which have axes in metres: outline from the side (BOTTOM, TOP, FIN) and from above
(HALF), and the shape of the sections from behind. Its outlines lie on those of the figure within about 1 mm; the
sections in between are drawn by eye. x to the rear, y to the side, z up, in metres.
"""
import argparse
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
for p in (os.path.join(HERE, '../../../../app'), os.path.join(os.environ.get('BOLTZMANN_HOME', ''), 'app'),
          os.path.expanduser('~/.local/share/boltzmannFoam/app')):
    if os.path.isdir(os.path.join(p, 'boltzmannapp')):
        sys.path.insert(0, p)
        break
else:
    sys.exit('The folder app of boltzmannFoam is not to be found: run this script inside the package or set BOLTZMANN_HOME to it.')
from boltzmannapp import cli, run, setup, shapes  # noqa: E402

LREF, AREA = .28, .012                      # length of the Knudsen number; area for half of the body
U, T, TW, RHO = 1115.31, 56., 300., 1.11e-4  # density at Kn 0.00275
SIZES = {'coarse': 4.0e-3, 'medium': 2.8e-3, 'fine': 2.0e-3}    # cells on the surface

# --- the body -----------------------------------------------------------------------------------------------------

NOSE, REAR, MID = .0051, .2923, .0307       # tip; lower edge of the base; height of the tip
A = [.0062, .008, .010, .0125, .015, .0175, .02, .025, .03, .035, .04, .045, .05, .055, .06, .065, .07, .075, .08, .09, .10, .11, .12, .13, .14, .15]
AB = A + [.16, .17, .18, .19, .20, .21, .22, .23, .24, .25, .26, .27, .28, .29, REAR]
BOTTOM = [.0252, .0234, .0218, .0203, .0192, .0182, .0172, .0153, .0134, .0118, .0103, .0089, .0074, .0064, .0052, .0043, .0034, .0027, .0019, .0009, .0003, 0, 0, 0, 0, 0,
          0, .0001, .0001, .0005, .0008, .0015, .0023, .0036, .0056, .0085, .0116, .0148, .0179, .0210, .0217]
AT = A + [.16, .17, .18, .19, .20, .21, .22, .23, .24, .255, .3063]
TOP = [.0357, .0368, .0380, .0394, .0409, .0423, .0437, .0463, .0492, .0520, .0549, .0577, .0606, .0632, .0654, .0672, .0687, .0698, .0707, .0718, .0723, .0729, .0735, .0737, .0738, .0740,
       .0739, .0738, .0737, .0735, .0734, .0732, .0730, .0728, .0725, .0725, .0862]
AH = A + [.16, .165, .17, .175, .18, .185, .19, .20, .21, .22, .23, .24, .25, .255, .26, .265, .27, .28, .29, .30, .304]
HALF = [.0067, .0086, .0104, .0125, .0142, .0156, .0168, .0188, .0206, .0220, .0233, .0244, .0256, .0268, .0279, .0291, .0302, .0314, .0325, .0349, .0372, .0395, .0418, .0440, .0464, .0486,
        .0510, .0524, .0545, .0566, .0586, .0602, .0616, .0641, .0667, .0695, .0723, .0751, .0779, .0793, .0802, .0805, .0805, .0816, .0830, .0843, .0846]
AF = [.18, .2445, .25, .255, .26, .265, .27, .28, .29, .30, .304]           # upper edge of the fin
FIN = [.0296, .0744, .0783, .0817, .0848, .0869, .0883, .0901, .0916, .0930, .0936]
BELL = [[0, .0862], [.005, .0860], [.010, .0853], [.015, .0839], [.020, .0817], [.025, .0783], [.030, .0733], [.035, .0671], [.040, .0592], [.045, .0512], [.050, .0463], [.0525, .0453], [.055, .0451]]
VALLEY, CANT, THICK, CORNER = .0450, .235, .0080, .0255     # between hump and fin; slope and thickness of the fin; lower corner
SLOPE = .2                                  # of the base, which leans to the rear
PARTS = dict(hump=26, floor=5, inner=12, tip=9, outer=16, low=40)


class Curve:
    """monotone cubic through points (Fritsch and Carlson)"""

    def __init__(self, x, y):
        self.x, self.y = np.asarray(x, float), np.asarray(y, float)
        h, d = np.diff(self.x), np.diff(self.y)/np.diff(self.x)
        m = np.zeros(len(self.x))
        a, b = 2*h[1:] + h[:-1], h[1:] + 2*h[:-1]
        ok = d[1:]*d[:-1] > 0
        m[1:-1][ok] = (a[ok] + b[ok])/(a[ok]/d[:-1][ok] + b[ok]/d[1:][ok])
        m[0], m[-1] = d[0], d[-1]
        self.m = m

    def __call__(self, v):
        v = min(max(v, self.x[0]), self.x[-1])
        i = min(max(np.searchsorted(self.x, v) - 1, 0), len(self.x) - 2)
        h = self.x[i + 1] - self.x[i]
        t = (v - self.x[i])/h
        return ((1 + 2*t)*(1 - t)**2*self.y[i] + t*(1 - t)**2*h*self.m[i] + t*t*(3 - 2*t)*self.y[i + 1] - t*t*(1 - t)*h*self.m[i + 1])


bottom, top, half, fin = Curve(AB, BOTTOM), Curve(AT, TOP), Curve(AH, HALF), Curve(AF, FIN)
bell = Curve([z/.055 for z, _ in BELL], [(y - .0450)/(.0862 - .0450) for _, y in BELL])


def step(t):
    t = np.clip(t, 0, 1)
    return t*t*(3 - 2*t)


def front(s):
    """half of a section ahead of the fins, from the top round to the bottom: y, z"""
    if s < .0062:
        q = math.sqrt(max(s - NOSE, 0)/(.0062 - NOSE))
        w, zb, zt = half(.0062)*q, MID - (MID - bottom(.0062))*q, MID + (top(.0062) - MID)*q
    else:
        w, zb, zt = half(s) if s < .16 else .0510 + (s - .16)*.23, bottom(s), top(s)
    c, k = .0305, step((s - NOSE)/.10)
    lo, up = 2 + 1.5*k, 2 + .15*k               # exponents: an ellipse at the nose, a flat belly further on
    t = np.linspace(0, math.pi/2, sum(PARTS.values()) - PARTS['low'])
    a = np.c_[w*np.sin(t)**(2/up), c + (zt - c)*np.clip(np.cos(t), 0, 1)**(2/up)]
    t = np.linspace(math.pi/2, 0, PARTS['low'] + 1)[1:]
    return np.r_[a, np.c_[w*np.sin(t)**(2/lo), c - (c - zb)*np.clip(np.cos(t), 0, 1)**(2/lo)]]


def rear(s, lean):
    """half of a section with a fin; `lean` is how far it follows the slope of the base"""
    def at(f):
        z = f(s)
        for _ in range(6):
            z = f(s + lean*SLOPE*(z - BOTTOM[-1]))
        return z, s + lean*SLOPE*(z - BOTTOM[-1])
    zb, (zt, _), (zf, xf) = bottom(s), at(top), at(fin)
    zf = max(zf, VALLEY + .0004)
    z0 = half(xf) - CANT*(zf - CORNER)

    def out(z):
        return z0 + CANT*(z - CORNER)
    r = min(THICK/2, (zf - VALLEY)*.98)
    v, c = min(.055, out(VALLEY) - THICK - .002), zf - r
    n = PARTS
    y = v*np.linspace(0, 1, n['hump'])
    P = [np.c_[y, [VALLEY + (zt - VALLEY)*min(max(bell(q/v), 0), 1) for q in y]]]
    P.append(np.c_[np.linspace(v, out(VALLEY) - THICK, n['floor'] + 1)[1:], np.full(n['floor'], VALLEY)])
    z = np.linspace(VALLEY, c, n['inner'] + 1)[1:]
    P.append(np.c_[out(z) - THICK, z])
    t = np.linspace(math.pi, 0, n['tip'] + 1)[1:]
    P.append(np.c_[out(c) - THICK/2 + THICK/2*np.cos(t), c + r*np.sin(t)])
    z = np.linspace(c, CORNER, n['outer'] + 1)[1:]
    flap = .003*np.clip((xf - .275)/.03, 0, 1)*(1 - step((z - .062)/.008))*step((z - CORNER)/.01)
    P.append(np.c_[out(z) + flap, z])
    t = np.linspace(math.pi/2, 0, n['low'] + 1)[1:]
    P.append(np.c_[z0*np.sin(t)**(2/3.5), CORNER - (CORNER - zb)*np.clip(np.cos(t), 0, 1)**(2/3.5)])
    return np.concatenate(P)


def section(s):
    lean, b = float(step((s - .262)/(REAR - .262))), float(step((s - .163)/.042))
    P = front(s) if b <= 0 else rear(s, lean) if b >= 1 else (1 - b)*front(s) + b*rear(s, lean)
    return np.c_[s + lean*SLOPE*(P[:, 1] - BOTTOM[-1]), P]


def ears(P):
    """triangles of a simple polygon"""
    def turn(a, b, c):
        return (b[0] - a[0])*(c[1] - a[1]) - (b[1] - a[1])*(c[0] - a[0])
    idx, out = list(range(len(P))), []
    if sum(P[i - 1][0]*P[i][1] - P[i][0]*P[i - 1][1] for i in range(len(P))) < 0:
        idx.reverse()
    while len(idx) > 3:
        best = None
        for k in range(len(idx)):
            i, j, l = idx[k - 1], idx[k], idx[(k + 1) % len(idx)]
            a, b, c = P[i], P[j], P[l]
            q = turn(a, b, c)
            if q <= 1e-14:
                continue
            Q = P[[m for m in idx if m not in (i, j, l)]]
            if np.all([(v[0] - u[0])*(Q[:, 1] - u[1]) - (v[1] - u[1])*(Q[:, 0] - u[0]) >= -1e-15 for u, v in ((a, b), (b, c), (c, a))], 0).any():
                continue
            good = q/max(np.sum((b - a)**2), np.sum((c - b)**2), np.sum((a - c)**2))
            if best is None or good > best[0]:
                best = (good, k, (i, j, l))
            if good > .3:
                break
        out.append(best[2])
        idx.pop(best[1])
    return out + [tuple(idx)]


def surface(n=(14, 48, 24, 38)):
    """closed surface as triangles, normals outwards"""
    t = np.linspace(0, 1, n[0] + 1)[1:]
    s = np.r_[NOSE + (.012 - NOSE)*t**2, np.linspace(.012, .163, n[1] + 1)[1:], np.linspace(.163, .205, n[2] + 1)[1:], np.linspace(.205, REAR, n[3] + 1)[1:]]
    R = np.array([section(v) for v in s])
    R[:, [0, -1], 1] = 0
    ring = np.concatenate([R, (R*[1, -1, 1])[:, -2:0:-1]], 1)
    q = ring.shape[1]
    V = np.r_[[[NOSE, 0, MID]], ring.reshape(-1, 3)]
    F = [(0, 1 + j, 1 + (j + 1) % q) for j in range(q)]
    for i in range(len(s) - 1):
        a = 1 + i*q
        for j in range(q):
            k = (j + 1) % q
            F += [(a + j, a + q + j, a + q + k), (a + j, a + q + k, a + k)]
    a = 1 + (len(s) - 1)*q
    F += [(a + i, a + j, a + l) for i, j, l in ears(ring[-1][:, 1:])]
    t = V[np.array(F)]
    size = np.linalg.norm(np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0]), axis=1)
    return [('body', t[size > 1e-14])]


# --- the mesh -----------------------------------------------------------------------------------------------------

def graded(a, lo, hi, b, h, r=1.25):
    """cells of the size h between lo and hi, growing outwards to a and b: ends, and the sections for blockMesh"""
    def side(L):
        if L <= 0:
            return 0, 0.
        n = max(1, round(math.log(1 + L*(r - 1)/(h*r))/math.log(r)))
        return n, h*r*(r**n - 1)/(r - 1)
    (n1, l1), (n2, l2) = side(lo - a), side(b - hi)
    m = max(1, round((hi - lo)/h))
    mid = m*h
    c = (lo + hi)/2
    lo, hi = (lo, lo + mid) if a == lo else (c - mid/2, c + mid/2)
    t = ['(%.8g %d %.8g)' % (l1, n1, r**(1 - n1))]*(n1 > 0) + ['(%.8g %d 1)' % (mid, m)] + ['(%.8g %d %.8g)' % (l2, n2, r**(n2 - 1))]*(n2 > 0)
    return lo - l1, hi + l2, n1 + m + n2, '(' + ' '.join(t) + ')'


def layout(p, kn, h):
    """the dictionaries of blockMesh and snappyHexMesh for the body of the Problem p"""
    lam = kn*LREF
    far = dict(up=min(.025 + 2.2*lam, .5), below=min(.05 + 2*lam, .5), side=min(.09 + 2.2*lam, .6),
               above=min(.11 + 2*lam, .5), down=min(.04 + 1.5*lam, .35))
    h0, near = 4*h, min(.010 + .3*lam, .03)
    lo, hi = p.lo, p.hi
    x = graded(lo[0] - far['up'], lo[0] - near, hi[0] + near, hi[0] + far['down'], h0)
    y = graded(0, 0, hi[1] + near, hi[1] + far['side'], h0)
    z = graded(lo[2] - far['below'], lo[2] - near, hi[2] + near, hi[2] + far['above'], h0)
    v = [(a, b, c) for c in z[:2] for a, b in ((x[0], y[0]), (x[1], y[0]), (x[1], y[1]), (x[0], y[1]))]
    block = setup.header('blockMeshDict') + '''scale   1;

vertices
(
%s
);

blocks
(
    hex (0 1 2 3 4 5 6 7) (%d %d %d) simpleGrading (%s %s %s)
);

edges ();

boundary
(
    freeStream { type patch; faces ((0 4 7 3) (1 2 6 5) (3 7 6 2) (4 5 6 7) (0 3 2 1)); }
    symmetryY { type symmetryPlane; faces ((0 1 5 4)); }
);
''' % ('\n'.join('    (%.10g %.10g %.10g)' % q for q in v), x[2], y[2], z[2], x[3], y[3], z[3])
    # thin cells at the wall where the gas in front of it is dense
    first = 3*p.lamw
    n = 0 if first > .45*h else int(min(max(math.ceil(1 + math.log(.45*h/first)/math.log(1.6)), 2), 6))
    p.box, p.nbox = np.array([[x[0], y[0], z[0]], [x[1], y[1], z[1]]]), np.array([x[2], y[2], z[2]])
    p.h, p.h0, p.level, p.layers = h, h0, 2, n
    p.first = .45*h/1.6**(n - 1) if n else h
    dense = kn < .1                             # a thin shock layer: finer cells through it
    at = (x[0] + .313*h0, y[1] - .371*h0, z[1] - .419*h0)
    snappy = setup.header('snappyHexMeshDict') + setup.SNAPPY % dict(
        regions='            body { name body; }', level=2, between=2, at='(%.10g %.10g %.10g)' % at, edges='',
        near='body { mode distance; levels ((%.4g 2) (%.4g 1)); }' % ((3*h, 10*h) if dense else (.5*h, 4*h)),
        add='true' if n else 'false', layers='body { nSurfaceLayers %d; }' % n if n else '')
    return block, snappy


def make(case, kn, alpha=20., size='coarse', method='Shakhov', velocities=None, steps=200):
    """write case and mesh; returns the Problem of the app and the number of cells"""
    if os.path.exists(case):
        raise SystemExit('The folder %s exists.' % case)
    stl = os.path.abspath(case) + '.stl'
    shapes.write_stl(stl, surface())
    p = setup.Problem(shape=stl, length=.3063 - NOSE, lref=LREF, gas='Ar', diameter=4.17e-10, tref=273., omega=.81, speed=U, temperature=T,
                      wall=TW, density=RHO*.00275/kn, alpha=alpha, method=method, quality='normal', symmetry='y', steps=steps)
    os.remove(stl)
    if velocities:
        p.spacing *= (p.nodes/velocities)**(1/3)
        p.nodes = int(velocities)
    os.makedirs(case)
    p.write(case)
    for f, t in zip(('blockMeshDict', 'snappyHexMeshDict'), layout(p, kn, SIZES[size])):
        open(os.path.join(case, 'system', f), 'w').write(t)
    return p, run._mesh(p, case, print)


def coefficients(case, alpha=20., kn=None):
    """drag, lift and heat with 0.012 m2 for half of the body"""
    import csv
    import re
    d = os.path.join(case, 'postProcessing/boltzmannFoam')
    last = max((q for q in os.listdir(d) if re.fullmatch(r'\d+', q)), key=int)
    r = next(q for q in csv.DictReader(open(os.path.join(d, last, 'patchFlux.csv'))) if q['patch'] == 'body')
    F = np.array([float(r[k]) for k in ('Fx_N', 'Fy_N', 'Fz_N')])
    c, s = math.cos(math.radians(alpha)), math.sin(math.radians(alpha))
    q = .5*RHO*.00275/kn*U**2*AREA
    return (F[0]*c + F[2]*s)/q, (F[2]*c - F[0]*s)/q, float(r['heatIntoWall_W'])/q/U


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument('case')
    a.add_argument('--kn', type=float, required=True, help='as in the paper: 2.75, 0.275, 0.0275 or 0.00275')
    a.add_argument('--alpha', type=float, default=20.)
    a.add_argument('--size', choices=list(SIZES), default='coarse')
    a.add_argument('--start', help='folder of an earlier run to start from')
    a.add_argument('--velocities', type=int, help='number of velocity nodes [6600]')
    a.add_argument('--method', default='Shakhov', choices=list(setup.METHODS))
    a.add_argument('--steps', type=int, default=200)
    a.add_argument('--run', type=int, help='run it on so many cores until drag, lift and heat stand still')
    a = a.parse_args()
    p, n = make(a.case, a.kn, a.alpha, a.size, a.method, a.velocities, a.steps)
    g = p.cost(n)[1]
    print('%d cells in half of the space, about %d velocities, %.3g unknowns, about %.0f GB of memory' % (n, p.nodes, n*p.nodes, g))
    run.tool(a.case, 'boltzmannInitialise')
    if a.start:
        run.start(a.case, a.start)
    if a.run:
        r = run.Solver(a.case, a.run, p)
        cli.follow(p, r, lambda t: print(t, flush=True))
        r.finish()
        print('with 0.012 m2 for half of the body: C_D %.4f  C_L %.4f  C_H %.4f' % coefficients(a.case, a.alpha, a.kn))


if __name__ == '__main__':
    main()
