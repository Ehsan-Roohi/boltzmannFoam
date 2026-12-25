#!/usr/bin/env python3
"""Orion-like capsule at Mach 8 and Knudsen number 0.00275: mesh and case for boltzmannFoam.

    makeCase.py <folder> [--size coarse|medium|fine|paper] [--start <folder of an earlier run>]
                [--velocities N] [--omega 0.81] [--method Shakhov] [--run <cores>]

After the "Orion-like capsule" of Zhuang, Wang, Guo, Ji, Wang and Xu (J. Comput. Phys. 115692, section
3.6). They give the Mach and the Knudsen number; the rest is that of their X38-like vehicle: argon at
1115.31 m/s, 56 K and 1.11e-4 kg/m3, 20 degrees angle of attack, wall at 300 K, length D = 0.28 m. The
viscosity follows from the Reynolds number that they give there, 5937: a power law with the exponent 0.81.

The shape is the published outer form of Orion: heat shield of radius 1.2 D, shoulder and rear corner of
radius 0.05 D, back shell at 32.5 degrees, length 0.656 D.

The mesh is one structured block wrapped around the body, for the half y >= 0: rows of cells along the
profile, around the axis (from the lee side at z > 0 to the windward side at z < 0) and away from the
wall. Cells next to the axis are prisms. Lengths in this file are in diameters.
"""
import argparse
import math
import os
import re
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

D = .28                                     # diameter in m
RN, RS, RA, BETA, LENGTH = 1.2, .05, .05, math.radians(32.5), .656
ALPHA = 20.
#           along the profile, around, away from the wall; first cell; cells of the shock layer
SIZES = {'coarse': ((36, 12, 30), 6e-4, .016), 'medium': ((52, 18, 44), 4e-4, .011),
         'fine': ((72, 26, 60), 2.8e-4, .0078), 'paper': ((160, 64, 160), 1.2e-4, .0032)}
PARTS = ('heatShield', 'shoulder', 'backShell', 'base')


def pieces():
    """the profile as (length, function of the arc length -> x, r and normal, name of the part)"""
    rs = .5 - RS
    xs = RN - math.sqrt((RN - RS)**2 - rs**2)
    phi = math.asin(rs/(RN - RS))
    n = np.array([math.sin(BETA), math.cos(BETA)])
    p0 = np.array([xs, rs]) + RS*n
    xa = LENGTH - RA
    ra = p0[1] + (-RA - (xa - p0[0])*n[0])/n[1]
    t = np.array([n[1], -n[0]])
    lc = (np.array([xa, ra]) + RA*n - p0) @ t
    end = math.pi/2 + BETA                  # direction of the back shell's normal, from upstream

    def arc(xc, rc, R, a0):
        def f(s):
            a = a0 + s/R
            return xc - R*math.cos(a), rc + R*math.sin(a), -math.cos(a), math.sin(a)
        return f
    return [(RN*phi, arc(RN, 0., RN, 0.), 'heatShield'), (RS*(end - phi), arc(xs, rs, RS, phi), 'shoulder'),
            (lc, lambda s: (p0[0] + t[0]*s, p0[1] + t[1]*s, n[0], n[1]), 'backShell'),
            (RA*(math.pi - end), arc(xa, ra, RA, end), 'base'), (ra, lambda s: (LENGTH, ra - s, 1., 0.), 'base')]


def surface(n=120, counts=(24, 16, 20, 8, 4)):
    """triangles of the parts, in m"""
    p, names = [], []
    for (L, f, name), k in zip(pieces(), counts):
        p += [f(s)[:2] for s in np.linspace(0, L, k + 1)[:-1]]
        names += [name]*k
    p = np.array(p + [(LENGTH, 0.)])*D
    out = {}
    for i, name in enumerate(names):
        out.setdefault(name, []).append(shapes.revolve([tuple(p[i]), tuple(p[i + 1])], n))
    return [(k, np.concatenate(v)) for k, v in out.items()]


def profile(ni):
    """grid lines at the wall, closest at the shoulder: x, r and normal of ni + 1 points, part of each cell"""
    P = pieces()
    e = np.r_[0, np.cumsum([q[0] for q in P])]
    s = np.linspace(0, e[-1], 40001)
    d = 1 + 2.6*np.exp(-np.abs(s - e[1] - .5*P[1][0])/.11) + .9*np.exp(-np.abs(s - e[3] - .5*P[3][0])/.08)
    d = np.convolve(np.pad(d, 800, mode='edge'), np.ones(1601)/1601, 'valid')
    c = np.r_[0, np.cumsum((d[1:] + d[:-1])/2*np.diff(s))]
    s = np.interp(np.linspace(0, 1, ni + 1), c/c[-1], s)
    part = lambda a: min(max(int(np.searchsorted(e, a, side='right')) - 1, 0), len(P) - 1)
    w = [P[part(a)][1](min(a - e[part(a)], P[part(a)][0])) for a in s]
    return np.array(w), [P[part(a)][2] for a in (s[1:] + s[:-1])/2]


def solve(f, lo, hi, n=60):
    """bisection for the root of a rising function"""
    for _ in range(n):
        m = .5*(lo + hi)
        lo, hi = (m, hi) if f(m) < 0 else (lo, m)
    return lo


def layers(nk, L, first, cap, b):
    """distances of the grid surfaces from the wall. b = 1: thin cells at the wall, a band of even cells for
    the shock layer and the shock, growing cells outside; b = 0: one growing row, for the wake"""
    k = np.arange(nk)
    r = solve(lambda q: (first*q**k).sum() - L, 1.0001, 3.)
    g = np.cumsum(np.r_[0, first*r**k])
    k1, k3 = int(round(.38*nk)), max(int(round(.17*nk)), 3)
    a = first*(cap/first)**(np.arange(k1)/k1)
    m = np.full(nk - k1 - k3, cap)
    if L - a.sum() - m.sum() <= cap*k3:
        m *= max((L - a.sum() - 1.5*cap*k3)/m.sum(), .3)
    q = np.arange(1, k3 + 1)
    r = solve(lambda x: a.sum() + m.sum() + (m[-1]*x**q).sum() - L, 1., 4.)
    f = np.cumsum(np.r_[0, a, m, m[-1]*r**q])
    return b*f*L/f[-1] + (1 - b)*g*L/g[-1]


def points(shape, first, cap, front=.80, back=2.6, side=1.30):
    """grid points X[i, j, k]. The outer surface is an ellipsoid about the middle of the body, drawn out in
    the direction of the stream; the lines leave the wall along its normal"""
    ni, nt, nk = shape
    al = math.radians(ALPHA)
    e = np.array([math.cos(al), 0, math.sin(al)])
    C0 = np.array([.33, 0, 0])
    w, names = profile(ni)

    def far(u):
        c = u @ e
        return 1/np.sqrt((c/np.where(c < 0, front, back))**2 + np.maximum(1 - c*c, 0)/side**2)
    X = np.zeros((ni + 1, nt + 1, nk + 1, 3))
    qs = np.linspace(0, math.pi, 4001)
    for j, t in enumerate(np.linspace(0, math.pi, nt + 1)):
        way = lambda q: np.stack([-np.cos(q), np.sin(q)*math.sin(t), np.sin(q)*math.cos(t)], -1)
        P = np.stack([w[:, 0], w[:, 1]*math.sin(t), w[:, 1]*math.cos(t)], -1)
        N = np.stack([w[:, 2], w[:, 3]*math.sin(t), w[:, 3]*math.cos(t)], -1)
        O = C0 + far(way(qs))[:, None]*way(qs)
        arc = np.r_[0, np.cumsum(np.linalg.norm(np.diff(O, axis=0), axis=1))]
        arc /= arc[-1]
        ray = np.zeros(ni + 1)                  # where the normals meet the outer surface
        for i in range(ni + 1):
            def out(m):
                v = P[i] + m*N[i] - C0
                return np.linalg.norm(v) - far(v/np.linalg.norm(v))
            v = P[i] + solve(out, 0., 6., 50)*N[i] - C0
            ray[i] = math.atan2(math.hypot(v[1], v[2]), -v[0])
        a = np.maximum.accumulate(np.interp(ray, qs, arc))
        a[0], a[-1] = 0, 1
        q = np.interp(.45*a + .55*np.linspace(0, 1, ni + 1), arc, qs)
        q[0], q[-1] = 0, math.pi
        O = C0 + far(way(q))[:, None]*way(q)
        for i in range(ni + 1):
            L = np.linalg.norm(O[i] - P[i])
            z = layers(nk, L, first, cap, .5*(1 + math.tanh(4*(.15 - N[i] @ e))))[:, None]/L
            u = (O[i] - C0)/np.linalg.norm(O[i] - C0)
            X[i, j] = ((2*z**3 - 3*z**2 + 1)*P[i] + (z**3 - 2*z**2 + z)*L*N[i] + (3*z**2 - 2*z**3)*O[i]
                       + (z**3 - z**2)*(.6*L*u + .4*(O[i] - P[i])))
    X[..., 1] = np.where(np.abs(X[..., 1]) < 1e-12, 0, X[..., 1])
    for i in (0, ni):
        X[i, ..., 1:] = 0
        X[i] = X[i, 0]
    return X, names


def write_mesh(case, X, names):
    """polyMesh of the block: internal faces in the order that OpenFOAM wants, then the patches"""
    ni, nt, nk = (n - 1 for n in X.shape[:3])
    idx = np.zeros((ni + 1, nt + 1, nk + 1), int)
    n0 = nk + 1
    idx[0] = np.arange(n0)
    idx[1:ni] = n0 + np.arange((ni - 1)*(nt + 1)*(nk + 1)).reshape(ni - 1, nt + 1, nk + 1)
    idx[ni] = n0 + (ni - 1)*(nt + 1)*(nk + 1) + np.arange(n0)
    P = np.concatenate([X[0, 0], X[1:ni].reshape(-1, 3), X[ni, 0]])*D
    cell = np.arange(ni*nt*nk).reshape(ni, nt, nk)
    # faces of constant i, j and k, seen from the cell with the larger index
    I = np.stack([idx[:, :-1, :-1], idx[:, 1:, :-1], idx[:, 1:, 1:], idx[:, :-1, 1:]], -1)
    J = np.stack([idx[:-1, :, :-1], idx[:-1, :, 1:], idx[1:, :, 1:], idx[1:, :, :-1]], -1)
    K = np.stack([idx[:-1, :-1, :], idx[1:, :-1, :], idx[1:, 1:, :], idx[:-1, 1:, :]], -1)
    flat = lambda a, q: a.reshape(-1, q) if q else a.reshape(-1)
    own = np.concatenate([flat(cell[:-1], 0), flat(cell[:, :-1], 0), flat(cell[..., :-1], 0)])
    nei = np.concatenate([flat(cell[1:], 0), flat(cell[:, 1:], 0), flat(cell[..., 1:], 0)])
    F = np.concatenate([flat(I[1:-1], 4), flat(J[:, 1:-1], 4), flat(K[..., 1:-1, :], 4)])
    o = np.lexsort((nei, own))
    own, nei, F = own[o], nei[o], F[o]
    part = np.array(names)
    B = [('freeStream', 'patch', cell[..., -1].ravel(), K[..., -1, :].reshape(-1, 4)),
         ('symmetryY', 'symmetryPlane', np.concatenate([cell[:, 0].ravel(), cell[:, -1].ravel()]),
          np.concatenate([J[:, 0, :, ::-1].reshape(-1, 4), J[:, -1].reshape(-1, 4)]))]
    for q in PARTS:
        B.append((q, 'wall', cell[part == q][..., 0].ravel(), K[part == q][..., 0, ::-1].reshape(-1, 4)))
    faces, owner, patches = [F], [own], []
    start = len(F)
    for name, kind, c, f in B:
        o = np.argsort(c, kind='stable')
        faces.append(f[o])
        owner.append(c[o])
        patches.append((name, kind, len(c), start))
        start += len(c)
    F, own = np.concatenate(faces), np.concatenate(owner)
    # all faces the other way round if the axes of the block are left-handed
    q = P[F[0]]
    a, b = np.unravel_index(own[0], cell.shape), np.unravel_index(nei[0], cell.shape)
    mid = lambda c: P[idx[c[0]:c[0] + 2, c[1]:c[1] + 2, c[2]:c[2] + 2].ravel()].mean(0)
    if np.cross(q[2] - q[0], q[3] - q[1]) @ (mid(b) - mid(a)) < 0:
        F = F[:, ::-1]
    d = os.path.join(case, 'constant/polyMesh')
    os.makedirs(d, exist_ok=True)

    def w(name, cls, rows, note=''):
        with open(os.path.join(d, name), 'w') as o:
            o.write('FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       %s;\n%s    location    "constant/polyMesh";\n    object      %s;\n}\n\n%d\n(\n' % (cls, note, name, len(rows)))
            o.write('\n'.join(rows))
            o.write('\n)\n')
    note = '    note        "nPoints:%d nCells:%d nFaces:%d nInternalFaces:%d";\n' % (len(P), cell.size, len(F), len(nei))
    w('points', 'vectorField', ['(%.12g %.12g %.12g)' % (x, y, z) for x, y, z in P.tolist()])
    text = []
    for a, b, c, e in F.tolist():               # next to the axis two points are one
        text.append('3(%d %d %d)' % (a, b, c) if e == a or e == c else '3(%d %d %d)' % (a, c, e) if a == b or b == c else '4(%d %d %d %d)' % (a, b, c, e))
    w('faces', 'faceList', text)
    w('owner', 'labelList', list(map(str, own.tolist())), note)
    w('neighbour', 'labelList', list(map(str, nei.tolist())), note)
    w('boundary', 'polyBoundaryMesh', ['    %s\n    {\n        type            %s;\n        nFaces          %d;\n        startFace       %d;\n    }' % p for p in patches])
    return cell.size


def make(case, size='medium', velocities=None, omega=.81, method='Shakhov', steps=200):
    """write the case; returns the Problem of the app and the number of cells"""
    if os.path.exists(case):
        raise SystemExit('The folder %s exists.' % case)
    os.makedirs(case)
    stl = os.path.join(case, 'capsule.stl')
    shapes.write_stl(stl, surface())
    p = setup.Problem(shape=stl, length=D, lref=D, gas='Ar', speed=1115.31, temperature=56., wall=300., density=1.11e-4,
                      alpha=ALPHA, method=method, omega=omega, quality='normal', symmetry='y', steps=steps)
    if velocities:
        p.spacing *= (p.nodes/velocities)**(1/3)
        p.nodes = int(velocities)
    p.write(case)
    X, names = points(*SIZES[size])
    return p, write_mesh(case, X, names)


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument('case')
    a.add_argument('--size', choices=list(SIZES), default='medium')
    a.add_argument('--start', help='folder of an earlier run to start from')
    a.add_argument('--velocities', type=int, help='number of velocity nodes [6700]; the paper has 19563')
    a.add_argument('--omega', type=float, default=.81)
    a.add_argument('--method', default='Shakhov', choices=list(setup.METHODS))
    a.add_argument('--steps', type=int, default=200)
    a.add_argument('--run', type=int, help='run it on so many cores until drag, lift and heat stand still')
    a = a.parse_args()
    p, n = make(a.case, a.size, a.velocities, a.omega, a.method, a.steps)
    print('%d cells in half of the space, about %d velocities, %.3g unknowns, about %.0f GB of memory' % (n, p.nodes, n*p.nodes, 6e-9*n*p.nodes))
    run.tool(a.case, 'boltzmannInitialise')
    if a.start:
        run.start(a.case, a.start)
    if a.run:
        r = run.Solver(a.case, a.run, p)
        cli.follow(p, r, lambda t: print(t, flush=True))
        r.finish()


if __name__ == '__main__':
    main()
