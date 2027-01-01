"""Loads, tables and pictures of a finished run."""
import base64
import csv
import json
import os
import re

import numpy as np

KB = 1.380649e-23


# OpenFOAM files -----------------------------------------------------------------

def _body(path):
    with open(path) as stream:
        t = stream.read()
    t = t[t.index('}', t.index('FoamFile')) + 1:]       # behind the header
    return t[t.index('(') + 1:t.rindex(')')]


def _numbers(t):
    return np.array(t.replace('(', ' ').replace(')', ' ').split(), float)


class Mesh:
    def __init__(self, case):
        d = os.path.join(case, 'constant/polyMesh/')
        self.pts = _numbers(_body(d + 'points')).reshape(-1, 3)
        f = re.findall(r'(\d+)\s*\(([^)]*)\)', _body(d + 'faces'))
        self.count = np.array([int(a) for a, _ in f])
        self.flat = np.array(' '.join(b for _, b in f).split(), int)
        self.start = np.concatenate([[0], np.cumsum(self.count)])
        self.own = np.array(_body(d + 'owner').split(), int)
        self.nei = np.array(_body(d + 'neighbour').split(), int)
        self.patches = {}
        for m in re.finditer(r'(?s)(\w+)\s*\{(.*?)\}', _body(d + 'boundary')):
            g = lambda k: int(re.search(k + r'\s+(\d+)', m.group(2)).group(1))
            self.patches[m.group(1)] = (g('startFace'), g('nFaces'))
        self.cells = max(self.own.max(), self.nei.max() if len(self.nei) else 0) + 1
        self.measure()

    def measure(self):
        """areas and centres of the faces, volumes and centres of the cells"""
        P = self.pts[self.flat]
        i = np.repeat(np.arange(len(self.count)), self.count)
        mean = np.add.reduceat(P, self.start[:-1])/self.count[:, None]
        nxt = np.arange(len(self.flat)) + 1
        nxt[self.start[1:] - 1] = self.start[:-1]
        Q = P[nxt]
        n = .5*np.cross(Q - P, mean[i] - P)
        a = np.linalg.norm(n, axis=1)
        self.S = np.add.reduceat(n, self.start[:-1])
        self.fc = np.add.reduceat((P + Q + mean[i])/3*a[:, None], self.start[:-1])/np.maximum(np.add.reduceat(a, self.start[:-1]), 1e-300)[:, None]
        nf, ni = len(self.count), len(self.nei)
        c, k = np.zeros((self.cells, 3)), np.zeros(self.cells)
        np.add.at(c, self.own, self.fc)
        np.add.at(k, self.own, 1)
        np.add.at(c, self.nei, self.fc[:ni])
        np.add.at(k, self.nei, 1)
        c /= k[:, None]
        V, C = np.zeros(self.cells), np.zeros((self.cells, 3))
        for idx, sg, f in ((self.own, 1, np.arange(nf)), (self.nei, -1, np.arange(ni))):
            v = sg*np.einsum('ij,ij->i', self.S[f], self.fc[f] - c[idx])/3
            np.add.at(V, idx, v)
            np.add.at(C, idx, v[:, None]*(.75*self.fc[f] + .25*c[idx]))
        self.V, self.C = V, C/V[:, None]

    def polygon(self, f):
        return self.pts[self.flat[self.start[f]:self.start[f + 1]]]


def field(path, n):
    with open(path) as stream:
        t = stream.read()
    t = t[t.index('internalField') + 13:t.index('boundaryField')].strip()
    if t.startswith('uniform'):
        v = _numbers(t[7:].rstrip(' ;\n'))
        return np.repeat(v[None], n, 0).squeeze()
    a = _numbers(t[t.index('(') + 1:t.rindex(')')])
    return a.reshape(n, -1).squeeze()


def times(case, sub=''):
    d = os.path.join(case, sub)
    return sorted((x for x in os.listdir(d) if re.fullmatch(r'\d+(\.\d+)?', x) and float(x) > 0), key=float)


def flow(case, problem, t, n):
    """density, velocity, temperature, Mach number in the cells"""
    f = lambda k: field(os.path.join(case, t, k), n)
    N, r, p, k = f('rhoN'), f('rhoM'), f('momentum'), f('linearKE')
    U = p/r[:, None]
    T = 2/(3*KB*N)*(k - .5*r*(U**2).sum(1))
    return dict(rho=N/problem.n, U=U, T=T/problem.T, M=np.linalg.norm(U, axis=1)/np.sqrt(5/3*problem.R*T), p=N*KB*T)


# loads ----------------------------------------------------------------------------

def surface(case, mesh):
    """table of the faces of all walls of the last step, in the order of the mesh

    A run on several cores writes the faces core by core, so they are found again by their centres."""
    d = 'postProcessing/boltzmannFoam'
    t = times(case, d)[-1]
    rows = [r for r in csv.DictReader(open(os.path.join(case, d, t, 'surfaceFlux.csv'))) if r['heatIntoWall'] not in ('', None)]
    out = []
    for w in dict.fromkeys(r['patch'] for r in rows):
        part = [r for r in rows if r['patch'] == w]
        a, n = mesh.patches[w]
        X = np.array([[float(r[c]) for c in 'xyz'] for r in part])
        out += [part[j] for i in range(a, a + n, 500) for j in _nearest(mesh.fc[i:min(i + 500, a + n)], X)]
    return t, out


def _nearest(A, B):
    """index of the point of B next to every point of A"""
    o = B.mean(0)
    A, B = A - o, B - o
    return ((A**2).sum(1)[:, None] + (B**2).sum(1) - 2*A @ B.T).argmin(1)


def loads(problem, rows):
    """force on the whole body [N], heat [W], by part and in all; per metre of depth in the plane"""
    k = 1/problem.part/(1 if problem.dim == 3 else problem.h0)
    out = {}
    for w in problem.walls:
        q = np.array([[float(r[c]) for c in ('area', 'tractionX', 'tractionY', 'tractionZ', 'heatIntoWall')] for r in rows if r['patch'] == w])
        if len(q):
            F = (q[:, 1:4]*q[:, :1]).sum(0)*k
            for a in problem.cut:
                F[a] = 0
            out[w] = dict(force=F, heat=(q[:, 4]*q[:, 0]).sum()*k, area=q[:, 0].sum()*k)
    tot = dict(force=sum(o['force'] for o in out.values()), heat=sum(o['heat'] for o in out.values()), area=sum(o['area'] for o in out.values()))
    q = .5*problem.rho*problem.U**2*problem.area
    for o in list(out.values()) + [tot]:
        o['drag'], o['lift'] = float(o['force'] @ problem.dirn), float(o['force'] @ problem.lift)
        o['CD'], o['CL'], o['CH'] = o['drag']/q, o['lift']/q, o['heat']/q/problem.U
    return out, tot


def summary(problem, parts, tot, solver=None, cells=None):
    I = problem.input
    per = '' if problem.dim == 3 else ' per metre of depth'
    s = ['boltzmannFoam: %s' % problem.name, '']
    a = lambda k, v: s.append('%-26s %s' % (k, v))
    if I['method'] in ('GeneralizedSoftSphere', 'LennardJones'):
        a('gas', '%s, %s, sigma %g m, epsilon/k %g K, nominal Kn based on sigma' % (I['gas'], I['method'], problem.d, I['epsilon_over_k']))
    else:
        a('gas', '%s as hard spheres' % I['gas'] if problem.omega == .5 and I['method'] != 'VariableSoftSphere' else '%s, viscosity ~ T^%g' % (I['gas'], problem.omega))
    if I.get('scattering_alpha') is not None:
        a('scattering exponent', str(I['scattering_alpha']))
    if I.get('b_max_sigma') is not None:
        a('impact cutoff / sigma', str(I['b_max_sigma']))
    a('method', '%s, %s' % (I['method'], problem_method(I['method'])))
    a('spatial transport', I['scheme'])
    if I['method'] == 'HardSphere':
        a('HS evaluation', I.get('hs_mode', 'standard'))
    if I.get('tolerance') is not None:
        a('requested tolerance', str(I['tolerance']))
    a('Mach number', '%.4g   (%.5g m/s, %.4g K)' % (problem.M, problem.U, problem.T))
    a('Knudsen number', '%.4g   (mean free path %.4g m, length %.4g m)' % (problem.kn, problem.lam, problem.lref))
    a('density', '%.5g kg/m3' % problem.rho)
    a('wall', '%.4g K, accommodation %.3g' % (problem.Tw, float(I['accommodation'])))
    if I['alpha']:
        a('angle of attack', '%.4g deg' % I['alpha'])
    if cells:
        a('grid', '%d cells x %d velocity nodes, quality %s' % (cells, solver and solver.nodes or problem.nodes, I['quality']))
    if solver:
        a('iteration', '%d steps, %s, %.1f min on %d core%s' % (solver.steps[-1]['step'] if solver.steps else 0, 'converged' if solver.converged else 'loads steady within %g %% over 20 steps' % (100*problem.Q['steady']) if solver.steady else 'NOT converged', (solver.steps[-1]['time'] if solver.steps else 0)/60, solver.n, '' if solver.n == 1 else 's'))
        if solver.defect is not None:
            a('conservation', 'collisions keep mass, momentum and energy within %.0e in every cell' % solver.defect if not solver.failed else
              'NOT KEPT by the collisions in %d cells, see log.boltzmannFoam' % solver.failed)
        if solver.sums and solver.steps:
            q = list(solver.steps[-1]['loads'].values())
            F, H = (sum(np.array(v[:3]) for v in q), sum(v[3] for v in q)) if q else (np.zeros(3), 0)
            if np.linalg.norm(F) > 0 and H:
                a('' if solver.defect is not None else 'conservation', 'all boundaries together: force %.1g %% of that on the body, energy %.1g %% of the heat' % (
                    100*solver.sums['force']/np.linalg.norm(F), 100*solver.sums['energy']/abs(H)))
    s += ['', 'Loads on the whole body%s; coefficients with the frontal area %.4g %s' % (per, problem.area, 'm2' if problem.dim == 3 else 'm'), '',
          '%-12s %14s %14s %14s %9s %9s %9s' % ('part', 'drag [N]', 'lift [N]', 'heat [W]', 'C_D', 'C_L', 'C_H')]
    row = lambda n, o: '%-12s %14.6g %14.6g %14.6g %9.4f %9.4f %9.4f' % (n[:12], o['drag'], o['lift'], o['heat'], o['CD'], o['CL'], o['CH'])
    if len(parts) > 1:
        s += [row(n, o) for n, o in parts.items()]
    s.append(row('all', tot))
    r, w = problem.h/problem.lam, problem.first/problem.lamw
    s.append('')
    if I['method'] != 'NoBinaryCollision' and problem.M > 1.2 and (r > .9 or w > 5):
        s.append('Note: the cells next to the body are %.2g mean free paths of the free stream long, and the first one at' % r)
        s.append('the wall is %.2g mean free paths of the gas in front of a blunt nose thick. The heat there can then come' % w)
        if w > 5:
            s.append('out too high, on a cylinder at Mach 10 by 11 % with 21 and by 49 % with 106 of these. Compare with a finer')
            s.append('quality.')
        elif problem.grow > 1.5:
            s.append('out some per cent too high, on a cylinder at Mach 10 by about 3 % with 3 and 1.3 of them, and on a slender')
            s.append('body by more. Compare with a finer quality.')
        else:
            s.append('out some per cent too high on a slender body, on a wedge at Mach 10 by 4 % with 3 and 1.7 of them and by 8 %')
            s.append('with 16 and 1.7. Compare with a finer quality.')
    if I['gas'] in ('N2', 'air'):
        s.append('Note: %s is treated as a monatomic gas, without rotation of the molecules.' % I['gas'])
    return '\n'.join(s) + '\n'


def problem_method(m):
    from .setup import METHODS
    return METHODS[m]


# pictures ---------------------------------------------------------------------------

def _fan(mesh, faces, val, pts_val=None):
    """triangles and corner values of polygons around their centres"""
    P, T, W = [], [], []
    n = 0
    for f, v in zip(faces, val):
        i = mesh.flat[mesh.start[f]:mesh.start[f + 1]]
        k = len(i)
        P.append(np.vstack([mesh.fc[f][None], mesh.pts[i]]))
        T.append(np.column_stack([np.full(k, n), n + 1 + np.arange(k), n + 1 + (np.arange(k) + 1) % k]))
        W.append(np.concatenate([[v], pts_val[i] if pts_val is not None else np.full(k, v)]))
        n += k + 1
    return np.concatenate(P), np.concatenate(T), np.concatenate(W)


def _corner(mesh, faces, val):
    """values at the points, mean of the faces around them"""
    s, w = np.zeros(len(mesh.pts)), np.zeros(len(mesh.pts))
    for f, v in zip(faces, val):
        i = mesh.flat[mesh.start[f]:mesh.start[f + 1]]
        np.add.at(s, i, v)
        np.add.at(w, i, 1)
    return s/np.maximum(w, 1)


def cut(mesh, problem, val):
    """triangles of the middle plane: ((points, triangles), {name: values}); axes x and y, or x and z"""
    second = 1 if problem.dim == 2 else 2
    name = 'back' if problem.dim == 2 else 'symmetryY'
    if name in mesh.patches:
        a, n = mesh.patches[name]
        F = np.arange(a, a + n)
        out = {}
        for k, v in val.items():
            c = v[mesh.own[F]]
            P, T, W = _fan(mesh, F, c, _corner(mesh, F, c))
            out[k] = W
        xy = P[:, [0, second]]
    else:
        h = np.cbrt(mesh.V)
        i = np.where(np.abs(mesh.C[:, 1]) <= .55*h)[0]
        i = i[np.argsort(-h[i])]
        q = mesh.C[i][:, [0, 2]]
        s = h[i][:, None]*.52
        xy = np.concatenate([q + s*np.array(d) for d in ((-1, -1), (1, -1), (1, 1), (-1, 1))])
        m = len(i)
        j = np.arange(m)
        T = np.concatenate([np.column_stack([j, j + m, j + 2*m]), np.column_stack([j, j + 2*m, j + 3*m])])
        out = {k: np.tile(v[i], 4) for k, v in val.items()}
    if (problem.dim == 2 and 1 in problem.cut) or (problem.dim == 3 and 2 in problem.cut):
        n = len(xy)
        xy = np.concatenate([xy, xy*[1, -1]])
        T = np.concatenate([T, T + n])
        out = {k: np.tile(v, 2) for k, v in out.items()}
    return (xy, T), out


def skin(mesh, problem, rows):
    """triangles of the walls with pressure, shear stress and heat flux; whole body"""
    F, V = [], []
    for w in problem.walls:
        a, n = mesh.patches[w]
        q = np.array([[float(r[c]) for c in ('normalStress', 'tangentStress', 'heatIntoWall')] for r in rows if r['patch'] == w])
        F.append(np.arange(a, a + n))
        V.append(q)
    F, V = np.concatenate(F), np.concatenate(V)
    out = {}
    for k, name in enumerate(('p', 'tau', 'q')):
        P, T, W = _fan(mesh, F, V[:, k])
        out[name] = W
    for a in problem.cut:
        n = len(P)
        s = np.ones(3)
        s[a] = -1
        P = np.concatenate([P, P*s])
        T = np.concatenate([T, T + n])
        out = {k: np.tile(v, 2) for k, v in out.items()}
    return P, T, out


def band(p, m, rows):
    """walls of a plane body drawn as a band of some depth"""
    a, n = m.patches[p.walls[0]]
    z = .32*p.L
    P, T, W = [], [], {'p': [], 'tau': [], 'q': []}
    r = [x for x in rows if x['patch'] in p.walls]
    k = 0
    for j, f in enumerate(range(a, a + n)):
        q = m.polygon(f)[:, :2]
        q = q[np.argsort(q[:, 0] + 1e-3*q[:, 1])]
        e = np.array([q[0], q[-1]])
        P += [[*e[0], -z], [*e[1], -z], [*e[1], z], [*e[0], z]]
        T += [[k, k + 1, k + 2], [k, k + 2, k + 3]]
        k += 4
        for c, key in (('normalStress', 'p'), ('tangentStress', 'tau'), ('heatIntoWall', 'q')):
            W[key] += [float(r[j][c])]*4
    P, T, W = np.array(P), np.array(T), {c: np.array(v) for c, v in W.items()}
    if 1 in p.cut:
        n = len(P)
        P, T, W = np.concatenate([P, P*[1, -1, 1]]), np.concatenate([T, T + n]), {c: np.tile(v, 2) for c, v in W.items()}
    return P, T, W


def view(case, p, m, fl, rows, folder):
    """surface and middle plane as triangles, for boltzmannStudio"""
    b64 = lambda a: base64.b64encode(np.ascontiguousarray(a, '<f4').tobytes()).decode()
    P, T, w = skin(m, p, rows) if p.dim == 3 else band(p, m, rows)
    (xy, Q), v = cut(m, p, dict(M=fl['M'], rho=fl['rho'], T=fl['T']))
    z = np.zeros(len(xy))
    C = np.column_stack([xy, z]) if p.dim == 2 else np.column_stack([xy[:, 0], z, xy[:, 1]])
    json.dump(dict(dim=p.dim, skin=dict(points=b64(P[T].reshape(-1, 3)), values={k: b64(a[T].ravel()) for k, a in w.items()}),
                   cut=dict(points=b64(C[Q].reshape(-1, 3)), values={k: b64(a[Q].ravel()) for k, a in v.items()}),
                   length=p.L, lo=[float(x) for x in P.min(0)], hi=[float(x) for x in P.max(0)], lam=p.lam, direction=[float(x) for x in p.dirn]),
              open(os.path.join(folder, 'view.json'), 'w'))


def pictures(case, problem, mesh, fl, rows, folder):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import PowerNorm
    from matplotlib.tri import Triangulation
    ink, soft = '#1f2430', '#5b6270'
    plt.rcParams.update({'font.size': 9.5, 'axes.titlesize': 10.5, 'axes.titleweight': 'bold', 'axes.titlelocation': 'left', 'text.color': ink, 'axes.labelcolor': soft,
                         'xtick.color': soft, 'ytick.color': soft, 'axes.edgecolor': '#b9bec8', 'axes.spines.top': False, 'axes.spines.right': False, 'savefig.dpi': 160})
    (xy, T), v = cut(mesh, problem, dict(rho=fl['rho'], T=fl['T'], M=fl['M']))
    x, y = xy.T
    lo, hi = problem.box
    D = max(problem.D, .25*problem.L)
    X = (max(lo[0], problem.lo[0] - 2.2*D), min(hi[0], problem.hi[0] + 1.2*D))
    half = min(abs(hi[1 if problem.dim == 2 else 2]), max(abs(problem.lo[1 if problem.dim == 2 else 2]), problem.hi[1 if problem.dim == 2 else 2]) + 1.6*D)
    asp = (2*half)/(X[1] - X[0])
    fig, ax = plt.subplots(1, 3, figsize=(12.6, min(12.6/3*asp + 1.05, 7)), sharey=True)
    show = (x[T].max(1) > X[0]) & (x[T].min(1) < X[1]) & (np.abs(y[T]).min(1) < half)
    for a, k, ti, cm in zip(ax, ('M', 'rho', 'T'), ('Mach number', 'Density / free stream', 'Temperature / free stream'), ('Blues', 'Purples', 'YlOrRd')):
        z = v[k]
        q = z[T[show]].ravel()
        b, t = np.percentile(q, [0, 99.7])
        lim = min(b, 1 if k != 'M' else 0), max(t, 1.05)
        nm = plt.Normalize(*lim) if k != 'rho' or lim[1] < 4 else PowerNorm(.5, *lim)
        im = a.tripcolor(Triangulation(x, y, T[show]), z, shading='gouraud', cmap=cm, norm=nm)
        a.set(xlim=X, ylim=(-half, half), aspect='equal', xlabel='x (m)', title=ti)
        cb = fig.colorbar(im, ax=a, shrink=.8, pad=.02)
        cb.outline.set_visible(False)
        cb.ax.tick_params(length=0)
    ax[0].set_ylabel('y (m)' if problem.dim == 2 else 'z (m)')
    fig.tight_layout()
    fig.savefig(os.path.join(folder, 'flow.png'))
    plt.close(fig)

    if problem.dim == 3:
        from matplotlib.collections import PolyCollection
        P, Q, w = skin(mesh, problem, rows)
        # parallel projection, seen from ahead, the side and above; far triangles first
        a, e = np.radians(-128), np.radians(22)
        eye = np.array([np.cos(e)*np.cos(a), np.cos(e)*np.sin(a), np.sin(e)])
        right = np.array([-np.sin(a), np.cos(a), 0])
        up = np.cross(eye, right)
        n = np.cross(P[Q[:, 1]] - P[Q[:, 0]], P[Q[:, 2]] - P[Q[:, 0]])
        n /= np.maximum(np.linalg.norm(n, axis=1), 1e-300)[:, None]
        light = eye + .5*up - .3*right
        shade = .66 + .34*np.abs(n @ (light/np.linalg.norm(light)))
        i = np.argsort(P[Q].mean(1) @ eye)
        T = np.stack([P[Q] @ right, P[Q] @ up], -1)[i]
        lo, hi = T.reshape(-1, 2).min(0), T.reshape(-1, 2).max(0)
        pad = .04*(hi - lo).max()
        fig, ax = plt.subplots(1, 2, figsize=(12.6, min(max(6.3*(hi - lo)[1]/(hi - lo)[0] + 1, 3), 7)))
        for a, key, ti, cm in zip(ax, ('p', 'q'), ('Pressure on the surface (Pa)', 'Heat flux into the surface (W/m²)'), ('Blues', 'YlOrRd')):
            z = w[key][Q[:, 0]]
            b, t = np.percentile(z, [.5, 99.5])
            c = plt.get_cmap(cm)(np.clip((z - b)/max(t - b, 1e-300), 0, 1)*.9 + .06)
            c[:, :3] *= shade[:, None]
            a.add_collection(PolyCollection(T, facecolors=c[i], edgecolors=c[i], linewidths=.25))
            a.set(xlim=(lo[0] - pad, hi[0] + pad), ylim=(lo[1] - pad, hi[1] + pad), aspect='equal', title=ti)
            a.set_axis_off()
            cb = fig.colorbar(plt.cm.ScalarMappable(plt.Normalize(b, t), cm), ax=a, shrink=.75, pad=.02)
            cb.outline.set_visible(False)
            cb.ax.tick_params(length=0)
        fig.tight_layout()
        fig.savefig(os.path.join(folder, 'surface.png'))
    else:
        fig, ax = plt.subplots(1, 3, figsize=(12.6, 3.6))
        q = [r for r in rows if r['patch'] in problem.walls]
        g = lambda c: np.array([float(r[c]) for r in q])
        xs, up = g('x'), g('y') >= (problem.lo[1] + problem.hi[1])/2
        for a, c, ti, col in zip(ax, ('normalStress', 'tangentStress', 'heatIntoWall'), ('Pressure on the surface (Pa)', 'Shear stress (Pa)', 'Heat flux into the surface (W/m²)'), ('#2a78d6', '#5a4fcf', '#e0572e')):
            for s, st, lb in ((up, '-', 'upper side'), (~up, (0, (4, 2)), 'lower side')):
                if 1 in problem.cut and s is not up or not s.any():
                    continue
                i = np.argsort(xs[s])
                a.plot(xs[s][i], g(c)[s][i], ls=st, color=col, lw=1.8, label=lb)
            a.set(title=ti, xlabel='x (m)')
            a.grid(color='#e8eaee')
            a.set_axisbelow(True)
        if 1 not in problem.cut:
            ax[0].legend(frameon=False)
        fig.tight_layout()
        fig.savefig(os.path.join(folder, 'surface.png'))
    plt.close(fig)


def report(case, problem, solver=None):
    """results folder: summary.txt, loads.json, surface.csv, flow.png, surface.png"""
    folder = os.path.join(case, 'results')
    os.makedirs(folder, exist_ok=True)
    m = Mesh(case)
    t, rows = surface(case, m)
    parts, tot = loads(problem, rows)
    s = summary(problem, parts, tot, solver, m.cells)
    open(os.path.join(folder, 'summary.txt'), 'w').write(s)
    j = lambda o: {k: (list(map(float, v)) if k == 'force' else float(v)) for k, v in o.items()}
    json.dump(dict(input=problem.input, mach=problem.M, knudsen=problem.kn, speed=problem.U, density=problem.rho, frontalArea=problem.area, cells=int(m.cells), nodes=solver and solver.nodes or problem.nodes,
                   converged=bool(solver.converged) if solver else None, loadsSteady=bool(solver.steady) if solver else None,
                   conservation=dict(collisions=solver.defect, failed=solver.failed, boundaries=solver.balance) if solver else None, parts={k: j(o) for k, o in parts.items()}, all=j(tot)),
              open(os.path.join(folder, 'loads.json'), 'w'), indent=1)
    c = ['patch', 'x', 'y', 'z', 'area', 'normalStress', 'tangentStress', 'heatIntoWall']
    with open(os.path.join(folder, 'surface.csv'), 'w') as o:
        o.write('part,x_m,y_m,z_m,area_m2,pressure_Pa,shear_Pa,heat_W_m2\n')
        for r in rows:
            if r['patch'] in problem.walls:
                o.write(','.join([r['patch']] + ['%.6g' % float(r[k]) for k in c[1:]]) + '\n')
    fl = flow(case, problem, times(case)[-1], m.cells)
    view(case, problem, m, fl, rows, folder)
    try:
        pictures(case, problem, m, fl, rows, folder)
    except Exception as e:                  # the numbers are worth more than the pictures
        s += '\nThe pictures could not be drawn (%s: %s).\n' % (type(e).__name__, e)
    return s, m, fl, rows, parts, tot
