"""Mesh, solver and progress."""
import math
import os
import re
import shutil
import subprocess
import time

import numpy as np

from .setup import FULL

HOME = os.environ.get('BOLTZMANN_HOME') or os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


class Failed(RuntimeError):
    pass


def environment():
    e = dict(os.environ)
    if not e.get('WM_PROJECT_DIR'):
        e['WM_PROJECT_DIR'] = '/usr/share/openfoam'
    e['PATH'] = os.path.join(HOME, 'bin') + ':' + e.get('PATH', '/usr/bin:/bin')
    e['LD_LIBRARY_PATH'] = os.path.join(HOME, 'lib') + ':' + e.get('LD_LIBRARY_PATH', '')
    e.setdefault('OMP_NUM_THREADS', '1')
    if hasattr(os, 'geteuid') and os.geteuid() == 0:
        e['OMPI_ALLOW_RUN_AS_ROOT'] = e['OMPI_ALLOW_RUN_AS_ROOT_CONFIRM'] = '1'
    return e


def cores():
    """physical cores; two threads of a core do not make this code faster"""
    try:
        s = set()
        a = b = None
        with open('/proc/cpuinfo') as info:
            for line in info:
                if line.startswith('physical id'):
                    a = line.split(':')[1].strip()
                elif line.startswith('core id'):
                    b = line.split(':')[1].strip()
                    s.add((a, b))
        n = len(s)
    except OSError:
        n = 0
    try:
        most = len(os.sched_getaffinity(0))
    except AttributeError:
        most = os.cpu_count() or 1
    return max(1, min(n or most, most))


def memory():
    """free memory in GB"""
    try:
        with open('/proc/meminfo') as info:
            t = info.read()
        return int(re.search(r'MemAvailable:\s+(\d+)', t).group(1))/1e6
    except (OSError, AttributeError):
        return 1e9


def tool(case, *cmd, log=None):
    log = os.path.join(case, 'log.' + (log or os.path.basename(cmd[0])))
    try:
        with open(log, 'w') as o:
            r = subprocess.run(cmd, cwd=case, stdout=o, stderr=subprocess.STDOUT, env=environment())
    except FileNotFoundError:
        raise Failed('the program %s is missing; is OpenFOAM installed? See install.sh' % cmd[0])
    t = open(log, errors='replace').read()
    if r.returncode or 'FOAM FATAL' in t:
        m = re.search(r'(?s)FOAM FATAL.*?\n(.*?)\n\s*\n', t)
        raise Failed('%s failed: %s\nThe whole message is in %s' % (cmd[0], (m.group(1).strip() if m else t[-300:].strip()), log))
    return t


def _flat(case, thickness):
    """a plane mesh has all points in two planes and empty sides"""
    d = os.path.join(case, 'constant/polyMesh/')
    t = open(d + 'points').read()
    i, j = t.index('(', t.index('// *')), t.rindex(')')
    p = np.array(t[i + 1:j].replace('(', ' ').replace(')', ' ').split(), float).reshape(-1, 3)
    z = p[:, 2]
    far = np.abs(z - z.mean()).max()
    p[:, 2] = np.where(z < z.mean(), 0., thickness)
    if far > .75*thickness:
        raise Failed('the plane mesh has points outside the two planes')
    open(d + 'points', 'w').write(t[:i + 1] + '\n' + '\n'.join('(%.12g %.12g %.12g)' % tuple(q) for q in p) + '\n' + t[j:])
    b = open(d + 'boundary').read()

    def kind(m):
        n, s = m.group(1), m.group(2)
        k = 'empty' if n in ('back', 'front') else 'symmetryPlane' if n.startswith('symmetry') else 'patch' if n == 'freeStream' else 'wall'
        s = re.sub(r'type\s+\w+;', 'type            %s;' % k, s, count=1)
        return '%s\n    {%s}' % (n, re.sub(r'\n\s*(inGroups|physicalType)[^;]*;', '', s))
    open(d + 'boundary', 'w').write(re.sub(r'(?s)(\w+)\s*\{(\s*type.*?)\}', kind, b))


def _nearest_plane(line, x):
    """points of a closed line next to the points x"""
    a, b = line, np.roll(line, -1, 0)
    e = b - a
    l = np.maximum((e**2).sum(1), 1e-300)
    out = np.empty_like(x)
    for k in range(0, len(x), 2000):
        q = x[k:k + 2000, None]
        t = np.clip(((q - a)*e).sum(-1)/l, 0, 1)
        y = a + t[..., None]*e
        i = ((q - y)**2).sum(-1).argmin(1)
        out[k:k + 2000] = y[np.arange(len(i)), i]
    return out


def _nearest_triangle(tri, x, reach):
    """points of triangles next to the points x; the triangles are looked for within `reach`"""
    n = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
    keep = (n**2).sum(1) > 0
    tri, n = tri[keep], n[keep]
    lo, hi = tri.min(1) - reach, tri.max(1) + reach
    order = np.argsort(lo[:, 0])
    tri, n, lo, hi = tri[order], n[order], lo[order], hi[order]
    wide = (hi[:, 0] - lo[:, 0]).max()
    out = x.copy()
    for k, q in enumerate(x):
        a, b = np.searchsorted(lo[:, 0], (q[0] - wide, q[0]), side='right')
        i = np.arange(a, b)
        i = i[((lo[i] <= q) & (hi[i] >= q)).all(1)]
        if not len(i):
            continue
        t, m = tri[i], n[i]
        # foot of the normal, if it lies inside, and the nearest points of the three sides
        foot = q - ((q - t[:, 0])*m).sum(1)[:, None]*m/(m**2).sum(1)[:, None]
        inside = np.ones(len(i), bool)
        best, y = np.full(len(i), np.inf), np.zeros((len(i), 3))
        for c in range(3):
            u, v = t[:, c], t[:, (c + 1) % 3]
            e = v - u
            inside &= (np.cross(e, foot - u)*m).sum(1) >= 0
            s = np.clip(((q - u)*e).sum(1)/np.maximum((e**2).sum(1), 1e-300), 0, 1)
            g = u + s[:, None]*e
            d = ((q - g)**2).sum(1)
            j = d < best
            best[j], y[j] = d[j], g[j]
        d = ((q - foot)**2).sum(1)
        j = inside & (d < best)
        best[j], y[j] = d[j], foot[j]
        out[k] = y[best.argmin()]
    return out


def _onto(problem, case):
    """move the points of the walls onto the body, and the points close to them along

    snappyHexMesh leaves them beside it by up to a fiftieth of a cell. That tilts single faces by a
    few degrees, and pressure, shear stress and heat flux of neighbours then go up and down. The way
    is not taken where a cell would lose half of its volume."""
    from .post import Mesh
    m = Mesh(case)
    f = [i for w in problem.walls if w in m.patches for i in range(m.patches[w][0], sum(m.patches[w]))]
    wall = np.unique(np.concatenate([m.flat[m.start[i]:m.start[i + 1]] for i in f]))
    P, X = m.pts, m.pts[wall]
    if problem.dim == 2:
        Y = X.copy()
        Y[:, :2] = _nearest_plane(np.asarray(problem.body)[:, :2], X[:, :2])
    else:
        from . import shapes
        Y = _nearest_triangle(shapes.triangles(problem.body).reshape(-1, 3, 3), X, .2*problem.h)
    d = Y - X
    for c in problem.cut:                       # points in a plane of symmetry stay there
        d[np.abs(X[:, c]) < 1e-9*problem.L, c] = 0
    size = np.linalg.norm(d, axis=1)
    d[size > .2*problem.h] = 0
    if not size.any():
        return 0.
    reach = 3*problem.h
    near = np.flatnonzero(((P >= X.min(0) - reach) & (P <= X.max(0) + reach)).all(1))
    near = np.setdiff1d(near, wall)
    if len(near):
        i, r = _neighbours(X, P[near], 1)
        shift = np.zeros_like(P)
        shift[near] = d[i[:, 0]]*np.maximum(1 - r[:, :1]/reach, 0)
        for c in range(3):                      # nor do those in the outer planes move out of them
            for v in (problem.box[0][c], problem.box[1][c]):
                shift[np.abs(P[:, c] - v) < 1e-9*problem.L, c] = 0
    else:
        shift = np.zeros_like(P)
    shift[wall] = d
    # cells that would become much smaller keep their points
    for _ in range(20):
        n = Mesh.__new__(Mesh)
        n.__dict__.update(m.__dict__)
        n.pts = P + shift
        n.measure()
        bad = np.flatnonzero(n.V < .5*m.V)
        if not len(bad):
            break
        hit = np.zeros(m.cells, bool)
        hit[bad] = True
        g = np.flatnonzero(hit[m.own] | np.r_[hit[m.nei], np.zeros(len(m.own) - len(m.nei), bool)])
        shift[np.unique(np.concatenate([m.flat[m.start[i]:m.start[i + 1]] for i in g]))] = 0
    else:
        return 0.
    d = os.path.join(case, 'constant/polyMesh/points')
    t = open(d).read()
    i, j = t.index('(', t.index('// *')), t.rindex(')')
    open(d, 'w').write(t[:i + 1] + '\n' + '\n'.join('(%.12g %.12g %.12g)' % tuple(q) for q in P + shift) + '\n' + t[j:])
    return float(size.max())


class Missed(Failed):
    pass


def mesh(problem, case, say=print):
    """mesh of the case. A body that falls between the background cells is tried again with smaller ones."""
    while True:
        try:
            return _mesh(problem, case, say)
        except Missed:
            if problem.finer > 2 or problem.level == 0:
                raise
            problem.finer += 1
            problem._mesh()
            for d in ('constant/polyMesh', 'constant/extendedFeatureEdgeMesh'):
                shutil.rmtree(os.path.join(case, d), ignore_errors=True)
            problem.write(case)


def _mesh(problem, case, say):
    """background mesh, refinement and snapping; number of cells"""
    say('mesh: background of %s cells' % ' x '.join(str(n) for n in problem.nbox[:problem.dim]))
    tool(case, 'blockMesh')
    tool(case, 'surfaceFeatureExtract')
    say('mesh: refinement to %.3g m and fit to the surface' % problem.h)
    tool(case, 'snappyHexMesh', '-overwrite')
    if problem.dim == 2:
        tool(case, 'extrudeMesh')
        for f in ('cellLevel', 'pointLevel', 'level0Edge', 'surfaceIndex', 'refinementHistory'):
            p = os.path.join(case, 'constant/polyMesh', f)
            if os.path.exists(p):
                os.remove(p)
        _flat(case, problem.h0)
    _onto(problem, case)
    t = tool(case, 'checkMesh')
    n = int(re.search(r'\n\s*cells:\s+(\d+)', t).group(1))
    bad = re.findall(r'\*\*\*?(.*)', t)
    b = open(os.path.join(case, 'constant/polyMesh/boundary')).read()
    for w in problem.walls:
        m = re.search(r'(?s)\b%s\s*\{.*?nFaces\s+(\d+)' % re.escape(w), b)
        if not m or int(m.group(1)) == 0:
            raise Missed('part "%s" of the body is not in the mesh; it is too small for this quality' % w)
    say('mesh: %d cells%s' % (n, '' if 'Mesh OK' in t else ', with remarks: ' + '; '.join(x.strip() for x in bad[:2])))
    return n


def split(case, n):
    """n parts of equal size, cut by planes across the longest direction. The scotch library, which
    does this elsewhere, is missing in the OpenFOAM of Ubuntu and Debian."""
    from .post import Mesh
    C = Mesh(case).C
    part = np.zeros(len(C), int)

    def cut(i, first, k):
        if k == 1:
            part[i] = first
            return
        a = k//2
        x = C[i][:, np.ptp(C[i], axis=0).argmax()]
        i = i[np.argsort(x, kind='stable')]
        m = len(i)*a//k
        cut(i[:m], first, a)
        cut(i[m:], first + a, k - a)
    cut(np.arange(len(C)), 0, n)
    head = 'FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       %s;\n    object      %s;\n}\n\n'
    open(os.path.join(case, 'constant/cellDecomposition'), 'w').write(
        head % ('labelList', 'cellDecomposition') + '%d\n(\n%s\n)\n' % (len(part), '\n'.join(map(str, part))))
    open(os.path.join(case, 'system/decomposeParDict'), 'w').write(
        head % ('dictionary', 'decomposeParDict') + 'numberOfSubdomains %d;\nmethod manual;\nmanualCoeffs { dataFile "cellDecomposition"; }\n' % n)


def _neighbours(A, B, k=4):
    """indices and distances of the k points of A next to each point of B"""
    k = min(k, len(A))
    try:
        from scipy.spatial import cKDTree
        d, i = cKDTree(A).query(B, k=k)
        return i.reshape(len(B), k), d.reshape(len(B), k)
    except ImportError:
        pass
    i, d = np.empty((len(B), k), int), np.empty((len(B), k))
    A = A.astype(np.float32)
    n = max(1, 20000000//len(A))
    for a in range(0, len(B), n):
        r = sum((B[a:a + n, c, None].astype(np.float32) - A[None, :, c])**2 for c in range(3))
        i[a:a + n] = np.argpartition(r, k - 1, axis=1)[:, :k]
        d[a:a + n] = np.sqrt(np.take_along_axis(r, i[a:a + n], axis=1))
    return i, d


def start(case, source, say=print):
    """density, momentum and energy of the last state of another run as the start state

    The gas is a local Maxwellian there. f itself comes back within the first steps, while the
    shock and the wake are in their places from the beginning."""
    from .post import Mesh, field
    t = [x for x in os.listdir(source) if re.fullmatch(r'\d+(\.\d+)?', x) and float(x) > 0] if os.path.isdir(source) else []
    if not t:
        raise Failed('the folder %s holds no result to start from' % source)
    t = max(t, key=float)
    A, B = Mesh(source).C, Mesh(case).C
    i, d = _neighbours(A, B)
    w = 1/np.maximum(d, 1e-12)**2
    w /= w.sum(1, keepdims=True)
    for f, kind in (('rhoN', 'scalar'), ('momentum', 'vector'), ('linearKE', 'scalar')):
        v = np.asarray(field(os.path.join(source, t, f), len(A))).reshape(len(A), -1)
        u = np.einsum('ij,ijk->ik', w, v[i])
        p = os.path.join(case, '0', f)
        s = open(p).read()
        a = s.index('internalField')
        b = s.index(';', s.index(')\n', a)) if 'nonuniform' in s[a:a + 60] else s.index(';', a)
        rows = '\n'.join('%.9g' % r[0] if kind == 'scalar' else '(%.9g %.9g %.9g)' % tuple(r) for r in u)
        open(p, 'w').write(s[:a] + 'internalField   nonuniform List<%s>\n%d\n(\n%s\n)\n' % (kind, len(u), rows) + s[b:])
    # the first steps need no upwind faces then
    p = os.path.join(case, 'constant/boltzmannProperties')
    s = open(p).read()
    open(p, 'w').write(re.sub(r'(\n\s*)steady(\s+)yes;', r'\1steady\2yes;\1startUpwind     2;', s, count=1))
    say('start state: the last one of %s, step %s' % (source, t))


class Solver:
    """boltzmannFoam as a process of its own, followed through its log"""

    def __init__(self, case, n=1, problem=None):
        self.case, self.n, self.problem = case, n, problem
        self.steady = False
        self.log = os.path.join(case, 'log.boltzmannFoam')
        self.pos, self.rest = 0, ''
        self.steps = []
        self.now = {}
        self.converged = False
        self.audit = None
        self.defect = None      # what collisions leave of mass, momentum, energy: worst cell of the last step
        self.failed = 0         # cells of the last step whose correction has failed
        self.sums = None        # over all boundaries, at the end: force and energy
        self.balance = None     # the same as shares of the fluxes: mass, momentum, energy, and the limit
        self.nodes = None       # velocity nodes of a cell
        self.t0 = time.time()
        cmd = ['boltzmannFoam']
        if n > 1:
            split(case, n)
            tool(case, 'decomposePar', '-force')
            cmd = ['mpirun', '--oversubscribe', '-np', str(n), 'boltzmannFoam', '-parallel']
        self.out = open(self.log, 'w')
        self.p = subprocess.Popen(cmd, cwd=case, stdout=self.out, stderr=subprocess.STDOUT, env=environment(), start_new_session=True)

    def poll(self):
        """new steps since the last call"""
        with open(self.log, errors='replace') as f:
            f.seek(self.pos)
            t = f.read()
            self.pos = f.tell()
        t = self.rest + t
        k = t.rfind('\n') + 1
        self.rest = t[k:]
        new = []
        for l in t[:k].splitlines():
            if l.startswith('    parcels per cell '):
                self.nodes = int(l.split()[3])
            elif l.startswith('Time = '):
                self.now = {'step': int(float(l[7:])), 'loads': {}}
            elif l.startswith('    Collision term'):
                self.now['term'] = l.split('=')[1].strip()
            elif l.startswith('    Defect of the invariants') and 'after it' in l:
                self.defect, self.failed = float(l.split(',')[1].split()[0]), 0
            elif l.startswith('    Correction has failed'):
                self.failed = int(l.split(' in ')[1].split()[0])
            elif l.startswith('    Balance over all boundaries'):
                q = re.findall(r'[-+]?\d[\d.]*(?:e[-+]?\d+)?', l)
                self.balance = dict(zip(('mass', 'momentum', 'energy', 'tolerance'), map(float, q)), passed='not within' not in l)
            elif l.startswith('Sum over all boundaries'):
                q = [float(x) for x in re.findall(r'[-+]?\d[\d.]*(?:e[-+]?\d+)?', l)]
                self.sums = dict(force=math.sqrt(sum(x*x for x in q[1:4])), energy=abs(q[4]))
            elif l.startswith('    Change (rhoN'):
                self.now['change'] = max(float(x) for x in l.split('=')[1].split('largest')[0].split())
            elif l.startswith('    Audit of the full'):
                self.audit = float(l.split('=')[1].split()[0])
            elif ': force (' in l:
                m = re.match(r'\s+(\S+): force \((\S+) (\S+) (\S+)\)\s+heat (\S+)', l)
                self.now['loads'][m.group(1)] = [float(x) for x in m.groups()[1:]]
            elif l.startswith('ExecutionTime') and 'change' in self.now:
                self.now['time'] = time.time() - self.t0
                self.steps.append(self.now)
                new.append(self.now)
                self.now = {}
            elif l.startswith('Converged'):
                self.converged = True
        return new

    def settled(self, window=20):
        """whether drag, lift and heat have stood still for a while, all of it with the collision
        term that was asked for. Single cells, mostly in the wake, can go on changing for long."""
        p, h = self.problem, self.steps[-window - 1:]
        if (p is None or p.input.get('conservative') or p.input.get('limited_fluxes')
                or p.input.get('tolerance') is not None
                or p.input.get('hs_mode', 'standard') != 'standard' or len(h) <= window):
            return False
        full = p.input['method'] in FULL
        if full and any(x.get('term', '').startswith('Shakhov') for x in h):
            return False
        F = np.array([[sum(v[i] for v in x['loads'].values()) for i in range(4)] for x in h])
        a = np.column_stack([F[:, :3] @ p.dirn, F[:, :3] @ p.lift, F[:, 3]/p.U])
        if (1 if p.dim == 2 else 2) in p.cut:
            a[:, 1] = 0        # half of a body: the other half takes this force away
        size = np.abs(a).max(0)
        floor = np.array([0, .1*size[0], .05*size[0]])
        return bool((np.ptp(a, axis=0) <= p.Q['steady']*np.maximum(size, floor)).all())

    def end(self):
        """let the solver write the present state and stop

        OpenFOAM reads controlDict again when the date of the file is more than 10 s later than
        that of the one it knows, so the new file is dated ahead. It takes the place of the old
        one in one go: the solver never sees half a file."""
        f = os.path.join(self.case, 'system/controlDict')
        t = open(f).read()
        with open(f + '.new', 'w') as o:
            o.write(re.sub(r'stopAt\s+endTime;', 'stopAt          writeNow;', t))
        when = time.time() + 60
        os.utime(f + '.new', (when, when))
        os.replace(f + '.new', f)
        self.steady = True

    def alive(self):
        a = self.p.poll() is None
        if a and not self.steady and self.settled():
            self.end()
        return a

    def stop(self):
        import signal
        if self.alive():
            os.killpg(self.p.pid, signal.SIGTERM)
            self.p.wait()

    def finish(self):
        self.p.wait()
        self.poll()
        self.out.close()
        t = open(self.log, errors='replace').read()
        if self.p.returncode or 'FOAM FATAL' in t:
            m = re.search(r'(?s)FOAM FATAL.*?\n(.*?)\n\s*\n', t)
            raise Failed('boltzmannFoam stopped: %s\nThe whole message is in %s' % ((m.group(1).strip() if m else t[-400:].strip()), self.log))
        if self.steady:
            f = os.path.join(self.case, 'system/controlDict')
            t = open(f).read()
            open(f, 'w').write(t.replace('stopAt          writeNow;', 'stopAt          endTime;'))
        if self.n > 1:
            tool(self.case, 'reconstructPar', '-latestTime')
            for k in range(self.n):
                shutil.rmtree(os.path.join(self.case, 'processor%d' % k), ignore_errors=True)
