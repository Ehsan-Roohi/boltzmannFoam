"""Mesh, solver and progress."""
import os
import re
import shutil
import subprocess
import time

import numpy as np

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
        for l in open('/proc/cpuinfo'):
            if l.startswith('physical id'):
                a = l.split(':')[1].strip()
            elif l.startswith('core id'):
                b = l.split(':')[1].strip()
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
        t = open('/proc/meminfo').read()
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
            if l.startswith('Time = '):
                self.now = {'step': int(float(l[7:])), 'loads': {}}
            elif l.startswith('    Collision term'):
                self.now['term'] = l.split('=')[1].strip()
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
        if p is None or len(h) <= window:
            return False
        full = p.input['method'] in ('HardSphere', 'CarlemanHardSphere')
        if full and any(x.get('term', '').startswith('Shakhov') for x in h):
            return False
        F = np.array([[sum(v[i] for v in x['loads'].values()) for i in range(4)] for x in h])
        a = np.column_stack([F[:, :3] @ p.dirn, F[:, :3] @ p.lift, F[:, 3]/p.U])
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
