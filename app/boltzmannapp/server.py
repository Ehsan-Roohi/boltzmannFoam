"""boltzmannStudio: the same runs from a page in the browser. Listens on this computer only."""
import argparse
import base64
import json
import os
import re
import secrets
import shutil
import subprocess
import threading
import time
import traceback
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import parse_qs, urlparse

import numpy as np

from . import __version__, cli, post, run, setup, shapes

HERE = os.path.dirname(os.path.abspath(__file__))
JOBS = {}
DG_LOCK = threading.Lock()
KEYS = tuple(setup.DEFAULTS)
b64 = lambda a: base64.b64encode(np.ascontiguousarray(a, '<f4').tobytes()).decode()


def entries(d, folder):
    """entries of a run from the page; a file name stands for an uploaded file"""
    k = {a: d.get(a) for a in KEYS}
    s = str(k['shape'] or 'sphere')
    if s.startswith('file:'):
        s = os.path.join(folder, 'bodies', os.path.basename(s[5:]))
        if not os.path.isfile(s):
            raise ValueError('the file %s is not there any more; load it again' % os.path.basename(s))
    elif os.sep in s or s.startswith('.'):
        raise ValueError('unknown shape')
    k['shape'] = s
    for a in ('length', 'lref', 'mach', 'speed', 'temperature', 'wall', 'kn', 'density', 'alpha', 'accommodation', 'omega', 'tref', 'diameter', 'scattering_alpha', 'epsilon_over_k', 'b_max_sigma'):
        if k[a] is not None:
            k[a] = float(k[a])
            if not np.isfinite(k[a]):
                raise ValueError('%s is not a number' % a)
    k['steps'] = int(k['steps'] or setup.DEFAULTS['steps'])
    k['unit'] = d.get('unit') or 'm'
    return k


def describe(p, cores):
    t = p.body if p.dim == 2 else shapes.triangles(p.body)
    if p.dim == 2:
        z = .32*p.L
        sides = shapes.extrude(p.body, -z, z)
        cap = ear(p.body)
        t = np.concatenate([sides, np.dstack([cap, np.full(cap.shape[:2] + (1,), z)]), np.dstack([cap[:, ::-1], np.full(cap.shape[:2] + (1,), -z)])])
    n = p.guess()
    s, g = p.cost(n, cores)
    return dict(dim=p.dim, triangles=b64(t), count=int(len(t)), length=p.L, lref=p.lref, lo=[float(x) for x in t.reshape(-1, 3).min(0)], hi=[float(x) for x in t.reshape(-1, 3).max(0)],
                speed=p.U, mach=p.M, density=p.rho, number=p.n, lam=p.lam, kn=p.kn, stagnation=p.T0, area=p.area, direction=[float(x) for x in p.dirn],
                symmetry=[int(a) for a in p.cut], open=p.open, cells=n, nodes=p.nodes, seconds=s, memory=g, free=run.memory(), wall=p.h/p.lamw)


def ear(p):
    """triangles of a closed plane line"""
    p = np.asarray(p, float)
    i = list(range(len(p)))
    out = []
    c = lambda a, b, d: (b[0] - a[0])*(d[1] - a[1]) - (b[1] - a[1])*(d[0] - a[0])
    guard = 0
    while len(i) > 3 and guard < 4*len(p):
        for k in range(len(i)):
            a, b, d = p[i[k - 1]], p[i[k]], p[i[(k + 1) % len(i)]]
            if c(a, b, d) <= 0:
                continue
            r = p[[j for j in i if j not in (i[k - 1], i[k], i[(k + 1) % len(i)])]]
            s = [(q[0] - u[0])*(v[1] - u[1]) - (q[1] - u[1])*(v[0] - u[0]) for q in (r.T,) for u, v in ((a, b), (b, d), (d, a))]
            if len(r) and ((s[0] < 0) & (s[1] < 0) & (s[2] < 0)).any():
                continue
            out.append([a, b, d])
            del i[k]
            break
        else:
            break
        guard += 1
    out += [[p[i[0]], p[i[k]], p[i[k + 1]]] for k in range(1, len(i) - 1)]
    return np.array(out)


class Job(threading.Thread):
    def __init__(self, folder, k, cores):
        super().__init__(daemon=True)
        self.p = cli.problem(k)
        base = '%s_%s' % (self.p.name, self.p.input['method'])
        i = 1
        while os.path.exists(os.path.join(folder, '%s_%d' % (base, i))):
            i += 1
        self.name_ = '%s_%d' % (base, i)
        self.case = os.path.join(folder, self.name_)
        self.cores = cores
        self.state, self.text, self.error = 'meshing', [], None
        self.solver = None
        self.halt = False
        self.t0 = time.time()

    def say(self, s):
        self.text.append(s)

    def run(self):
        try:
            p = self.p
            n = cli.prepare(p, self.case, self.say)
            self.cells = n
            k = max(1, min(self.cores, n//300 + 1))
            s, g = p.cost(n, k)
            if g > run.memory():
                raise run.Failed('this needs %.1f GB of memory and only %.1f GB are free. Take a lower quality or a lower Mach number' % (g, run.memory()))
            self.say('%d cells with %d velocities each, on %d core%s' % (n, p.nodes, k, '' if k == 1 else 's'))
            run.tool(self.case, 'boltzmannInitialise')
            if self.halt:
                self.state = 'stopped'
                return
            self.solver = run.Solver(self.case, k, p)
            self.state = 'running'
            while self.solver.alive():
                self.solver.poll()
                if self.halt:
                    self.solver.stop()
                    self.state = 'stopped'
                    self.say('stopped')
                    return
                time.sleep(.4)
            self.state = 'evaluating'
            self.solver.finish()
            post.report(self.case, p, self.solver)
            self.say('converged' if self.solver.converged else 'loads steady' if self.solver.steady else 'stopped at the largest number of steps, not converged')
            self.state = 'finished'
        except (run.Failed, ValueError) as e:
            self.error, self.state = str(e), 'failed'
        except Exception as e:                      # shown on the page, not lost in the terminal
            traceback.print_exc()
            self.error, self.state = '%s: %s' % (type(e).__name__, e), 'failed'

    def status(self, since=0):
        p, s = self.p, self.solver
        q = .5*p.rho*p.U**2*p.area*p.part*(1 if p.dim == 3 else p.h0)
        st = []
        for x in (s.steps[since:] if s else []):
            F = [sum(v[i] for v in x['loads'].values()) for i in range(4)]
            st.append([x['step'], x['change'], sum(F[i]*p.dirn[i] for i in range(3))/q, F[3]/q/p.U, 0 if x.get('term', '').startswith('Shakhov') and p.input['method'] in setup.FULL else 1, x['time']])
        return dict(id=self.name_, state=self.state, text=self.text, error=self.error, steps=st, total=len(s.steps) if s else 0,
                    tolerance=p.Q['tol']*min(1, p.M), folder=self.case, seconds=time.time() - self.t0, most=int(p.input['steps']))


class Page(BaseHTTPRequestHandler):
    folder = '.'
    cores = 1
    protocol_version = 'HTTP/1.1'

    def log_message(self, *a):
        pass

    def send(self, data, kind='application/json', code=200, name=None):
        if not isinstance(data, bytes):
            data = json.dumps(data).encode()
        self.send_response(code)
        self.send_header('Content-Type', kind)
        self.send_header('Content-Length', str(len(data)))
        self.send_header('Cache-Control', 'no-store')
        self.send_header('X-Content-Type-Options', 'nosniff')
        if name:
            self.send_header('Content-Disposition', 'attachment; filename="%s"' % name)
        self.end_headers()
        self.wfile.write(data)

    def fair(self):
        """only pages of this server may use it"""
        h = (self.headers.get('Host') or '').rsplit(':', 1)[0]
        if h not in ('localhost', '127.0.0.1', '[::1]'):
            self.send(dict(error='open this page as http://localhost'), code=403)
            return False
        return True

    def do_GET(self):
        if not self.fair():
            return
        u = urlparse(self.path)
        q = {k: v[0] for k, v in parse_qs(u.query).items()}
        try:
            if u.path == '/':
                return self.send(open(os.path.join(HERE, 'page.html'), 'rb').read(), 'text/html; charset=utf-8')
            if u.path == '/dg':
                with open(os.path.join(HERE, 'dg.html'), 'rb') as f:
                    return self.send(f.read(), 'text/html; charset=utf-8')
            if u.path == '/api/info':
                return self.send(dict(version=__version__, solid={k: t for k, (_, t) in shapes.SOLID.items()}, plane={k: t for k, (_, t) in shapes.PLANE.items()}, methods=setup.METHODS,
                                      schemes=setup.SCHEMES, extended=list(setup.EXTENDED),
                                      gases=list(setup.GAS), defaults=setup.DEFAULTS, cores=self.cores, folder=os.path.abspath(self.folder), runs=runs(self.folder)))
            if u.path == '/api/job':
                j = JOBS.get(q.get('id'))
                return self.send(j.status(int(q.get('since', 0))) if j else dict(error='no such run'), code=200 if j else 404)
            m = re.fullmatch(r'/runs/([\w.-]+)/([\w.-]+)', u.path)
            if m and '..' not in u.path:
                f = os.path.join(self.folder, m.group(1), 'results', m.group(2))
                if os.path.isfile(f):
                    kind = {'png': 'image/png', 'json': 'application/json', 'csv': 'text/csv', 'txt': 'text/plain; charset=utf-8'}.get(f.rsplit('.', 1)[-1], 'application/octet-stream')
                    return self.send(open(f, 'rb').read(), kind, name=m.group(1) + '_' + m.group(2) if q.get('save') else None)
            self.send(dict(error='not found'), code=404)
        except (BrokenPipeError, ConnectionResetError):
            pass
        except Exception as e:
            self.send(dict(error=str(e)), code=500)

    def do_POST(self):
        if not self.fair():
            return
        if self.headers.get('X-Boltzmann') != 'studio':
            return self.send(dict(error='only the page itself may start runs'), code=403)
        u = urlparse(self.path)
        q = {k: v[0] for k, v in parse_qs(u.query).items()}
        n = int(self.headers.get('Content-Length') or 0)
        if n > 200e6:
            return self.send(dict(error='the file is larger than 200 MB'), code=413)
        body = self.rfile.read(n)
        try:
            if u.path == '/api/dg':
                from .dg import DG, Lattice
                d = json.loads(body)
                allowed = dict(cells=('12','24','32','48'), degree=('0','1','2','3'),
                               nodes=('3','5'), rate=('0','1'), time=('0.01','0.04','0.08'),
                               problem=('wave','shock-tube'))
                if not isinstance(d, dict) or any(d.get(k) not in v for k,v in allowed.items()):
                    raise ValueError('Invalid DG parameters')
                if not DG_LOCK.acquire(blocking=False):
                    return self.send(dict(error='A DG experiment is running'), code=409)
                try:
                    grid = Lattice(int(d['nodes']), float(d['rate']))
                    op = DG(int(d['cells']), int(d['degree']), grid, d['problem'])
                    result, profile, _ = op.solve(float(d['time']))
                    return self.send(dict(summary=result, profile=profile.tolist()))
                finally:
                    DG_LOCK.release()
            if u.path == '/api/shape':
                d = json.loads(body)
                return self.send(describe(cli.problem(entries(d, self.folder)), min(int(d.get('cores') or self.cores), 64)))
            if u.path == '/api/upload':
                f = re.sub(r'[^\w.-]+', '_', os.path.basename(q.get('name', 'body.stl')))[-80:].lstrip('.') or 'body.stl'
                d = os.path.join(self.folder, 'bodies')
                os.makedirs(d, exist_ok=True)
                open(os.path.join(d, f), 'wb').write(body)
                try:
                    shapes.get(os.path.join(d, f))
                except Exception:
                    os.remove(os.path.join(d, f))
                    raise
                return self.send(dict(shape='file:' + f, name=f))
            if u.path == '/api/run':
                if any(j.state in ('meshing', 'running', 'evaluating') for j in JOBS.values()):
                    raise ValueError('a run is going on; wait for its end or stop it')
                d = json.loads(body)
                j = Job(self.folder, entries(d, self.folder), max(1, min(int(d.get('cores') or self.cores), 64)))
                JOBS[j.name_] = j
                j.start()
                return self.send(dict(id=j.name_))
            if u.path == '/api/stop':
                j = JOBS.get(q.get('id'))
                if j:
                    j.halt = True
                return self.send(dict(ok=bool(j)))
            self.send(dict(error='not found'), code=404)
        except (BrokenPipeError, ConnectionResetError):
            pass
        except (ValueError, run.Failed, KeyError) as e:
            self.send(dict(error=str(e)), code=400)
        except Exception as e:
            traceback.print_exc()
            self.send(dict(error='%s: %s' % (type(e).__name__, e)), code=500)


def runs(folder):
    out = []
    for d in sorted(os.listdir(folder)) if os.path.isdir(folder) else []:
        r = os.path.join(folder, d, 'results')
        if os.path.exists(os.path.join(r, 'loads.json')) and os.path.exists(os.path.join(r, 'view.json')):
            try:
                l = json.load(open(os.path.join(r, 'loads.json')))
                out.append(dict(id=d, mach=l['mach'], kn=l['knudsen'], method=l['input']['method'], alpha=l['input']['alpha'], CD=l['all']['CD'], CL=l['all']['CL'], CH=l['all']['CH'],
                                quality=l['input']['quality'], converged=l['converged'] or l.get('loadsSteady', False), time=os.path.getmtime(os.path.join(r, 'loads.json'))))
            except (ValueError, KeyError):
                pass
    return sorted(out, key=lambda x: -x['time'])


def show(url):
    """open the page; from inside Windows (WSL) with the browser of Windows"""
    try:
        with open('/proc/version') as f:
            if 'microsoft' in f.read().lower():
                c = shutil.which('cmd.exe') or '/mnt/c/Windows/System32/cmd.exe'
                subprocess.Popen([c, '/c', 'start', url], cwd='/mnt/c', stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
                return
    except OSError:
        pass
    webbrowser.open(url)


def main(argv=None):
    a = argparse.ArgumentParser(prog='boltzmannStudio', description='boltzmannFoam in the browser, on this computer.')
    a.add_argument('--folder', default=os.path.expanduser('~/boltzmannRuns'), help='where the runs are kept [~/boltzmannRuns]')
    a.add_argument('--port', type=int, default=8765)
    a.add_argument('--cores', type=int, default=run.cores())
    a.add_argument('--no-browser', action='store_true')
    a.add_argument('--listen', default='127.0.0.1', help='address to listen on; 0.0.0.0 inside a container [127.0.0.1]')
    a = a.parse_args(argv)
    os.makedirs(a.folder, exist_ok=True)
    Page.folder, Page.cores = a.folder, a.cores
    for port in range(a.port, a.port + 20):
        try:
            s = ThreadingHTTPServer((a.listen, port), Page)
            break
        except OSError:
            continue
    else:
        raise SystemExit('no free port from %d on' % a.port)
    url = 'http://localhost:%d' % port
    print('boltzmannStudio %s: open %s in your browser. Runs are kept in %s. Ctrl+C ends it.' % (__version__, url, a.folder), flush=True)
    if not a.no_browser:
        threading.Timer(.5, show, [url]).start()
    try:
        s.serve_forever()
    except KeyboardInterrupt:
        for j in JOBS.values():
            j.halt = True
            if j.solver:
                j.solver.stop()
        print('\nended')
    return 0
