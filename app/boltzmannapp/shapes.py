"""Bodies as triangles. Read and write STL, a few ready shapes, sizes and symmetry."""
import os
import re
import struct

import numpy as np

SOLID = {}      # name: (function, text)
PLANE = {}


def _solid(text):
    def add(f):
        SOLID[f.__name__] = (f, text)
        return f
    return add


def _plane(text):
    def add(f):
        PLANE[f.__name__] = (f, text)
        return f
    return add


# STL ------------------------------------------------------------------------

def read_stl(path):
    """[(name, triangles (n, 3, 3)), ...] of an ASCII or binary file"""
    data = open(path, 'rb').read()
    if len(data) >= 84:
        n = struct.unpack('<I', data[80:84])[0]
        if len(data) == 84 + 50*n and n:
            a = np.frombuffer(data, np.dtype([('v', '<f4', (4, 3)), ('c', '<u2')]), n, 84)
            return [('body', a['v'][:, 1:].astype(float))]
    text = data.decode('latin-1')
    out = []
    for m in re.finditer(r'(?is)\bsolid\b[ \t]*([^\r\n]*)(.*?)\bendsolid\b', text):
        v = re.findall(r'(?i)vertex\s+(\S+)\s+(\S+)\s+(\S+)', m.group(2))
        if v:
            name = re.sub(r'\W+', '_', m.group(1).strip()).strip('_') or 'body'
            if name[0].isdigit():
                name = 'part_' + name
            out.append((name, np.array(v, float).reshape(-1, 3, 3)))
    if not out:
        raise ValueError('%s: no triangles found, is it an STL file?' % os.path.basename(path))
    names = set()
    for i, (name, t) in enumerate(out):
        k = name
        j = 2
        while k in names or k in ('freeStream', 'symmetryY', 'symmetryZ', 'sides'):
            k = '%s_%d' % (name, j)
            j += 1
        names.add(k)
        out[i] = (k, t)
    return out


def write_stl(path, solids):
    with open(path, 'w') as o:
        for name, t in solids:
            n = np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0])
            a = np.linalg.norm(n, axis=1)
            t, n = t[a > 0], n[a > 0]/a[a > 0][:, None]
            o.write('solid %s\n' % name)
            for q, m in zip(t, n):
                o.write('facet normal %.6g %.6g %.6g\nouter loop\n' % tuple(m))
                for p in q:
                    o.write('vertex %.9g %.9g %.9g\n' % tuple(p))
                o.write('endloop\nendfacet\n')
            o.write('endsolid %s\n' % name)


def read_points(path):
    """closed line in the plane, two numbers in each line of the file"""
    p = []
    for l in open(path):
        l = l.split('#')[0].replace(',', ' ').split()
        try:
            p.append((float(l[0]), float(l[1])))
        except (IndexError, ValueError):
            continue
    p = np.array(p)
    if len(p) < 3:
        raise ValueError('%s: at least three points with x and y are needed' % os.path.basename(path))
    if np.allclose(p[0], p[-1]):
        p = p[:-1]
    x, y = p.T
    if (x*np.roll(y, -1) - np.roll(x, -1)*y).sum() < 0:
        p = p[::-1]
    return p


def extrude(p, z0, z1):
    """side walls of a prism over the closed line p"""
    q = np.roll(p, -1, axis=0)
    f = lambda a, z: np.column_stack([a, np.full(len(a), z)])
    a, b, c, d = f(p, z0), f(q, z0), f(q, z1), f(p, z1)
    return np.concatenate([np.stack([a, b, c], 1), np.stack([a, c, d], 1)])


# Parts ------------------------------------------------------------------------

def revolve(profile, n=72):
    """body of revolution about x, profile [(x, r), ...] from the front to the back"""
    a = np.linspace(0, 2*np.pi, n + 1)
    ring = lambda x, r: np.column_stack([np.full(n + 1, float(x)), r*np.cos(a), r*np.sin(a)])
    out = []
    for (x1, r1), (x2, r2) in zip(profile[:-1], profile[1:]):
        A, B = ring(x1, r1), ring(x2, r2)
        if r1 > 0:
            out.append(np.stack([A[:-1], B[:-1], A[1:]], 1))
        if r2 > 0:
            out.append(np.stack([B[:-1], B[1:], A[1:]], 1))
    return np.concatenate(out)


def block(lo, hi, turn=None):
    x = np.array([[a, b, c] for a in (lo[0], hi[0]) for b in (lo[1], hi[1]) for c in (lo[2], hi[2])], float)
    if turn is not None:
        x = x @ turn.T
    q = ((0, 1, 3, 2), (4, 6, 7, 5), (0, 4, 5, 1), (2, 3, 7, 6), (0, 2, 6, 4), (1, 5, 7, 3))
    return np.array([[x[a], x[b], x[c]] for f in q for a, b, c in (f[:3], (f[0], f[2], f[3]))])


def arc(x0, r0, R, a0, a1, n):
    return [(x0 - R*np.cos(t), r0 + R*np.sin(t)) for t in np.linspace(a0, a1, n)]


# Ready shapes; the largest extent is 1 ------------------------------------------

@_solid('sphere')
def sphere():
    p = arc(.5, 0, .5, 0, np.pi, 37)
    p[0], p[-1] = (0, 0), (1, 0)
    return [('body', revolve(p))]


@_solid('entry capsule, blunt side forward')
def capsule():
    R, a = 1.2, np.arcsin(.45/1.2)
    p = arc(R, 0, R, 0, a, 13)
    p[0] = (0, 0)
    x, r = p[-1]
    p += [(x + .02, .485), (x + .06, .5), (x + .10, .485), (.74, .13), (.78, .07), (.79, 0)]
    return [('body', revolve(p))]


@_solid('cone, tip forward')
def cone():
    return [('side', revolve([(0, 0), (.1, .025), (1, .25)])), ('base', revolve([(1, .25), (1, 0)]))]


@_solid('cylinder with a flat nose')
def rod():
    return [('nose', revolve([(0, 0), (0, .2)])), ('side', revolve([(0, .2), (1, .2)])), ('base', revolve([(1, .2), (1, 0)]))]


@_solid('cube')
def cube():
    return [('body', block((0, -.5, -.5), (1, .5, .5)))]


@_solid('rocket with four fins')
def rocket():
    nose = [(.3*s, .06*np.sqrt(s)*(1.5 - .5*s)) for s in np.linspace(0, 1, 13)]
    body = revolve(nose + [(1, .06), (1, 0)])
    fins = []
    for k in range(4):
        c, s = np.cos(k*np.pi/2), np.sin(k*np.pi/2)
        T = np.array([[1, 0, 0], [0, c, -s], [0, s, c]])
        lo, hi = -.012, .012
        P = np.array([(.72, .03), (.98, .03), (.98, .2), (.88, .2)])
        A = np.column_stack([P, np.full(4, lo)])
        B = np.column_stack([P, np.full(4, hi)])
        t = [[A[0], A[2], A[1]], [A[0], A[3], A[2]], [B[0], B[1], B[2]], [B[0], B[2], B[3]]]
        for i in range(4):
            j = (i + 1) % 4
            t += [[A[i], A[j], B[j]], [A[i], B[j], B[i]]]
        fins.append(np.array(t) @ T.T)
    return [('body', body), ('fins', np.concatenate(fins))]


@_solid('satellite with two solar panels')
def satellite():
    a = np.radians(40)
    T = np.array([[np.cos(a), 0, np.sin(a)], [0, 1, 0], [-np.sin(a), 0, np.cos(a)]])
    s = 1/4.8
    bus = block((-.5, -.5, -.5), (.5, .5, .5))
    panel = np.concatenate([block((-.06, y0, -.45), (.06, y1, .45), T) for y0, y1 in ((.8, 2.4), (-2.4, -.8))]
                           + [block((-.07, y0, -.07), (.07, y1, .07), T) for y0, y1 in ((.4, .9), (-.9, -.4))])
    p = arc(-.5, 0, .3, 0, np.pi/2, 10)
    p = [(-.5 + (x + .5)*.8, r) for x, r in p]
    p[0] = (p[0][0], 0)
    dish = revolve(p + [(-.4, .3), (-.4, 0)], 48)
    return [('bus', bus*s), ('panels', panel*s), ('dish', dish*s)]


@_plane('circular cylinder')
def cylinder():
    a = np.linspace(0, 2*np.pi, 181)[:-1]
    return np.column_stack([.5 - .5*np.cos(a), -.5*np.sin(a)])


@_plane('square cylinder')
def square():
    return np.array([(0, -.5), (1, -.5), (1, .5), (0, .5)], float)


@_plane('wedge, tip forward')
def wedge():
    return np.array([(0, 0), (1, -.2), (1, .2)], float)


@_plane('thin flat plate')
def plate():
    return np.array([(0, -.02), (1, -.02), (1, .02), (0, .02)], float)


@_plane('double wedge (diamond) aerofoil')
def diamond():
    return np.array([(0, 0), (.5, -.08), (1, 0), (.5, .08)], float)


def naca(digits, n=80):
    """four-digit aerofoil with a closed trailing edge"""
    m, p, t = int(digits[0])/100, int(digits[1])/10, int(digits[2:])/100
    x = .5*(1 - np.cos(np.linspace(0, np.pi, n)))
    y = 5*t*(.2969*np.sqrt(x) - .126*x - .3516*x**2 + .2843*x**3 - .1036*x**4)
    c, d = np.zeros(n), np.zeros(n)
    if m and p:
        f = x < p
        c = np.where(f, m/p**2*(2*p*x - x**2), m/(1 - p)**2*(1 - 2*p + 2*p*x - x**2))
        d = np.where(f, 2*m/p**2*(p - x), 2*m/(1 - p)**2*(p - x))
    s = np.arctan(d)
    up = np.column_stack([x - y*np.sin(s), c + y*np.cos(s)])
    lo = np.column_stack([x + y*np.sin(s), c - y*np.cos(s)])
    return np.concatenate([lo, up[-2:0:-1]])


@_plane('NACA 0012 aerofoil')
def naca0012():
    return naca('0012')


def get(name):
    """(dimensions, body) of a ready shape, an STL file or a file of points"""
    if name in SOLID:
        return 3, SOLID[name][0]()
    if name in PLANE:
        return 2, PLANE[name][0]()
    if re.fullmatch(r'naca\d{4}', name):
        return 2, naca(name[4:])
    if not os.path.isfile(name):
        raise ValueError('"%s" is neither a file nor one of the shapes %s' % (name, ', '.join(list(SOLID) + list(PLANE))))
    if name.lower().endswith('.stl'):
        return 3, read_stl(name)
    return 2, read_points(name)


# Measures -----------------------------------------------------------------------

def triangles(solids):
    return np.concatenate([t for _, t in solids])


def thickness(body):
    """side of the cube, diameter of the sphere or circle with the same volume to surface ratio"""
    if isinstance(body, np.ndarray):
        x, y = body.T
        A = .5*abs((x*np.roll(y, -1) - np.roll(x, -1)*y).sum())
        return 4*A/np.linalg.norm(np.roll(body, -1, 0) - body, axis=1).sum()
    t = triangles(body)
    n = np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0])
    V = abs(sum(np.einsum('ij,ij->i', q[:, 0], np.cross(q[:, 1], q[:, 2])).sum()/6 for _, q in body))
    return 6*V/(.5*np.linalg.norm(n, axis=1).sum())


def skin(body):
    """area of the surface; length of the line in the plane"""
    if isinstance(body, np.ndarray):
        return np.linalg.norm(np.roll(body, -1, 0) - body, axis=1).sum()
    t = triangles(body)
    return .5*np.linalg.norm(np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0]), axis=1).sum()


def open_edges(solids):
    """edges that do not belong to an even number of triangles, all parts together or part by part"""
    def count(t):
        s = np.ptp(t.reshape(-1, 3), axis=0).max()
        k = np.round(t.reshape(-1, 3)/(s*1e-6)).astype(np.int64)
        _, i = np.unique(k, axis=0, return_inverse=True)
        i = i.reshape(-1, 3)
        e = np.sort(np.concatenate([i[:, [0, 1]], i[:, [1, 2]], i[:, [2, 0]]]), axis=1)
        e = e[e[:, 0] != e[:, 1]]
        _, c = np.unique(e, axis=0, return_counts=True)
        return int((c % 2).sum())
    return min(count(triangles(solids)), sum(count(t) for _, t in solids))


def shoulder(body, flow, turn=50., steep=30.):
    """whether a plane line turns outwards by more than `turn` degrees at one end of a face that the
    stream hits at more than `steep` degrees, as at the front corners of a square"""
    flow = np.asarray(flow, float)[:2]/np.linalg.norm(flow)
    x = body[:-1] if np.allclose(body[0], body[-1]) else body
    d = np.roll(x, -1, 0) - x
    d = d/np.linalg.norm(d, axis=1)[:, None]        # of the face that starts at a point
    area = (x[:, 0]*np.roll(x[:, 1], -1) - np.roll(x[:, 0], -1)*x[:, 1]).sum()
    hit = -np.sign(area)*(d[:, 1]*flow[0] - d[:, 0]*flow[1]) > np.sin(np.radians(steep))
    b = np.roll(d, 1, 0)
    angle = np.degrees(np.sign(area)*np.arctan2(b[:, 0]*d[:, 1] - b[:, 1]*d[:, 0], (b*d).sum(1)))
    return bool(((angle > turn) & (hit | np.roll(hit, 1))).any())


def leading(body, flow, angle=60.):
    """sharp edges, below `angle` degrees inside, that point against the stream: corner points of a
    plane line, or edges of a surface as pairs of points"""
    flow = np.asarray(flow, float)/np.linalg.norm(flow)
    if isinstance(body, np.ndarray) and body.ndim == 2 and body.shape[1] == 2:
        x = body[:-1] if np.allclose(body[0], body[-1]) else body
        a, b = np.roll(x, 1, 0) - x, np.roll(x, -1, 0) - x
        a, b = a/np.linalg.norm(a, axis=1)[:, None], b/np.linalg.norm(b, axis=1)[:, None]
        area = .5*(x[:, 0]*np.roll(x[:, 1], -1) - np.roll(x[:, 0], -1)*x[:, 1]).sum()
        turn = (b[:, 0]*a[:, 1] - b[:, 1]*a[:, 0])*np.sign(area)       # above 0 where the corner sticks out
        ok = ((a*b).sum(1) > np.cos(np.radians(angle))) & (turn > 0) & ((a + b) @ flow > .5*np.linalg.norm(a + b, axis=1))
        return [tuple(p) for p in x[ok]]
    t = triangles(body)
    size = np.ptp(t.reshape(-1, 3), axis=0).max()
    n = np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0])
    s = np.linalg.norm(n, axis=1)
    t, n = t[s > 1e-12*size**2], (n/np.maximum(s, 1e-300)[:, None])[s > 1e-12*size**2]
    k = np.round(t.reshape(-1, 3)/(size*1e-6)).astype(np.int64)
    _, first, i = np.unique(k, axis=0, return_index=True, return_inverse=True)
    i, X = i.reshape(-1, 3), t.reshape(-1, 3)[first]
    known, out = {}, []
    for f, (p, q, r) in enumerate(i):
        for a, b, c in ((p, q, r), (q, r, p), (r, p, q)):
            e = (min(a, b), max(a, b))
            if e not in known:
                known[e] = (f, c)
                continue
            g, d = known[e]
            m = (X[a] + X[b])/2
            u, v = X[c] - m, X[d] - m
            l = (X[b] - X[a])/max(np.linalg.norm(X[b] - X[a]), 1e-300)
            u, v = u - (u @ l)*l, v - (v @ l)*l
            u, v = u/max(np.linalg.norm(u), 1e-300), v/max(np.linalg.norm(v), 1e-300)
            w = u + v
            # sharp, sticking out of the body, and met by the stream
            if u @ v > np.cos(np.radians(angle)) and (n[f] + n[g]) @ w < 0 and w @ flow > .3*np.linalg.norm(w):
                out.append((tuple(X[a]), tuple(X[b])))
    return out


def symmetric(body, axis):
    """whether the mirror image in x_axis = 0 is the body itself, judged by the integrals of
    odd functions up to the third degree over the surface"""
    if isinstance(body, np.ndarray):
        p = body
        q = np.roll(p, -1, 0)
        L = np.linalg.norm(q - p, axis=1)
        s = np.ptp(p, axis=0).max()
        pts, w = [], []
        for g, a in ((.5 - .15**.5, 5/18), (.5, 8/18), (.5 + .15**.5, 5/18)):
            pts.append((p + g*(q - p))/s)
            w.append(a*L)
        pts, w = np.concatenate(pts), np.concatenate(w)
    else:
        t = triangles(body)
        A = .5*np.linalg.norm(np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0]), axis=1)
        s = np.ptp(t.reshape(-1, 3), axis=0).max()
        v = [t[:, i] for i in range(3)]
        m = [(v[i] + v[j])/2 for i, j in ((0, 1), (1, 2), (2, 0))]
        c = sum(v)/3
        pts = np.concatenate(v + m + [c])/s
        w = np.concatenate([A*3/60]*3 + [A*8/60]*3 + [A*27/60])
    o = [i for i in range(pts.shape[1]) if i != axis]
    y = pts[:, axis]
    f = [y, y**3] + [y*pts[:, i] for i in o] + [y*pts[:, i]*pts[:, j] for i in o for j in o]
    scale = (w*np.abs(y)).sum() + 1e-300
    return all(abs((w*g).sum()) < 2e-3*scale for g in f)


def frontal(body, direction):
    """area of the shadow in the direction of the flow; per unit depth in the plane"""
    d = np.asarray(direction, float)
    if isinstance(body, np.ndarray):
        s = body @ np.array([-d[1], d[0]])
        return np.ptp(s)
    d = d/np.linalg.norm(d)
    a = np.array([0, 1., 0]) if abs(d[1]) < .9 else np.array([1., 0, 0])
    a -= (a @ d)*d
    a /= np.linalg.norm(a)
    b = np.cross(d, a)
    t = triangles(body)
    p = np.stack([t @ a, t @ b], -1)
    lo = p.reshape(-1, 2).min(0)
    h = np.ptp(p.reshape(-1, 2), axis=0).max()/600
    q = (p - lo)/h
    n = np.ceil(q.reshape(-1, 2).max(0)).astype(int) + 1
    im = np.zeros(n, bool)
    for r in q:
        i0, j0 = np.floor(r.min(0)).astype(int)
        i1, j1 = np.ceil(r.max(0)).astype(int) + 1
        x, y = np.meshgrid(np.arange(i0, i1) + .5, np.arange(j0, j1) + .5, indexing='ij')
        e = [(r[(k + 1) % 3, 0] - r[k, 0])*(y - r[k, 1]) - (r[(k + 1) % 3, 1] - r[k, 1])*(x - r[k, 0]) for k in range(3)]
        w = ((e[0] >= 0) & (e[1] >= 0) & (e[2] >= 0)) | ((e[0] <= 0) & (e[1] <= 0) & (e[2] <= 0))
        u, v = r[1] - r[0], r[2] - r[0]
        if abs(u[0]*v[1] - u[1]*v[0]) > 1e-9:
            im[i0:i1, j0:j1] |= w[:im.shape[0] - i0, :im.shape[1] - j0]
    return im.sum()*h*h
