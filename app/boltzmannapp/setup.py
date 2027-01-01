"""From a body and the state of the gas to a complete case of boltzmannFoam."""
import math
import os
import re

import numpy as np

from . import shapes

KB = 1.380649e-23

# mass [kg]; diameter [m] and exponent of the viscosity as variable hard spheres at 273 K, after
# G. A. Bird, Molecular Gas Dynamics and the Direct Simulation of Gas Flows, 1994, appendix A
GAS = {
    'Ar': (6.63e-26, 4.17e-10, .81), 'He': (6.65e-27, 2.33e-10, .66), 'Ne': (3.35e-26, 2.77e-10, .66),
    'Kr': (1.39e-25, 4.76e-10, .80), 'Xe': (2.18e-25, 5.74e-10, .85),
    'N2': (4.65e-26, 4.17e-10, .74), 'air': (4.81e-26, 4.19e-10, .77)}
MONATOMIC = ('Ar', 'He', 'Ne', 'Kr', 'Xe')

METHODS = {
    'HardSphere': 'full Boltzmann integral for hard spheres, fast spectral method',
    'VariableHardSphere': 'the same with the viscosity law of the gas, or that of --omega',
    'VariableSoftSphere': 'variable soft spheres with angle-dependent scattering (VSS)',
    'GeneralizedSoftSphere': 'nonpolar Fan generalized soft spheres (GSS)',
    'LennardJones': 'classical Lennard-Jones 12-6 scattering with a finite impact cutoff',
    'CarlemanHardSphere': 'full Boltzmann integral, discrete velocities',
    'Shakhov': 'relaxation model with the right heat conduction',
    'EllipsoidalBGK': 'relaxation model with the right heat conduction',
    'BGK': 'simplest relaxation model',
    'NoBinaryCollision': 'no collisions, free-molecular flow'}
PAIR = ('GeneralizedSoftSphere', 'LennardJones')
FULL = ('HardSphere', 'VariableHardSphere', 'VariableSoftSphere', 'CarlemanHardSphere') + PAIR

# Keys are the exact names accepted by solution.scheme in boltzmannProperties.
HS_MODES = ('standard', 'standard-unsplit', 'direct', 'direct-unsplit')
SCHEMES = {
    'vanAlbada': 'Second order (van Albada)',
    'upwind': 'First order (upwind)',
    'vanLeer': 'Second order (van Leer)',
    'limitedLinear': 'Limited linear',
    'linearUpwind': 'Linear upwind',
}
EXTENDED = {
    'eno2': 'ENO2',
    'minmod': 'MUSCL minmod',
    'superbee': 'MUSCL superbee',
    'MC': 'MUSCL MC',
    'THINCBVD': 'MUSCL THINC-BVD',
    'CWENO3': 'CWENO3',
    'CWENO5': 'CWENO5',
    'WENO3JS': 'WENO3-JS',
    'WENO3Z': 'WENO3-Z',
    'WENO5JS': 'WENO5-JS',
    'WENO5Z': 'WENO5-Z',
    'WENO7JS': 'WENO7-JS',
    'TENO3': 'TENO3',
    'TENO5': 'TENO5',
    'TENO6': 'TENO6',
    'TENO7': 'TENO7',
}
SCHEMES.update(EXTENDED)


def scheme_name(value):
    """Accept WENO5-Z and weno5z, keeping the dictionary spelling canonical."""
    lookup = {key.lower(): key for key in SCHEMES}
    if not isinstance(value, str):
        raise ValueError('Expected a spatial transport scheme')
    key = value.lower().replace('-', '')
    if key not in lookup:
        raise ValueError('scheme must be one of ' + ', '.join(SCHEMES))
    return lookup[key]

QUALITY = {
    # cells over the thickness and at most over the length of the body (space, plane);
    # radius and spacing of the velocity nodes in thermal speeds; tolerance;
    # thin cells at a cold wall in space and in the plane, where they cost little: at most so many layers, how much
    # they grow from one to the next, thickness of the last in parts of a cell. With a growth of 1.6 the heat flux
    # to a cylinder stays 3 % too high however small the other cells are, with 1.3 a few tenths of a per cent
    'fast':   dict(cells=(12, 60, 20, 120), radius=4.2, spacing=.95, tol=2e-2, rule=26, eq=1e-3, far=5, between=2, lam=2., layers=((3, 1.6, .45), (6, 1.6, .45)), room=4., steady=1e-3, budget=(12000, 5000)),
    'normal': dict(cells=(20, 90, 34, 200), radius=4.5, spacing=.80, tol=1e-2, rule=26, eq=1e-3, far=9, between=2, lam=1.3, layers=((4, 1.6, .45), (23, 1.3, .45)), room=5., steady=5e-4, budget=(30000, 14000)),
    'fine':   dict(cells=(32, 130, 56, 340), radius=4.9, spacing=.67, tol=5e-3, rule=50, eq=1e-4, far=16, between=3, lam=.9, layers=((5, 1.6, .45), (25, 1.3, .45)), room=6., steady=2e-4, budget=(100000, 40000))}

DEFAULTS = dict(shape='sphere', length=1., lref=None, gas='Ar', mach=5., speed=None, temperature=200., wall=300.,
                kn=.2, density=None, alpha=0., method='HardSphere', quality='fast', scheme='vanAlbada', accommodation=1.,
                symmetry='auto', steps=300, omega=None, tref=None, diameter=None, start=None,
                scattering_alpha=None, epsilon_over_k=None, b_max_sigma=None,
                refine=None, velocities=None, still=None, conservative=False, positive=False, refresh_stalled=False,
                initial_moments='off', limited_fluxes=False, keep_fluxes=False,
                hs_mode='standard', tolerance=None)


def header(name, cls='dictionary'):
    return ('FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       %s;\n    object      %s;\n}\n'
            '// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //\n\n' % (cls, name))


def num(x):
    return '%.8g' % x


def vec(v):
    return '(%s)' % ' '.join(num(x) for x in v)


class Problem:
    """all numbers of a run"""

    def __init__(self, **k):
        p = dict(DEFAULTS)
        for a, b in k.items():
            if a not in p:
                raise ValueError('unknown entry "%s"' % a)
            if b is not None:
                p[a] = b
        self.input = p
        if p['hs_mode'] not in HS_MODES:
            raise ValueError('Unknown HardSphere evaluation mode')
        if p['hs_mode'] != 'standard' and p['method'] != 'HardSphere':
            raise ValueError('--hs-mode requires HardSphere')
        if p['hs_mode'].startswith('direct') and p['refresh_stalled']:
            raise ValueError('Direct evaluation already refreshes every cell. Omit --refresh-stalled.')
        for key in ('tolerance', 'velocities'):
            if p[key] is not None:
                value = float(p[key])
                if not math.isfinite(value) or value <= 0:
                    raise ValueError('%s must be finite and positive' % key)
                p[key] = value
        if p['tolerance'] is not None and p['tolerance'] >= 1:
            raise ValueError('tolerance must be below 1')
        if p['initial_moments'] not in ('off', 'audit', 'match'):
            raise ValueError('initial_moments must be off, audit or match')
        if p['keep_fluxes'] and p['method'] != 'Shakhov':
            raise ValueError('--keep-fluxes requires --method Shakhov')
        for a in ('gas',):
            if p[a] not in GAS:
                raise ValueError('gas "%s" is not one of %s' % (p[a], ', '.join(GAS)))
        if p['method'] not in METHODS:
            raise ValueError('method "%s" is not one of %s' % (p['method'], ', '.join(METHODS)))
        if p['quality'] not in QUALITY:
            raise ValueError('quality is fast, normal or fine')
        p['scheme'] = scheme_name(p['scheme'])
        if p['scheme'] in EXTENDED and p['limited_fluxes']:
            raise ValueError('Extended transport needs corrected one-sided fluxes. Omit --limited-fluxes.')
        self.Q = dict(QUALITY[p['quality']])
        if p['still']:                          # loads that have to stand still within a smaller share
            k = min(1., float(p['still'])/self.Q['steady'])
            self.Q['steady'] *= k
            self.Q['tol'] *= k
        # factors by which cells are smaller, and velocity nodes closer, than those of the quality
        self.refine, self.dense = float(p['refine'] or 1), float(p['velocities'] or 1)
        self.dim, body = shapes.get(str(p['shape']))
        self.name = re.sub(r'\W+', '_', os.path.splitext(os.path.basename(str(p['shape'])))[0]) or 'body'

        # size and place of the body
        x = body if self.dim == 2 else shapes.triangles(body).reshape(-1, 3)
        lo, hi = x.min(0), x.max(0)
        L = (hi - lo).max()
        self.scale = p['length']/L if p['length'] else 1.
        shift = -(lo + hi)/2
        shift[0] = -lo[0]
        move = lambda q: (q + shift)*self.scale
        self.body = move(body) if self.dim == 2 else [(n, move(t)) for n, t in body]
        self.lo, self.hi = move(lo), move(hi)
        self.L = (self.hi - self.lo).max()
        self.lref = p['lref'] or self.L
        self.thick = shapes.thickness(self.body)
        self.skin = shapes.skin(self.body)
        self.open = 0 if self.dim == 2 else shapes.open_edges(self.body)

        # gas; with an exponent omega other than 0.5 the viscosity of variable hard spheres,
        # whose diameter belongs to the temperature tref
        self.m, self.d, w = GAS[p['gas']]
        method = p['method']
        for key in ('diameter', 'omega', 'tref', 'scattering_alpha', 'epsilon_over_k', 'b_max_sigma'):
            if p[key] is not None:
                p[key] = float(p[key])
                if not (math.isfinite(p[key]) and p[key] > 0):
                    raise ValueError(key + ' must be finite and positive')
        if method in PAIR:
            if p['omega'] is not None or p['tref'] is not None:
                raise ValueError('For pair potentials specify sigma and epsilon/k in place of omega and Tref')
            if p['gas'] == 'Ar':
                p['diameter'] = p['diameter'] or 3.405e-10
                p['epsilon_over_k'] = p['epsilon_over_k'] or 119.8
            if not p['diameter'] or not p['epsilon_over_k']:
                raise ValueError('Supply --diameter (sigma in m) and --epsilon-over-k (K) for this gas')
        elif p['epsilon_over_k'] is not None:
            raise ValueError('epsilon/k belongs to GSS and Lennard-Jones only')
        if method == 'LennardJones':
            p['b_max_sigma'] = p['b_max_sigma'] or 3.5
            if not 1 <= p['b_max_sigma'] <= 20:
                raise ValueError('b_max_sigma must be between 1 and 20')
        elif p['b_max_sigma'] is not None:
            raise ValueError('b_max_sigma belongs to Lennard-Jones only')
        if method in ('VariableSoftSphere', 'GeneralizedSoftSphere'):
            p['scattering_alpha'] = p['scattering_alpha'] or (1.4 if method == 'VariableSoftSphere' else 1.5)
        if p['scattering_alpha'] is not None:
            if method not in ('VariableSoftSphere', 'GeneralizedSoftSphere', 'Shakhov', 'EllipsoidalBGK', 'BGK'):
                raise ValueError('This method has no scattering_alpha')
            if not 1 <= p['scattering_alpha'] <= 2:
                raise ValueError('scattering_alpha must be between 1 and 2')
        self.d = p['diameter'] or self.d
        self.omega = p['omega'] or (w if method in ('VariableHardSphere', 'VariableSoftSphere') else .5)
        self.Tref = float(p['tref'] or 273.)
        if not .5 <= self.omega <= 1:
            raise ValueError('the exponent omega of the viscosity lies between 0.5 (hard spheres) and 1 (Maxwell molecules)')
        if self.omega != .5 and p['method'] in ('HardSphere', 'CarlemanHardSphere'):
            raise ValueError('%s is the collision integral of hard spheres, omega 0.5. For another viscosity take VariableHardSphere, or a relaxation model such as Shakhov' % p['method'])
        self.R = KB/self.m
        self.T, self.Tw = float(p['temperature']), float(p['wall'])
        self.a = math.sqrt(5/3*self.R*self.T)
        self.U = float(p['speed']) if p['speed'] else p['mach']*self.a
        self.M = self.U/self.a
        if self.U <= 0:
            raise ValueError('the free stream needs a speed')
        # For GSS and LJ report the nominal Kn based on pi*sigma**2.
        sig = math.sqrt(2)*math.pi*self.d**2*(self.Tref/self.T)**(self.omega - .5)
        self.n = p['density']/self.m if p['density'] else 1/(sig*p['kn']*self.lref)
        self.rho = self.n*self.m
        self.lam = 1/(sig*self.n)
        self.kn = self.lam/self.lref
        self.T0 = self.T*(1 + self.M**2/3)
        al = math.radians(p['alpha'])
        self.dirn = np.array([math.cos(al), math.sin(al), 0]) if self.dim == 2 else np.array([math.cos(al), 0, math.sin(al)])
        self.lift = np.array([-math.sin(al), math.cos(al), 0]) if self.dim == 2 else np.array([-math.sin(al), 0, math.cos(al)])

        # symmetry planes: y = 0 (and z = 0) through the middle of the body
        want = p['symmetry']
        cut = []
        for ax, nm in ((1, 'y'), (2, 'z')):
            if ax >= self.dim or abs(self.dirn[ax]) > 1e-9:
                continue
            ok = shapes.symmetric(self.body, ax)
            if want == 'auto' and ok or want not in ('auto', 'none') and nm in want:
                cut.append(ax)
        self.cut = cut
        self.part = .5**len(cut)
        self.area = shapes.frontal(self.body, self.dirn[:self.dim])
        self.finer = 0          # steps by which the background mesh is made finer
        self.sharp = 2 if self.dim == 2 else 1      # halvings of the cells at sharp leading edges
        self.wide = 1.          # factor on the cells to stay within the budget
        self._mesh()
        while self.guess() > self.Q['budget'][3 - self.dim]*self.refine**self.dim and self.wide < 4:
            self.wide *= 1.08
            self._mesh()
        self._velocities()

    # mesh ---------------------------------------------------------------------

    def _mesh(self):
        i = 0 if self.dim == 3 else 2
        n, most = self.Q['cells'][i:i + 2]
        h = max(self.thick/n, self.L/most)*self.wide/self.refine
        # diameter of the circle, or height in the plane, with the area of the shadow
        D = max(self.area if self.dim == 2 else math.sqrt(4*self.area/math.pi), .05*self.L)
        self.D = D
        lam, M = self.lam, self.M
        if M > 1.2:
            blunt = .143*math.exp(3.24/M**2) if self.dim == 3 else .386*math.exp(min(4.67/M**2, 2))
            off = .65*D*blunt
            up = min(2*off + .3*D + 10*lam, self.Q['room']*D)
            side = min(1.5*off + .5*D + 10*lam, self.Q['room']*D) + .15*self.L
            down = min((.7 if M > 4 else 1.5)*D + 3*lam, 3*D)
            coarse = min(self.Q['lam']*lam, D/2.5)/self.refine
        else:
            up = side = self.Q['far']*D
            down = 1.3*up
            coarse = .45*D/self.refine
        k = int(min(max(round(math.log2(max(coarse, h)/h)), 0), 6)) - self.finer
        k = max(k, 1 if M > 1.2 and self.input['quality'] == 'fast' else 0)
        self.h, self.h0, self.level = h, h*2**k, k
        lo, hi = [], []
        for ax in range(self.dim):
            a = self.lo[ax] - (up if ax == 0 else side)
            b = self.hi[ax] + (down if ax == 0 else side)
            if ax in self.cut:
                a = 0.
                b = self.h0*max(2, math.ceil(b/self.h0 - .2))
            else:
                m = max(3, math.ceil((b - a)/self.h0 - .2))
                c = (a + b)/2
                a, b = c - m*self.h0/2, c + m*self.h0/2
            lo.append(a)
            hi.append(b)
        if self.dim == 2:
            lo.append(0.)
            hi.append(self.h0)
        self.box = np.array([lo, hi])
        self.nbox = np.maximum(np.round((self.box[1] - self.box[0])/self.h0).astype(int), 1)
        # mean free path of the gas that is pressed against the cold wall
        q = .92*self.rho*self.U**2/(self.n*KB*self.Tw) if M > 1 else self.T/self.Tw
        self.lamw = lam/max(1, q)
        # thin layers of cells along the wall where the gas in front of it is dense and cold
        n = 0
        most, grow, last = self.Q['layers'][self.dim == 2]
        if M > 1.2 and h > 2*self.lamw and self.input['method'] != 'NoBinaryCollision':
            if self.dim == 2 and shapes.shoulder(self.body, self.dirn[:2]):
                # with cells more than 155 times as long as thin the one at the corner does not come to rest
                most = min(most, int(1 + math.log(155*last)/math.log(grow)))
            n = int(min(max(math.ceil(1 + math.log(last*h/(2*self.lamw))/math.log(grow)), 2), most))
        self.layers, self.grow, self.last = n, grow, last
        self.first = last*h/grow**(n - 1) if n else h       # height of the first cell

    def guess(self):
        """number of cells before there is a mesh"""
        n = float(np.prod(self.nbox))
        h1 = self.h*2 if self.level > 1 else self.h
        d = .35*self.D
        if self.dim == 3:
            A = self.skin*self.part
            n += (4 + self.layers)*A/self.h**2 + (A*d + 2*d**3*self.part)/h1**3*(self.level > 0)
        else:
            A = self.skin*self.part
            n += (6 + self.layers)*A/self.h + (A*d + 3*d**2*self.part)/h1**2*(self.level > 0)
        return int(n)

    # velocities ----------------------------------------------------------------

    def _velocities(self):
        c = lambda T: math.sqrt(self.R*T)
        hot = c(max(self.T0, self.Tw))
        iso = 1/(1 + self.M**2/2)               # 1 in a slow flow, 0 in a hypersonic one
        self.centre = self.U/8*self.dirn
        r = (self.Q['radius'] + 1.*iso)*hot
        r = max(r, self.U*7/8 + 3.6*c(self.T))
        r *= 1 + .15*min(self.dense - 1, 1)
        self.radius = r
        cold = c(min(self.Tw, self.T) if self.M < 1.5 else self.Tw)
        self.spacing = min((self.Q['spacing'] - .15*iso)*cold, r/6)
        if self.M >= 1.5:
            # nodes further apart than two thermal speeds of the free stream do not hold its
            # temperature: too many molecules drift sideways to the wall (streams of a few
            # kelvin, as in hypersonic wind tunnels)
            self.spacing = min(self.spacing, 2*c(self.T))
        if self.input['method'] in PAIR:
            # Near-forward LJ gain and loss nearly cancel. Resolve even the
            # colder of the two reference Maxwellians before refinement.
            limit = .50 if self.input['method'] == 'LennardJones' else .625
            self.spacing = min(self.spacing, limit*c(min(self.T, self.Tw)))
        self.spacing /= self.dense
        self.nodes = int(4*math.pi/3*(r/self.spacing)**3*(.5 if self.dim == 2 else 1))
        if self.input['method'] == 'CarlemanHardSphere':
            s = self.spacing
            shift = s*round(self.U*self.dirn[0]/4/s)
            far = max(r, abs(self.U*self.dirn[0] - shift) + 3*c(self.T), abs(self.U*self.lift[0]) + 3*c(self.T))
            n = 2*math.ceil(.9*far/s)
            self.lattice = (n, s, shift)
            self.nodes = n**3
            if n > 65:
                raise ValueError('the Carleman kernel would need %d^3 velocity nodes; use HardSphere' % n)

    def cost(self, cells, cores=1):
        """rough time [s] and memory [GB]"""
        u = cells*self.nodes/1e6
        w = {'HardSphere': 35., 'VariableHardSphere': 45., 'CarlemanHardSphere': 45., 'NoBinaryCollision': 2.5}.get(self.input['method'], 8.)
        g = 13e-3 if self.input['method'] in FULL else 6e-3
        method = self.input['method']
        if method in PAIR or method == 'VariableSoftSphere':
            # Approximate table cost per MPI rank, before mirror reduction.
            n = 2*math.ceil(1.75*self.radius/self.spacing + 2)
            terms = 36 if method in PAIR else (1 if self.input['scattering_alpha'] == 1 else 12)
            tables = 16*terms*(self.Q['rule']//2)*n*n*(n//2+1)*cores/1e9
            w = 45.*terms*(2 if method in PAIR else 1)
            return w*u/(cores**.85), g*u + .3*max(1, cores/4) + tables
        return w*u/(cores**.85), g*u + .3*max(1, cores/4)

    # files -----------------------------------------------------------------------

    def _edges(self, case):
        """finer cells along the sharp edges that the stream meets first

        The heat flux of a sharp leading edge changes over a mean free path, and the layers of
        thin cells run out there."""
        if self.M <= 1.2 or not self.sharp:
            return ''
        e = shapes.leading(self.body, self.dirn[:self.dim])
        if self.dim == 2:
            e = [((x, y, -self.h0), (x, y, 2*self.h0)) for x, y in e]
        if not len(e):
            return ''
        pts = [q for s in e for q in s]
        open(os.path.join(case, 'constant/triSurface/leading.eMesh'), 'w').write(
            header('leading.eMesh', 'featureEdgeMesh') + '%d\n(\n%s\n)\n\n%d\n(\n%s\n)\n' % (
                len(pts), '\n'.join(vec(q) for q in pts), len(e), '\n'.join('(%d %d)' % (2*i, 2*i + 1) for i in range(len(e)))))
        k = self.level + self.sharp
        return '{ file "leading.eMesh"; levels ((%s %d)); } ' % (num(4*self.h/2**self.sharp), k)

    def write(self, case):
        for d in ('0', 'system', 'constant/triSurface'):
            os.makedirs(os.path.join(case, d), exist_ok=True)
        def w(f, t):
            with open(os.path.join(case, f), 'w') as stream:
                stream.write(t)
        U = self.U*self.dirn
        three = self.dim == 3
        solids = self.body if three else [('body', shapes.extrude(self.body, -self.h0, 2*self.h0))]
        self.walls = [n for n, _ in solids]
        shapes.write_stl(os.path.join(case, 'constant/triSurface/body.stl'), solids)

        lo, hi = self.box
        v = [(x, y, z) for z in (lo[2], hi[2]) for x, y in ((lo[0], lo[1]), (hi[0], lo[1]), (hi[0], hi[1]), (lo[0], hi[1]))]
        side = {'x0': '(0 4 7 3)', 'x1': '(1 2 6 5)', 'y0': '(0 1 5 4)', 'y1': '(3 7 6 2)', 'z0': '(0 3 2 1)', 'z1': '(4 5 6 7)'}
        B = {'freeStream': ('patch', ['x0', 'x1', 'y1'])}
        B['symmetryY' if 1 in self.cut else 'freeStream'] = ('symmetryPlane', ['y0']) if 1 in self.cut else ('patch', ['x0', 'x1', 'y1', 'y0'])
        if three:
            f = B['freeStream'][1] + ['z1']
            if 2 in self.cut:
                B['symmetryZ'] = ('symmetryPlane', ['z0'])
            else:
                f = f + ['z0']
            B['freeStream'] = ('patch', f)
        else:
            B['back'] = ('patch', ['z0'])
            B['front'] = ('patch', ['z1'])
        w('system/blockMeshDict', header('blockMeshDict') + 'scale   1;\n\nvertices\n(\n%s\n);\n\nblocks\n(\n    hex (0 1 2 3 4 5 6 7) (%d %d %d) simpleGrading (1 1 1)\n);\n\nedges ();\n\nboundary\n(\n%s\n);\n' % (
            '\n'.join('    ' + vec(p) for p in v), *self.nbox,
            '\n'.join('    %s { type %s; faces (%s); }' % (k, t, ' '.join(side[f] for f in s)) for k, (t, s) in B.items())))

        w('system/surfaceFeatureExtractDict', header('surfaceFeatureExtractDict') + 'body.stl\n{\n    extractionMethod    extractFromSurface;\n    extractFromSurfaceCoeffs { includedAngle 150; }\n    writeObj            no;\n}\n')
        k = self.level
        near = self.M > 1.2 and k > 0
        at = self.box[0] + self.h0*np.array([.313, 0, 0])
        at[1] = self.box[1][1] - .371*self.h0
        at[2] = self.box[1][2] - .419*self.h0
        snappy = SNAPPY % dict(
            regions='\n'.join('            %s { name %s; }' % (n, n) for n in self.walls), level=k,
            near='body { mode distance; levels ((%s %d)); }' % (num(.35*self.D), max(k - 1, 1)) if near else '',
            between=self.Q['between'], at=vec(at), edges=self._edges(case), add='true' if self.layers else 'false',
            layers=' '.join('%s { nSurfaceLayers %d; }' % (n, self.layers) for n in self.walls) if self.layers else '')
        change = [('expansionRatio 1.6;', 'expansionRatio %s;' % num(self.grow)),
                  ('finalLayerThickness 0.45;', 'finalLayerThickness %s;' % num(self.last))]
        if self.first < .065*self.h:
            # Many layers have flat cells at the wall. With the usual limits snappyHexMesh takes such layers
            # away at sharp corners and next to narrow faces, and then one more from each face to the next.
            change += [('minDeterminant 0.001;', 'minDeterminant 1e-6;'), ('minTwist 0.02;', 'minTwist 0.001;'),
                       ('minFaceWeight 0.05;', 'minFaceWeight 0.002;'), ('minVolRatio 0.01;', 'minVolRatio 0.001;'),
                       ('maxNonOrtho 65;', 'maxNonOrtho 80;'), ('minTetQuality 1e-30;', 'minTetQuality -1e30;')]
        for usual, other in change:
            if usual not in snappy:
                raise ValueError('the template of snappyHexMeshDict has no "%s"' % usual)
            snappy = snappy.replace(usual, other)
        w('system/snappyHexMeshDict', header('snappyHexMeshDict') + snappy)
        w('system/controlDict', header('controlDict') + CONTROL % int(self.input['steps']))
        w('system/fvSchemes', header('fvSchemes') + ''.join('%s { default %s; }\n' % (a, b) for a, b in (
            ('ddtSchemes', 'none'), ('gradSchemes', 'none'), ('divSchemes', 'none'), ('laplacianSchemes', 'none'),
            ('interpolationSchemes', 'linear'), ('snGradSchemes', 'none'))))
        w('system/fvSolution', header('fvSolution') + 'solvers\n{\n}\n')
        if not three:
            w('system/extrudeMeshDict', header('extrudeMeshDict') + 'constructFrom patch;\nsourceCase ".";\nsourcePatches (back);\nexposedPatchName front;\nflipNormals true;\nextrudeModel linearNormal;\nnLayers 1;\nexpansionRatio 1.0;\nlinearNormalCoeffs { thickness %s; }\nmergeFaces false;\nmergeTol 0;\n' % num(self.h0))
        w('system/boltzmannInitialiseDict', header('boltzmannInitialiseDict') + 'numberDensities\n{\n    gas     %s;\n}\n\ntemperature     %s;\n\nvelocity        %s;\n' % (num(self.n), num(self.T), vec(U)))
        for q, dim, inf, wl in (('T', '[0 0 0 1 0 0 0]', num(self.T), num(self.Tw)), ('U', '[0 1 -1 0 0 0 0]', vec(U), '(0 0 0)')):
            b = ['    freeStream { type fixedValue; value uniform %s; }' % inf]
            b += ['    symmetry%s { type symmetryPlane; }' % 'xYZ'[a] for a in self.cut]
            b += ['    "(back|front)" { type empty; }'] if not three else []
            b += ['    "(%s)" { type fixedValue; value uniform %s; }' % ('|'.join(self.walls), wl)]
            w('0/boundary' + q, header('boundary' + q, 'volScalarField' if q == 'T' else 'volVectorField')
              + 'dimensions      %s;\n\ninternalField   uniform %s;\n\nboundaryField\n{\n%s\n}\n' % (dim, '0' if q == 'T' else '(0 0 0)', '\n'.join(b)))

        I = self.input
        ball = 'type ball; centre %s; radius %s; spacing %s;' % (vec(self.centre), num(self.radius), num(self.spacing))
        coeffs = '%sCoeffs\n{\n%s    angularRule     %d;\n    equilibriumTolerance %s;\n}\n' % (
            *(('VariableHardSphere', '    Tref            %s;\n' % num(self.Tref)) if I['method'] == 'VariableHardSphere' else ('HardSphere', '')), self.Q['rule'], num(self.Q['eq']))
        if I['method'] in PAIR or I['method'] == 'VariableSoftSphere':
            values = [('angularRule', self.Q['rule'])]
            if I['method'] == 'VariableSoftSphere':
                values += [('Tref', self.Tref), ('equilibriumTolerance', self.Q['eq'])]
            for entry, key in [('scatteringAlpha','scattering_alpha'), ('epsilonOverK','epsilon_over_k'), ('bMaxSigma','b_max_sigma')]:
                if I[key] is not None:
                    values.append((entry, I[key]))
            coeffs = I['method']+'Coeffs\n{\n'+''.join('    %s %s;\n'%(k,num(v)) for k,v in values)+'}\n'
        if I['method'] == 'CarlemanHardSphere':
            coeffs += '\nCarlemanHardSphereCoeffs\n{\n    velocityGrid { type lattice; nodes %d; spacing %s; shift %s; }\n}\n' % (self.lattice[0], num(self.lattice[1]), num(self.lattice[2]))
        if I['method'] in ('Shakhov', 'EllipsoidalBGK', 'BGK'):
            keep = '    keepFluxes      yes;\n' if I['keep_fluxes'] else ''
            if I['scattering_alpha'] is not None:
                keep += '    scatteringAlpha %s;\n' % num(I['scattering_alpha'])
            coeffs += '\n%sCoeffs\n{\n    Tref            %s;\n%s}\n' % (I['method'], num(self.Tref), keep)
        if I['limited_fluxes']:
            if I['method'] == 'CarlemanHardSphere':
                # The model-specific lattice takes precedence over the global grid.
                coeffs = coeffs.replace('velocityGrid { type lattice;', 'velocityGrid { oneSidedFluxes limited; type lattice;')
            else:
                ball += ' oneSidedFluxes limited;'
        acc = float(I['accommodation'])
        wall = 'WallInteractionModel            MaxwellianThermal;\n' if acc >= 1 else 'WallInteractionModel            MixedDiffuseSpecular;\n\nMixedDiffuseSpecularCoeffs\n{\n    diffuseFraction %s;\n}\n' % num(acc)
        more = ''.join('    %s;\n' % b for a, b in (('conservative', 'steadyFluxTolerance 1e-4'), ('positive', 'positiveDistribution yes'), ('refresh_stalled', 'refreshStalledCells yes')) if I[a])
        if I['initial_moments'] != 'off':
            more += '    initialMoments { mode %s; }\n' % I['initial_moments']
        tol = self.steady_tolerance
        if I['hs_mode'].startswith('direct'):
            more += '    surrogate       none;\n'
        if I['method'] == 'HardSphere':
            eq = 0 if I['hs_mode'].startswith('direct') else self.Q['eq']
            beam = '    beamLimit       0;\n' if I['hs_mode'].endswith('-unsplit') else ''
            coeffs = ('HardSphereCoeffs\n{\n    angularRule     %d;\n%s'
                      '    equilibriumTolerance %s;\n}\n') % (self.Q['rule'], beam, num(eq))
        w('constant/boltzmannProperties', header('boltzmannProperties') + PROPERTIES % dict(
            title='%s: %s at Mach %.3g, mean free path %.3g m, Knudsen number %.3g' % (self.name, I['gas'], self.M, self.lam, self.kn),
            ball=ball, wall=wall, method=I['method'], scheme=I['scheme'], coeffs=coeffs, n=num(self.n), m=num(self.m), d=num(self.d), omega=num(self.omega), tol=num(tol), sur=num(.25*tol), more=more))
        return self


    @property
    def steady_tolerance(self):
        target = self.input.get('tolerance')
        return target if target is not None else self.Q['tol']*min(1, self.M)


CONTROL = '''application     boltzmannFoam;

startFrom       latestTime;
startTime       0;
stopAt          endTime;
endTime         %d;            // steps at most
deltaT          1;

writeControl    timeStep;
writeInterval   50;
purgeWrite      2;
writeFormat     ascii;
writePrecision  8;
timePrecision   8;
runTimeModifiable yes;
'''

PROPERTIES = '''// %(title)s

velocityGrid { %(ball)s }

%(wall)s
// HardSphere | VariableHardSphere | CarlemanHardSphere | Shakhov | EllipsoidalBGK | BGK |
// NoBinaryCollision
BinaryCollisionModel            %(method)s;

%(coeffs)s
InflowBoundaryModel             FreeStream;

FreeStreamCoeffs
{
    numberDensities { gas %(n)s; }
}

typeIdList                      (gas);

moleculeProperties
{
    gas
    {
        mass                            %(m)s;
        diameter                        %(d)s;
        internalDegreesOfFreedom        0;
        omega                           %(omega)s;
    }
}

solution
{
    steady          yes;
    scheme          %(scheme)s;
    tolerance       %(tol)s;
    fullInterval    6;
    surrogateStart  80;
    surrogateTolerance %(sur)s;
%(more)s}
'''

SNAPPY = '''castellatedMesh true;
snap            true;
addLayers       %(add)s;

geometry
{
    body.stl
    {
        type    triSurfaceMesh;
        name    body;
        regions
        {
%(regions)s
        }
    }
}

castellatedMeshControls
{
    maxLocalCells       10000000;
    maxGlobalCells      20000000;
    minRefinementCells  0;
    maxLoadUnbalance    0.1;
    nCellsBetweenLevels %(between)d;
    features            ( { file "body.eMesh"; level %(level)d; } %(edges)s);
    refinementSurfaces  { body { level (%(level)d %(level)d); patchInfo { type wall; } } }
    resolveFeatureAngle 30;
    refinementRegions   { %(near)s }
    locationInMesh      %(at)s;
    allowFreeStandingZoneFaces true;
}

snapControls
{
    nSmoothPatch        3;
    tolerance           2.0;
    nSolveIter          50;
    nRelaxIter          5;
    nFeatureSnapIter    15;
    implicitFeatureSnap false;
    explicitFeatureSnap true;
    multiRegionFeatureSnap false;
}

addLayersControls
{
    relativeSizes true; layers { %(layers)s } expansionRatio 1.6; finalLayerThickness 0.45; minThickness 0.05; nGrow 0;
    featureAngle 130; nRelaxIter 5; nSmoothSurfaceNormals 1; nSmoothNormals 3; nSmoothThickness 10;
    maxFaceThicknessRatio 0.8; maxThicknessToMedialRatio 0.6; minMedianAxisAngle 90; minMedialAxisAngle 90; nBufferCellsNoExtrude 0; nLayerIter 50;
}

meshQualityControls
{
    maxNonOrtho 65; maxBoundarySkewness 20; maxInternalSkewness 4; maxConcave 80; minVol 1e-30; minTetQuality 1e-30;
    minArea -1; minTwist 0.02; minDeterminant 0.001; minFaceWeight 0.05; minVolRatio 0.01; minTriangleTwist -1;
    nSmoothScale 4; errorReduction 0.75;
}

mergeTolerance 1e-6;
'''
