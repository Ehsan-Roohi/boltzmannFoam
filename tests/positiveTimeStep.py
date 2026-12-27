#!/usr/bin/env python3
"""
boltzmannFoam, test of solution { positiveTimeStep yes; }

    positiveTimeStep.py [folder]

Gases on a line of 12 cells with time steps in which the step without the option makes f negative
or stops, although each pass of the implicit scheme is positive. b = dt nu, l the Courant number:

    emptying   a dense cell in a fast stream runs empty. More leaves than the cell has once
               l b > 1 + b; here l = 4, b = 4. No f >= 0 has the density that is left
    ripple     uniform gas in a fast stream, its density up and down by 0.1 % from cell to cell.
               For a cold stream the ripple is multiplied by (1 + b)^2/(1 + b + 2 l) - b in a
               step, and grows once l (b - 1) > 1 + b; here l = b = 4, the factor is -2.1
    beams      streams of 2500 m/s against each other
    blast      a cell at 5000 K in gas of 300 K
    release    gas next to a hundred-thousandth of its density, second-order scheme
    walls      gas at 3000 K between walls at 300 and 600 K

Without the option each has to fail, or else it shows nothing. With it f >= 0 at every node after
every step, mass, momentum and energy of the closed box stay what they are (between walls the
mass), and the ripple is damped. The last lines take short steps, in which nothing becomes
negative: the option must not change them.
"""
import array, csv, glob, math, os, re, struct, subprocess, sys, tempfile
from pathlib import Path

R, MASS = 1.380649e-23/6.63e-26, 6.63e-26
HEAD = 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n'


def write(path, cls, body):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as f: f.write(HEAD % (cls, os.path.basename(path)) + body)


def run(command, c, *more):
    with open('%s/log.%s' % (c, command), 'w') as log:
        return subprocess.run([command, *more], cwd=c, stdout=log, stderr=subprocess.STDOUT).returncode


def make(c, gas, model, dt, steps, solution='', omega=.81, walls=None, h=1.25e-4, grid=''):
    """a line of cells with gas = [(n, u, T), ...], in a ring or between two walls = (T0, T1)"""
    os.makedirs(c, exist_ok=False)
    n, L = len(gas), h*len(gas)
    ends = ('left { type wall; faces ((0 4 7 3)); } right { type wall; faces ((1 2 6 5)); }' if walls else
            'left { type cyclic; neighbourPatch right; faces ((0 4 7 3)); } right { type cyclic; neighbourPatch left; faces ((1 2 6 5)); }')
    write(c + '/system/blockMeshDict', 'dictionary', '''scale 1;
vertices ((0 0 0) (%g 0 0) (%g %g 0) (0 %g 0) (0 0 %g) (%g 0 %g) (%g %g %g) (0 %g %g));
blocks (hex (0 1 2 3 4 5 6 7) (%d 1 1) simpleGrading (1 1 1)); edges ();
boundary ( %s sides { type empty; faces ((0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7)); } );
''' % (L, L, h, h, h, L, h, L, h, h, h, h, n, ends))
    write(c + '/system/controlDict', 'dictionary', '''application boltzmannFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime %.12g; deltaT %.12g;
writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 14; timePrecision 12; runTimeModifiable false;
''' % (steps*dt*(1 + 1e-9), dt))
    write(c + '/system/fvSchemes', 'dictionary', ''.join('%s { default none; }\n' % a for a in
          ('ddtSchemes', 'gradSchemes', 'divSchemes', 'laplacianSchemes', 'snGradSchemes')) + 'interpolationSchemes { default linear; }\n')
    write(c + '/system/fvSolution', 'dictionary', 'solvers {}\n')
    write(c + '/system/decomposeParDict', 'dictionary', 'numberOfSubdomains 2; method simple; simpleCoeffs { n (2 1 1); delta 0.001; }\n')
    write(c + '/system/boltzmannInitialiseDict', 'dictionary', 'numberDensities { gas %g; } velocity (0 0 0); temperature 300;\n' % gas[0][0])
    def patches(value):
        end = [('type fixedValue; value uniform %s;' % v if walls else 'type cyclic;') for v in value]
        return 'boundaryField { left { %s } right { %s } sides { type empty; } }\n' % tuple(end)
    write(c + '/0/boundaryT', 'volScalarField', 'dimensions [0 0 0 1 0 0 0];\ninternalField uniform 300;\n' + patches(walls or (0, 0)))
    write(c + '/0/boundaryU', 'volVectorField', 'dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\n' + patches(['(0 0 0)']*2))
    write(c + '/constant/boltzmannProperties', 'dictionary', '''%s
WallInteractionModel MaxwellianThermal; InflowBoundaryModel NoInflow;
BinaryCollisionModel %s; %sCoeffs { Tref 300; }
typeIdList (gas);
moleculeProperties { gas { mass 6.63e-26; diameter 4e-10; internalDegreesOfFreedom 0; omega %g; } }
solution { steady no; writeParcels yes; %s }
''' % (grid, model, model, omega, solution))
    if run('blockMesh', c) or run('boltzmannInitialise', c): sys.exit('no start for ' + c)
    def field(name, cls, dim, kind, rows):
        p = c + '/0/' + name
        tail = Path(p).read_text()
        tail = tail[tail.index('boundaryField'):]
        write(p, cls, 'dimensions %s;\ninternalField nonuniform List<%s> %d\n(\n%s\n);\n' % (dim, kind, n, '\n'.join(rows)) + tail)
    field('rhoN', 'volScalarField', '[0 -3 0 0 0 0 0]', 'scalar', ['%.14g' % a for a, u, T in gas])
    field('rhoM', 'volScalarField', '[1 -3 0 0 0 0 0]', 'scalar', ['%.14g' % (a*MASS) for a, u, T in gas])
    field('momentum', 'volVectorField', '[1 -2 -1 0 0 0 0]', 'vector', ['(%.14g 0 0)' % (a*MASS*u) for a, u, T in gas])
    field('linearKE', 'volScalarField', '[1 -1 -2 0 0 0 0]', 'scalar', ['%.14g' % (.5*a*MASS*(u*u + 3*R*T)) for a, u, T in gas])


def fields(c, time, name):
    s = (Path(c) / time / name).read_text()
    s = s[s.index('internalField') + 13:s.index('boundaryField')]
    if 'nonuniform' in s: s = s[s.index('('):]
    return [float(x) for x in re.findall(r'[-+]?\d[\d.]*(?:e[-+]?\d+)?', s)]


def solve(c, ranks=1):
    if ranks == 1: return run('boltzmannFoam', c)
    root = ['--allow-run-as-root'] if os.geteuid() == 0 else []
    return (run('decomposePar', c) or run('mpirun', c, *root, '--oversubscribe', '-np', str(ranks), 'boltzmannFoam', '-parallel')
            or run('reconstructPar', c, '-noLagrangian'))


def negative(path):
    """largest negative part of f in a cell, over the sum of f in this cell"""
    low = 0.
    with open(path, 'rb') as g:
        size, cells, nodes = struct.unpack('3i', g.read(12)); g.read(16)
        for _ in range(cells):
            f = array.array('d' if size == 8 else 'f'); f.fromfile(g, nodes)
            if not all(map(math.isfinite, f)) or math.fsum(f) <= 0:
                return math.inf
            low = max(low, -math.fsum(x for x in f if x < 0)/abs(math.fsum(f)))
    return low


def result(c, start, walls=None):
    """steps done, largest negative part of f in a cell, change of the sums over the box, log lines"""
    times = sorted((t for t in os.listdir(c) if re.fullmatch(r'[\d.]+(e-?\d+)?', t) and t != '0'), key=float)
    low, change = 0., 0.
    n, rho = len(start), math.fsum(a*MASS for a, u, T in start)
    e = math.fsum(.5*a*MASS*(u*u + 3*R*T) for a, u, T in start)
    unit = [rho] + [math.sqrt(2*rho*e)]*3 + [e]
    def total(t):
        mom = fields(c, t, 'momentum')
        v = [math.fsum(fields(c, t, 'rhoM'))] + [math.fsum(mom[j::3]) for j in range(3)] + [math.fsum(fields(c, t, 'linearKE'))]
        if not all(map(math.isfinite, v)):
            raise ValueError('nonfinite totals at ' + t)
        return v
    prescribed = total('0')
    realized = None
    audit = c + '/postProcessing/boltzmannFoam/initialMoments.csv'
    if os.path.isfile(audit):
        with open(audit) as f:
            row, = [r for r in csv.DictReader(f) if r['stage'] == 'realized']
        # reportInitialMoments normalizes momentum by total mass times
        # sqrt(mass-weighted mean RT). All cells have the same volume here.
        q = math.sqrt(rho*math.fsum(a*MASS*R*T for a, u, T in start))
        names = ['boxMass', 'boxMomentumX', 'boxMomentumY', 'boxMomentumZ', 'boxEnergy']
        realized = [a + z*float(row[k]) for a,z,k in zip(prescribed, [rho,q,q,q,e], names)]
        if not all(map(math.isfinite, realized)):
            raise ValueError('nonfinite initial moments')
    def defect(x,y):
        a = [abs(xi-yi)/s for xi,yi,s in zip(x,y,unit)]
        return a[0] if walls else max(a)
    first = None
    from_start = 0.
    for t in times:
        low = max(low, negative('%s/%s/lagrangian/boltzmann/f' % (c, t)))
        now = total(t)
        first = first or now
        change = max(change, defect(now, first))
        if realized is not None:
            from_start = max(from_start, defect(now, realized))
    if realized is not None and first is not None:
        with open(c + '/totals.csv', 'w', newline='') as fp:
            w = csv.writer(fp)
            w.writerow(['initial_vs_input','step1_vs_initial','max_vs_initial','max_vs_step1'])
            w.writerow([defect(realized,prescribed),defect(first,realized),from_start,change])
    log = (Path(c) / 'log.boltzmannFoam').read_text()
    passes = [int(a) for a in re.findall(r'Positive time step\s*= (\d+) passes', log)]
    return len(times), low, change, passes, (from_start if realized is not None else math.inf)



def frequency(n, T, omega=.81):
    """loss frequency of the relaxation models, p/mu"""
    k = 1.380649e-23
    mu = 15*math.sqrt(math.pi*MASS*k*300)/(2*math.pi*16e-20*(5 - 2*omega)*(7 - 2*omega))*(T/300)**omega
    return n*k*T/mu


def main():
    parent = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else 'positiveTimeStep')
    os.makedirs(parent, exist_ok=True)
    work = tempfile.mkdtemp(prefix='run-', dir=parent)
    print('Fresh test directory', work)
    N, h, n, bad = 12, 1.25e-4, 1e23, False

    dt = 4*h/2500                                       # l = 4 with the stream
    dense = 4/dt/frequency(1, 300)                      # b = 4
    far = lambda u, T, courant: courant*h/(u + 6*math.sqrt(R*T))
    wave = [2500*math.cos(2*math.pi*(i + .5)/N) for i in range(N)]
    cases = [('emptying', [(dense*(1 if i == 3 else 1e-3), 2500, 300) for i in range(N)], 'BGK', dt, 6, {}),
             ('ripple', [(dense*(1 + 1e-3*(-1)**i), 2500, 300) for i in range(N)], 'BGK', dt, 12, {}),
             ('beams', [(n, u, 300) for u in wave], 'Shakhov', far(2500, 300, 40), 6, {}),
             ('beams, hard spheres', [(n, u, 300) for u in wave], 'HardSphere', far(2500, 300, 10), 2, dict(omega=.5)),
             ('blast', [(n, 0, 5000 if i == 5 else 300) for i in range(N)], 'Shakhov', far(0, 5000, 40), 6, {}),
             ('release', [(n if i < 6 else n*1e-5, 0, 300) for i in range(N)], 'EllipsoidalBGK', far(0, 300, 20), 6, dict(solution='scheme vanAlbada;')),
             ('walls', [(n, 0, 3000)]*N, 'Shakhov', far(0, 3000, 40), 8, dict(walls=(300, 600)))]
    ripple = lambda c, t: abs(math.fsum(a*(-1)**i for i, a in enumerate(fields(c, t, 'rhoM'))))

    print('                       without: steps  negative part | with: steps  negative part   change of sums  passes')
    for name, gas, model, dt, steps, more in cases:
        row = []
        for on in (False, True):
            c = '%s/%s_%s' % (work, re.sub(r'\W+', '_', name), 'new' if on else 'old')
            extra = dict(more, solution=more.get('solution', '') + (' positiveTimeStep yes; initialMoments { mode audit; }' if on else ''))
            make(c, gas, model, dt, steps, **extra)
            code = solve(c)
            row.append(result(c, gas, more.get('walls')))
        old, new = row
        def element_size(path):
            with open(path, 'rb') as stream:
                return struct.unpack('i', stream.read(4))[0]
        single = any(element_size(p) == 4 for p in glob.glob(c + '/*/lagrangian/boltzmann/f'))
        limit = 1e-5 if single else 1e-9
        fails = old[0] < steps or old[1] > 1e-3
        ok = (code == 0 and new[0] == steps and len(new[3]) == steps
              and new[1] <= (1e-7 if single else 1e-15) and new[2] < limit
              and new[4] < limit and max(new[3] or [999]) < 100)
        print('    maximum change from realized t=0 (walls use mass only) %.3e' % new[4])
        if name == 'ripple':
            t = sorted((t for t in os.listdir(c) if re.fullmatch(r'[\d.]+(e-?\d+)?', t) and t != '0'), key=float)
            ok = ok and bool(t) and ripple(c, t[-1]) < 1e-2*ripple(c, '0')
        print('%-22s %9d/%-2d %12.1e   | %9d/%-2d %12.1e %14.1e %8d   %s' % (name, old[0], steps, old[1], new[0], steps, *new[1:3], max(new[3] or [999]),
              'ok' if ok and fails else 'WRONG' if not ok else 'WRONG, shows nothing'), flush=True)
        bad |= not (ok and fails)

    # The same on two ranks: densities and energies as on one
    c = work + '/two_ranks'
    make(c, *cases[4][1:5], 'positiveTimeStep yes;')
    if solve(c, 2): print('two ranks: WRONG, no result'); bad = True
    else:
        one, off, low = work + '/blast_new', 0., 0.
        t = max((t for t in os.listdir(one) if re.fullmatch(r'[\d.]+(e-?\d+)?', t)), key=float)
        for name in ('rhoM', 'linearKE'):
            x, y = fields(one, t, name), fields(c, t, name)
            off = max(off, max(abs(a - b) for a, b in zip(x, y))/max(x))
        for path in glob.glob(c + '/processor*/*/lagrangian/boltzmann/f'): low = max(low, negative(path))
        ok = off < (1e-4 if single else 1e-7) and low == 0
        print('blast on two ranks: fields differ by %.1e, negative part %.1e   %s' % (off, low, 'ok' if ok else 'WRONG'))
        bad |= not ok

    # Short steps, upwind, between walls: the same numbers with and without
    gas = [(n*(1 + .2*math.sin(2*math.pi*(i + .5)/N)), 0, 400) for i in range(N)]
    out = []
    for on in (False, True):
        c = work + '/short_' + ('new' if on else 'old')
        make(c, gas, 'Shakhov', far(0, 400, .5), 10, 'positiveTimeStep yes;' if on else '', walls=(300, 600))
        solve(c)
        t = max((t for t in os.listdir(c) if re.fullmatch(r'[\d.]+(e-?\d+)?', t)), key=float)
        out.append((Path(c) / t / 'lagrangian/boltzmann/f').read_bytes())
    print('short steps, f with and without the option: %s' % ('identical' if out[0] == out[1] else 'WRONG, different'))
    bad |= out[0] != out[1]
    sys.exit(bad)


if __name__ == '__main__':
    main()
