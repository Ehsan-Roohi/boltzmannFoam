#!/usr/bin/env python3
"""The gas that a run starts with against the gas that its fields ask for (solution/initialMoments).

    tests/initialMoments.py [--work folder] [--suite all|unit|box|restart|parallel|refuse]
                            [--ranks 1,2] [--precision DP|SP]      boltzmannFoam and OpenFOAM in the path

conservation.py looks at changes after the first step and cannot see a start that is wrong. Here
every number is taken against the fields rhoM, momentum and linearKE of time 0.

unit      InitialMoments.H alone: known answers, failures, and 33 Maxwellians on small and
          large balls of velocities against a second fit, written in Python
box       periodic box with a temperature wave of 30 %, radius 4.5, 6 and 7.5 sqrt(R T0), with and
          without collisions, and the moving gas of conservation.py. "off", "audit" and no entry at
          all have to give the same files; "match" has to hold the five totals for 40 steps
restart   a start from a file with fitted f equals the fit of the solver; a gas that is no
          Maxwellian is not touched when a run continues
parallel  the same totals on two ranks; a failure on one rank ends both
refuse    a gas that does not exist on the grid, unknown entries, single precision

The precision of the build is read from a file that it writes; with --precision another one is a failure.
In single precision "match" is refused, and the limits are those of its rounding.

Exit code 1 if a check has failed or could not be run.
"""
import argparse, filecmp, math, os, re, shutil, struct, subprocess, sys, tempfile
import conservation as box
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
R, T0, CELLS = box.R, box.T0, box.CELLS
C0, DX = math.sqrt(R*T0), box.L/box.CELLS
H = 4.5*(3 + math.sqrt(2))/24                               # spacing, in units of C0
LIMIT = 1e-11                                               # of the five totals
REFERENCE = {4.5: -2.650245896e-3, 6.: -1.267385205e-5, 7.5: 7.077625e-9}
FIELDS = ('rhoN', 'rhoM', 'momentum', 'linearKE')
bad = 0


def check(what, ok, number=None):
    global bad
    bad += not ok
    print('  %-86s %9s  %s' % (what, '' if number is None else '%.1e' % number, 'ok' if ok else 'FAILED'), flush=True)


# ---------------------------------------------------------------- the same mathematics in Python

def ball(radius, centre=(0, 0, 0)):
    n = 2*(math.ceil(radius/H) + 1)
    x = [(i - .5*(n - 1))*H for i in range(n)]
    return [(a, b, c) for a in x for b in x for c in x if a*a + b*b + c*c <= radius*radius]


def sample(nodes, U, T):
    k = H**3/(2*math.pi*T)**1.5
    return [k*math.exp(-sum((v - u)**2 for v, u in zip(c, U))/(2*T)) for c in nodes]


def solve(A, b):
    n = len(b)
    M = [row[:] + [x] for row, x in zip(A, b)]
    for i in range(n):
        p = max(range(i, n), key=lambda k: abs(M[k][i]))
        M[i], M[p] = M[p], M[i]
        for k in range(i + 1, n):
            f = M[k][i]/M[i][i]
            M[k] = [x - f*y for x, y in zip(M[k], M[i])]
    x = [0.]*n
    for i in reversed(range(n)): x[i] = (M[i][n] - sum(M[i][k]*x[k] for k in range(i + 1, n)))/M[i][i]
    return x


def fit(nodes, q, U, T):
    """shares with the exact five moments, and D1 and the error of the fourth moment"""
    s = math.sqrt(T)
    psi, c4 = [], []
    for c in nodes:
        C = [(v - u)/s for v, u in zip(c, U)]
        c2 = sum(a*a for a in C)
        psi.append((1., C[0], C[1], C[2], (c2 - 3)/2))
        c4.append(c2*c2)
    p, l = q[:], [0.]*5
    for _ in range(30):
        r = [math.fsum(a*b[i] for a, b in zip(p, psi)) - (i == 0) for i in range(5)]
        if max(map(abs, r)) < 1e-14: break
        A = [[math.fsum(a*b[i]*b[j] for a, b in zip(p, psi)) for j in range(5)] for i in range(5)]
        d = solve(A, [-x for x in r])
        l = [a + b for a, b in zip(l, d)]
        p = [a*math.exp(sum(x*y for x, y in zip(l, b))) for a, b in zip(q, psi)]
    return p, sum(abs(a - b) for a, b in zip(p, q)), math.fsum(a*b for a, b in zip(p, c4))/15/math.fsum(p) - 1


# ---------------------------------------------------------------- cases

def edit(path, *pairs):
    s = open(path).read()
    for a, b in pairs:
        s, n = re.subn(a, b, s)
        if not n: sys.exit('%s: no %s' % (path, a))
    with open(path, 'w') as f: f.write(s)


def case(c, setup, entry='', steps=None, dt=None, start=''):
    """a case of conservation.py with 17 digits and an entry in solution"""
    box.make(c, *setup)
    edit(c + '/system/controlDict', ('writePrecision 14', 'writePrecision 17'), ('timePrecision 12', 'timePrecision 15'))
    if dt: edit(c + '/system/controlDict', (r'endTime \S+ deltaT \S+', 'endTime %.17g; deltaT %.17g;' % (steps*dt*(1 + 1e-9), dt)))
    if entry or start: edit(c + '/constant/boltzmannProperties', (r'solution \{ steady no;', 'solution { steady no; %s %s' % (entry, start)))
    return c


def wave(c, radius, model='HardSphere', entry='', short=1, start='', contrast=.3):
    """gas at rest with a temperature wave on a ball of the given radius, in units of sqrt(R T0)"""
    grid = 'velocityGrid { centre (0 0 0); radius %.17g; spacing %.17g; } ' % (radius*C0, H*C0) if radius else ''
    rule = 'angularRule 50; ' if model == 'HardSphere' else ''
    return case(c, (model, grid + rule, .5, 1/(DX*16e-20), contrast, 0, 0, (0, 0, 0), 40), entry, 40, .01*DX/C0*short, start)


def run(c): box.run('boltzmannFoam', c)


def times(c): return sorted((t for t in os.listdir(c) if re.fullmatch(r'[\d.]+(e-?\d+)?', t) and float(t) > 0), key=float)


def totals(c, parts=('',)):
    """largest change of the five totals from the fields of time 0, and the change of the first step"""
    def mean(t): return [math.fsum(x)/len(x) for x in zip(*(box.total(c + p, t) for p in parts))]
    a, all_ = mean('0'), [mean(t) for t in times(c + parts[0])]
    unit = [a[0]] + 3*[a[0]*C0] + [a[4]]
    change = [[(x - y)/u for x, y, u in zip(b, a, unit)] for b in all_]
    return [max(abs(x[i]) for x in change) for i in range(5)], change[0], len(all_)


def same(a, b):
    ta, tb = times(a), times(b)
    return bool(ta) and ta == tb and all(filecmp.cmp('%s/%s/%s' % (a, t, f), '%s/%s/%s' % (b, t, f), False) for t in ta for f in FIELDS)


def close(a, b):
    """largest difference of the totals; FFTW picks its algorithm by the clock, so that two runs of the
    same program with the full integral differ in the last digits"""
    if times(a) != times(b) or not times(a): return 1
    return max(abs(x - y)/u for t in times(a) for x, y, u in zip(box.total(a, t), box.total(b, t), unit_of(a)))


def unit_of(c):
    a = box.total(c, '0')
    return [a[0]] + 3*[a[0]*C0] + [a[4]]


def report(c):
    """postProcessing/boltzmannFoam/initialMoments.csv by stage"""
    rows = [l.strip().split(',') for l in open(c + '/postProcessing/boltzmannFoam/initialMoments.csv')]
    return {r[0]: dict(zip(rows[0], r)) for r in rows[1:]}


MODES = {'none': '', 'off': 'initialMoments { mode off; }', 'audit': 'initialMoments { mode audit; cellTable yes; }',
         'match': 'initialMoments { mode match; cellTable yes; }'}


# ---------------------------------------------------------------- suites

def unit(work, precision, ranks):
    print('== InitialMoments.H alone')
    exe = work + '/checkInitialMoments'
    built = subprocess.run(['g++', '-std=c++14', '-O2', '-I' + HERE + '/../src/lagrangian/Boltzmann/clouds/Templates/BoltzmannCloud',
                            HERE + '/checkInitialMoments.cpp', '-o', exe]).returncode == 0
    check('compiled', built)
    if not built: return
    a = subprocess.run([exe], stdout=subprocess.PIPE, universal_newlines=True)
    print(a.stdout, end='')
    check('known answers and failures', a.returncode == 0)
    a = subprocess.run([exe, 'sweep'], stdout=subprocess.PIPE, universal_newlines=True)
    rows = [l.split(',') for l in a.stdout.splitlines()[1:]]
    gases = {'rest': ((0, 0, 0), 1.), 'moving': ((.7, -.4, .25), 1.), 'hot': ((0, 0, 0), 1 + .3*math.cos(math.pi/8))}
    worst = 0
    for name, radius, nodes, raw, fourth, D1, eta, its in rows:
        U, T = gases[name]
        x = ball(float(radius))
        p, d, e4 = fit(x, sample(x, U, T), U, T)
        worst = max(worst, abs(d - float(D1)), abs(e4 - float(fourth)), abs(len(x) - int(nodes)))
    check('33 Maxwellians against the fit in Python: size of the fit, fourth moment', a.returncode == 0 and len(rows) == 33 and worst <= 1e-10, worst)
    poor = [r[:2] for r in rows if float(r[5]) > .01 or abs(float(r[4])) > .01]
    check('a ball of radius 2.5 passes the fit and is still seen to be too small', ['rest', '2.5'] in poor and ['hot', '4.5'] in poor and ['rest', '6'] not in poor)


def boxes(work, precision, ranks):
    print('== periodic box against the fields of time 0')
    modes = [m for m in MODES if precision == 'DP' or m != 'match']
    # Off by rounding of single precision
    limit = LIMIT if precision == 'DP' else 1e-6
    jobs = {}
    for radius in REFERENCE:
        for model in ('HardSphere', 'NoBinaryCollision'):
            for m in modes: jobs['%s_%g_%s' % (model, radius, m)] = lambda c, a=(radius, model, MODES[m]): wave(c, *a)
    for m in modes: jobs['moving_' + m] = lambda c, m=m: case(c, box.CASES[0][1:], MODES[m])
    shakhov = dict((a[0], a[1:]) for a in box.CASES)['Shakhov']
    for m in modes: jobs['shakhov_' + m] = lambda c, m=m: case(c, shakhov, MODES[m])
    jobs['short_off'] = lambda c: wave(c, 4.5, 'NoBinaryCollision', '', 1e-3)

    def go(n):
        c = '%s/%s' % (work, n)
        jobs[n](c)
        run(c)
        return n, totals(c)
    with ThreadPoolExecutor(os.cpu_count()) as ex: res = dict(ex.map(go, jobs))

    for radius, reference in REFERENCE.items():
        x = ball(radius)
        m = e = 0
        for j in range(CELLS):
            T = 1 + .3*math.cos(2*math.pi*(j + .5)/CELLS)
            q = sample(x, (0, 0, 0), T)
            m += math.fsum(q)/CELLS
            e += math.fsum(a*(b[0]**2 + b[1]**2 + b[2]**2) for a, b in zip(q, x))/3/CELLS
        for model in ('HardSphere', 'NoBinaryCollision'):
            n = '%s_%g_' % (model, radius)
            d = res[n + 'none'][1][4]
            check('%s, radius %g: energy of the start %+.9e, as computed outside' % (model, radius, d), abs(d - (e/m - 1)) <= limit and abs(d - reference) <= limit, abs(d - (e/m - 1)))
            if model == 'NoBinaryCollision':
                check('    no entry, off and audit give the same files', all(same(work + '/' + n + 'none', work + '/' + n + k) for k in ('off', 'audit')))
            else:
                gap = max(close(work + '/' + n + 'none', work + '/' + n + k) for k in ('off', 'audit'))
                check('    no entry, off and audit give the same totals', gap <= (1e-14 if precision == 'DP' else 1e-6), gap)
            r = report(work + '/' + n + 'audit')
            check('    and audit finds it', abs(float(r['realized']['boxEnergy']) - d) <= limit, abs(float(r['realized']['boxEnergy']) - d))
            if 'match' in modes:
                peak, _, steps = res[n + 'match']
                r = report(work + '/' + n + 'match')
                check('    match: five totals over %d steps' % steps, max(peak) <= LIMIT and steps == 40, max(peak))
                check('    match: worst cell as stored, and at the first step', float(r['stored']['largestEta']) <= 1e-12 and float(r['realized']['largestEta']) <= LIMIT, float(r['realized']['largestEta']))
    d = res['short_off'][1][4]
    check('a thousandth of the time step leaves the error', abs(d - REFERENCE[4.5]) <= limit, abs(d - REFERENCE[4.5]))

    first = res['moving_none'][1]
    check('moving gas: energy %+.3e, momentum up to %.3e' % (first[4], max(map(abs, first[1:4]))), precision == 'SP' or abs(first[4] + 1.32618e-6) < 1e-10 and abs(max(map(abs, first[1:4])) - 3.092e-7) < 1e-10)
    gap = max(close(work + '/moving_none', work + '/moving_' + k) for k in ('off', 'audit'))
    check('    no entry, off and audit give the same totals', gap <= (1e-14 if precision == 'DP' else 1e-6), gap)
    check('the same with the Shakhov model: the same files', all(same(work + '/shakhov_none', work + '/shakhov_' + k) for k in ('off', 'audit')))
    for n in ('moving', 'shakhov'):
        if 'match' in modes: check('%s gas, match: five totals over 40 steps' % n, max(res[n + '_match'][0]) <= LIMIT, max(res[n + '_match'][0]))
    for c in [n for n in res if n.endswith('_match') and 'NoBinary' not in n]:
        log = open('%s/%s/log.boltzmannFoam' % (work, c)).read()
        d = [float(a) for a in re.findall(r'Defect of the invariants\s*= \S+ before the correction, (\S+) after', log)]
        check('    %s: collisions keep the invariants' % c, bool(d) and max(d) <= 1e-10 and 'Correction has failed' not in log, max(d) if d else None)


def nodes_of(c, h):
    """stored nodes in their order, from a probe; its 8 digits are enough to find the place on the grid"""
    rows = [[float(a) for a in l.split()] for l in open(c + '/lagrangian/boltzmann/f_0') if l[0] != '#']
    return [tuple((math.floor(a/h) + .5)*h for a in r[:3]) for r in rows]


def restart(work, precision, ranks):
    print('== start from a file')
    if precision == 'DP':
        c = wave(work + '/probe', 4.5, start='writeParcels yes; parcelProbes ((6e-5 6e-5 6e-5));')
        run(c)
        t = times(c)[0]
        raw = open('%s/%s/lagrangian/boltzmann/f' % (c, t), 'rb').read(28)
        size, cells, nk, h, f0 = struct.unpack('=iiidd', raw)
        x = nodes_of(c + '/' + t, h)
        full = 4*nk                             # images in y and z
        out = {}
        for kind in ('raw', 'fitted'):
            d = wave('%s/file_%s' % (work, kind), 4.5, entry=MODES['match'])
            rho = box.total(d, '0')[0]
            e = [float(a) for a in re.search(r'\(\n(.*?)\n\)', open(d + '/0/linearKE').read(), re.S).group(1).split()]
            f = []
            for j in range(CELLS):
                theta = 2*e[j]/rho/3
                k = 4*h**3/(2*math.pi*theta)**1.5
                q = [k*math.exp(-(a*a + b*b + g*g)/(2*theta)) for a, b, g in x]
                if kind == 'fitted':
                    # The whole ball, so that nothing is taken from the symmetry
                    every = [(a, s*b, z*g) for a, b, g in x for s in (1, -1) for z in (1, -1)]
                    p = fit(every, [a/4 for a in q for _ in range(4)], (0, 0, 0), theta)[0]
                    q = [4*a for a in p[::4]]
                f += [rho*a/(4*h**3*f0) for a in q]
            os.makedirs(d + '/0/lagrangian/boltzmann')
            with open(d + '/0/lagrangian/boltzmann/f', 'wb') as o: o.write(raw + struct.pack('=%dd' % len(f), *f))
            run(d)
            out[kind] = totals(d)
            check('%s f in a file: read, and not fitted again' % kind, 'mode match skipped' in open(d + '/log.boltzmannFoam').read())
        check('raw f from a file has the same error as the start from the fields', abs(out['raw'][1][4] - REFERENCE[4.5]) <= LIMIT, abs(out['raw'][1][4] - REFERENCE[4.5]))
        check('f fitted in Python holds the five totals', max(out['fitted'][0]) <= LIMIT, max(out['fitted'][0]))
        m = wave(work + '/fresh_match', 4.5, entry=MODES['match'])
        run(m)
        d = work + '/file_fitted'
        gap = max(abs(a - b)/max(map(abs, box.total(m, '0'))) for t in times(m) for a, b in zip(box.total(m, t), box.total(d, t)))
        check('and the solver\'s own fit gives the same totals', gap <= LIMIT, gap)

    # Two streams, far from a Maxwellian, for 5 steps; then on from the file
    setup = dict((a[0], a[1:]) for a in box.CASES)['Shakhov, two streams']
    # A grid of its own: the one that the solver chooses follows the fields and would be another one at the restart
    grid = ' velocityGrid { centre (0 0 0); radius 4200; spacing 250; }'
    first = case(work + '/streams', (setup[0], setup[1] + grid) + setup[2:-1] + (5,), start='writeParcels yes;')
    run(first)
    last = times(first)[-1]
    for m in ('off', 'match', 'audit'):
        d = '%s/streams_%s' % (work, m)
        shutil.rmtree(d, ignore_errors=True)
        shutil.copytree(first, d)
        for t in times(d)[:-1]: shutil.rmtree(d + '/' + t)
        edit(d + '/system/controlDict', ('startFrom startTime', 'startFrom latestTime'), (r'endTime \S+;', 'endTime %.17g;' % (2.0000001*float(last))))
        edit(d + '/constant/boltzmannProperties', ('writeParcels yes;', 'writeParcels yes; ' + MODES[m]))
        run(d)
    check('two streams go on from a file: %d steps' % (len(times(work + '/streams_off')) - 1), len(times(work + '/streams_off')) == 6)
    check('match and audit do not touch them', all(same(work + '/streams_off', '%s/streams_%s' % (work, m)) for m in ('match', 'audit')))


def split(c, n):
    box.write(c + '/system/decomposeParDict', 'dictionary', 'numberOfSubdomains %d;\nmethod simple;\nsimpleCoeffs { n (%d 1 1); delta 0.001; }\n' % (n, n))
    box.run('decomposePar', c)


def mpirun(c, n, limit=120):
    with open(c + '/log.boltzmannFoam', 'w') as log:
        return subprocess.run(['mpirun', '--oversubscribe', '-np', str(n), 'boltzmannFoam', '-parallel'], cwd=c, stdout=log, stderr=subprocess.STDOUT, timeout=limit,
                              env=dict(os.environ, OMPI_ALLOW_RUN_AS_ROOT='1', OMPI_ALLOW_RUN_AS_ROOT_CONFIRM='1')).returncode


def parallel(work, precision, ranks):
    print('== several ranks')
    for n in ranks:
        if n == 1: continue
        for m in ('off', 'match'):
            if m == 'match' and precision == 'SP': continue
            c = wave('%s/ranks%d_%s' % (work, n, m), 4.5, entry=MODES[m])
            run(c)
            one = totals(c)
            for t in times(c): shutil.rmtree(c + '/' + t)
            split(c, n)
            code = mpirun(c, n)
            many = totals(c, ['/processor%d' % i for i in range(n)]) if code == 0 else ([1]*5, [1]*5, 0)
            gap = max(abs(a - b) for a, b in zip(one[1] + one[0], many[1] + many[0]))
            check('%s on %d ranks: totals of one rank' % (m, n), code == 0 and many[2] == 40 and gap <= (LIMIT if precision == 'DP' else 1e-6), gap)
        if precision == 'SP': continue
        # Only the last cell, on the last rank, is too cold
        c = wave('%s/ranks%d_cold' % (work, n), 4.5, entry=MODES['match'])
        s = open(c + '/0/linearKE').read()
        e = re.search(r'\(\n(.*?)\n\)', s, re.S).group(1).split()
        with open(c + '/0/linearKE', 'w') as f: f.write(s.replace('\n%s\n)' % e[-1], '\n%.17g\n)' % (.1*float(e[-1]))))
        split(c, n)
        try: code = mpirun(c, n, 60)
        except subprocess.TimeoutExpired: code = None
        log = open(c + '/log.boltzmannFoam').read()
        check('one cold cell on the last of %d ranks ends all of them' % n, bool(code) and 'of rank %d' % (n - 1) in log and 'support' in log and not times(c + '/processor0'))


def refuse(work, precision, ranks):
    print('== what has to stop')
    def stops(name, words, **a):
        c = wave(work + '/' + name, a.pop('radius', 4.5), **a)
        with open(c + '/log.boltzmannFoam', 'w') as log: code = subprocess.run(['boltzmannFoam'], cwd=c, stdout=log, stderr=subprocess.STDOUT).returncode
        log = open(c + '/log.boltzmannFoam').read()
        check(name.replace('_', ' ') + ': "%s"' % words, code != 0 and words in log and not times(c))
    stops('unknown_mode', 'choose off, audit or match', entry='initialMoments { mode fit; }')
    stops('misspelled_entry', 'unknown entry celltable', entry='initialMoments { mode audit; celltable yes; }')
    if precision == 'SP':
        stops('match_in_single_precision', 'needs the phase-space arrays in', entry=MODES['match'])
        return
    # Grid of the solver itself; the coldest cell has less than h^2/4
    stops('gas_colder_than_the_grid', 'outside_support', radius=None, contrast=.9, entry=MODES['match'])
    c = wave(work + '/cold_audit', None, contrast=.9, entry=MODES['audit'])
    run(c)
    d = float(report(c)['realized']['boxEnergy'])
    check('    audit reports that the box starts with %.2f %% too much energy' % (100*d), .005 < d < .05 and abs(d - totals(c)[1][4]) <= LIMIT, abs(d - totals(c)[1][4]))


def precision_of(work):
    c = wave(work + '/precision', 2.5, 'NoBinaryCollision', start='writeParcels yes;', short=1e-3)
    edit(c + '/system/controlDict', ('stopAt endTime', 'stopAt writeNow'))
    run(c)
    return {4: 'SP', 8: 'DP'}[struct.unpack('=i', open('%s/%s/lagrangian/boltzmann/f' % (c, times(c)[0]), 'rb').read(4))[0]]


SUITES = {'unit': unit, 'box': boxes, 'restart': restart, 'parallel': parallel, 'refuse': refuse}


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--work')
    p.add_argument('--precision', choices=('DP', 'SP'), help='that the build has to have')
    p.add_argument('--suite', choices=['all'] + list(SUITES), default='all')
    p.add_argument('--ranks', default='1,2')
    a = p.parse_args()
    if a.work: os.makedirs(a.work, exist_ok=True)
    work = os.path.abspath(tempfile.mkdtemp(prefix='initialMoments.', dir=a.work))
    precision = precision_of(work)
    print('work folder %s, build in %s' % (work, {'DP': 'double precision', 'SP': 'single precision'}[precision]))
    if a.precision: check('precision ' + a.precision, a.precision == precision)
    for name, suite in SUITES.items():
        if a.suite in ('all', name): suite(work, precision, [int(n) for n in a.ranks.split(',')])
    print('%d checks have FAILED' % bad if bad else 'all checks passed')
    sys.exit(bool(bad))


if __name__ == '__main__':
    main()
