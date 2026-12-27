#!/usr/bin/env python3
"""What a steady run leaves of mass, momentum and energy, with one-sided fluxes corrected and limited.

    tests/limitedFluxes.py [--work folder] [--ranks 1,2]        boltzmannFoam and OpenFOAM in the path

Argon at Mach 10 and Kn 0.25 around a wedge, one half of the flow, 400 cells, Shakhov model. The gas behind the
body is thin, and the jump of f in the full cells beside it takes more from some of its nodes than arrives there. With "oneSidedFluxes corrected" the update of f holds these nodes above zero for ever, which is a
source. With "limited" the flux is cut on both sides of the face instead.

limited    has to pass the audit of the full equation, to hold no node, and to close the sums over all boundaries;
           f must not be negative; force and heat have to be those of "corrected"
parallel   the same on two ranks
refuse     time steps, and a wrong word

Exit code 1 if a check has failed or could not be run.
"""
import argparse, array, csv, glob, math, os, re, shutil, struct, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor

R, T, U, RHO, TW = 1.380649e-23/6.63e-26, 200., 2634.658, 3.1692163e-7, 500.
HEAD = 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n'
bad = 0


def check(what, ok, number=None):
    global bad
    bad += not ok
    print('  %-86s %9s  %s' % (what, '' if number is None else '%.1e' % number, 'ok' if ok else 'FAILED'), flush=True)


def put(path, cls, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as f: f.write(HEAD % (cls, os.path.basename(path)) + text)


def case(d, rule, steps=150, solution='steady yes;'):
    # corners: along y = 0, along the wedge and the line behind its edge, at the top
    P = [(-1, 0), (0, 0), (1, 0), (2.2, 0), (1, .2), (2.2, .2), (-1, 1.6), (0, 1.6), (1, 1.6), (2.2, 1.6)]
    n = len(P)
    blocks = [((0, 1, 7, 6), (8, 12), 6), ((1, 4, 8, 7), (12, 12), 6), ((4, 5, 9, 8), (10, 12), 6), ((2, 3, 5, 4), (10, 4), 1)]
    points = ' '.join('(%g %g %g)' % (x, y, z) for z in (0, .1) for x, y in P)
    quad = lambda *e: ' '.join('(%d %d %d %d)' % (a, b, b + n, a + n) for a, b in e)
    flat = lambda k: ' '.join('(%d %d %d %d)' % tuple(i + k*n for i in b[0]) for b in blocks)
    hexes = ' '.join('hex (%s) (%d %d 1) simpleGrading (1 %g 1)' % (' '.join(str(i + k*n) for k in (0, 1) for i in b), *c, g) for b, c, g in blocks)
    put(d + '/system/blockMeshDict', 'dictionary', 'vertices (%s);\nblocks (%s);\nboundary\n(\n' % (points, hexes)
        + '    freeStream { type patch; faces (%s); }\n' % quad((0, 6), (6, 7), (7, 8), (8, 9), (3, 5), (5, 9))
        + '    symmetryY { type symmetryPlane; faces (%s); }\n' % quad((0, 1), (2, 3))
        + '    body { type wall; faces (%s); }\n' % quad((1, 4), (2, 4))
        + '    back { type empty; faces (%s); }\n    front { type empty; faces (%s); }\n);\n' % (flat(0), flat(1)))
    put(d + '/system/controlDict', 'dictionary', 'application boltzmannFoam; startFrom latestTime; startTime 0; stopAt endTime; endTime %d; deltaT 1; writeControl timeStep; writeInterval %d; writePrecision 17;\n' % (steps, steps))
    put(d + '/system/fvSchemes', 'dictionary', 'ddtSchemes { default none; } gradSchemes { default none; } divSchemes { default none; } laplacianSchemes { default none; } interpolationSchemes { default linear; } snGradSchemes { default none; }\n')
    put(d + '/system/fvSolution', 'dictionary', 'solvers {}\n')
    put(d + '/system/decomposeParDict', 'dictionary', 'numberOfSubdomains 2; method simple; simpleCoeffs { n (2 1 1); delta 0.001; }\n')
    put(d + '/system/boltzmannInitialiseDict', 'dictionary', 'numberDensities { gas %.9g; } velocity (%g 0 0); temperature %g;\n' % (RHO/6.63e-26, U, T))
    other = 'symmetryY { type symmetryPlane; } "(back|front)" { type empty; }'
    put(d + '/0/boundaryU', 'volVectorField', 'dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0);\nboundaryField { freeStream { type fixedValue; value uniform (%g 0 0); } body { type fixedValue; value uniform (0 0 0); } %s }\n' % (U, other))
    put(d + '/0/boundaryT', 'volScalarField', 'dimensions [0 0 0 1 0 0 0]; internalField uniform 0;\nboundaryField { freeStream { type fixedValue; value uniform %g; } body { type fixedValue; value uniform %g; } %s }\n' % (T, TW, other))
    put(d + '/constant/boltzmannProperties', 'dictionary', '''velocityGrid { centre (329.33225 0 0); radius 5045.8; spacing 360; oneSidedFluxes %s; }
BinaryCollisionModel Shakhov; ShakhovCoeffs { Tref 1000; } WallInteractionModel MaxwellianThermal; InflowBoundaryModel FreeStream;
FreeStreamCoeffs { numberDensities { gas %.9g; } }
typeIdList (gas); moleculeProperties { gas { mass 6.63e-26; diameter 3.595e-10; internalDegreesOfFreedom 0; omega 0.734; } }
solution { %s writeParcels yes; tolerance 1e-6; auditTolerance 1e-5; steadyFluxTolerance 3e-8; }
''' % (rule, RHO/6.63e-26, solution))
    return d


def run(d, *command, name=None):
    with open('%s/log.%s' % (d, name or command[0]), 'w') as log:
        return subprocess.run(command + (('-case', d) if command[0] != 'mpirun' else ()), cwd=d, stdout=log, stderr=subprocess.STDOUT).returncode


def go(d, ranks=1):
    if run(d, 'blockMesh'): sys.exit('blockMesh has failed in ' + d)
    if run(d, 'boltzmannInitialise'): return 1
    if ranks == 1: return run(d, 'boltzmannFoam')
    if run(d, 'decomposePar'): sys.exit('decomposePar has failed in ' + d)
    root = ('--allow-run-as-root',) if hasattr(os, 'geteuid') and os.geteuid() == 0 else ()
    return run(d, 'mpirun', *root, '--oversubscribe', '-np', str(ranks), 'boltzmannFoam', '-parallel', name='boltzmannFoam')


def negative(folders):
    """largest negative part of f in a cell, over the sum of f in this cell"""
    worst = 0.
    for d in folders:
        path = max(glob.glob(d + '/*/lagrangian/boltzmann/f'), key=lambda p: float(p.split('/')[-4]))
        with open(path, 'rb') as g:
            size, cells, nodes = struct.unpack('3i', g.read(12)); g.read(16)
            for _ in range(cells):
                f = array.array('d' if size == 8 else 'f'); f.fromfile(g, nodes)
                worst = max(worst, -math.fsum(x for x in f if x < 0)/math.fsum(f))
    return worst


def result(d):
    """log, force, heat and the net sums in the measure of the solver, half the sum of the magnitudes of all faces"""
    log = open(d + '/log.boltzmannFoam').read()
    f = max(glob.glob(d + '/postProcessing/boltzmannFoam/*/surfaceFlux.csv'), key=lambda p: float(p.split('/')[-2]))
    net, size, force, heat = [0.]*5, [0.]*3, 0., 0.
    for r in csv.DictReader(open(f)):
        A = float(r['area'])
        x = [A*float(r[k]) for k in ('massFlux', 'labEnergyFlux', 'tractionX', 'tractionY', 'tractionZ')]
        net = [a + b for a, b in zip(net, x)]
        size = [size[0] + abs(x[0]), size[1] + abs(x[1]), size[2] + math.hypot(*x[2:4])]
        if r['model'] == 'diffuse': force += x[2]; heat += A*float(r['heatIntoWall'])
    audit = re.findall(r'Audit of the full equation\s+= (\S+)', log)
    held = re.findall(r'f held above zero at (\d+)', log)
    return dict(converged='\nConverged' in log, force=force, heat=heat, audit=float(audit[-1]) if audit else None, held=int(held[-1]) if held else None,
                net=(2*abs(net[0])/size[0], 2*math.hypot(net[2], net[3])/size[2], 2*abs(net[1])/size[1]))


def main():
    a = argparse.ArgumentParser(); a.add_argument('--work'); a.add_argument('--ranks', default='1,2')
    a = a.parse_args()
    if a.work: os.makedirs(a.work, exist_ok=True)
    work = os.path.abspath(tempfile.mkdtemp(prefix='limitedFluxes.', dir=a.work))
    print('Fresh test directory', work)
    ranks = [int(x) for x in a.ranks.split(',')]
    jobs = [('corrected', 'corrected', 1)] + [('limited_%d' % n, 'limited', n) for n in ranks]
    with ThreadPoolExecutor(max(1, (os.cpu_count() or 1)//2)) as pool:
        codes = list(pool.map(lambda j: go(case(work + '/' + j[0], j[1], 60 if j[1] == 'corrected' else 150), j[2]), jobs))
    for j, code in zip(jobs, codes): check('%s has run to its end' % j[0], code == 0)
    if bad: return
    old = result(work + '/corrected')
    print('  for comparison, corrected after 60 steps: %s, negative part of f %.1e,\n      sums over the boundaries %.1e (mass) %.1e (momentum) %.1e (energy)'
          % (('converged' if old['converged'] else 'not converged', negative([work + '/corrected'])) + old['net']))
    check('the case has the fault that is looked for: corrected leaves more than 1e-6', max(old['net']) > 1e-6, max(old['net']))
    for n in ranks:
        new = result('%s/limited_%d' % (work, n)); on = ', %d ranks' % n if n > 1 else ''
        if new['audit'] is None or new['held'] is None:
            print('    missing full-equation audit or held-node count, inspect convergence history')
        check('limited%s: converged, residual of the full equation' % on, new['converged'] and new['audit'] is not None and new['audit'] < 1e-5, new['audit'])
        check('limited%s: no node held above zero' % on, new['held'] == 0, new['held'])
        check('limited%s: sums of mass, momentum and energy over all boundaries' % on, max(new['net']) < 1e-7, max(new['net']))
        x = negative(['%s/limited_%d' % (work, n)] if n == 1 else glob.glob('%s/limited_%d/processor*' % (work, n)))
        check('limited%s: negative part of f, share of the density in the worst cell' % on, x < 1e-6, x)
        for k in ('force', 'heat'):
            check('limited%s: %s against corrected' % (on, k), abs(new[k]/old[k] - 1) < 1e-3, abs(new[k]/old[k] - 1))
    if len(ranks) > 1:
        x, y = (result('%s/limited_%d' % (work, n)) for n in ranks[:2])
        d = max(abs(x[k]/y[k] - 1) for k in ('force', 'heat'))
        check('limited: force and heat on %d and %d ranks' % tuple(ranks[:2]), d < 1e-6, d)
    for name, rule, solution, words in (('steps', 'limited', 'steady no;', 'is for steady runs'), ('word', 'limitd', 'steady yes;', 'choose plain, corrected or limited')):
        d = case(work + '/' + name, rule, 2, solution)
        check('refused: ' + ('time steps' if name == 'steps' else 'a wrong word'), go(d) != 0 and words in ' '.join(open(d + '/log.boltzmannInitialise').read().split()))


if __name__ == '__main__':
    main()
    print('  all checks passed' if not bad else '  %d CHECKS HAVE FAILED' % bad)
    sys.exit(bad > 0)
