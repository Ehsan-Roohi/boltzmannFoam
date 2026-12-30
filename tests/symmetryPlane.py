#!/usr/bin/env python3
"""One half of a flow with a symmetry plane against the whole flow without one.

    tests/symmetryPlane.py [--work folder]        boltzmannFoam and OpenFOAM in the path

Argon at Mach 10 and Kn 0.01 around a cylinder, 24 x 28 cells for one half, Shakhov model. The mesh is far too
coarse for the result. The upper half of the whole circle has the same cells as the half with the plane, so the
heat flux of every wall face has to be the same. Each case runs until it has converged or for 150 steps; after
that the heat has to stand still.

image       behind a symmetry plane lies the mirror image of the cell in front of it (imageCells yes, the default)
no image    the face value of the molecules that arrive there is extrapolated from one side, as up to 0.14. The
            heat to the cell at the stagnation point then comes out too low. The case has to show that.

Exit code 1 if a check has failed or could not be run.
"""
import argparse, csv, glob, math, os, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor

T, U, RHO, TW, MASS = 200., 2624., 2.818e-5, 500., 6.63e-26
R, FAR = .1524, .55                 # radius of the cylinder and of the outer boundary [m]
HEAD = 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n'
bad = 0


def check(what, ok, number):
    global bad
    bad += not ok
    print('  %-86s %9.1e  %s' % (what, number, 'ok' if ok else 'FAILED'), flush=True)


def put(path, cls, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as f: f.write(HEAD % (cls, os.path.basename(path)) + text)


def case(d, whole, solution=''):
    # quarters of a ring, from the nose over the top to the rear and, for the whole circle, back below
    n = 4 if whole else 3
    at = lambda i, r: (-r*math.cos(math.pi/2*i), r*math.sin(math.pi/2*i))
    P = [at(i, r) for i in range(n) for r in (R, FAR)]
    N = len(P)
    p = lambda i, far: 2*(i % n) + far
    quarters = range(4 if whole else 2)
    points = ' '.join('(%.12g %.12g %g)' % (x if abs(x) > 1e-12 else 0, y if abs(y) > 1e-12 else 0, z) for z in (0, .01) for x, y in P)
    quad = lambda *e: ' '.join('(%d %d %d %d)' % (a, b, b + N, a + N) for a, b in e)
    ring = lambda k: ' '.join('(%d %d %d %d)' % tuple(q + k*N for q in (p(i, 0), p(i, 1), p(i + 1, 1), p(i + 1, 0))) for i in quarters)
    # along the first edge from the wall outwards, along the second around the cylinder
    cells = ' '.join('hex (%s) (28 12 1) simpleGrading (60 1 1)' % ' '.join(str(q + k*N) for k in (1, 0) for q in (p(i, 0), p(i, 1), p(i + 1, 1), p(i + 1, 0))) for i in quarters)
    arcs = ' '.join('arc %d %d (%.12g %.12g %g)' % (p(i, far) + k*N, p(i + 1, far) + k*N, *at(i + .5, FAR if far else R), .01*k) for i in quarters for far in (0, 1) for k in (0, 1))
    plane = '' if whole else '    symmetryY { type symmetryPlane; faces (%s); }\n' % quad((0, 1), (4, 5))
    put(d + '/system/blockMeshDict', 'dictionary', 'vertices (%s);\nblocks (%s);\nedges (%s);\nboundary\n(\n' % (points, cells, arcs)
        + '    freeStream { type patch; faces (%s); }\n' % quad(*((p(i, 1), p(i + 1, 1)) for i in quarters)) + plane
        + '    body { type wall; faces (%s); }\n' % quad(*((p(i, 0), p(i + 1, 0)) for i in quarters))
        + '    back { type empty; faces (%s); }\n    front { type empty; faces (%s); }\n);\n' % (ring(0), ring(1)))
    put(d + '/system/controlDict', 'dictionary', 'application boltzmannFoam; startFrom latestTime; startTime 0; stopAt endTime; endTime 150; deltaT 1; writeControl timeStep; writeInterval 25; writePrecision 12;\n')
    put(d + '/system/fvSchemes', 'dictionary', 'ddtSchemes { default none; } gradSchemes { default none; } divSchemes { default none; } laplacianSchemes { default none; } interpolationSchemes { default linear; } snGradSchemes { default none; }\n')
    put(d + '/system/fvSolution', 'dictionary', 'solvers {}\n')
    put(d + '/system/boltzmannInitialiseDict', 'dictionary', 'numberDensities { gas %.9g; } velocity (%g 0 0); temperature %g;\n' % (RHO/MASS, U, T))
    other = ('' if whole else 'symmetryY { type symmetryPlane; } ') + '"(back|front)" { type empty; }'
    put(d + '/0/boundaryU', 'volVectorField', 'dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0);\nboundaryField { freeStream { type fixedValue; value uniform (%g 0 0); } body { type fixedValue; value uniform (0 0 0); } %s }\n' % (U, other))
    put(d + '/0/boundaryT', 'volScalarField', 'dimensions [0 0 0 1 0 0 0]; internalField uniform 0;\nboundaryField { freeStream { type fixedValue; value uniform %g; } body { type fixedValue; value uniform %g; } %s }\n' % (T, TW, other))
    put(d + '/constant/boltzmannProperties', 'dictionary', '''velocityGrid { centre (328 0 0); radius 5045.8; spacing 360; }
BinaryCollisionModel Shakhov; ShakhovCoeffs { Tref 1000; } WallInteractionModel MaxwellianThermal; InflowBoundaryModel FreeStream;
FreeStreamCoeffs { numberDensities { gas %.9g; } }
typeIdList (gas); moleculeProperties { gas { mass %g; diameter 3.595e-10; internalDegreesOfFreedom 0; omega 0.734; } }
solution { steady yes; tolerance 1e-4; %s }
''' % (RHO/MASS, MASS, solution))
    return d


def go(d):
    for command in ('blockMesh', 'boltzmannInitialise', 'boltzmannFoam'):
        with open('%s/log.%s' % (d, command), 'w') as log:
            if subprocess.run((command, '-case', d), cwd=d, stdout=log, stderr=subprocess.STDOUT).returncode: return command
    return ''


def heat(d, back=0):
    """heat flux of the wall faces of the upper half, by their angle from the nose; back: how many files before the last one"""
    f = sorted(glob.glob(d + '/postProcessing/boltzmannFoam/*/surfaceFlux.csv'), key=lambda p: float(p.split('/')[-2]))[-1 - back]
    q = sorted((math.degrees(math.atan2(float(r['y']), -float(r['x']))), float(r['heatIntoWall'])) for r in csv.DictReader(open(f)) if r['patch'] == 'body')
    return [b for a, b in q if a > 0]


def main():
    a = argparse.ArgumentParser(); a.add_argument('--work'); a = a.parse_args()
    if a.work: os.makedirs(a.work, exist_ok=True)
    work = os.path.abspath(tempfile.mkdtemp(prefix='symmetryPlane.', dir=a.work))
    print('Fresh test directory', work)
    jobs = [case(work + '/whole', True), case(work + '/half', False), case(work + '/noImage', False, 'imageCells no;')]
    with ThreadPoolExecutor(max(1, (os.cpu_count() or 1)//2)) as pool: ends = list(pool.map(go, jobs))
    for d, end in zip(jobs, ends):
        if end: print('  FAILED: %s of %s' % (end, d))
    if any(ends): return 1
    whole, half, old = map(heat, jobs)
    top = max(whole)
    x = max(abs(p - q) for d in jobs for p, q in zip(heat(d), heat(d, 1)))/top
    check('the heat stands still over the last 25 steps', x < 2e-4, x)
    x = max(abs(p - q) for p, q in zip(whole, half))/top
    check('heat flux of all %d wall faces, half with the plane against the whole circle' % len(half), len(half) == len(whole) == 24 and x < 1e-3, x)
    x = 1 - old[0]/whole[0]
    check('the case has the fault that is looked for: imageCells no, stagnation point too low', x > .01, x)
    return bad


if __name__ == '__main__': sys.exit(bool(main()))
