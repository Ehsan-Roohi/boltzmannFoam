#!/usr/bin/env python3
"""Mass, momentum and energy of a gas in a periodic box, for every collision model.

    tests/conservation.py [work folder]                boltzmannFoam and OpenFOAM in the path

Eight cells between cyclic patches, time steps, no walls: whatever the molecules do, the sums
of mass, momentum and energy over the box may not change. The gas starts with a temperature
wave of 30 % and a shear wave, and moves in all three directions, so that none of the three
momenta vanishes by symmetry.

A cell of the hard spheres can take three ways: the full integral, a Maxwellian beam apart
from the other molecules, or the Shakhov form where the gas is close to equilibrium. The first
is the way of the first case; "near equilibrium" and "two streams" take the others. The steps
between two evaluations of a steady run are checked by Alltest, in the logs of its cases.

In "Shakhov, two streams" the gas is so far from equilibrium that a part of the gain of the
model is negative and cut off, and that the correction brings the loss frequency to its lower
limit at some nodes.

Two things are read, both with limits for each of the five moments:

  collision term    what the correction leaves of sum psi (G - nu f), largest cell of all
                    steps, from the log ("Defect of the invariants ... after it")
  box               change of the sums over all cells from the first step to the last, from
                    the fields rhoM, momentum and linearKE

in units of the collisions, and of the mass, the mass times the thermal speed, and the
energy. In single precision (the default) both are rounding, 1e-7 or less.
"""
import math, os, re, shutil, subprocess, sys

R = 1.380649e-23/6.63e-26           # argon
L, CELLS, T0 = 1e-3, 8, 300.
HEAD = 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n'
LATTICE = 'velocityGrid { type lattice; nodes 17; spacing 230; shift 0; }'

#         name                            model                 coefficients                  omega n [1/m3] wave shear push velocity  steps
CASES = [('HardSphere',                    'HardSphere',         '',                           .5,   2e22,   .3,  80,   0,   (120, 60, -90), 40),
         ('HardSphere, near equilibrium',  'HardSphere',         'equilibriumTolerance 0.05;', .5,   2e22,   .02, 10,   0,   (120, 60, -90), 40),
         ('HardSphere, two streams',       'HardSphere',         '',                           .5,   1e22,   .3,  80,   1500, (120, 60, -90), 10),
         ('VariableHardSphere',            'VariableHardSphere', 'Tref 300;',                  .734, 2e22,   .3,  80,   0,   (120, 60, -90), 40),
         ('CarlemanHardSphere',            'CarlemanHardSphere', LATTICE,                      .5,   2e22,   .3,  80,   0,   (120, 60, -90), 40),
         ('Shakhov',                       'Shakhov',            'Tref 300;',                  .81,  2e22,   .3,  80,   0,   (120, 60, -90), 40),
         ('Shakhov, two streams',          'Shakhov',            'Tref 300;',                  .81,  1e22,   .3,  80,   2500, (120, 60, -90), 40),
         ('Shakhov, two streams, keepFluxes', 'Shakhov',         'Tref 300; keepFluxes yes;',  .81,  1e22,   .3,  80,   2500, (120, 60, -90), 40),
         ('EllipsoidalBGK',                'EllipsoidalBGK',     'Tref 300;',                  .81,  2e22,   .3,  80,   0,   (120, 60, -90), 40),
         ('BGK',                           'BGK',                'Tref 300;',                  .81,  2e22,   .3,  80,   0,   (120, 60, -90), 40)]


def write(path, cls, body):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as f: f.write(HEAD % (cls, os.path.basename(path)) + body)


def make(c, model, coeffs, omega, n0, wave, shear, push, U, steps):
    shutil.rmtree(c, ignore_errors=True)
    h = L/CELLS
    write(c + '/system/blockMeshDict', 'dictionary', '''scale 1;
vertices ((0 0 0) (%g 0 0) (%g %g 0) (0 %g 0) (0 0 %g) (%g 0 %g) (%g %g %g) (0 %g %g));
blocks (hex (0 1 2 3 4 5 6 7) (%d 1 1) simpleGrading (1 1 1));
edges ();
boundary
(
    left  { type cyclic; neighbourPatch right; faces ((0 4 7 3)); }
    right { type cyclic; neighbourPatch left; faces ((1 2 6 5)); }
    sides { type empty; faces ((0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7)); }
);
''' % (L, L, h, h, h, L, h, L, h, h, h, h, CELLS))
    dt = .2*h/(6*math.sqrt(R*T0*(1 + wave)) + shear + push)
    write(c + '/system/controlDict', 'dictionary', '''application boltzmannFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime %.12g; deltaT %.12g;
writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 14; timePrecision 12;
runTimeModifiable false;
''' % (steps*dt*(1 + 1e-9), dt))
    write(c + '/system/fvSchemes', 'dictionary', ''.join('%s { default none; }\n' % a for a in
          ('ddtSchemes', 'gradSchemes', 'divSchemes', 'laplacianSchemes', 'snGradSchemes')) + 'interpolationSchemes { default linear; }\n')
    write(c + '/system/fvSolution', 'dictionary', 'solvers {}\n')
    write(c + '/system/boltzmannInitialiseDict', 'dictionary',
          'numberDensities { gas %g; }\nvelocity (0 0 0);\ntemperature %g;\n' % (n0, T0))
    patches = 'boundaryField { left { type cyclic; } right { type cyclic; } sides { type empty; } }\n'
    write(c + '/0/boundaryT', 'volScalarField', 'dimensions [0 0 0 1 0 0 0];\ninternalField uniform %g;\n' % T0 + patches)
    write(c + '/0/boundaryU', 'volVectorField', 'dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\n' + patches)
    write(c + '/constant/boltzmannProperties', 'dictionary', '''WallInteractionModel MaxwellianThermal;
InflowBoundaryModel NoInflow;
BinaryCollisionModel %s;
%sCoeffs { %s }
typeIdList (gas);
moleculeProperties { gas { mass 6.63e-26; diameter 4e-10; internalDegreesOfFreedom 0; omega %g; } }
solution { steady no; }
''' % (model, model, coeffs, omega))
    run('blockMesh', c)
    run('boltzmannInitialise', c)

    # The start state of the cells
    rho, u, e = [], [], []
    for i in range(CELLS):
        x = 2*math.pi*(i + .5)/CELLS
        v = (U[0] + push*math.cos(x), U[1] + shear*math.sin(x), U[2])
        rho.append(n0*6.63e-26)
        u.append(v)
        e.append(.5*rho[-1]*(sum(a*a for a in v) + 3*R*T0*(1 + wave*math.cos(x))))
    def field(name, cls, dim, kind, rows):
        write(c + '/0/' + name, cls, 'dimensions %s;\ninternalField nonuniform List<%s> %d\n(\n%s\n);\n' % (dim, kind, CELLS, '\n'.join(rows)) + patches)
    field('rhoN', 'volScalarField', '[0 -3 0 0 0 0 0]', 'scalar', ['%.14g' % (r/6.63e-26) for r in rho])
    field('rhoM', 'volScalarField', '[1 -3 0 0 0 0 0]', 'scalar', ['%.14g' % r for r in rho])
    field('momentum', 'volVectorField', '[1 -2 -1 0 0 0 0]', 'vector', ['(%.14g %.14g %.14g)' % tuple(r*a for a in v) for r, v in zip(rho, u)])
    field('linearKE', 'volScalarField', '[1 -1 -2 0 0 0 0]', 'scalar', ['%.14g' % a for a in e])


def run(command, c):
    with open('%s/log.%s' % (c, command), 'w') as log:
        if subprocess.run([command], cwd=c, stdout=log, stderr=subprocess.STDOUT).returncode:
            sys.exit('%s has failed, see %s/log.%s' % (command, c, command))


def total(c, time):
    """mean over the cells of density, the three momenta and energy"""
    out = []
    for name in ('rhoM', 'momentum', 'linearKE'):
        s = open('%s/%s/%s' % (c, time, name)).read()
        s = s[s.index('internalField') + 13:s.index('boundaryField')]
        if 'nonuniform' in s: s = s[s.index('('):]          # behind the number of cells
        v = [float(x) for x in re.findall(r'[-+]?\d[\d.]*(?:e[-+]?\d+)?', s)]
        m = 3 if name == 'momentum' else 1
        out += [math.fsum(v[k::m])/(len(v)//m) for k in range(m)]
    return out


def main():
    work = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else 'conservation')
    limit, bad = 1e-6, False
    print('largest of all steps          collision term: before    after |  box: mass      px        py        pz      energy')
    for name, *case in CASES:
        c = '%s/%s' % (work, re.sub(r'\W+', '_', name))
        make(c, *case)
        run('boltzmannFoam', c)
        log = open(c + '/log.boltzmannFoam').read()
        d = re.findall(r'Defect of the invariants\s*= (\S+) before the correction, (\S+) after', log)
        before, after = (max(float(x[i]) for x in d) for i in (0, 1)) if d else (float('nan'),)*2
        times = sorted((t for t in os.listdir(c) if re.fullmatch(r'[\d.]+(e-?\d+)?', t) and t != '0'), key=float)
        a = total(c, times[0])
        p = a[0]*math.sqrt(R*T0)
        unit = [a[0], p, p, p, a[4]]
        change = [max(abs(total(c, t)[i] - a[i]) for t in times[1:])/unit[i] for i in range(5)]
        good = after <= limit and max(change) <= limit and 'Correction has failed' not in log
        if name == 'Shakhov, two streams' and 'Loss frequency at its limit' not in log:
            print('  the limit of the loss frequency was not reached: this case tests nothing')
            good = False
        bad |= not good
        print('%-32s            %8.1e  %8.1e |       %s  %s' % (name, before, after, '  '.join('%8.1e' % x for x in change), 'ok' if good else 'FAILED'), flush=True)
    sys.exit(bad)


if __name__ == '__main__':
    main()
