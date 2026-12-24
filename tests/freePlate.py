#!/usr/bin/env python3
"""Free-molecular flow along a plate: what the velocity grid alone does to the loads.

One cubic cell with a diffuse plate at y = 0 and the free stream on the other
five faces, no collisions. A plate normal to y then receives the undisturbed free
stream (300 K, 1412.54 m/s, 1e20 1/m3 of mass 4.65e-26 kg; wall 500 K), and

    J = rho sqrt(R T/2 pi),  tau = J U,  q = J [U^2/2 + 2 R (T - Tw)]

exactly. Every error of the solver is one of the half-range sum over the nodes. The
plate can be turned against the nodes; the free stream turns with it.

usage: freePlate.py OUTPUT_FOLDER   (boltzmannFoam and blockMesh in the path)
"""
import csv, glob, math, os, subprocess, sys

R = 1.380649e-23/4.65e-26; U, T, Tw, rho = 1412.54, 300., 500., 4.65e-6
J = rho*math.sqrt(R*T/(2*math.pi)); TAU, Q = J*U, J*(U*U/2 + 2*R*(T - Tw)); A = math.sqrt(R*T)
HEAD = 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n'


def put(path, cls, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    open(path, 'w').write(HEAD % (cls, os.path.basename(path)) + text)


def case(d, grid, angle=0):
    c, s = math.cos(math.radians(angle)), math.sin(math.radians(angle))
    points = ' '.join('(%.12g %.12g %g)' % (x*c - y*s, x*s + y*c, z) for z in (0, 1) for x, y in ((0, 0), (1, 0), (1, 1), (0, 1)))
    stream = '(%.12g %.12g 0)' % (U*c, U*s)
    put(d + '/system/blockMeshDict', 'dictionary', 'vertices (' + points + ''');
blocks (hex (0 1 2 3 4 5 6 7) (1 1 1) simpleGrading (1 1 1));
boundary
(
    freeStream { type patch; faces ((0 4 7 3) (1 2 6 5) (3 7 6 2) (0 3 2 1) (4 5 6 7)); }
    plate { type wall; faces ((0 1 5 4)); }
);
''')
    put(d + '/system/controlDict', 'dictionary', 'application boltzmannFoam; startFrom latestTime; startTime 0; stopAt endTime; endTime 200; deltaT 1; writeControl timeStep; writeInterval 200; writePrecision 10;\n')
    put(d + '/system/fvSchemes', 'dictionary', 'ddtSchemes { default none; } gradSchemes { default Gauss linear; } divSchemes { default none; } laplacianSchemes { default none; } interpolationSchemes { default linear; } snGradSchemes { default corrected; }\n')
    put(d + '/system/fvSolution', 'dictionary', 'solvers {}\n')
    put(d + '/system/boltzmannInitialiseDict', 'dictionary', 'numberDensities { gas 1e20; } velocity ' + stream + '; temperature 300;\n')
    put(d + '/0/boundaryU', 'volVectorField', 'dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0);\nboundaryField { freeStream { type fixedValue; value uniform ' + stream + '; } plate { type fixedValue; value uniform (0 0 0); } }\n')
    put(d + '/0/boundaryT', 'volScalarField', 'dimensions [0 0 0 1 0 0 0]; internalField uniform 0;\nboundaryField { freeStream { type fixedValue; value uniform 300; } plate { type fixedValue; value uniform 500; } }\n')
    put(d + '/constant/boltzmannProperties', 'dictionary', '''velocityGrid { %s }
BinaryCollisionModel NoBinaryCollision; WallInteractionModel MaxwellianThermal; InflowBoundaryModel FreeStream;
FreeStreamCoeffs { numberDensities { gas 1e20; } }
typeIdList (gas); moleculeProperties { gas { mass 4.65e-26; diameter 4.17e-10; internalDegreesOfFreedom 0; omega 0.5; } }
solution { steady yes; scheme upwind; relaxation 0.7; tolerance 1e-5; }
''' % grid)


def main(out):
    os.makedirs(out)
    a = 1.5776247391919689*8*A        # the lattices of HS 0.7 have this width
    lattice = 'type lattice; nodes %d; spacing %.10g; oneSidedFluxes %s;'
    ball = 'type ball; centre (500 0 0); radius 2800; spacing %g; halfWidth 4620; oneSidedFluxes %s;'
    turned = 'type ball; centre (0 0 0); radius 3100; spacing %g; halfWidth 5100; oneSidedFluxes %s;'
    grids = []
    for rule, sizes in (('plain', (9, 13, 17, 33)), ('corrected', (9, 13, 17, 10, 12, 18))):
        grids += [('lattice %d^3, %s' % (n, rule), a/(n - 1), 0, lattice % (n, a/(n - 1), rule)) for n in sizes]
    grids += [('ball, ' + rule, h, 0, ball % (h, rule)) for rule in ('plain', 'corrected') for h in (270, 200, 150, 100)]
    grids += [('ball, ' + rule, 270, angle, turned % (270, rule)) for rule in ('plain', 'corrected') for angle in (2, 5, 10, 20, 45)]
    with open(out + '/freePlate.csv', 'w') as f:
        w = csv.writer(f); w.writerow(['grid', 'angle_deg', 'spacing_m_s', 'spacing_over_sqrtRT', 'nodes_stored', 'tau_Pa', 'exact_tau_Pa', 'tau_error_pct', 'q_W_m2', 'exact_q_W_m2', 'q_error_pct'])
        for i, (name, h, angle, grid) in enumerate(grids):
            d = '%s/run%d' % (out, i); case(d, grid, angle)
            for app in ('blockMesh', 'boltzmannInitialise', 'boltzmannFoam'):
                with open('%s/log.%s' % (d, app), 'w') as log:
                    subprocess.run([app, '-case', d], stdout=log, stderr=subprocess.STDOUT, check=True)
            log = open(d + '/log.boltzmannFoam').read()
            assert '\nConverged' in log, d
            nodes = int(log.split('parcels per cell')[1].split()[0])
            r = [x for x in csv.DictReader(open(glob.glob(d + '/postProcessing/boltzmannFoam/*/patchFlux.csv')[0])) if x['patch'] == 'plate'][0]
            along = math.cos(math.radians(angle)), math.sin(math.radians(angle))
            t, q = float(r['Fx_N'])*along[0] + float(r['Fy_N'])*along[1], float(r['heatIntoWall_W'])
            row = [name, angle, '%.5g' % h, '%.4f' % (h/A), nodes, '%.8g' % t, '%.8g' % TAU, '%.3f' % (100*(t/TAU - 1)), '%.8g' % q, '%.8g' % Q, '%.3f' % (100*(q/Q - 1))]
            w.writerow(row); print(*row, flush=True)


if __name__ == '__main__':
    main(sys.argv[1])
