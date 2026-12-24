#!/usr/bin/env python3
"""Case of boltzmannFoam HS 0.7 (constant/kineticProperties) to the common format.

usage: fromKineticProperties.py OLD_CASE NEW_CASE [CarlemanHardSphere|HardSphere]

Mesh, gas, inflow and walls keep their values in SI units. Both collision kernels
are entered, each with its own velocity grid: the lattice of the old case for
CarlemanHardSphere, a ball for HardSphere with the grid that the solver chooses by
default. Switch between them with BinaryCollisionModel in
constant/boltzmannProperties. Inflow profiles and transient cases are refused.
"""
import math, os, re, shutil, sys

KB = 1.380649e-23


def parse(text):
    """dictionary of an OpenFOAM dictionary; values are strings"""
    text = re.sub(r'//.*', '', re.sub(r'/\*.*?\*/', '', text, flags=re.S))
    tokens = re.findall(r'"[^"]*"|\([^()]*\)|[{};]|[^\s{};()]+', text)

    def block(i):
        d, words = {}, []
        while i < len(tokens):
            t = tokens[i]
            if t == '}':
                return d, i
            if t == '{':
                d[words[0]], i = block(i + 1)
                words = []
            elif t == ';':
                if words:
                    d[words[0]] = ' '.join(words[1:])
                words = []
            else:
                words.append(t)
            i += 1
        return d, i
    return block(0)[0]


def patches(case):
    """names and mesh types of the patches"""
    f = os.path.join(case, 'constant/polyMesh/boundary')
    if not os.path.exists(f):
        f = os.path.join(case, 'system/blockMeshDict')
    s = re.sub(r'//.*', '', open(f).read())
    if f.endswith('blockMeshDict'):
        s = s[s.index('boundary'):]
    else:
        s = s[s.index('('):]
    return re.findall(r'(\w+)\s*\{\s*type\s+(\w+)\s*;', s)


HEADER = '''FoamFile
{
    version     2.0;
    format      ascii;
    class       %s;
    object      %s;
}
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

'''


def main(old, new, model):
    d = parse(open(os.path.join(old, 'constant/kineticProperties')).read())
    num = lambda k, default=None: float(d.get(k, default))
    if d.get('transport', 'steadyDVM') != 'steadyDVM':
        sys.exit('only steadyDVM cases')
    models = d.get('boundaryModels', {})
    T0, n0, m = num('temperature'), num('numberDensity'), num('moleculeMass')
    L, kn = num('length'), num('Kn')
    sigma = math.sqrt(KB*T0/m)
    diameter = (math.sqrt(2)*math.pi*n0*kn*L)**-0.5
    stream = '(%s 0 0)' % d['speed']
    Tw = d.get('wallTemperature', d['temperature'])

    U, T, n, single = {}, {}, {}, {}
    for name, kind in patches(old):
        if kind in ('empty', 'cyclic', 'symmetryPlane', 'symmetry'):
            U[name] = T[name] = n[name] = kind
            continue
        spec = models.get(name, models.get('defaultWall') if kind == 'wall' else None)
        if spec is None:
            sys.exit('no boundary model for ' + name)
        what = spec['type']
        if what == 'profile':
            sys.exit('profiles have to be converted by hand: ' + name)
        U[name] = spec.get('U', '(0 0 0)' if kind == 'wall' else stream)
        T[name] = spec.get('T', Tw if what == 'diffuse' else d['temperature'])
        n[name] = '0' if what == 'vacuum' else spec.get('numberDensity', d['numberDensity'])
        if kind == 'wall':
            n[name] = '0'
            if what == 'specular':
                single[name] = 'SpecularReflection'
    opened = [n[k] for k, kind in patches(old) if kind == 'patch']

    os.makedirs(new + '/0'); os.makedirs(new + '/constant')
    shutil.copytree(old + '/system', new + '/system')
    if os.path.isdir(old + '/constant/polyMesh'):
        shutil.copytree(old + '/constant/polyMesh', new + '/constant/polyMesh')

    def field(name, cls, dim, zero, values):
        with open('%s/0/%s' % (new, name), 'w') as f:
            f.write(HEADER % (cls, name) + 'dimensions      %s;\n\ninternalField   uniform %s;\n\nboundaryField\n{\n' % (dim, zero))
            for k, v in values.items():
                if v in ('empty', 'cyclic', 'symmetryPlane', 'symmetry'):
                    f.write('    %s\n    {\n        type            %s;\n    }\n' % (k, v))
                else:
                    f.write('    %s\n    {\n        type            fixedValue;\n        value           uniform %s;\n    }\n' % (k, v))
            f.write('}\n')
    field('boundaryU', 'volVectorField', '[0 1 -1 0 0 0 0]', '(0 0 0)', U)
    field('boundaryT', 'volScalarField', '[0 0 0 1 0 0 0]', '0', T)
    if len(set(opened)) > 1 or '0' in opened:
        field('boundaryRhoN', 'volScalarField', '[0 -3 0 0 0 0 0]', '0', n)

    species = d.get('species', 'gas')
    sweeps = int(d.get('shakhovSweeps', 0))
    scheme = d.get('transportScheme', 'upwind')
    out = HEADER % ('dictionary', 'boltzmannProperties')
    out += '''// Converted from boltzmannFoam HS 0.7: %s

// Collision kernel: CarlemanHardSphere (discrete velocities) or HardSphere (fast
// spectral method). Each one uses the velocityGrid of its own coefficients.
BinaryCollisionModel            %s;

CarlemanHardSphereCoeffs
{
    velocityGrid                // all nodes of a cube, populations f h^3
    {
        type        lattice;
        nodes       %s;
        spacing     %.10g;      // %s sqrt(R T0)
        shift       %.10g;
    }
''' % (os.path.basename(os.path.normpath(old)), model, d['resolution'], num('velocitySpacing')*sigma, d['velocitySpacing'], num('velocityShift', 0)*sigma)
    if sweeps:
        out += '    shakhovBeta %s;\n' % d.get('shakhovBeta', '2')
    out += '''}

HardSphereCoeffs
{
    // velocityGrid of type ball: default
}

WallInteractionModel            MaxwellianThermal;

'''
    if single:
        out += 'patchWallInteractionModels\n{\n' + ''.join('    %-20s %s;\n' % e for e in single.items()) + '}\n\n'
    out += 'InflowBoundaryModel             %s;\n\n' % ('FreeStream' if opened else 'NoInflow')
    if opened:
        out += 'FreeStreamCoeffs\n{\n    numberDensities { %s %s; }\n}\n\n' % (species, d['numberDensity'])
    out += '''typeIdList                      (%s);

moleculeProperties
{
    %s
    {
        mass                            %s;
        diameter                        %.12g;
        internalDegreesOfFreedom        0;
        omega                           0.5;
    }
}

solution
{
    steady          yes;
    scheme          %s;
    tolerance       %s;
    referenceLength %s;
''' % (species, species, d['moleculeMass'], diameter, scheme, d['tolerance'], d['length'])
    for a, b in (('linearFraction', 'linearFraction'), ('hsResidualTolerance', 'hsResidualTolerance')):
        if a in d:
            out += '    %-15s %s;\n' % (b, d[a])
    if sweeps and model == 'CarlemanHardSphere':
        out += '    surrogate       Shakhov;\n    fullInterval    %d;\n' % (sweeps + 1)
    out += '}\n'
    open(new + '/constant/boltzmannProperties', 'w').write(out)

    open(new + '/system/boltzmannInitialiseDict', 'w').write(HEADER % ('dictionary', 'boltzmannInitialiseDict') + '''numberDensities
{
    %s %s;
}

velocity        %s;
temperature     %s;
''' % (species, d.get('initialNumberDensity', d['numberDensity']), d.get('initialVelocity', stream), d.get('initialTemperature', d['temperature'])))

    c = open(new + '/system/controlDict').read()
    c = re.sub(r'startFrom\s+\w+;', 'startFrom latestTime;', c)
    c = re.sub(r'(?m)^endTime\s+[^;]+;', 'endTime %s;' % d['maxIterations'], c)
    c = re.sub(r'writeInterval\s+[^;]+;', 'writeInterval %s;' % d['maxIterations'], c)
    open(new + '/system/controlDict', 'w').write(c)


if __name__ == '__main__':
    if len(sys.argv) not in (3, 4):
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else 'CarlemanHardSphere')
