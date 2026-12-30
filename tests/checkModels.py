"""Two time steps per model on a single homogeneous argon cell."""
import os, re, shutil, subprocess
from pathlib import Path
root=Path.cwd()
base=Path(os.environ["V14"])/"tutorials/discreteMethods/boltzmannFoam/scanlon2010/caseA_relaxation"
models=dict(GeneralizedSoftSphere='epsilonOverK 119.8;',LennardJones='epsilonOverK 119.8; bMaxSigma 3.5;',
    VariableSoftSphere='Tref 273.15; scatteringAlpha 1.4;',VariableHardSphere='Tref 273.15;',
    HardSphere='',Shakhov='',EllipsoidalBGK='',BGK='',NoBinaryCollision='',CarlemanHardSphere='')
def header(name):
    return "FoamFile\n{\n    version 2.0;\n    format ascii;\n    class dictionary;\n    object "+name+";\n}\n"
def write(name,s):
    Path(name).write_text(header(Path(name).name)+s)
def run(cmd):
    fp=Path("log."+cmd)
    with fp.open("w") as f:
        done=subprocess.run([cmd],stdout=f,stderr=subprocess.STDOUT)
    if done.returncode:
        print(fp.read_text()[-1600:])
        raise RuntimeError(cmd)
for model,coeffs in models.items():
    folder=root/model
    folder.mkdir()
    os.chdir(folder)
    os.environ["PWD"]=str(folder)
    for k in ('system','constant','0'):shutil.copytree(base/k,k)
    path=Path('system/blockMeshDict')
    path.write_text(path.read_text().replace('(40 1 1)','(1 1 1)'))
    write('system/boltzmannInitialiseDict',"""
numberDensities { Ar 2.7e25; }
temperature 273.15;
velocity (0 0 0);
beams
(
 (0.5 ((23.85 0 0) 272.24))
 (0.5 ((-23.85 0 0) 272.24))
);
""")
    grid='type lattice; nodes 12; spacing 200; shift 0;' if model=='CarlemanHardSphere' else 'type ball; centre (0 0 0); radius 1431; spacing 119.25;'
    d=3.405e-10 if model in ('GeneralizedSoftSphere','LennardJones') else 4.11e-10
    omega=.81 if model.startswith('Variable') else .5
    write('constant/boltzmannProperties',f"""
velocityGrid {{ {grid} }}
WallInteractionModel MaxwellianThermal;
BinaryCollisionModel {model};
{model}Coeffs {{ {coeffs} }}
InflowBoundaryModel NoInflow;
typeIdList (Ar);
moleculeProperties
{{
    Ar {{ mass 6.63e-26; diameter {d}; internalDegreesOfFreedom 0; omega {omega}; }}
}}
solution
{{
    steady no;
    timeScheme CrankNicolson;
    writeParcels yes;
}}
""")
    write('system/controlDict',"""
application boltzmannFoam;
startFrom startTime;
startTime 0;
stopAt endTime;
endTime 2e-11;
deltaT 1e-11;
writeControl timeStep;
writeInterval 1;
writeFormat ascii;
writePrecision 14;
timePrecision 14;
runTimeModifiable no;
""")
    print(model,flush=True)
    for cmd in ('blockMesh','boltzmannInitialise','boltzmannFoam'):run(cmd)
    log=Path("log.boltzmannFoam").read_text()
    assert 'Selecting BinaryCollisionModel '+model in log
    assert 'FOAM FATAL' not in log and 'Correction has failed' not in log
    assert len(re.findall(r'^Time = ',log,re.M))==2 and 'End' in log
    assert not re.search(r'\b(nan|inf)\b',log,re.I)
    if model in ('GeneralizedSoftSphere','LennardJones','VariableSoftSphere'):
        m=re.search(r'stress relaxation (\S+), heat-flux relaxation (\S+) of',log)
        assert m and max(abs(float(x)-1) for x in m.groups())<.005, m
        defects=re.findall(r'before the correction, (\S+) after it',log)
        assert defects and max(map(float,defects))<1.e-10
    print('\n'.join(l for l in log.splitlines() if 'relaxation ' in l or 'Defect of' in l))
print("All ten models OK")
