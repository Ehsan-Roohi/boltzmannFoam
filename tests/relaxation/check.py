import numpy as np
import math, csv, sys, re, subprocess, shutil, struct,os,json
from pathlib import Path
from scipy.integrate import simpson
from reference import T,p,n,mass,d,omega,theta,mu1,alpha
src=Path(os.environ['V14'])/'tutorials/discreteMethods/boltzmannFoam/scanlon2010/caseA_relaxation'
def run(cmd):
    fp=Path('log.'+cmd)
    with fp.open('w') as f: done=subprocess.run([cmd],stdout=f,stderr=subprocess.STDOUT)
    if done.returncode:
        print(fp.read_text()[-2000:])
        raise RuntimeError(cmd)
def header(n):
    return 'FoamFile\n{\n    version 2.0;\n    format ascii;\n    class dictionary;\n    object '+n+';\n}\n'
def write(path,content):
    Path(path).write_text(header(Path(path).name)+content)
def change(path,pattern,repl):
    a,k=re.subn(pattern,repl,Path(path).read_text())
    assert k==1
    Path(path).write_text(a)
def test(name,radius,h,b,dtau,N):
    st=math.sqrt(theta)
    folder=Path(name);folder.mkdir();os.chdir(folder);os.environ['PWD']=os.getcwd()
    for k in ('system','constant','0'):shutil.copytree(src/k,k)
    dt=dtau*mu1(1.)/p
    change('system/blockMeshDict',r'\(40 1 1\)','(1 1 1)')
    write('system/boltzmannInitialiseDict',f"""
numberDensities {{ Ar {n:.17g}; }}
temperature {T};
velocity (0 0 0);
beams
(
 (0.5 (({b*st:.17g} 0 0) {T*(1-b*b/3):.17g}))
 (0.5 (({-b*st:.17g} 0 0) {T*(1-b*b/3):.17g}))
);
""")
    write('constant/boltzmannProperties',f"""
velocityGrid {{ type ball; centre (0 0 0); radius {radius*st:.17g}; spacing {h*st:.17g}; }}
WallInteractionModel MaxwellianThermal;
BinaryCollisionModel VariableSoftSphere;
VariableSoftSphereCoeffs {{ Tref {T}; angularRule 50; scatteringAlpha {float(os.environ['VSS_ALPHA'])}; equilibriumTolerance 1e-10; }}
InflowBoundaryModel NoInflow;
typeIdList (Ar);
moleculeProperties
{{
    Ar {{ mass {mass:.17g}; diameter {d:.17g}; internalDegreesOfFreedom 0; omega {omega}; }}
}}
solution
{{
    steady no;
    timeScheme CrankNicolson;
    writeParcels yes;
    parcelProbes ((0.5e-6 0.0125e-6 0.0125e-6));
}}
""")
    write('system/controlDict',f"""
application boltzmannFoam;
startFrom startTime;
startTime 0;
stopAt endTime;
endTime {dt*N:.17g};
deltaT {dt:.17g};
writeControl timeStep;
writeInterval 1;
writeFormat ascii;
writePrecision 14;
timePrecision 14;
runTimeModifiable no;
""")
    run('blockMesh')
    run('boltzmannInitialise')
    # The text probe supplies the grid order. Subsequent samples use DP binary.
    info=np.loadtxt('0/lagrangian/boltzmann/f_0')
    change('constant/boltzmannProperties',r'    parcelProbes [^\n]+;', '')
    run('boltzmannFoam')
    log=Path('log.boltzmannFoam').read_text()
    assert 'Selecting BinaryCollisionModel VariableSoftSphere' in log and 'Parcels read from time 0' in log
    assert 'FOAM FATAL' not in log and 'Correction has failed' not in log
    print('\n'.join(l for l in log.splitlines() if 'relaxation ' in l or 'parcels per cell' in l or 'variable hard spheres:' in l))
    ar=re.search(r'at T = (\S+): stress relaxation (\S+), heat-flux relaxation (\S+) of the exact rate, residue at equilibrium (\S+)',log)
    assert ar
    Tcheck,ratio,heat_ratio,eqres=[float(i) for i in ar.groups()]
    times=sorted([z for z in Path('.').iterdir() if z.is_dir() and re.fullmatch('[0-9.eE+-]+',z.name)],key=lambda z:float(z.name))
    assert len(times)==N+1, (len(times),N)
    xyz=np.rint(info[:,:3]/(st*h)*2)*.5
    assert np.max(abs(xyz*st*h-info[:,:3]))<.0001
    xyz*=h
    xyz2=(xyz**2).sum(axis=1)
    moments=[]
    for j,z in enumerate(times):
        with (z/'lagrangian/boltzmann/f').open('rb') as fp:
            size,cells,count=struct.unpack('iii',fp.read(12))
            spacing,scale=struct.unpack('dd',fp.read(16))
            assert (size,cells,count)==(8,1,len(info)) and abs(spacing/(st*h)-1)<1.e-9
            f=np.fromfile(fp,dtype='f8',count=count)*scale*spacing**3
            assert len(f)==count and np.isfinite(f).all()
            if j==0: assert np.max(abs(info[:,3]*spacing**3-f))/f.max()<1.e-6
        rho=f.sum()
        U=f@xyz/rho
        anis=f@(xyz[:,0]**2-.5*(xyz[:,1]**2+xyz[:,2]**2))
        moments.append([float(z.name),rho,*U,f@xyz2,anis,-np.minimum(f,0.).sum()/rho])
    data=np.array(moments)
    t=data[:,0]
    assert np.allclose(t,np.arange(N+1)*dt,rtol=1e-10,atol=1.e-25)
    stress=data[:,6]/data[0,6]
    assert abs(data[0,6]/(data[0,1]*b*b)-1)<.01
    mu=p*simpson(stress,x=t)
    trap=p*np.sum(.5*(stress[1:]+stress[:-1])*np.diff(t))
    np.savetxt('relaxation.csv',np.column_stack([data,stress]),delimiter=',',
         header='t_s,rho_kgm3,ux_over_sigma,uy_over_sigma,uz_over_sigma,twice_energy_over_RT0,normal_stress_diff_over_RT0,negative_mass_fraction,stress_ratio',comments='')
    def change0(x):return float(np.max(abs(x/x[0]-1)))
    result=dict(name=name,gas='VSS',radius_sigma=radius,spacing_sigma=h,beam_sigma=b,dt_over_mu1p=dtau,
        steps=N,nodes=len(xyz),T_audit=Tcheck,T0_realized=T*data[0,5]/(3*data[0,1]),rho0_realized=data[0,1],
        stress_rate_ratio_to_model=ratio,heat_rate_ratio_to_model=heat_ratio,residual_equilibrium=eqres,
        mu1_from_audit=mu1(float(os.environ['VSS_ALPHA']))*(Tcheck/T)**omega/ratio,
        viscosity_area=mu,viscosity_area_trapezoid=trap,delta_vs_guide_percent=100*(mu/2.116e-5-1),
        final_normalized_stress=stress[-1],mass_drift=change0(data[:,1]),
        max_momentum_over_rho_sigma=float(abs(data[:,2:5]).max()),energy_drift=change0(data[:,5]),
        max_negative_mass_fraction=float(data[:,7].max()),mu1_VHS=mu1(1.),mu1_VSS=mu1(alpha))
    print(json.dumps(result,indent=2,allow_nan=False),flush=True)
    Path('result.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    os.chdir('..')
if __name__=='__main__':
    test(sys.argv[1],*map(float,sys.argv[2:6]),int(sys.argv[6]))
