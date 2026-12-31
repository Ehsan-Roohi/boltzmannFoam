"""Hard-sphere initial normal-stress decay in a periodic homogeneous mixture.
Velocity units s=sqrt(kT/m), time units 1/(n*pi*d^2*s)."""
import math, struct, os, re, sys, tempfile, shutil
from pathlib import Path
from beamAccuracy import field, run
import numpy as np

src=Path(__file__).resolve().parents[1]/'tutorials/discreteMethods/boltzmannFoam/scanlon2010/caseA_relaxation'
T=273.15
mass=66.3e-27
d=.411e-9
k=1.380649e-23
n=88415./(k*T)
st=math.sqrt(k*T/mass)
freq=n*math.pi*d*d*st
def write(f,body):
    f.write_text('FoamFile\n{\n version 2.0;\n format ascii;\n class dictionary;\n object '+f.name+';\n}\n'+body)

def exact(cold,q):
    # D(g)=gx^2-(gy^2+gz^2)/2. For HS, postcollision directions average to zero in D.
    # d<A>/dt=-n*pi*d^2*E[abs(g)*D(g)]/4. Like pairs give zero by symmetry.
    x,w=np.polynomial.hermite.hermgauss(q)
    x*=math.sqrt(2*(cold**2+1))
    w/=math.sqrt(math.pi)
    a=(6+x[:,None,None])**2
    b=x[None,:,None]**2+x[None,None,:]**2
    return np.einsum('i,j,k,ijk->',w,w,w,np.sqrt(a+b)*(a-b/2))/(2*6**2)

def discrete(xyz, f, h, stress):
    # Non-circular autocorrelation gives the weight of every initial relative velocity.
    i=np.rint((xyz-xyz.min(axis=0))/h).astype(int)
    shape=2*i.max(axis=0)+1
    a=np.zeros(tuple(shape))
    a[tuple(i.T)]=f
    assert abs(a.sum()-1)<1e-10
    p=np.fft.ifftn(np.abs(np.fft.fftn(a))**2).real
    x,y,z=np.meshgrid(*[(np.fft.fftfreq(k)*k*h)**2 for k in shape],indexing='ij',sparse=True)
    return np.sum(p*np.sqrt(x+y+z)*(x-(y+z)/2))/(4*stress)

def check(root,cold,h,beam):
    wd=root/('c%.2fh%.2fb%d'%(cold,h,beam));wd.mkdir()
    for s in ('system','constant','0'): shutil.copytree(src/s,wd/s)
    mesh=wd/'system/blockMeshDict'
    mesh.write_text(mesh.read_text().replace('(40 1 1)','(1 1 1)'))
    write(wd/'system/boltzmannInitialiseDict',f"""
numberDensities {{ Ar {n:.17g}; }}
temperature {T};
velocity (0 0 0);
beams ((0.25 (({4.5*st:.17g} 0 0) {T*cold**2:.17g})) (0.75 (({-1.5*st:.17g} 0 0) {T:.17g})));
""")
    prop=wd/'constant/boltzmannProperties'
    write(prop,f"""
velocityGrid {{ type ball; centre (0 0 0); radius {9*st:.17g}; spacing {h*st:.17g}; }}
WallInteractionModel MaxwellianThermal;
BinaryCollisionModel HardSphere;
HardSphereCoeffs {{ angularRule 50; equilibriumTolerance 0; beamLimit {1.05 if beam else 0}; }}
InflowBoundaryModel NoInflow;
typeIdList (Ar);
moleculeProperties {{ Ar {{ mass {mass:.17g}; diameter {d:.17g}; internalDegreesOfFreedom 0; omega 0.5; }} }}
solution {{
    steady no;
    timeScheme CrankNicolson;
    writeParcels yes;
    parcelProbes ((0.5e-6 0.0125e-6 0.0125e-6));
}}
""")
    # Use two second-order forward differences at t=0 (dt and 2*dt).
    dt=.000002/freq
    write(wd/'system/controlDict',f"""
application boltzmannFoam;
startFrom startTime;
startTime 0;
stopAt endTime;
endTime {dt*4:.17g};
deltaT {dt:.17g};
writeControl timeStep;
writeInterval 1;
writeFormat ascii;
writePrecision 14;
timePrecision 14;
runTimeModifiable no;
""")
    run(['blockMesh'],wd);run(['boltzmannInitialise'],wd)
    info=np.loadtxt(wd/'0/lagrangian/boltzmann/f_0')
    prop.write_text(re.sub(r'    parcelProbes [^\n]+;','',prop.read_text()))
    log=run(['boltzmannFoam'],wd)
    times=sorted([z for z in wd.iterdir() if z.is_dir() and re.fullmatch('[0-9.eE+-]+',z.name)],key=lambda z:float(z.name))
    assert len(times)==5
    xyz=np.rint(info[:,:3]/(st*h)*2)*.5*h
    assert np.max(abs(xyz*st-info[:,:3]))<.01
    rho=[];a=[];mom=[];en=[];mode=[]
    for j,z in enumerate(times):
        with (z/'lagrangian/boltzmann/f').open('rb') as fp:
            sz,cell,count=struct.unpack('iii',fp.read(12));spacing,scale=struct.unpack('dd',fp.read(16))
            assert sz==8 and cell==1 and count==len(info)
            f=np.fromfile(fp,dtype='f8',count=count)*scale*spacing**3
        rho.append(f.sum());f=f/rho[-1]
        u=f@xyz;v2=(xyz-u)**2
        mom.append(u);en.append(f@(xyz**2).sum(axis=1))
        a.append(f@(v2[:,0]-.5*(v2[:,1]+v2[:,2])))
        if not j: check_pairs=discrete(xyz,f,h,a[0])
        if j and (z/'collisionModes').exists(): mode.append(int(field(str(z/'collisionModes'),1).item()))
    rate=lambda j:(3*a[0]-4*a[j]+a[2*j])/(2*j*dt*freq*a[0])
    ref=exact(cold,80)
    assert abs(ref-exact(cold,56))<1e-5
    dev=max(np.max(np.abs(np.array(rho)/rho[0]-1)),np.max(np.abs(np.array(en)/en[0]-1)),np.max(np.abs(np.array(mom)-mom[0])))
    print('::notice title=Initial rate::box,'+','.join(map(str,[cold,h,beam,count,mode[0] if mode else 'missing',
       ref,rate(1),100*(rate(1)/ref-1),abs(rate(2)-rate(1)),a[0],dev,
       en[0],6.75+3*(.25*cold**2+.75),np.linalg.norm(mom[0]),rho[0]/(mass*n),min(mode),max(mode),
       check_pairs,100*(rate(1)/check_pairs-1)])),flush=True)

with tempfile.TemporaryDirectory() as t:
    fails=0
    for sig in [dict(boxA=.45,boxB=.8,boxC=.30,boxD=.6)[sys.argv[1]]]:
        for h in [1.2,1.,.85,.6,3/7]:
            for beam in (1,0):
                try:check(Path(t),sig,h,beam)
                except Exception as e:
                    import traceback
                    fails+=1
                    print('::error title=Box::'+str((sig,h,beam))+' '+traceback.format_exc().replace('\n',' ')[-420:])
                    if fails>=2:raise
    if fails:raise RuntimeError('unresolved cases')
