"""Small off/on tests on a truly multidimensional, periodic, uniform Cartesian mesh.
Use the named tagged branch's 1-D file writer for dictionaries only. Compare with t=0.
Run from a new directory with tests/ on PYTHONPATH and OpenFOAM v2512 DP sourced.
"""
from pathlib import Path
import math,sys,re,csv,os,struct
import numpy as np
from positiveTimeStep import make,run,fields,write,R,MASS

if __name__ == '__main__':
    if len(sys.argv)!=3 or sys.argv[1] not in ('2','3') or sys.argv[2] not in ('Shakhov','HardSphere'):
        raise SystemExit('Usage: periodicMoments.py 2|3 Shakhov|HardSphere')
    D=int(sys.argv[1])
    model=sys.argv[2]
else:
    D,model=2,'Shakhov'
N=6 if D==2 else 4
nz=1 if D==2 else N
H=1.25e-4
end=8.e-7
n=N*N*nz
Z,Y,X=np.meshgrid(*[(np.arange(j)+.5)*2*np.pi/j for j in (nz,N,N)],indexing='ij')
X,Y,Z=[v.ravel() for v in (X,Y,Z)]
rho=1e23*MASS*(1+.18*np.cos(X)*np.sin(Y)+.13*np.sin(Z))
U=np.column_stack([330*np.sin(X)*np.cos(Y)+230,270*np.sin(Y)*np.cos(X)-110,200*np.sin(Z) if D==3 else X*0])
T=300*(1+.25*np.sin(Y)*np.cos(X)+.12*np.sin(Z))
P=rho[:,None]*U
E=.5*rho*((U**2).sum(axis=1)+3*R*T)
ref=np.r_[rho.sum(),P.sum(axis=0),E.sum()]
units=np.r_[ref[0], np.repeat(np.sqrt(2*ref[0]*ref[-1]),3),ref[-1]]
def setup(p,steps,on):
    c=str(p)
    gas=[(a/MASS,b,t) for a,b,t in zip(rho,U[:,0],T)]
    make(c,gas,model,end/steps,steps,solution='initialMoments { mode match; } scheme vanAlbada; positiveTimeStep '+on+';',omega=.5 if model=='HardSphere' else .81,grid='velocityGrid { centre (0 0 0); radius 2200; spacing 240; }')
    a,b,h=N*H,N*H,nz*H
    faces='left { type cyclic; neighbourPatch right; faces ((0 4 7 3)); } right { type cyclic; neighbourPatch left; faces ((1 2 6 5)); } down { type cyclic; neighbourPatch up; faces ((0 1 5 4)); } up { type cyclic; neighbourPatch down; faces ((3 7 6 2)); } '
    faces+=('sides { type empty; faces ((0 3 2 1) (4 5 6 7)); }' if D==2 else 'front { type cyclic; neighbourPatch back; faces ((0 3 2 1)); } back { type cyclic; neighbourPatch front; faces ((4 5 6 7)); }')
    write(c+'/system/blockMeshDict','dictionary','scale 1; vertices ((0 0 0) (%g 0 0) (%g %g 0) (0 %g 0) (0 0 %g) (%g 0 %g) (%g %g %g) (0 %g %g)); blocks (hex (0 1 2 3 4 5 6 7) (%d %d %d) simpleGrading (1 1 1)); edges (); boundary (%s);\n'%(a,a,b,b,h,a,h,a,b,h,b,h,N,N,nz,faces))
    for f in (p/'0').iterdir():
        if not f.is_file():continue
        s=f.read_text()
        s=re.sub(r'\bsides\s*\{[^}]*\}', 'down { type cyclic; } up { type cyclic; } '+('sides { type empty; }' if D==2 else 'front { type cyclic; } back { type cyclic; }'),s)
        if f.name in ('momentum','linearKE'):
            vals='\n'.join(['(%.17g %.17g %.17g)'%tuple(v) for v in P] if f.name=='momentum' else ['%.17g'%v for v in E])
            k=s.index('(',s.index('internalField'))
            s=s[:k]+'(\n'+vals+'\n);\n'+s[s.index('boundaryField'):]
        f.write_text(s)
    if run('blockMesh',c):raise RuntimeError('mesh '+c)
    macros=np.r_[np.sum(fields(c,'0','rhoM')), np.array(fields(c,'0','momentum')).reshape(-1,3).sum(0), np.sum(fields(c,'0','linearKE'))]
    assert np.max(abs(macros-ref)/units)<1e-12
def examine(p,steps,on):
    c=str(p)
    setup(p,steps,on)
    code=run('boltzmannFoam',c)
    times=sorted([x.name for x in p.iterdir() if x.is_dir() and re.fullmatch(r'[\d.]+(e-?\d+)?',x.name) and float(x.name)>0],key=float)
    log=(p/'log.boltzmannFoam').read_text(errors='replace')
    passes=re.findall(r'Positive time step\s*= (\d+) passes',log)
    neg=0.;mindist=math.inf
    defects=np.zeros(5);out=None
    for t in times:
        with (p/t/'lagrangian/boltzmann/f').open('rb') as f:
            size,ncells,nv=struct.unpack('3i',f.read(12));f.read(16)
            assert size==8 and ncells==n
            v=np.fromfile(f,dtype='f8',count=ncells*nv).reshape(ncells,nv)
            assert np.isfinite(v).all() and np.min(v.sum(1))>0
            mindist=min(mindist,float(v.min()))
            neg=max(neg,float((-np.minimum(v,0.).sum(1)/v.sum(1)).max()))
        a=np.array(fields(c,t,'rhoM')); m=np.array(fields(c,t,'momentum')).reshape(-1,3); e=np.array(fields(c,t,'linearKE'))
        defects=np.maximum(defects,np.abs(np.r_[a.sum(),m.sum(0),e.sum()]-ref)/units)
        out=a
    complete=code==0 and len(times)==steps and abs(float(times[-1])-end)<1e-13 and (on=='no' or len(passes)==steps)
    return [D,model,on,steps,code,len(times),complete,mindist,neg,*defects,max(map(int,passes),default=0)],out if complete else None

if __name__ == '__main__':
    checks=[]
    with open('transient.csv','x') as fp:
        w=csv.writer(fp)
        w.writerow('dim model positive steps exit written complete fmin negmass mass px py pz energy maxpasses density_L1_pct'.split())
        reference=None
        for steps,on in ([(64,'yes'),(32,'yes'),(8,'yes'),(4,'yes'),(2,'yes'),(2,'no'),(8,'no'),(64,'no')] if model=='Shakhov' else [(2,'yes'),(2,'no')]):
            p=Path('run-'+str(steps)+'-'+on)
            if p.exists():raise FileExistsError(p)
            row,density=examine(p,steps,on)
            if steps==64 and on=='yes':reference=density
            if reference is not None and density is not None:row+=[100*np.abs(density-reference).sum()/reference.sum()]
            else:row+=['']
            if on=='yes':
                checks.append(bool(row[6] and row[7]>=0 and max(row[9:14])<1e-9))
            else:
                checks.append(bool(row[6] or 'density -' in (p/'log.boltzmannFoam').read_text()))
            w.writerow(row);fp.flush()
            print(*row,flush=True)

    if not checks or not all(checks):
        raise SystemExit('Check the positive step, t=0 conservation or control run')
    print('PERIODIC_OK')
