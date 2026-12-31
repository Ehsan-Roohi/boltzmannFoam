"""Check the v0.16.0 packaged operator on a fixed physical mesh. No changes to the solver."""
import os, re, sys, subprocess, tempfile, csv, time, json, hashlib
from pathlib import Path
import numpy as np
from hsConvergence import field

def run(argv,wd,limit=500):
    p=subprocess.run(argv,cwd=wd,env=dict(os.environ,PWD=str(wd)),timeout=limit,text=True,
                     stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
    if p.returncode: raise RuntimeError(p.stdout[-550:].replace('\n',' '))
    return p.stdout

def case(root,tag,factor,beam,method='HardSphere',rule=None,mach=1.5,kn=1,stop=120,tol=1e-5,scheme='vanAlbada'):
    folder=root/tag
    args=['boltzmannRun','cylinder','--case',tag,'--mach',str(mach),'--kn',str(kn),
          '--quality','fast','--velocity-refinement',str(factor),'--scheme',scheme,
          '--method',method,'--tolerance',str(tol),'--steps',str(stop),'--mesh-only','--cores','1']
    if method=='HardSphere':args.extend(['--hs-mode','direct' if beam else 'direct-unsplit'])
    out=run(args,root)
    n=int(re.search(r'(\d+) cells x',out)[1])
    prop=folder/'constant/boltzmannProperties'
    s=prop.read_text()
    if method=='HardSphere' and beam not in (0,1.05):
        s=s.replace('HardSphereCoeffs\n{','HardSphereCoeffs\n{\n    beamLimit '+str(beam)+';')
        assert 'beamLimit '+str(beam)+';' in s
    if rule:
        s,k=re.subn(r'angularRule\s+\d+;',f'angularRule {rule};',s)
        assert k==1
    if method=='CarlemanHardSphere':
        s=s.replace('    fullInterval','    surrogate none;\n    fullInterval')
        assert 'surrogate none;' in s
    prop.write_text(s)
    # Check geometry, gas and density across the solver families.
    mesh=folder/'constant/polyMesh'
    digest=hashlib.sha256()
    for k in ('points','owner','neighbour','faces'):
        digest.update((mesh/k).read_bytes())
    ctrl=folder/'system/controlDict'
    ctrl.write_text(ctrl.read_text().replace('writeInterval   50;', 'writeInterval   5;').replace('purgeWrite      2;', 'purgeWrite      0;'))
    run(['boltzmannInitialise'],folder)
    t=time.perf_counter()
    log=run(['boltzmannFoam'],folder)
    seconds=time.perf_counter()-t
    num=int(float(re.search(r'Number of parcels\s*=\s*([\d.+eE-]+)',log)[1]))//n
    h=list(csv.DictReader((folder/'postProcessing/boltzmannFoam/iterations.csv').open()))
    r=h[-1]; it=int(r['step'])
    delta=max(float(r[z]) for z in ('changeRhoN','changeMomentum','changeP'))
    audit=float(r['auditDiagonal']) if r['auditDiagonal'] else None
    bal=float(r['massBalance'])
    ok=bool(re.search(r'(?m)^\s*Converged\b',log)) and audit is not None and max(audit,bal,delta)<=tol
    fx,q=map(float,re.findall(r': force\s+\(\s*([-\d.eE+]+)[^)]*\)\s+heat\s+([-\d.eE+]+)',log)[-1])
    data=[tag,n,num,it,int(ok),delta,bal,audit,fx,q,round(seconds,3),digest.hexdigest()[:12]]
    print('::notice title=Load::load,'+','.join(str(x) for x in data),flush=True)
    mode=[]; changed=[];prev=None
    for d in sorted([x for x in folder.iterdir() if x.name.isdigit() and int(x.name)>0],key=lambda x:int(x.name)):
        if not (d/'collisionModes').is_file(): continue
        m=field(str(d/'collisionModes'),n)
        cat=np.sign(m)
        mode.append((int(d.name),int(sum(m<0)),int(sum(m==0))))
        if prev is not None: changed.append(int(sum(cat!=prev)))
        prev=cat
    print('::notice title=Modes::modes,'+tag+','+'|'.join('%d:%d:%d'%z for z in mode[-10:])+','+str(sum(changed)),flush=True)
    p=folder/'postProcessing/boltzmannFoam'/str(it)/'patchFlux.csv'
    if p.exists():
        print('::notice title=Patch::patch,'+tag+','+' '.join(p.read_text().splitlines()[-1:])[:240],flush=True)
    return data

sets={
    'C12':[('C12',1,None,'CarlemanHardSphere')],
    'C14':[('C14',1.25,None,'CarlemanHardSphere')],
    'C18':[('C18',1.5,None,'CarlemanHardSphere')],
    'cut':[('baseOn',1,1.05),('baseOff',1,0),('cut04',1,.4),('cut07',1,.7)],
    'fine':[('fineOff',2,0)],
    'angular':[('q50',1.5,0,'HardSphere',50),('q50coarse',1,0,'HardSphere',50)],
    'beam':[('fineOn',2,1.05,'HardSphere',None,1.5,1,55)],
    'low':[('Kn01off',1,0,'HardSphere',None,1.5,.1,95),('Kn01on',1,1.05,'HardSphere',None,1.5,.1,95)],
    'flow':[('lowMoff',1,0,'HardSphere',None,.5),('lowMon',1,1.05,'HardSphere',None,.5)],
    'tight':[('strictOff',1,0,'HardSphere',None,1.5,1,120,1.e-7),('strictOff15',1.5,0,'HardSphere',None,1.5,1,120,1.e-7)],
}
if __name__=='__main__':
    os.sched_setaffinity(0,{min(os.sched_getaffinity(0))})
    with tempfile.TemporaryDirectory() as tmp:
        for args in sets[sys.argv[1]]:
            try: case(Path(tmp),*args)
            except Exception as e:
                print('::error title=Case::'+args[0]+' '+str(e).replace('\n',' ')[:550],flush=True)
                raise
