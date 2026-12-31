"""Is the coarse steady iteration sensitive to the macroscopic accelerator?"""
from beamAccuracy import run
import re, tempfile, csv
from pathlib import Path

with tempfile.TemporaryDirectory() as t:
    for scheme in ['vanAlbada','CWENO5','TENO7','TENO5']:
        root=Path(t)
        folder=root/scheme
        run(['boltzmannRun','cylinder','--case',scheme,'--mach','1.5','--kn','1','--quality','fast',
             '--scheme',scheme,'--method','Shakhov','--tolerance','1e-5','--steps','650',
             '--mesh-only','--cores','1'],root)
        prop=folder/'constant/boltzmannProperties'
        s=prop.read_text()
        s,n=re.subn(r'(?m)^(\s*solution\s*\{)',r'\1\n    acceleration none;',s)
        assert n==1
        prop.write_text(s)
        run(['boltzmannInitialise'],folder)
        log=run(['boltzmannFoam'],folder)
        assert 'acceleration none' in log
        rows=list(csv.DictReader((folder/'postProcessing/boltzmannFoam/iterations.csv').open()))
        change=[max(float(r[z]) for z in ('changeRhoN','changeMomentum','changeP')) for r in rows]
        r=rows[-1]
        success=bool(re.search(r'(?m)^\s*Converged\b',log))
        print('::notice title=Without macros::nomacro,'+','.join(map(str,[scheme,r['step'],int(success),
              change[-1],r['massBalance'],r['auditDiagonal'],min(change[-20:]),max(change[-20:])])),flush=True)
