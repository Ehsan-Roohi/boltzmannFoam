"""Same grid and gas at each level, common tolerance, one solve per scheme."""
import re, os, tempfile, sys, shutil, csv
from pathlib import Path
from beamAccuracy import run
from boltzmannapp import cli, setup

def measure(folder,refine):
    os.chdir(folder)
    os.environ["PWD"]=str(folder)
    cfg=dict(shape="cylinder",quality="fast",method="Shakhov",mach=1.5,kn=1.,scheme="vanAlbada",
             tolerance=1.e-5,steps=180,cores=1,refine=refine)
    p=cli.problem(cfg)
    n=cli.prepare(p,'base')
    run(['boltzmannInitialise'],folder/'base')
    modes=list(setup.SCHEMES) if refine<2.5 else ['vanAlbada','TENO7','WENO5Z','upwind','CWENO5']
    results=[]
    for name in modes[10:]:
        case=folder/name
        shutil.copytree(folder/'base',case)
        f=case/'constant/boltzmannProperties'
        new,k=re.subn(r'(?m)^( *scheme +)vanAlbada;',r'\g<1>'+name+';',f.read_text())
        assert k==1
        f.write_text(new)
        try: log=run(['boltzmannFoam'],case,140)
        except Exception as e:
            print('::notice title=Incomplete::skipped,'+str(refine)+','+name+','+str(e)[:180]);continue
        hits=re.search(r'Extended transport: '+name+r' on (\d+) of (\d+) internal faces',log)
        cover=hits.groups() if hits else ('-','-')
        last=list(csv.DictReader((case/'postProcessing/boltzmannFoam/iterations.csv').open()))[-1]
        ok=bool(re.search(r'(?m)^\s*Converged\b',log))
        fx,q=map(float,re.findall(r': force\s+\(\s*([-\d.eE+]+)[^)]*\)\s+heat\s+([-\d.eE+]+)',log)[-1])
        results.append('tx,'+','.join(map(str,[refine,n,name,*cover,last['step'],int(ok),fx,q,last['auditDiagonal'],last['massBalance']])))
    for j in range(0,len(results),3):
        print('::notice title=Transport::'+' | '.join(results[j:j+3]),flush=True)
with tempfile.TemporaryDirectory() as tmp:
    try: measure(Path(tmp),float(sys.argv[1]))
    except Exception:
        import traceback
        print('::error title=Mesh::'+traceback.format_exc().replace('\n',' ')[-490:]);raise
