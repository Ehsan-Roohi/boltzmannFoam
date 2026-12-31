from beamAccuracy import case
import tempfile, os, sys, csv
from pathlib import Path

scheme=sys.argv[1]
os.sched_setaffinity(0,{min(os.sched_getaffinity(0))})
with tempfile.TemporaryDirectory() as td:
    for family, cap in [('Shakhov',650),('HardSphere',180)]:
        tag=family+'-'+scheme
        try:
            case(Path(td),tag,1,0,family,stop=cap,scheme=scheme)
            rows=list(csv.DictReader((Path(td)/tag/'postProcessing/boltzmannFoam/iterations.csv').open()))
            change=[max(float(r[z]) for z in ('changeRhoN','changeMomentum','changeP')) for r in rows]
            audit=[float(r['auditDiagonal']) for r in rows if r['auditDiagonal']]
            print('::notice title=Finish::tail,'+tag+','+','.join(map(str,[min(change[-20:]),max(change[-20:]),
                sum(not r['macroCFL'] for r in rows),len(audit),min(audit,default=None)])),flush=True)
        except Exception as exc:
            print('::error title=Scheme::'+str(exc).replace('\n',' ')[-320:])
            raise
