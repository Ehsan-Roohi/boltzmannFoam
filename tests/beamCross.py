from beamAccuracy import case
import tempfile, os, sys
from pathlib import Path

h='HardSphere'
c='CarlemanHardSphere'
runs={
    'v2':[('C2',2,None,c)],
    'v225':[('C225',2.25,None,c)],
    'kn':[('Kn01C',1.5,None,c,None,1.5,.1,100)],
    'm05':[('lowMC',1.5,None,c,None,.5)],
    'm3C':[('M3C',1,None,c,None,3),('M3C125',1.25,None,c,None,3)],
    'm3Cr':[('M3C15',1.5,None,c,None,3)],
    'm3':[('M3on',1,1.05,h,None,3,1,85),('M3off',1,0,h,None,3,1,85)],
    'm3on':[('M3on125',1.25,1.05,h,None,3,1,72)],
    'm3off':[('M3off125',1.25,0,h,None,3,1,72)],
    'm3ref':[('M3off15',1.5,0,h,None,3,1,72)],
}
os.sched_setaffinity(0,{min(os.sched_getaffinity(0))})
with tempfile.TemporaryDirectory() as td:
    for args in runs[sys.argv[1]]:
        try:case(Path(td),*args)
        except Exception as e:
            print("::error title=Comparison::"+str(e).replace("\n"," ")[:500])
            raise
