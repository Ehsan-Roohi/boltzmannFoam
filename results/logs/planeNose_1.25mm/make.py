"""planar flat-nosed body with the cell sizes of case F: make.py new_folder base_cell_mm folder_of_the_tutorial_of_case_F"""
import sys, os, shutil, subprocess
T=sys.argv[3].rstrip('/')+'/'
c,h=sys.argv[1],float(sys.argv[2]); shutil.rmtree(c,ignore_errors=True); os.makedirs(c+'/0'); os.makedirs(c+'/constant'); shutil.copytree(T+'system',c+'/system')
for f in ('snappyHexMeshDict','surfaceFeatureExtractDict','decomposeParDict'): os.remove(c+'/system/'+f)
shutil.copy(T+'constant/boltzmannProperties',c+'/constant')
H=lambda cl,o:'FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       %s;\n    object      %s;\n}\n'%(cl,o)
X=(-15,20,40); Y=(0,10,45); P=[(x,y,z) for z in (0,1) for y in Y for x in X]; v=lambda i,j,k:i+3*j+9*k; n=lambda a,b:round((b-a)/h)
B=[(0,0),(0,1),(1,1)]; hexa='\n'.join('    hex (%s) (%d %d 1) simpleGrading (1 1 1)'%(' '.join(str(q) for q in (v(i,j,0),v(i+1,j,0),v(i+1,j+1,0),v(i,j+1,0),v(i,j,1),v(i+1,j,1),v(i+1,j+1,1),v(i,j+1,1))),n(X[i],X[i+1]),n(Y[j],Y[j+1])) for i,j in B)
f=lambda a,b:'(%d %d %d %d)'%(v(*a,0),v(*b,0),v(*b,1),v(*a,1))
pat=dict(flow=('patch',[f((0,0),(0,1)),f((0,1),(0,2)),f((0,2),(1,2)),f((1,2),(2,2)),f((2,1),(2,2))]),axis=('symmetryPlane',[f((0,0),(1,0))]),nose=('wall',[f((1,0),(1,1))]),barrel=('wall',[f((1,1),(2,1))]),frontAndBack=('empty',['(%s)'%' '.join(str(v(a,b,k)) for a,b in ((i,j),(i+1,j),(i+1,j+1),(i,j+1))) for i,j in B for k in (0,1)]))
open(c+'/system/blockMeshDict','w').write(H('dictionary','blockMeshDict')+'scale 1e-3;\nvertices\n(\n'+'\n'.join('    (%g %g %g)'%p for p in P)+'\n);\nblocks\n(\n'+hexa+'\n);\nedges ();\nboundary\n(\n'+'\n'.join('    %s { type %s; faces (%s); }'%(k,t,' '.join(q)) for k,(t,q) in pat.items())+'\n);\nmergePatchPairs ();\n')
W=lambda name,box:'    { name c0; type cellSet; action new; source boxToCell; sourceInfo { box %s; } }\n'%box
def level(k,boxes):
    s=''.join('    { name c%d; type cellSet; action %s; source boxToCell; box (%g %g -1) (%g %g 1); }\n'%(k,'new' if i==0 else 'add',*[.001*q for q in b]) for i,b in enumerate(boxes))
    open(c+'/system/topoSetDict.%d'%k,'w').write(H('dictionary','topoSetDict')+'actions\n(\n'+s+');\n')
    open(c+'/system/refineMeshDict.%d'%k,'w').write(H('dictionary','refineMeshDict')+'set c%d;\ncoordinateSystem global;\nglobalCoeffs { tan1 (1 0 0); tan2 (0 1 0); }\npatchLocalCoeffs { patch flow; tan1 (1 0 0); }\ndirections (tan1 tan2);\nuseHexTopology no;\ngeometricCut yes;\nwriteMesh no;\n'%k)
level(1,((13.75,0,20,15),(20,10,25,15),(25,10,40,13.75))); level(2,((18.75,0,20,11.25),(20,10,21.25,11.25)))
for q in ('T','U'):
    s=open(T+'0/boundary'+q).read(); i=s.index('boundaryField'); wall='type fixedValue; value uniform %s;'%('300' if q=='T' else '(0 0 0)')
    flow='type fixedValue; value uniform %s;'%('100' if q=='T' else '(1000 0 0)')
    s=s[:i]+'boundaryField\n{\n    flow { %s }\n    axis { type symmetryPlane; }\n    nose { %s }\n    barrel { %s }\n    frontAndBack { type empty; }\n}\n'%(flow,wall,wall); open(c+'/0/boundary'+q,'w').write(s)
def do(*a): 
    r=subprocess.run(a+('-case',c),stdout=open(c+'/log.'+a[0]+(a[-1][-1] if len(a)>1 and 'Dict' in a[-1] else ''),'w'),stderr=subprocess.STDOUT)
    if r.returncode: sys.exit('failed: '+' '.join(a))
do('blockMesh')
for k in (1,2): do('topoSet','-dict','system/topoSetDict.%d'%k); do('refineMesh','-overwrite','-dict','system/refineMeshDict.%d'%k)
do('checkMesh'); do('boltzmannInitialise')
