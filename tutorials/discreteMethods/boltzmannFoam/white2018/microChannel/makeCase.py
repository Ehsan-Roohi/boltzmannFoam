"""Pressure-driven flow in a plane channel, section 5.4 of the dsmcFoam+ paper: length/height 20,
pressure ratio 3, gas and wall at 300 K. Writes a case.

    python3 makeCase.py name delta_m [scale [spacing [radius [angle [model [tolerance]]]]]]

delta_m   sqrt(pi)/(2 Kn), Kn the mean of the Knudsen numbers at inlet and outlet, with the mean
          free path of the hard spheres and the height of the channel
scale     of the size of the cells, 1
spacing   of the velocity nodes in units of sqrt(R T), 0.4
radius    of the ball of velocity nodes, 4.8
angle     in degrees by which the channel is turned against the velocity nodes, 33.7. Molecules that
          fly almost along the channel carry much of the flow at large Knudsen numbers; in a turned
          channel the nodes offer many more directions close to that of the walls.
"""
import os,sys,math
a=sys.argv; name=a[1]; dm=float(a[2]); s=float(a[3]) if len(a)>3 else 1.; hv=float(a[4]) if len(a)>4 else .4
rad=float(a[5]) if len(a)>5 else 4.8; ang=math.radians(float(a[6]) if len(a)>6 else 33.7); model=a[7] if len(a)>7 else 'HardSphere'; tol=a[8] if len(a)>8 else '2e-6'
kB=1.380649e-23; m=4.65e-26; d=4.17e-10; T=300.; R=kB/m
h=0.4e-6; L=20*h; dz=h/5                       # height of the tutorial microScaleTestCase
Kn_in=math.sqrt(math.pi)/(4*dm)                # mean of inlet and outlet Kn = 2 Kn_in = sqrt(pi)/(2 dm)
lam=Kn_in*h; n_in=1/(math.sqrt(2)*math.pi*d*d*lam); p_in=n_in*kB*T; p_out=p_in/3
def sizes(L,a,b):
    if abs(a-b)<1e-9*L or a>=L/2: return max(2,round(L/min(a,L/2))),1.
    r=(L-a)/(L-b); n=max(2,round(1+math.log(b/a)/math.log(r))); return n,b/a
# half a height: first cell at the wall, last in the middle
yw=min(.045*h,max(.35*lam,.012*h))*s; ym=min(.09*h,max(1.2*lam,.04*h))*s
ny,gy=sizes(h/2,yw,ym)
xe=min(.20*h,max(.6*lam,.08*h))*s; xm=.36*h*s
nx,gx=sizes(L/2,xe,xm)
X=[-L/2,0,L/2]; Y=[-h/2,0,h/2]
c,si=math.cos(ang),math.sin(ang)
for q in ('system','constant','0'): os.makedirs(name+'/'+q,exist_ok=True)
def head(o,cl='dictionary'): return 'FoamFile\n{\n    version 2.0;\n    format ascii;\n    class %s;\n    object %s;\n}\n\n'%(cl,o)
v=[];idx={}
for k in (0,1):
    for j in range(3):
        for i in range(3): idx[i,j,k]=len(v); v.append((c*X[i]-si*Y[j],si*X[i]+c*Y[j],k*dz))
B=[];w=[];inl=[];out=[]
for j in (0,1):
    for i in (0,1):
        q=[idx[i,j,0],idx[i+1,j,0],idx[i+1,j+1,0],idx[i,j+1,0],idx[i,j,1],idx[i+1,j,1],idx[i+1,j+1,1],idx[i,j+1,1]]
        B.append('    hex (%s) (%d %d 1) simpleGrading (%.8g %.8g 1)'%(' '.join(map(str,q)),nx,ny,gx if i==0 else 1/gx,gy if j==0 else 1/gy))
        f=lambda *t:'(%d %d %d %d)'%t
        if i==0: inl.append(f(q[0],q[4],q[7],q[3]))
        if i==1: out.append(f(q[1],q[2],q[6],q[5]))
        if j==0: w.append(f(q[0],q[1],q[5],q[4]))
        if j==1: w.append(f(q[3],q[7],q[6],q[2]))
def patch(n,t,fs): return '    %s\n    {\n        type %s;\n        faces\n        (\n%s\n        );\n    }\n'%(n,t,'\n'.join('            '+z for z in fs))
open(name+'/system/blockMeshDict','w').write(head('blockMeshDict')+'scale 1;\n\nvertices\n(\n'+'\n'.join('    (%.9g %.9g %.9g)'%p for p in v)+'\n);\n\nblocks\n(\n'+'\n'.join(B)+'\n);\n\nedges ();\n\nboundary\n(\n'+patch('walls','wall',w)+patch('inlet','patch',inl)+patch('outlet','patch',out)+');\n\ndefaultPatch { name frontAndBack; type empty; }\n\nmergePatchPairs ();\n')
open(name+'/system/controlDict','w').write(head('controlDict')+'application boltzmannFoam;\nstartFrom latestTime;\nstartTime 0;\nstopAt endTime;\nendTime 600;\ndeltaT 1;\nwriteControl timeStep;\nwriteInterval 50;\npurgeWrite 1;\nwriteFormat ascii;\nwritePrecision 8;\nwriteCompression off;\ntimeFormat general;\ntimePrecision 6;\nrunTimeModifiable yes;\n')
open(name+'/system/fvSchemes','w').write(head('fvSchemes')+'ddtSchemes { default none; }\ngradSchemes { default none; }\ndivSchemes { default none; }\nlaplacianSchemes { default none; }\ninterpolationSchemes { default linear; }\nsnGradSchemes { default none; }\n')
open(name+'/system/fvSolution','w').write(head('fvSolution'))
open(name+'/system/boltzmannInitialiseDict','w').write(head('boltzmannInitialiseDict')+'numberDensities { N2 %.8g; }\ntemperature 300;\nvelocity (0 0 0);\n'%(2/3*n_in))
def field(o,cl,dim,q): return head(o,cl)+'dimensions %s;\ninternalField uniform %s;\nboundaryField\n{\n    walls { type fixedValue; value uniform %s; }\n    inlet { type fixedValue; value uniform %s; }\n    outlet { type fixedValue; value uniform %s; }\n    frontAndBack { type empty; }\n}\n'%(dim,q,q,q,q)
open(name+'/0/boundaryT','w').write(field('boundaryT','volScalarField','[0 0 0 1 0 0 0]','300'))
open(name+'/0/boundaryU','w').write(field('boundaryU','volVectorField','[0 1 -1 0 0 0 0]','(0 0 0)'))
th=math.sqrt(R*T)
open(name+'/constant/boltzmannProperties','w').write(head('boltzmannProperties')+'''// Pressure-driven flow in a plane channel, length/height 20, pressure ratio 3
// (C. White et al., Comput. Phys. Commun. 224, 2018, section 5.4); hard spheres,
// delta_m = %g, mean free path at the inlet %.4g m

velocityGrid { type ball; centre (0 0 0); radius %.2f; spacing %.3f; }

WallInteractionModel            MaxwellianThermal;
BinaryCollisionModel            %s;
InflowBoundaryModel             SubsonicPressure;
SubsonicPressureCoeffs
{
    inlet  { pressure %.8g; temperature 300; }
    outlet { pressure %.8g; }
}
typeIdList                      (N2);
moleculeProperties
{
    N2 { mass %g; diameter %g; internalDegreesOfFreedom 0; omega 0.5; }
}
solution { steady yes; tolerance %s; massTolerance 1e-3; relaxation 0.5; }
'''%(dm,lam,rad*th,hv*th,model,p_in,p_out,m,d,tol))
open(name+'/case.txt','w').write('%.9g %.9g %.9g %.9g %.9g %.9g %.9g\n'%(dm,Kn_in,p_in,p_out,h,L,dz))
print(name,'delta_m',dm,'Kn_in %.4g'%Kn_in,'p_in %.5g Pa'%p_in,'cells',4*nx*ny,'(%d x %d)'%(2*nx,2*ny))
