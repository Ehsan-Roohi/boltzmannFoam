/* homogeneous DSMC (NTC, hard spheres) from two Maxwellians: moments against time */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
static uint64_t s[4];
static inline uint64_t rotl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
static inline double U01(void){uint64_t r=rotl(s[1]*5,7)*9,t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rotl(s[3],45);return (r>>11)*0x1.0p-53;}
static double G(void){double u=U01()+1e-300,v=U01();return sqrt(-2*log(u))*cos(2*M_PI*v);}
int main(int c,char**a){ /* N n m d dt steps every share1 U1 T1 U2 T2 seed */
  long N=atol(a[1]);double n=atof(a[2]),m=atof(a[3]),d=atof(a[4]),dt=atof(a[5]);int ns=atoi(a[6]),ev=atoi(a[7]);double sh=atof(a[8]),U1=atof(a[9]),T1=atof(a[10]),U2=atof(a[11]),T2=atof(a[12]);int seed=atoi(a[13]);
  s[0]=1234567+seed;s[1]=987654321;s[2]=5555;s[3]=77777;for(int i=0;i<1000;i++)U01();
  const double K=1.380649e-23,R=K/m,sig=M_PI*d*d;double(*v)[3]=malloc(sizeof(double)*3*N);long N1=(long)(sh*N+.5);
  for(long i=0;i<N;i++){double T=i<N1?T1:T2,U=i<N1?U1:U2,q=sqrt(R*T);v[i][0]=U+q*G();v[i][1]=q*G();v[i][2]=q*G();}
  double gmax=2000,rem=0;
  for(int st=0;;st++){
    if(st%ev==0){double M[3]={0};for(long i=0;i<N;i++)for(int k=0;k<3;k++)M[k]+=v[i][k]/N;double xx=0,yy=0,q=0,f4=0,A=0,B=0,C=0;for(long i=0;i<N;i++){double x=v[i][0]-M[0],y=v[i][1]-M[1],z=v[i][2]-M[2],c2=x*x+y*y+z*z;xx+=x*x;yy+=.5*(y*y+z*z);q+=.5*x*c2;f4+=c2*c2;double ax=sqrt(v[i][1]*v[i][1]+22500.)-150,az=sqrt(v[i][2]*v[i][2]+22500.)-150,e2=v[i][0]*v[i][0]+v[i][1]*v[i][1]+v[i][2]*v[i][2];A+=.5*(ax+az);B+=.5*(ax+az)*v[i][0];C+=.25*(ax+az)*e2;}
      double th=(xx+2*yy)/3/N;printf("%.6e %.4f %.6f %.6f %.6f %.6f %.6f %.6g %.6g\n",st*dt,th/R,xx/N/th,yy/N/th,q/N/pow(th,1.5),f4/N/15/th/th,A/N,B/N,C/N);fflush(stdout);}
    if(st==ns)break;double nc=0.5*n*sig*gmax*dt*N+rem;long k=(long)nc;rem=nc-k;
    for(long j=0;j<k;j++){long i=(long)(U01()*N),l;do l=(long)(U01()*N);while(l==i);double gx=v[i][0]-v[l][0],gy=v[i][1]-v[l][1],gz=v[i][2]-v[l][2],g=sqrt(gx*gx+gy*gy+gz*gz);if(g>gmax)gmax=g;
      if(U01()*gmax<g){double ct=2*U01()-1,sn=sqrt(1-ct*ct),ph=2*M_PI*U01();double hx=.5*g*ct,hy=.5*g*sn*cos(ph),hz=.5*g*sn*sin(ph),cx=.5*(v[i][0]+v[l][0]),cy=.5*(v[i][1]+v[l][1]),cz=.5*(v[i][2]+v[l][2]);v[i][0]=cx+hx;v[i][1]=cy+hy;v[i][2]=cz+hz;v[l][0]=cx-hx;v[l][1]=cy-hy;v[l][2]=cz-hz;}}
  }return 0;}
