/* DSMC in one dimension (NTC, hard spheres): cold gas set in motion along a diffuse wall at y = 0, the analogue in time of a leading edge.
   dsmc1d ncells H npart n m d U T Tw dt steps every seed  ->  time, J, tau, q, u arriving, e arriving per interval; profiles at the end of each interval in prof.<seed>.<k> */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
static uint64_t s[4];
static inline uint64_t rotl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
static inline double U01(void){uint64_t r=rotl(s[1]*5,7)*9,t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rotl(s[3],45);return (r>>11)*0x1.0p-53;}
static double G(void){double u=U01()+1e-300,v=U01();return sqrt(-2*log(u))*cos(2*M_PI*v);}
typedef struct{float y,x,v,z;}P; /* place, vx, vy, vz */
int main(int c,char**a){
  int nc=atoi(a[1]);double H=atof(a[2]);long N=atol(a[3]);double pr0=atof(a[4]),m=atof(a[5]),d=atof(a[6]),T2=atof(a[7]),T=atof(a[8]),Tw=atof(a[9]),dt=atof(a[10]);int ns=atoi(a[11]),ev=atoi(a[12]),seed=atoi(a[13]);
  s[0]=1234567+seed;s[1]=987654321;s[2]=5555;s[3]=77777;for(int i=0;i<1000;i++)U01();
  const double K=1.380649e-23,R=K/m,sig=M_PI*d*d,cq=sqrt(R*Tw),c2=sqrt(R*T2),dy=H/nc;(void)T;
  int M0=20000;double*cum=malloc(sizeof(double)*(M0+1));cum[0]=0;for(int i=0;i<M0;i++){double y=(i+.5)/M0,Ty=pow(pow(Tw,1.5)+(pow(T2,1.5)-pow(Tw,1.5))*y,2./3);cum[i+1]=cum[i]+pr0/(K*Ty)*H/M0;}
  const double fn=cum[M0]/N;double Et=0;
  P*p=malloc(sizeof(P)*N),*q=malloc(sizeof(P)*N);int*ct=malloc(sizeof(int)*(nc+1)),*cell=malloc(sizeof(int)*N);double*gm=malloc(sizeof(double)*nc),*rem=calloc(nc,sizeof(double));
  for(int i=0;i<nc;i++)gm[i]=1500;{int k=0;for(long i=0;i<N;i++){double q=(i+U01())*cum[M0]/N;while(k<M0-1&&cum[k+1]<q)k++;double y=(k+U01())/M0,Ty=pow(pow(Tw,1.5)+(pow(T2,1.5)-pow(Tw,1.5))*y,2./3),r=sqrt(R*Ty);p[i].y=y*H*(1-1e-7);p[i].x=r*G();p[i].v=r*G();p[i].z=r*G();}}
  double J=0,X=0,E=0,O=0;long nca=0,ncb=0;double (*pr)[6]=calloc(nc,sizeof(*pr));
  for(int st=1;st<=ns;st++){
    for(long i=0;i<N;i++){double y=p[i].y+p[i].v*dt;
      if(y<0){double tr=dt+p[i].y/p[i].v;double vx=p[i].x,vy=p[i].v,vz=p[i].z;J+=1;X+=vx;E+=.5*(vx*vx+vy*vy+vz*vz);
        p[i].x=cq*G();p[i].z=cq*G();p[i].v=cq*sqrt(-2*log(U01()+1e-300));O+=.5*(p[i].x*(double)p[i].x+p[i].z*(double)p[i].z+p[i].v*(double)p[i].v);y=p[i].v*(dt-tr);if(dt-tr<0)y=0;}
      if(y>=H){double tr=(H-p[i].y)/p[i].v;Et+=.5*(p[i].x*(double)p[i].x+p[i].v*(double)p[i].v+p[i].z*(double)p[i].z);p[i].x=c2*G();p[i].z=c2*G();p[i].v=-c2*sqrt(-2*log(U01()+1e-300));Et-=.5*(p[i].x*(double)p[i].x+p[i].v*(double)p[i].v+p[i].z*(double)p[i].z);y=H+p[i].v*(dt-tr);if(y>=H)y=H*(1-1e-7);if(y<0)y=0;}
      p[i].y=y;int k=(int)(y/dy);if(k>=nc)k=nc-1;cell[i]=k;}
    memset(ct,0,sizeof(int)*(nc+1));for(long i=0;i<N;i++)ct[cell[i]+1]++;for(int k=0;k<nc;k++)ct[k+1]+=ct[k];
    {int*w=malloc(sizeof(int)*nc);memcpy(w,ct,sizeof(int)*nc);for(long i=0;i<N;i++)q[w[cell[i]]++]=p[i];free(w);P*t=p;p=q;q=t;}
    for(int k=0;k<nc;k++){long b=ct[k],M=ct[k+1]-b;if(M<2)continue;double w=.5*M*(M-1)*fn*sig*gm[k]*dt/dy+rem[k];long l=(long)w;rem[k]=w-l;
      for(long j=0;j<l;j++){long i=b+(long)(U01()*M),h;do h=b+(long)(U01()*M);while(h==i);P*A=p+i,*B=p+h;double gx=A->x-B->x,gy=A->v-B->v,gz=A->z-B->z,g=sqrt(gx*gx+gy*gy+gz*gz);nca++;if(g>gm[k])gm[k]=g;
        if(U01()*gm[k]<g){ncb++;double co=2*U01()-1,sn=sqrt(1-co*co),ph=2*M_PI*U01(),hx=.5*g*co,hy=.5*g*sn*cos(ph),hz=.5*g*sn*sin(ph),cx=.5*(A->x+B->x),cy=.5*(A->v+B->v),cz=.5*(A->z+B->z);A->x=cx+hx;A->v=cy+hy;A->z=cz+hz;B->x=cx-hx;B->v=cy-hy;B->z=cz-hz;}}}
    if(st>ev*(st/ev)-0&&0){}
    if((st-1)%ev>=ev/2)for(long i=0;i<N;i++){int k=(int)(p[i].y/dy);if(k>=nc)k=nc-1;pr[k][0]++;pr[k][1]+=p[i].x;pr[k][2]+=p[i].v;pr[k][3]+=p[i].x*(double)p[i].x;pr[k][4]+=p[i].v*(double)p[i].v;pr[k][5]+=p[i].z*(double)p[i].z;}
    if(st%ev==0){double w=fn*m/(ev*dt);printf("%.6e %.7g %.7g %.7g %.5g\n",(st-.5*ev)*dt,J*w,(E-O)*w,-Et*w,J);Et=0;fflush(stdout);J=X=E=O=0;
      char f[99];sprintf(f,"prof.%d.%d",seed,st/ev);FILE*o=fopen(f,"w");int hs=ev-ev/2;for(int k=0;k<nc;k++){double M=pr[k][0]+1e-300,u=pr[k][1]/M,v=pr[k][2]/M;fprintf(o,"%.6e %.6g %.6g %.6g %.6g %.6g %.6g\n",(k+.5)*dy,M*fn/dy/hs,u,v,(pr[k][3]/M-u*u)/R,(pr[k][4]/M-v*v)/R,pr[k][5]/M/R);}fclose(o);memset(pr,0,nc*sizeof(*pr));}
  }
  fprintf(stderr,"collisions %ld of %ld attempts\n",ncb,nca);return 0;}
