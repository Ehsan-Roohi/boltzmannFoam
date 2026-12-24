#pragma once
// Conservative finite-velocity Carleman quadrature. p_i includes the velocity
// cell volume. Coordinate axes, face and body diagonals represent the 13
// unoriented lines in the 26-point spherical rule.
#include <cmath>
#include <algorithm>
#include <map>
#include <array>
#include <vector>
#include <stdexcept>
#include <numeric>
#include <iostream>
#include <iomanip>
#include <fstream>
namespace eb {
using Vec=std::array<double,3>;
using Arr=std::vector<double>;
using I3=std::array<int,3>;
inline double dot(const Vec&a,const Vec&b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
struct Edge {int i,j;};
struct Plane {int first,last;double w;};
struct Lattice {
    int n,N;
    double h;
    std::vector<Vec> v;
    std::vector<Plane> planes;
    std::vector<Edge> edges;
    int id(int x,int y,int z) const {return (x*n+y)*n+z;}
    Lattice(int size,double spacing,double offset=0):n(size),N(n*n*n),h(spacing),v(N) {
        if(n<5||n>65||!(h>0))throw std::runtime_error("lattice dimensions");
        const double c=(n-1)*.5;
        for(int x=0;x<n;++x)for(int y=0;y<n;++y)for(int z=0;z<n;++z)
            v[id(x,y,z)]={{(x-c)*h+offset,(y-c)*h,(z-c)*h}};
        for(int a=0;a<=1;++a)for(int b=-1;b<=1;++b)for(int d=-1;d<=1;++d) {
            if(!a&&(b<0||(!b&&d<=0)))continue;
            int norm=a*a+b*b+d*d;
            double wt=norm==1?1./21:(norm==2?4./105:9./280);
            for(int l=1;l<n;++l) {
                std::map<int,std::vector<Edge>> sets;
                for(int x=0;x<n;++x)for(int y=0;y<n;++y)for(int z=0;z<n;++z) {
                    int X=x+l*a,Y=y+l*b,Z=z+l*d;
                    if(X<0||X>=n||Y<0||Y>=n||Z<0||Z>=n)continue;
                    sets[x*a+y*b+z*d].push_back({id(x,y,z),id(X,Y,Z)});
                }
                for(auto& block:sets) {
                    const auto& ar=block.second;
                    if(ar.size()<2)continue;
                    int from=edges.size();
                    edges.insert(edges.end(),ar.begin(),ar.end());
                    planes.push_back({from,int(edges.size()),2*std::sqrt(2.)*wt*l*h*norm*std::sqrt(double(norm))});
                }
            }
        }
    }
    void collide(const double* p,double* gain,double* loss) const {
        std::fill_n(gain,N,0.);std::fill_n(loss,N,0.);
        for(const auto& s:planes) {
            double lo=0,hi=0;
            const Edge* start=edges.data()+s.first;const Edge* end=edges.data()+s.last;
            for(const Edge* e=start;e!=end;++e){lo+=p[e->i];hi+=p[e->j];}
            lo*=s.w;hi*=s.w;
            if(lo==0&&hi==0)continue;
            for(const Edge* e=start;e!=end;++e) {
                gain[e->i]+=lo*p[e->j];loss[e->i]+=hi;
                gain[e->j]+=hi*p[e->i];loss[e->j]+=lo;
            }
        }
    }
};
struct Moments {
    double n=0,T=0,tx=0,ty=0,tz=0;
    Vec u{};
    Moments(const Lattice& lat,const double*p) {
        for(int j=0;j<lat.N;++j) {
            const auto& c=lat.v[j];
            n+=p[j];
            for(int k=0;k<3;++k)u[k]+=p[j]*c[k];
            tx+=p[j]*c[0]*c[0];ty+=p[j]*c[1]*c[1];tz+=p[j]*c[2]*c[2];
        }
        if(!(n>0))throw std::runtime_error("bad density");
        for(double& x:u)x/=n;
        tx=tx/n-u[0]*u[0];ty=ty/n-u[1]*u[1];tz=tz/n-u[2]*u[2];
        T=(tx+ty+tz)/3;
    }
};
struct Relax {
    Lattice L;
    Arr p,avg,gain,loss;
    double error=0;
    int frozen=0;
    int plus,minus;
    Relax(int radius,int beam,int axis=0):L(2*radius+1,std::sqrt(3.)/beam),p(L.N),avg(L.N),gain(L.N),loss(L.N) {
        if(beam<3||beam%3||beam>=radius)throw std::runtime_error("beam index must be a positive multiple of three smaller than radius");
        if(axis<0||axis>2)throw std::runtime_error("beamAxis must be 0, 1 or 2");
        int stride=axis==0?L.n*L.n:(axis==1?L.n:1);
        const int origin=L.id(radius,radius,radius);
        plus=origin+stride*beam;minus=origin-stride*beam;
        p[plus]=p[minus]=.5;
    }
    void run(double dt,int steps,int start,double sigma,double lambda,std::ostream& hist) {
        if(!(steps>start&&start>0&&lambda>0&&dt>0&&sigma>0))throw std::runtime_error("invalid averaging range");
        const double dt0=dt*sigma/lambda;
        hist<<"step,seconds,Tx_over_T0,Ty_over_T0,Tz_over_T0,mean_T_over_T0,massError,meanSpeedDrift,L1step,minPopulation\n";
        double last=0;
        int count=0;
        for(int it=0;it<=steps;++it) {
            if(it<12||it%25==0||it==start||it==steps||it==frozen) {
                Moments m(L,p.data());
                double speed=std::sqrt(dot(m.u,m.u));
                error=std::max(error,std::max(std::abs(m.n-1),std::max(speed,std::abs(m.T-1))));
                hist<<std::setprecision(14)<<it<<","<<it*dt<<","<<m.tx<<","<<m.ty<<","<<m.tz<<","<<m.T<<","<<m.n-1<<","<<speed<<","<<last<<","<<*std::min_element(p.begin(),p.end())<<"\n";
                if(error>1e-9)throw std::runtime_error("homogeneous conservation");
            }
            if(it>=start && it<steps) {
                if(frozen) {
                    for(int j=0;j<L.N;++j)avg[j]+=(steps-it)*p[j];
                    count+=steps-it;it=steps-1;
                } else {
                    for(int j=0;j<L.N;++j)avg[j]+=p[j];
                    ++count;
                }
            }
            if(it==steps)break;
            if(frozen){if(it<start)it=start-1;continue;}
            L.collide(p.data(),gain.data(),loss.data());
            last=0;
            for(int j=0;j<L.N;++j) {
                double delta=dt0*(gain[j]-p[j]*loss[j]);
                p[j]+=delta;last+=std::abs(delta);
                if(!(p[j]>=0&&std::isfinite(p[j])))throw std::runtime_error("negative population in homogeneous relaxation");
            }
            if(last<1e-14)frozen=it+1;
        }
        if(count!=steps-start)throw std::runtime_error("sample count");
        for(double& x:avg)x/=count;
    }
};
} // namespace eb
