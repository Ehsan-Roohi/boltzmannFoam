#pragma once
// From boltzmannFoam HS 0.7. Changed for the common solver: the nodes may be
// those of any grid with N, n, h, v and id(); id() is negative where nothing is
// stored, originOf() gives the first corner of the cube and motionOf() the velocity
// with which a node carries its molecules, which is the node itself on a lattice. Real is the type of
// the populations. The reflection itself is the same.
#include "elasticHS.hpp"
#include <memory>
namespace eb {
inline Vec originOf(const Lattice& L){return L.v[0];}
inline Vec motionOf(const Lattice& L,int j){return L.v[j];}
// Angular reflection on a Cartesian velocity cube. The positive prior is a
// trilinear interpolation of f/M at the reflected velocity, multiplied by M.
// Exponential tilting restores integrated incoming number, energy and the
// two tangential momentum fluxes. No interpolation of physical-space cells.
struct Mirror {
    struct Entry {int j;double a;};
    struct Node {int j,first,last;double vn;Vec phi;};
    std::vector<Node> in,out;
    std::vector<Entry> stencil;
    Arr q;
    static Vec cross3(const Vec& a,const Vec& b){
        return {{a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]}};
    }
    template<class Grid>
    explicit Mirror(const Grid& L,const Vec& normal,double beta) {
        const Vec first=originOf(L);
        Vec aux=std::abs(normal[0])<.8?Vec{{1,0,0}}:Vec{{0,1,0}};
        Vec a=cross3(normal,aux); double len=std::sqrt(dot(a,a));
        for(double& t:a)t/=len;
        const Vec b=cross3(normal,a);
        for(int j=0;j<L.N;++j){
            auto v=L.v[j];double vn=dot(v,normal);
            const double flow=dot(motionOf(L,j),normal);
            if(flow==0)continue;
            Node item{j,0,0,std::abs(flow),{{dot(v,a),dot(v,b),.5*dot(v,v)}}};
            if(flow>0){out.push_back(item);continue;}
            item.first=int(stencil.size());
            int k[3];double u[3];
            for(int l=0;l<3;++l) {
                double s=(v[l]-2*vn*normal[l]-first[l])/L.h;
                s=std::max(0.,std::min(s,double(L.n-1)));
                k[l]=std::min(int(s),L.n-2);u[l]=s-k[l];
            }
            double z=0;
            for(int mask=0;mask<8;++mask) {
                const int x=mask&1,y=(mask>>1)&1,w=(mask>>2)&1;
                int t=L.id(k[0]+x,k[1]+y,k[2]+w);
                const double weight=(x?u[0]:1-u[0])*(y?u[1]:1-u[1])*(w?u[2]:1-u[2]);
                if(weight<=0 || t<0 || dot(motionOf(L,t),normal)<=0)continue;
                const double r=beta*(dot(L.v[t],L.v[t])-dot(v,v));
                stencil.push_back({t,weight*std::exp(std::max(-60.,std::min(60.,r)))});
                z+=weight;
            }
            item.last=int(stencil.size());
            if(z>0)for(int t=item.first;t<item.last;++t)stencil[t].a/=z;
            in.push_back(item);
        }
        if(in.empty()||out.empty())throw std::runtime_error("velocity cube has incompatible normal support");
        q.resize(in.size());
    }
    static Vec solve(double H[3][3], Vec b) {
        for(int k=0;k<3;++k) {
            int p=k;
            for(int i=k+1;i<3;++i)if(std::abs(H[i][k])>std::abs(H[p][k]))p=i;
            if(std::abs(H[p][k])<1e-22)throw std::runtime_error("singular specular fit. Refine velocity grid");
            if(p!=k){for(int j=k;j<3;++j)std::swap(H[k][j],H[p][j]);std::swap(b[k],b[p]);}
            const double d=H[k][k];
            for(int j=k;j<3;++j)H[k][j]/=d;
            b[k]/=d;
            for(int i=0;i<3;++i)if(i!=k){
                double c=H[i][k];for(int j=k;j<3;++j)H[i][j]-=c*H[k][j];
                b[i]-=c*b[k];
            }
        }
        return b;
    }
    template<class Real,class Array>
    void reflect(const Real* g,Array& reflected) {
        double mass=0;Vec target{};
        for(const auto& o:out) {
            double f=o.vn*g[o.j];mass+=f;
            for(int i=0;i<3;++i)target[i]+=f*o.phi[i];
        }
        if(mass==0){for(const auto& a:in)reflected[a.j]=0.;return;}
        for(auto& t:target)t/=mass;
        double prior=0;
        for(std::size_t k=0;k<in.size();++k){
            const auto& a=in[k];double f=0;
            for(int m=a.first;m<a.last;++m)f+=g[stencil[m].j]*stencil[m].a;
            // Keep a positive reference for unsupported tails and grazing bins.
            q[k]=a.vn*std::max(f/mass,1.e-35*std::exp(-std::min(500.,a.phi[2])));
            prior+=q[k];
        }
        for(double& t:q)t/=prior;
        for(int rep=0;rep<45;++rep) {
            Vec mu{};
            for(std::size_t k=0;k<q.size();++k)for(int i=0;i<3;++i)mu[i]+=q[k]*in[k].phi[i];
            Vec r{};double err=0;
            for(int i=0;i<3;++i){r[i]=target[i]-mu[i];err=std::max(err,std::abs(r[i])/(1+std::abs(target[i])));}
            if(err<2e-12){
                for(std::size_t k=0;k<in.size();++k)reflected[in[k].j]=mass*q[k]/in[k].vn;
                return;
            }
            double cov[3][3]={};
            for(std::size_t k=0;k<q.size();++k)for(int i=0;i<3;++i)for(int j=0;j<3;++j)
                cov[i][j]+=q[k]*(in[k].phi[i]-mu[i])*(in[k].phi[j]-mu[j]);
            Vec dir=solve(cov,r);
            // Backtracking on the convex log-partition objective.
            const double slope=dot(dir,r);
            double frac=1,high=0,z=0;
            for(int line=0;line<50;++line,frac*=.5) {
                high=-1.e300;
                for(const auto& a:in)high=std::max(high,frac*dot(dir,a.phi));
                z=0;
                for(std::size_t k=0;k<q.size();++k)z+=q[k]*std::exp(frac*dot(dir,in[k].phi)-high);
                if(z>0 && high+std::log(z)-frac*dot(dir,target)<=-1.e-4*frac*slope+2e-14)break;
            }
            if(!(frac>1.e-15 && z>0))break;
            for(std::size_t k=0;k<q.size();++k)q[k]*=std::exp(frac*dot(dir,in[k].phi)-high)/z;
        }
        throw std::runtime_error("specular flux constraints not resolved. Increase velocity range or resolution");
    }
};
}
