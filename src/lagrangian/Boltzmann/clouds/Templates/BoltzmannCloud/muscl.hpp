#pragma once
// From boltzmannFoam HS 0.7. Changed for the common solver: the reconstruction is
// in Slope::incrementFrom, which takes the populations through a function and in
// either precision, so that neighbours behind a processor or cyclic patch can lie
// in another array. The formulas are the same.
#include "elasticHS.hpp"
#include <limits>

namespace eb {
// Geometry relative to the donor cell. Across a translational periodic
// boundary, neighbourOffset includes the translation into the donor frame.
struct Side {
    int peer;
    Vec toFace,neighbourOffset;
};
inline Vec sub3(const Vec& x,const Vec& y) {
    return {{x[0]-y[0],x[1]-y[1],x[2]-y[2]}};
}
inline Vec mul3(Vec x,double a) {
    for(double& y:x)y*=a;
    return x;
}
struct Slope {
    // Either a collinear MUSCL pair or an inverse-distance weighted LS row.
    int front=-1,back=-1;
    double fp=0,bp=0;
    struct Term {int peer;double weight;};
    std::vector<Term> terms;
    bool interior=false;
    explicit Slope(const std::vector<Side>& sides,const Side& face):interior(face.peer>=0){
        const double r=std::sqrt(dot(face.toFace,face.toFace));
        if(!(r>0))return;
        const auto u=mul3(face.toFace,1/r);
        // Use a one-dimensional stencil only if the face itself lies on
        // the line through the donor and its peer (or an outside face).
        for(const Side& s:sides)if(s.peer>=0){
            const auto& d=s.neighbourOffset;
            const double d2=dot(d,d),p=dot(u,d);
            if(!(d2>0&&p*p>=(1.-1.e-12)*d2))continue;
            if(p>0&&s.peer==face.peer){front=s.peer;fp=r/p;}
            if(p<0&&-r/p>bp){back=s.peer;bp=-r/p;}
        }
        if((front>=0&&back>=0)||(!interior&&back>=0))return;
        // A one-sided pair is appropriate on a row ending at a boundary.
        // For unstructured stencils use all independent neighbour directions.
        if(front>=0){
            for(const auto& s:sides)if(s.peer<0){
                const double p=dot(u,s.toFace);
                if(p<0 && p*p>=(1.-1.e-12)*dot(s.toFace,s.toFace))return;
            }
        }
        front=back=-1;
        Vec axis[3]{};int rank=0;
        for(const auto& s:sides)if(s.peer>=0){
            auto d=s.neighbourOffset;
            const double size2=dot(d,d);
            if(!(size2>0))continue;
            d=mul3(d,1/std::sqrt(size2));
            for(int t=0;t<rank;++t)d=sub3(d,mul3(axis[t],dot(axis[t],d)));
            const double rr=dot(d,d);
            if(rr>1.e-12)axis[rank++]=mul3(d,1/std::sqrt(rr));
            if(rank==3)break;
        }
        if(!rank)return;
        double mat[3][4]{};
        for(int a=0;a<rank;++a){
            mat[a][rank]=dot(axis[a],face.toFace);
            for(const auto& s:sides)if(s.peer>=0){
                const auto& d=s.neighbourOffset;
                const double rr=dot(d,d);
                if(!(rr>0))continue;
                for(int b=0;b<rank;++b)mat[a][b]+=dot(axis[a],d)*dot(axis[b],d)/rr;
            }
        }
        for(int a=0;a<rank;++a){
            int pivot=a;
            for(int b=a+1;b<rank;++b)if(std::abs(mat[b][a])>std::abs(mat[pivot][a]))pivot=b;
            if(std::abs(mat[pivot][a])<1.e-10)return;
            if(a!=pivot)for(int b=a;b<=rank;++b)std::swap(mat[pivot][b],mat[a][b]);
            const double p=mat[a][a];
            for(int b=a;b<=rank;++b)mat[a][b]/=p;
            for(int b=0;b<rank;++b)if(b!=a){
                const double f=mat[b][a];
                for(int j=a;j<=rank;++j)mat[b][j]-=f*mat[a][j];
            }
        }
        for(const auto& s:sides)if(s.peer>=0){
            const auto& d=s.neighbourOffset;
            const double rr=dot(d,d);
            if(!(rr>0))continue;
            double h=0;
            for(int a=0;a<rank;++a)h+=mat[a][rank]*dot(axis[a],d)/rr;
            terms.push_back({s.peer,h});
        }
    }
    template<class Real>
    static Real vanLeer(Real a,Real b) {
        if((a>0&&b>0)||(a<0&&b<0))return (Real(2)*a/(a+b))*b;
        return 0;
    }
    // Returns a face increment, not the face value.  |df| <= f makes
    // both reconstructed half-range distributions nonnegative.
    void increment(const double* field,int cell,int count,double* df) const {
        incrementFrom([&](int i){return field+std::size_t(i)*count;},cell,count,df);
    }
    // ptr(i) gives the populations of cell i
    template<class Access,class Real>
    void incrementFrom(const Access& ptr,int cell,int count,Real* df) const {
        const Real* g=ptr(cell);
        if(front>=0 || back>=0){
            const Real* a=front<0?nullptr:ptr(front);
            const Real* b=back<0?nullptr:ptr(back);
            const Real fp=this->fp,bp=this->bp;
            for(int j=0;j<count;++j){
                const Real x=g[j];
                const Real da=a?fp*(a[j]-x):0,db=b?bp*(x-b[j]):0;
                Real z=a&&b?vanLeer(da,db):(a?da:db);
                if(a)z=std::copysign(std::min(std::abs(z),std::abs(a[j]-x)),z);
                df[j]=std::max(-x,std::min(x,z));
            }
        }else{
            for(int j=0;j<count;++j){
                const Real x=g[j];Real z=0,lo=0,hi=0;
                for(const auto& e:terms){
                    const Real d=ptr(e.peer)[j]-x;
                    z+=d*Real(e.weight);
                    lo=std::min(lo,d);hi=std::max(hi,d);
                }
                // A skew boundary stencil can extrapolate much farther than
                // a half-cell. Limit it to the same one-ring bounds.
                z=std::max(lo,std::min(hi,z));
                df[j]=std::max(-x,std::min(x,z));
            }
        }
    }
};

struct Muscl {
    int count;
    double fraction;
    std::vector<std::vector<Slope>> slopes;
    std::vector<std::pair<int,int>> physical;
    Arr source,delta,trace,frozen;
    Muscl(int n,const std::vector<std::vector<Side>>& geom,int nBoundary,double factor=1.):
        count(n),fraction(factor),slopes(geom.size()),physical(nBoundary,{-1,-1}),
        source(geom.size()*std::size_t(n)),delta(n),trace(n),frozen(std::size_t(nBoundary)*n) {
        for(std::size_t i=0;i<geom.size();++i)for(const auto& side:geom[i]){
            if(side.peer<0)physical.at(-1-side.peer)={int(i),int(slopes[i].size())};
            slopes[i].emplace_back(geom[i],side);
        }
        for(auto z:physical)if(z.first<0)throw std::runtime_error("missing boundary stencil");
    }
    const double* frozenBoundary(int patchFace) const {
        return frozen.data()+std::size_t(patchFace)*count;
    }
    const double* boundary(const Arr& f,int patchFace) {
        const auto c=physical.at(patchFace);
        slopes[c.first][c.second].increment(f.data(),c.first,count,trace.data());
        const double* g=f.data()+std::size_t(c.first)*count;
        if(fraction!=1.)for(double& z:trace)z*=fraction;
        for(int j=0;j<count;++j)trace[j]+=g[j];
        return trace.data();
    }
    // The upwind operator is implicit. Scatter each frozen outgoing
    // increment to both cells with opposite signs in volume-integrated units.
    // Boundary inflow uses the actual reconstructed trace in the caller.
    template<class Links,class Volumes>
    void refresh(const Arr& f,const Links& links,const Volumes& volume,const std::vector<Vec>& velocities) {
        std::fill(source.begin(),source.end(),0.);
        for(std::size_t i=0;i<slopes.size();++i){
            double* owner=source.data()+i*count;
            for(std::size_t k=0;k<slopes[i].size();++k){
                const auto& side=links[i][k];
                slopes[i][k].increment(f.data(),int(i),count,delta.data());
                if(fraction!=1.)for(double& z:delta)z*=fraction;
                double* other=side.peer>=0 ? source.data()+std::size_t(side.peer)*count : nullptr;
                const double ratio=other?volume[i]/volume[side.peer]:0;
                if(!other){
                    double* values=frozen.data()+std::size_t(-1-side.peer)*count;
                    for(int j=0;j<count;++j)values[j]=f[i*count+j]+delta[j];
                }
                for(int j=0;j<count;++j){
                    const double a=dot(velocities[j],side.S);
                    if(a>0){
                        const double q=a*delta[j];owner[j]-=q;
                        if(other)other[j]+=q*ratio;
                    }
                }
            }
        }
    }
};
} // namespace eb
