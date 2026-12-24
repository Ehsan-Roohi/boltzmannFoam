// g++ -O3 -std=c++17 tools/checkShakhov.cpp -o checkShakhov && ./checkShakhov
#include "shakhov.hpp"
using namespace eb;

static Vec heat(const Lattice& L,const double* g,const Vec& u) {
    Vec Q{};
    for(int j=0;j<L.N;++j) {
        Vec v=L.v[j];for(int k=0;k<3;++k)v[k]-=u[k];
        for(int k=0;k<3;++k)Q[k]+=.5*g[j]*dot(v,v)*v[k];
    }
    return Q;
}

int main() {
    double conserved=0,thermal=0,split=0;
    int cases=0;
    for(int n:{5,8,9,15,21})for(double shift:{0.,.43,1.8})for(double width:{3.,4.5}){
        Lattice L(n,2*width/(n-1),shift);
        Shakhov model(L);
        Arr g(L.N),S(L.N),gain(L.N),loss(L.N),D(L.N);
        for(int j=0;j<L.N;++j){
            Vec v=L.v[j];v[0]-=shift;
            const double x=v[0]-.37,y=v[1]+.12,z=v[2]-.53;
            g[j]=std::exp(-(.31*x*x+.6*y*y+.48*z*z))+
                 .17*std::exp(-(.8*(x+1)*(x+1)+.18*(y-1)*(y-1)+.8*(z+1.5)*(z+1.5)));
        }
        const double n0=std::accumulate(g.begin(),g.end(),0.);
        for(double& v:g)v*=1.7/n0;
        const double nu=model.target(g.data(),S.data());
        if(!(nu>0))return 1;
        const Moments m(L,g.data()),t(L,S.data());
        conserved=std::max(conserved,std::abs(m.n-t.n));
        conserved=std::max(conserved,std::abs(m.T-t.T));
        auto q=heat(L,g.data(),m.u),p=heat(L,S.data(),m.u);
        for(int k=0;k<3;++k){
            conserved=std::max(conserved,std::abs(m.u[k]-t.u[k]));
            thermal=std::max(thermal,std::abs(q[k]/3-p[k]));
        }
        L.collide(g.data(),gain.data(),loss.data());
        if(!model.freeze(g.data(),gain.data(),loss.data(),D.data()))return 2;
        for(int j=0;j<L.N;++j){
            split=std::max(split,std::abs(D[j]+nu*(S[j]-g[j])-(gain[j]-g[j]*loss[j])));
            if(!(Shakhov::positive(nu*S[j]+D[j],nu,g[j])>=0))return 3;
        }
        ++cases;
    }
    Lattice L(7,1);
    Shakhov model(L);Arr g(L.N,0.),S(L.N);
    g[L.id(3,3,3)]=1.;
    if(model.target(g.data(),S.data())!=0)return 4;
    if(Shakhov::positive(-1.,1.,2.)!=.5)return 5;
    std::cout<<std::setprecision(9)<<"tests="<<cases<<" maxInvariant="<<conserved
             <<" maxHeatError="<<thermal<<" maxSplitError="<<split
             <<" coldFallback=pass positivityGuard=pass\n";
    if(!(conserved<1e-11&&thermal<1e-11&&split<1e-14))return 6;
    return 0;
}
