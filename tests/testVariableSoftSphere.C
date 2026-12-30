// Standalone VSS kernel checks, before any moment reconstruction in OpenFOAM.
// Compile as tests/testVariableHardSphere.C, using the same include path.
#include "fastSpectralHardSphere.H"
#include <cstdio>
#include <algorithm>
#include <cmath>
#include <vector>
#include <stdexcept>
using Op = kinetic::fastSpectralHardSphere<double>;
int main()
{
    const int N=32;
    const int n=N*N*N;
    const double pi=std::acos(-1.0), L=10., R=9., dv=2*L/N;
    const auto rule=kinetic::angularRule::lebedev(50);
    const std::array<bool,3> even={{false,false,false}};
    Op::workspace ws(N,N);
    std::vector<double> F(n),M(n),P(n),G(n),nu(n),Q0(n),loss(n);
    for (int i=0,k=0;i<N;++i) for(int j=0;j<N;++j) for(int l=0;l<N;++l,++k)
    {
        const double x=(i+.5)*dv-L,y=(j+.5)*dv-L,z=(l+.5)*dv-L;
        M[k]=std::exp(-.5*(x*x+y*y+z*z))/std::pow(2*pi,1.5);
        P[k]=x*y;
        F[k]=M[k]*(1+0.005*P[k]);
    }
    auto eval=[&](const Op& op,const std::vector<double>& f)
    {
        std::copy(f.begin(),f.end(),ws.cube());
        op.evaluate(ws,G.data(),nu.data());
    };
    for(double s:{0.,0.31,0.5})
    {
        {
            const Op vhs(N,N,L,R,1,rule,even,s,1),limit(N,N,L,R,1,rule,even,s,1,1);
            eval(vhs,F);
            const auto a=G,b=nu;
            eval(limit,F);
            if (G!=a || nu!=b) throw std::runtime_error("VHS limit mismatch");
        }
        for(double alpha:{1.4,1.8})
        {
            const Op vss(N,N,L,R,1,rule,even,s,12,alpha);
            eval(vss,M);
            double freq=0,eq=0;
            std::copy(M.begin(),M.end(),ws.cube());
            vss.frequency(ws,loss.data());
            for(int j=0;j<n;++j)
            {
                if (!std::isfinite(nu[j]+G[j]) || std::abs(nu[j]-loss[j])>1.e-10)
                    throw std::runtime_error("invalid frequency");
                freq+=nu[j]*M[j]*dv*dv*dv;
                Q0[j]=G[j]-nu[j]*M[j];
                eq=std::max(eq,std::abs(Q0[j]));
            }
            eval(vss,F);
            double change=0,stress=0;
            for(int j=0;j<n;++j)
            {
                change+=P[j]*(G[j]-nu[j]*F[j]-Q0[j]);
                stress+=P[j]*(F[j]-M[j]);
            }
            const double target=4*std::sqrt(pi)*std::pow(4.,-s)*std::tgamma(2-s);
            const double shear=8*std::sqrt(pi)/15*std::pow(4.,-s)*std::tgamma(4-s)
                *6*alpha/((alpha+1)*(alpha+2));
            double a=freq/target-1,b=-change/stress/shear-1;
            std::printf("s=%.2f alpha=%.1f meanRateErr=%+.6g stressRateErr=%+.6g equilibriumMax=%.4g\n",s,alpha,a,b,eq);
            if(!(std::abs(a)<.005 && std::abs(b)<.005 && eq<1.e-5))
                throw std::runtime_error("VSS quadrature outside tolerance");
        }
    }
    std::puts("VSS kernel OK");
}
