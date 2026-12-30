// Raw spectral pair integrals versus independent Maxwellian averages.
#include "fastSpectralHardSphere.H"
#include <cstdio>
#include <algorithm>
#include <cmath>
#include <vector>
#include <stdexcept>
using Op = kinetic::fastSpectralHardSphere<double>;
int main()
{
    const int N=40;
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
    for(bool lj : {false,true})
    {
        for(double T : {1.,273.15/119.8,5.})
        {
            const kinetic::pairPotential pot(lj,1/T);
            const Op op(N,N,L,R,1,rule,even,0,1,1,&pot);
            eval(op,M);
            double freq=0,eq=0;
            for(int j=0;j<n;++j)
            {
                freq+=nu[j]*M[j]*dv*dv*dv;
                Q0[j]=G[j]-nu[j]*M[j];
                eq=std::max(eq,std::abs(Q0[j]));
            }
            const double mean=4*std::sqrt(pi)*(lj?pot.bMax*pot.bMax:
                (3.962*std::tgamma(2-.133)*std::pow(T,-.133)
                +4.558*std::tgamma(2-1.25)*std::pow(T,-1.25))/pi);
            const double shear=16*std::sqrt(pi)/5*pot.omega22(T);
            std::printf("%s T*=%.6g meanErr=%+.6g equilibriumMax=%.5g",
                        lj?"LJ":"GSS",T,freq/mean-1,eq);
            if(!(std::abs(freq/mean-1)<.005 && eq<.0001))
                throw std::runtime_error("mean frequency or equilibrium error");
            for(bool heat : {false,true})
            {
                for(int i=0,k=0;i<N;++i)for(int j=0;j<N;++j)for(int l=0;l<N;++l,++k)
                {
                    double x=(i+.5)*dv-L,y=(j+.5)*dv-L,z=(l+.5)*dv-L;
                    P[k]=heat?x*(.5*(x*x+y*y+z*z)-2.5):x*y;
                    F[k]=M[k]*(1+.005*P[k]);
                }
                eval(op,F);
                double change=0,den=0;
                for(int j=0;j<n;++j)
                {
                    change+=P[j]*(G[j]-nu[j]*F[j]-Q0[j]);
                    den+=P[j]*(F[j]-M[j]);
                }
                double err=-change/den/(heat?2*shear/3:shear)-1;
                std::printf(" %sErr=%+.6g",heat?"heat":"shear",err);
                std::fflush(stdout);
                if(!(std::abs(err)<.01))throw std::runtime_error("relaxation rate error");
            }
            std::puts("");
        }
    }
    std::puts("Pair kernels OK");
}
