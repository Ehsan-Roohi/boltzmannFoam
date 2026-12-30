// Deterministic classical pair scattering for single-species GSS and LJ 12-6.
// In this file d is the potential length sigma, E is m g^2/(4 epsilon).
#ifndef kinetic_pairPotential_H
#define kinetic_pairPotential_H
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>
namespace kinetic {
struct unitGauss
{
    std::vector<double> x,w;
    explicit unitGauss(int n)
    {
        if(n<4 || n>1024) throw std::invalid_argument("quadrature order outside 4..1024");
        for(int i=0;i<n;i++)
        {
            double t=std::cos(std::acos(-1.)*(i+.75)/(n+.5)), d=0;
            for(int j=0;j<80;++j)
            {
                double a=1,b=t;
                for(int k=2;k<=n;++k)
                {
                    double c=((2*k-1)*t*b-(k-1)*a)/k;
                    a=b; b=c;
                }
                d=n*(t*b-a)/(t*t-1);
                double dt=b/d; t-=dt;
                if(std::abs(dt)<1.e-15) break;
            }
            x.push_back(.5*(1+t)); w.push_back(1/((1-t*t)*d*d));
        }
    }
};

class pairPotential
{
    const unitGauss angle_,orbit_,thermal_;
    std::vector<double> shear_;
    // The outer turning point in r is the first zero in u=sigma/r.
    // Below the orbiting threshold, bracket the outer root on the
    // incoming side of the centrifugal barrier.
    double ljCosine(double E, double b2) const
    {
        const double C=4/E;
        auto F=[&](double u2){
            const double u6=u2*u2*u2;
            return 1-b2*u2+C*u6*(1-u6);
        };
        double lo=0,hi=1;
        if(E<.8)
        {
            const double q=E/(4+2*std::sqrt(4-5*E)); // (2-sqrt(4-5E))/10
            const double u2=std::cbrt(q);
            if(F(u2)<=0) hi=u2;
        }
        while(F(hi)>0)hi*=2;
        for(int i=0;i<60;++i)
        {
            const double mid=.5*(lo+hi);
            if(F(mid)>0)lo=mid; else hi=mid;
        }
        const double v=.5*(hi+lo),r=v*v*v;
        double sum=0;
        // u=u_turn (1-y^2) removes the square-root singularity.
        // Subtract F(u_turn) analytically for grazing encounters.
        for(size_t j=0;j<orbit_.x.size();++j)
        {
            const double y=orbit_.x[j], a=(1-y*y)*(1-y*y);
            const double f=y*y*(2-y*y)*(b2*v-C*r*(1+a+a*a)*(1-r*(1+a*a*a)));
            if(!(f>0))throw std::runtime_error("unresolved LJ turning point");
            sum+=orbit_.w[j]*2*y/std::sqrt(f);
        }
        return -std::cos(2*std::sqrt(b2*v)*sum);
    }
public:
    const bool lj;
    const double epsilonR,alpha,bMax;
    const int order;
    const unitGauss speed;
    pairPotential(bool isLJ,double epsR,double shape=1.5,double cutoff=3.5,
                  int radial=36,int ng=96,int nb=112,int orbit=80)
    :angle_(nb),orbit_(orbit),thermal_(80),lj(isLJ),epsilonR(epsR),
     alpha(shape),bMax(cutoff),order(radial),speed(ng)
    {
        if(!(epsilonR>0 && std::isfinite(epsilonR) && alpha>=1 && alpha<=2
             && bMax>=1 && bMax<=20 && order>=12 && order<=128))
            throw std::invalid_argument("Check epsilonOverK, scatteringAlpha, bMaxSigma and radialNodes");
        if(lj)
        {
            // Tabulate Q^(2)/(2 pi sigma^2/3) against log reduced energy.
            // mu() uses the same finite impact cutoff as the gain and loss.
            for(int j=-240;j<=320;++j)
                shear_.push_back(transport(std::exp(j*.05)));
        }
    }
    // Nonpolar Fan GSS, sigma_total/sigma^2.
    static double gss(double E)
    {
        return 3.962*std::pow(E,-.133)+4.558*std::pow(E,-1.25);
    }
    // Pass cos(chi) and the differential area divided by pi sigma^2.
    template<class Fun> void each(double E,Fun accept) const
    {
        if(!(E>0 && std::isfinite(E)))throw std::invalid_argument("invalid relative energy");
        if(!lj)
        {
            double area=gss(E)/std::acos(-1.);
            for(size_t j=0;j<angle_.x.size();++j)
                accept(2*std::pow(angle_.x[j],1/alpha)-1,area*angle_.w[j]);
            return;
        }
        double limit=bMax*bMax,cut=limit;
        if(E<.8)
        {
            const double q=E/(4+2*std::sqrt(4-5*E));
            cut=std::min(limit,(1+4/E*q*(1-q))/std::cbrt(q));
        }
        // Integrate in squared impact parameter. Resolve both sides
        // of the orbiting singularity without sampling it.
        for(size_t j=0;j<angle_.x.size();++j)
        {
            const double x=angle_.x[j],w=angle_.w[j];
            if(cut<limit)
            {
                accept(ljCosine(E,cut*(1-x*x)),2*cut*x*w);
                accept(ljCosine(E,cut+(limit-cut)*x*x),2*(limit-cut)*x*w);
            }
            else
            {
                const double b=bMax*x;
                accept(ljCosine(E,b*b),2*limit*x*w);
            }
        }
    }
    double transport(double E) const
    {
        double s=0;
        each(E,[&](double c,double w){s+=1.5*(1-c*c)*w;});
        return s;
    }
    // First Chapman-Enskog viscosity is 5 sqrt(m kT/pi)/(16 d^2 Omega22).
    double omega22(double Tstar) const
    {
        if(!lj)
            return alpha/((alpha+1)*(alpha+2)*std::acos(-1.))*
                (3.962*std::tgamma(4-.133)*std::pow(Tstar,-.133)
                +4.558*std::tgamma(4-1.25)*std::pow(Tstar,-1.25));
        double s=0;
        for(size_t i=0;i<thermal_.x.size();++i)
        {
            const double x=40*thermal_.x[i], E=Tstar*x;
            const double a=std::log(E)*20+240;
            double q;
            if(a>=0 && a<shear_.size()-1)
            {
                const size_t j=size_t(a);
                q=shear_[j]+(a-j)*(shear_[j+1]-shear_[j]);
            }
            else q=transport(E);
            s+=thermal_.w[i]*(40./6)*x*x*x*std::exp(-x)*q;
        }
        return s;
    }
};
} // namespace kinetic
#endif
