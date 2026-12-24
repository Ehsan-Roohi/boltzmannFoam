#pragma once
#include "elasticHS.hpp"

namespace eb {
// Steady defect correction derived from the Q-P split in solver1d.py::ci_step
// and the translational G_t in wu_model.py. Here p=f*dv^3, v is in sigma
// units, not sqrt(2)*sigma. The HS kernel remains the only physical operator.
// All rates in this file omit the common 1/Kn, applied by the FV solver.
struct Shakhov {
    const Lattice& lat;
    const double beta;
    explicit Shakhov(const Lattice& l,double penalty=2.):lat(l),beta(penalty){
        if(!(beta>0 && std::isfinite(beta)))throw std::runtime_error("invalid shakhovBeta");
    }

    // Orthogonal polynomials of the sampled Gaussian in thermal coordinates.
    // Projecting in tensor-product form costs O(3*n) outside the population
    // passes. The quadratic projection restores n, u, T on a finite grid.
    // A third-order basis restores the specified heat moment independently.
    struct Axis {
        double x[65], w[65], base[65], h1[65], h2[65], h3[65];
        double d1=0,d2=0,d3=0,skew=0;
        bool build(const Lattice& l,int k,double mean,double invS) {
            const int n=l.n;
            double z=0,m1=0,m2=0,m3=0;
            for(int i=0;i<n;++i) {
                const double t=x[i]=(l.v[l.id(i,i,i)][k]-mean)*invS;
                w[i]=std::exp(-.5*t*t);
                z+=w[i];m1+=t*w[i];m2+=t*t*w[i];m3+=t*t*t*w[i];
            }
            if(!(z>1e-100))return false;
            m1/=z;m2/=z;m3/=z;
            double c21=0,c31=0;
            d1=d2=d3=skew=0;
            for(int i=0;i<n;++i){
                w[i]/=z;
                const double a=h1[i]=x[i]-m1;
                h2[i]=x[i]*x[i]-m2;h3[i]=x[i]*x[i]*x[i]-m3;
                d1+=w[i]*a*a;
                c21+=w[i]*a*h2[i];c31+=w[i]*a*h3[i];
            }
            if(!(d1>1e-8))return false;
            c21/=d1;c31/=d1;
            double c32=0;
            for(int i=0;i<n;++i){
                h2[i]-=c21*h1[i];h3[i]-=c31*h1[i];
                d2+=w[i]*h2[i]*h2[i];c32+=w[i]*h2[i]*h3[i];
            }
            if(!(d2>1e-8))return false;
            c32/=d2;
            const double a=-m1/d1,b=(1.-m2+c21*m1)/d2;
            for(int i=0;i<n;++i){
                h3[i]-=c32*h2[i];d3+=w[i]*h3[i]*h3[i];
                base[i]=w[i]*(1+a*h1[i]+b*h2[i]);
                skew+=base[i]*x[i]*x[i]*x[i];
            }
            return d3>1e-8&&std::isfinite(skew);
        }
    };

    // Returns nu and fills the projected Shakhov target. A zero return
    // disables this predictor on an under-resolved local thermal stencil.
    double target(const double* p,double* M) const {
        const Moments m(lat,p);
        if(!(m.n>1.e-100&&m.T>1e-12&&std::isfinite(m.T)))return 0;
        const double s=std::sqrt(m.T),invs=1./s;
        Axis ax[3];
        for(int k=0;k<3;++k)if(!ax[k].build(lat,k,m.u[k],invs))return 0;
        const Axis &X=ax[0],&Y=ax[1],&Z=ax[2];
        const int n=lat.n;
        Vec heat{};
        // heat = 2*q/s^3. The target heat is (1-Pr)*q, Pr=2/3.
        for(int i=0;i<n;++i)for(int j=0;j<n;++j){
            const int a=lat.id(i,j,0);
            const double xy=X.x[i]*X.x[i]+Y.x[j]*Y.x[j];
            double sum=0,qz=0;
            for(int k=0;k<n;++k){
                const double z=Z.x[k],r=p[a+k]*(xy+z*z);
                sum+=r;qz+=r*z;
            }
            heat[0]+=sum*X.x[i];heat[1]+=sum*Y.x[j];heat[2]+=qz;
        }
        for(int k=0;k<3;++k){
            const auto& A=ax[k];
            // R_i=h3_i + h1_i*(h2_j+h2_k), orthogonal to all quadratics.
            // On an unbounded continuum this is c_i*(|c|^2-5), norm^2=10.
            const double rr=A.d3+A.d1*(ax[(k+1)%3].d2+ax[(k+2)%3].d2);
            heat[k]=(heat[k]/3.-m.n*A.skew)/rr;
            if(!std::isfinite(heat[k]))return 0;
        }
        for(int i=0;i<n;++i)for(int j=0;j<n;++j){
            const int a=lat.id(i,j,0);
            const double base=m.n*X.base[i]*Y.base[j],w=X.w[i]*Y.w[j];
            const double c0=heat[0]*(X.h3[i]+X.h1[i]*Y.h2[j])
                           +heat[1]*(Y.h3[j]+Y.h1[j]*X.h2[i]);
            const double c1=heat[0]*X.h1[i]+heat[1]*Y.h1[j],c2=X.h2[i]+Y.h2[j];
            for(int k=0;k<n;++k){
                const double correction=c0+c1*Z.h2[k]+heat[2]*(Z.h3[k]+Z.h1[k]*c2);
                M[a+k]=base*Z.base[k]+w*Z.w[k]*correction;
            }
        }
        // mu_HS=(5/16d^2)*sqrt(m*k*T/pi), lambda=1/(sqrt(2)*pi*n*d^2).
        // Thus (p/mu)*lambda_ref/sigma_ref = 16/(5*sqrt(2*pi))*n*sqrt(T).
        // beta scales only the numerical penalization. The same beta is
        // subtracted in the defect and added back on every inner sweep.
        return beta*(16./(5.*std::sqrt(2.*3.14159265358979323846)))*m.n*s;
    }

    bool freeze(const double* p,const double* gain,const double* loss,double* defect) const {
        const double nu=target(p,defect);
        if(!(nu>0))return false;
        for(int j=0;j<lat.N;++j)defect[j]=gain[j]-loss[j]*p[j]-nu*(defect[j]-p[j]);
        return true;
    }

    // Apply only after adding incoming fluxes. If the signed defect or a
    // negative Shakhov tail would violate positivity, limit that predictor
    // component. A final unmodified HS iteration is always required.
    static double positive(double numerator,double denominator,double old) {
        if(!(denominator>0&&std::isfinite(denominator)&&std::isfinite(numerator)))
            throw std::runtime_error("nonfinite Shakhov predictor");
        return numerator>=0 ? numerator/denominator : .25*old;
    }
};
} // namespace eb
