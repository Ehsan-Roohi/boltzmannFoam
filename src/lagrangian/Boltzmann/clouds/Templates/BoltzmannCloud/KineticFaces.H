// Scalar finite-volume reconstructions on a uniform, oriented line of cells.
// The caller selects the upwind orientation. This file is independent of the
// OpenFOAM field types so the same kernels can be checked with a C++14 compiler.
#ifndef boltzmannKineticFaces_H
#define boltzmannKineticFaces_H

#include <algorithm>
#include <array>
#include <cmath>

namespace Foam {

enum class transportScheme
{
    upwind, linearUpwind, vanLeer, vanAlbada, limitedLinear,
    eno2, minmod, superbee, MC, THINCBVD, CWENO3, CWENO5,
    WENO3JS, WENO3Z, WENO5JS, WENO5Z, WENO7JS, TENO3, TENO5, TENO6, TENO7
};

namespace kineticFaces {
using Scheme = transportScheme;

// Half-width of a face-centred stencil valid for both signs of velocity.
inline int width(Scheme s)
{
    switch (s)
    {
        case Scheme::WENO7JS: case Scheme::TENO7: return 4;
        case Scheme::WENO5JS: case Scheme::WENO5Z: case Scheme::CWENO5:
        case Scheme::TENO5: case Scheme::TENO6: case Scheme::THINCBVD: return 3;
        case Scheme::WENO3JS: case Scheme::WENO3Z: case Scheme::CWENO3:
        case Scheme::TENO3: case Scheme::eno2: case Scheme::MC:
        case Scheme::minmod: case Scheme::superbee: return 2;
        default: return 0;
    }
}

using Poly = std::array<double,6>;

// Invert the cell-average interpolation problem once. Interpolate the primitive
// at integer cell edges in units of dx, then differentiate its Lagrange basis.
// The origin is the upwind cell centre, the target is x = 1/2.
struct Operators
{
    double matrix[7][4][6][6] = {};
    double gram[6][6] = {};
    Operators()
    {
        for (int n=2; n<=6; ++n)
        for (int back=0; back<std::min(n,4); ++back)
        for (int i=1; i<=n; ++i)
        {
            double a[7]={1,0,0,0,0,0,0};
            int degree=0;
            for (int j=0; j<=n; ++j)
            {
                if (i==j) continue;
                const double x=j-back-0.5;
                for (int k=++degree; k>=0; --k)
                    a[k]=((k ? a[k-1] : 0)-x*a[k])/(i-j);
            }
            for (int k=0; k<n; ++k)
            for (int t=0; t<i; ++t)
                matrix[n][back][k][t]+=(k+1)*a[k+1];
        }
        // Integral over [-1/2,1/2] of the products of like-order derivatives.
        for (int i=1; i<6; ++i)
        for (int j=1; j<6; ++j)
        {
            double factor=1;
            for (int l=1; l<=std::min(i,j); ++l)
            {
                factor*=(i-l+1)*(j-l+1);
                const int e=i+j-2*l;
                if (!(e%2)) gram[i][j]+=factor/((e+1)*(1<<e));
            }
        }
    }
    Poly fit(const double* q, int n, int back) const
    {
        Poly a{};
        for (int k=0; k<n; ++k)
        for (int j=0; j<n; ++j)
            a[k]+=matrix[n][back][k][j]*q[j-back];
        return a;
    }
    double smooth(const Poly& a, int n) const
    {
        double b=0;
        for (int i=1; i<n; ++i)
        for (int j=1; j<n; ++j)
            b+=a[i]*gram[i][j]*a[j];
        return std::max(b,0.);
    }
};

inline double eval(const Poly& a)
{
    double f=a[5];
    for (int i=4; i>=0; --i) f=a[i]+0.5*f;
    return f;
}

inline double mc(double dl, double dr)
{
    if (dl*dr<=0) return 0;
    return std::copysign(std::min(.5*std::abs(dl+dr),
              2*std::min(std::abs(dl),std::abs(dr))),dl);
}

inline void thinc(const double* q, double& l, double& r)
{
    l=r=q[0];
    if ((q[0]-q[-1])*(q[1]-q[0])<=0) return;
    const double lo=std::min(q[-1],q[1]), span=std::abs(q[1]-q[-1]);
    const double dir=q[1]>q[-1] ? 1 : -1, b=1.6, h=std::tanh(b);
    const double c=std::min(1.-1e-12,std::max(1e-12,(q[0]-lo)/span));
    const double a=(std::exp(b*dir*(2*c-1))/std::cosh(b)-1)/h;
    l=lo+.5*span*(1+dir*a);
    r=lo+.5*span*(1+dir*(h+a)/(1+a*h));
}

// q[0] is the upwind cell. The source values are normalized by their local
// maximum and shifted by q[0] to avoid cancellation in distribution tails.
inline double increment(Scheme s, const double* q)
{
    const double dl=q[0]-q[-1], dr=q[1]-q[0];
    if (s==Scheme::eno2) return .5*(std::abs(dl)<=std::abs(dr) ? dl : dr);
    if (s==Scheme::MC) return .5*mc(dl,dr);
    if (s==Scheme::minmod || s==Scheme::superbee)
    {
        if (dl*dr<=0) return 0;
        double a=std::abs(dl), b=std::abs(dr);
        double v=s==Scheme::minmod ? std::min(a,b)
                   : std::max(std::min(2*a,b),std::min(a,2*b));
        return std::copysign(.5*v,dl);
    }
    if (s==Scheme::THINCBVD)
    {
        double mL[3],mR[3],tL[3],tR[3];
        for (int i=0; i<3; ++i)
        {
            const double* x=q+i-1;
            const double h=.5*mc(x[0]-x[-1],x[1]-x[0]);
            mL[i]=x[0]-h; mR[i]=x[0]+h;
            thinc(x,tL[i],tR[i]);
        }
        double vm=std::abs(mR[0]-mL[1])+std::abs(mR[1]-mL[2]);
        double vt=std::abs(tR[0]-tL[1])+std::abs(tR[1]-tL[2]);
        return dl*dr>0 && vt<vm ? tR[1] : mR[1];
    }
    static const Operators op;
    const int r=width(s);
    Poly poly[4]{};
    double d[4]={}, beta[4]={}, alpha[4]={};
    int count=r;
    double tau=0;
    if (s==Scheme::TENO6)
    {
        count=4;
        d[0]=.45; d[1]=.30; d[2]=.05; d[3]=.20;
        poly[0]=op.fit(q,3,1); poly[1]=op.fit(q,3,0);
        poly[2]=op.fit(q,3,2); poly[3]=op.fit(q,4,0);
        for (int i=0;i<4;++i) beta[i]=op.smooth(poly[i],i==3 ? 4 : 3);
        tau=op.smooth(op.fit(q,6,2),6)-(beta[2]+4*beta[0]+beta[1])/6;
    }
    else if (s==Scheme::CWENO3 || s==Scheme::CWENO5)
    {
        count=r+1;
        d[0]=.5; d[1]=r==2 ? .25 : .125; d[2]=.25; d[3]=.125;
        poly[0]=op.fit(q,2*r-1,r-1);
        for (int i=1;i<count;++i)
        {
            poly[i]=op.fit(q,r,r-i);
            for (int j=0;j<r;++j) poly[0][j]-=d[i]*poly[i][j];
        }
        for (double& v:poly[0]) v/=d[0];
        for (int i=0;i<count;++i) beta[i]=op.smooth(poly[i],2*r-1);
    }
    else
    {
        if (r==2) {d[0]=1./3;d[1]=2./3;}
        if (r==3) {d[0]=.1;d[1]=.6;d[2]=.3;}
        if (r==4) {d[0]=1./35;d[1]=12./35;d[2]=18./35;d[3]=4./35;}
        for (int i=0;i<r;++i)
        {
            poly[i]=op.fit(q,r,r-1-i);
            beta[i]=op.smooth(poly[i],r);
        }
        tau=std::abs(beta[0]-beta[r-1]);
    }
    const double eps=1e-12;
    const bool inverse=s==Scheme::TENO3 || s==Scheme::TENO7;
    if (inverse || s==Scheme::TENO5 || s==Scheme::TENO6)
    {
        double sum=0;
        for (int i=0;i<count;++i)
        {
            const double a=inverse ? 1/(beta[i]+eps) : 1+tau/(beta[i]+eps);
            const double c=a*a*a;
            sum+=(alpha[i]=c*c);
        }
        if (!(sum>0)) return 0;
        const double cutoff=s==Scheme::TENO6 ? 1e-7 : 1e-5;
        for (int i=0;i<count;++i) alpha[i]=alpha[i]>=cutoff*sum ? d[i] : 0;
    }
    else
    {
        const bool z=s==Scheme::WENO3Z || s==Scheme::WENO5Z;
        for (int i=0;i<count;++i)
        {
            const double v=(z ? tau : 1)/(beta[i]+eps);
            alpha[i]=d[i]*((z ? 1 : 0)+v*v);
        }
    }
    double sum=0,num=0;
    for (int i=0;i<count;++i) {sum+=alpha[i];num+=alpha[i]*eval(poly[i]);}
    return num/sum;
}

template<class Real>
inline Real outgoing(Scheme s, const Real* const* u, int k)
{
    const int r=width(s);
    const double donor=u[0][k];
    double scale=0;
    for (int i=1-r;i<=r;++i) scale=std::max(scale,std::abs(double(u[i][k])));
    if (scale==0 || !r) return Real(donor);
    double val[8]={};
    double* q=val+3;
    for (int i=1-r; i<=r; ++i) q[i]=(double(u[i][k])-donor)/scale;
    const double high=donor+scale*increment(s,q);
    // Guard a single interface, never clip a cell average. Both cells use
    // this same outgoing flux. This is not a cell-positivity proof.
    return Real(high>=0 && std::isfinite(high) ? high : std::max(0.,donor));
}
} // namespace kineticFaces
} // namespace Foam
#endif
