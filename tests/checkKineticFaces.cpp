// c++ -O2 -std=c++14 tests/checkKineticFaces.cpp -o /tmp/checkKineticFaces
#include "../src/lagrangian/Boltzmann/clouds/Templates/BoltzmannCloud/KineticFaces.H"
#include <iostream>
#include <stdexcept>
#include <cmath>
using S = Foam::transportScheme;
namespace kf = Foam::kineticFaces;
static void require(bool ok, const char* s)
{
    if (!ok) throw std::runtime_error(s);
}

static double face(S s,const double* means,bool reverse=false)
{
    const double* cells[8];
    for (int i=0;i<8;++i) cells[i]=means+(reverse?7-i:i);
    return kf::outgoing(s,cells+3,0);
}

static double smooth(S s,int n)
{
    const double dx=2*std::acos(-1.)/n, sinc=2*std::sin(dx/2)/dx;
    double err=0;
    for (int i=0;i<n;++i)
    {
        double x=dx*i+.47, a[8];
        for (int j=0;j<8;++j) a[j]=1+.23*sinc*std::sin(x+(j-3.5)*dx);
        for (bool reverse:{false,true})
            err+=std::abs(face(s,a,reverse)-(1+.23*std::sin(x)));
    }
    return err/(2*n);
}

int main()
{
    const S schemes[]={S::eno2, S::minmod, S::superbee, S::MC, S::THINCBVD, S::CWENO3, S::CWENO5, S::WENO3JS, S::WENO3Z, S::WENO5JS, S::WENO5Z, S::WENO7JS, S::TENO3, S::TENO5, S::TENO6, S::TENO7};
    for (auto s:schemes)
    {
        double a[8]={},b[8]={};
        for (int j=0;j<8;++j) a[j]=3;
        require(face(s,a)==3 && face(s,a,true)==3,"constant");
        for (int j=0;j<8;++j) a[j]=1+.02*(j-3.5);
        require(std::abs(face(s,a)-1)<1e-10 && std::abs(face(s,a,true)-1)<1e-10,"linear");
        for (int j=0;j<8;++j) b[7-j]=a[j]=(j<4?1:1e-12);
        require(face(s,a)==face(s,b,true) && face(s,a,true)==face(s,b),"mirror");
        require(std::isfinite(face(s,a)) && face(s,a,true)>=0,"face positivity");
        const double e=smooth(s,32), f=smooth(s,64);
        const double rate=std::log2(e/f);
        std::cout << int(s) << "  L1=" << f << "  order=" << rate << std::endl;
        require(f<e && std::isfinite(rate),"refinement");
        if (s==S::TENO7) require(rate>6.75,"TENO7 order");
        if (s==S::TENO6) require(rate>5.75,"TENO6 order");
        if (s==S::TENO5 || s==S::WENO5Z) require(rate>4.75,"fifth order");
    }
    std::cout<<"All extended scalar transport checks passed.\n";
}
