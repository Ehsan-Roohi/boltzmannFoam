#include "pairPotential.H"
#include <cstdio>
#include <stdexcept>
#include <cmath>
int main()
{
    kinetic::pairPotential g(false,1),lj(true,1,1,3.5),fine(true,1,1,6,36,96,320,160);
    const double beta[]={79.365,7.042,2.099,.626,.391};
    const double published[]={42.41,18.87,12.58,8.147,6.331};
    bool ok=true;
    for(int k=0;k<5;++k)
    {
        double e=.5/beta[k],area=0,defl=0;
        fine.each(e,[&](double c,double w){area+=w;defl+=w*(1-c);});
        double err=defl*std::acos(-1.)/published[k]-1;
        std::printf("beta %g  Q1/sigma^2 %.8g  Khrapak %.6g  delta %.5g %%\n",beta[k],defl*std::acos(-1.),published[k],100*err);
        ok=ok && std::abs(area-36)<1.e-8 && std::abs(err)<.015;
        const double expect=6*1.5/(2.5*3.5)*g.gss(e)/std::acos(-1.);
        ok=ok && std::abs(g.transport(e)/expect-1)<2.e-5;
    }
    for(double T:{.5,1.,273.15/119.8,5.,10.})
    {
        const double x=lj.omega22(T),y=fine.omega22(T),z=g.omega22(T);
        const double ref=1.1*std::pow(T,-.133)+.4*std::pow(T,-1.25);
        std::printf("T* %.6g Omega22 GSS %.7g  Fan %.7g  LJ %.7g  LJ refined %.7g\n",T,z,ref,x,y);
        ok=ok && std::abs(z/ref-1)<.001 && std::abs(x/y-1)<.015 && x>0;
    }
    return ok?0:1;
}
