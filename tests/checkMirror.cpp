#include "mirror.hpp"
#include <random>
using namespace eb;
int main() {
    std::mt19937 rng(501);
    std::normal_distribution<double> gauss(0,1);
    for(double shift:{0.,.43}) {
        Lattice L(9,1.125,shift);
        double mass=0,energy=0,shear=0,diagonal=0;
        Arr f(L.N),g(L.N);
        const int trials=80;
        for(int k=0;k<trials;++k) {
            Vec n={{gauss(rng),gauss(rng),gauss(rng)}};
            if(k==0)n={{1,1,0}};
            double length=std::sqrt(dot(n,n));for(double& x:n)x/=length;
            double sum=0;
            for(int i=0;i<L.N;++i) {
                auto v=L.v[i];
                f[i]=std::exp(-.5*dot(v,v)+.21*v[0]-.17*v[1]+.11*v[2]+.15*std::sin(12.19*i));
                sum+=f[i];
            }
            for(double& x:f)x/=sum;
            Mirror M(L,n,.5);M.reflect(f.data(),g);
            Vec force{};double m=0,e=0;
            for(int i=0;i<L.N;++i) {
                auto v=L.v[i];
                double vn=dot(n,v),value=vn>=0?f[i]:g[i];
                if(!(value>=0&&std::isfinite(value)))return 1;
                if(k==0 && !shift && vn<-1.e-11) {
                    int x=i/(L.n*L.n),y=(i/L.n)%L.n,z=i%L.n;
                    double target=f[L.id(L.n-1-y,L.n-1-x,z)];
                    diagonal=std::max(diagonal,std::abs(value-target));
                }
                m+=vn*value;e+=.5*vn*value*dot(v,v);
                for(int a=0;a<3;++a)force[a]+=vn*value*v[a];
            }
            double p=dot(force,n);
            for(int a=0;a<3;++a)force[a]-=p*n[a];
            mass=std::max(mass,std::abs(m));energy=std::max(energy,std::abs(e));
            shear=std::max(shear,std::sqrt(dot(force,force)));
        }
        std::cout<<"normals="<<trials<<" shift="<<shift<<" mass="<<mass<<" energy="<<energy<<" shear="<<shear;
        if(!shift)std::cout<<" diagonalExactMax="<<diagonal;
        std::cout<<std::endl;
        if(mass>1e-12 || energy>1e-10 || shear>1e-10 || diagonal>1e-13)return 2;
    }
}
