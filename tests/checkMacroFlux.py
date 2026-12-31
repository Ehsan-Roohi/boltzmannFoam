"""Compile the production halfFlux routine alone for a deterministic derivative check."""
from pathlib import Path
import subprocess
import tempfile
s = Path('src/lagrangian/Boltzmann/clouds/Templates/BoltzmannCloud/BoltzmannCloudMacroscopic.C').read_text()
kernel = s[s.index('inline void halfFlux'):s.index('//- In-place inverse')]
test = r'''
int main() {
    std::mt19937 gen(1122);
    std::uniform_real_distribution<double> u(-1,1);
    double fd = 0, worst = 0, frozen = 0, shared = 0;
    for (int l=0; l<10000; l++) {
        double w[5]={std::exp(3*u(gen)),0,0,0,std::exp(4*u(gen))};
        double a=std::sqrt(w[4]);
        double n[3]={u(gen),u(gen),u(gen)}, nn=std::sqrt(n[0]*n[0]+n[1]*n[1]+n[2]*n[2]);
        double o[5]={w[0],0,0,0,w[4]};
        for (int i=0;i<3;i++){n[i]/=nn;w[1+i]=a*6*u(gen);o[1+i]=a*6*u(gen);}
        double b[25],r[25];halfFlux(w,n,b);
        // Independent centred differences of the flux, in primitive variables.
        auto flux = [&](const double* z,int i) {
            const double vn=z[1]*n[0]+z[2]*n[1]+z[3]*n[2];
            const double T=z[4], s=vn/std::sqrt(2*T);
            const double ph=0.5*std::erfc(-s);
            const double J=ph*vn+std::sqrt(T/(2*M_PI))*std::exp(-s*s);
            return z[0]*(z[1+i]*J+n[i]*T*ph);
        };
        for(int j=0;j<5;j++) {
            const double h=1e-4*(j==0||j==4 ? w[j] : a);
            double d[4][3];
            const int offsets[4]={-2,-1,1,2};
            for(int k=0;k<4;k++){
                double z[5];std::copy(w,w+5,z);z[j]+=offsets[k]*h;
                for(int i=0;i<3;i++)d[k][i]=flux(z,i);
            }
            for(int i=0;i<3;i++){
                double df=(d[0][i]-8*d[1][i]+8*d[2][i]-d[3][i])/(12*h);
                fd=std::max(fd,std::abs(df-b[5*(i+1)+j])/(1+std::abs(df)));
            }
        }
        for(int mode=1;mode<=3;mode++){
            halfFlux(w,n,r,mode,o);
            double err=0;
            for(int j=0;j<25;j++){
              if(!std::isfinite(r[j])||!std::isfinite(b[j]))return 3;
              if((j<5||j>=20)&&r[j]!=b[j])return 4;
              err=std::max(err,std::abs(r[j]-b[j])/(1+std::abs(b[j])));
            }
            if(mode==1)worst=std::max(worst,err);
            if(mode==2)frozen=std::max(frozen,err);
            if(mode==3)shared=std::max(shared,err);
        }
    }
    std::printf("::notice title=Jacobian::n=10000 max |dB|/(1+|B|) active=%.15g lag=%.8g shared=%.8g\n",worst,frozen,shared);
    std::printf("::notice title=Finite difference::original versus 4th order difference, max scaled error %.12g\n",fd);
    return !(fd<1e-7 && worst<1e-11 && frozen>1e-3 && shared>1e-3);
}
'''
with tempfile.TemporaryDirectory() as d:
    f = Path(d) / 'derivatives.cpp'
    f.write_text('#include <cmath>\n#include <algorithm>\n#include <cstdio>\n#include <random>\n' + kernel + test)
    binary = Path(d) / 'check'
    subprocess.run(['g++','-std=c++14','-Wall','-Wextra','-O2',str(f),'-o',str(binary)],check=True)
    subprocess.run([str(binary)],check=True)
