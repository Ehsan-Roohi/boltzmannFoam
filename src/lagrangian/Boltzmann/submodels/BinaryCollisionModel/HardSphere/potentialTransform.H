// Included in namespace kinetic by fastSpectralHardSphere.C.
// For identical molecules the gain is unchanged by swapping x and y,
// the orthogonal legs of lengths g cos(chi/2), g sin(chi/2).
// Per hemisphere direction, the measure is
// 2 pi g^3 dg dSigma/(pi d^2). Integration over the azimuth gives J0.
// Interpolate in x^2 and y^2, where both Fourier factors are entire.
template<class Real>
void fastSpectralHardSphere<Real>::setPotential
(
    const pairPotential& pot, const std::vector<int>& slot
)
{
    const int n=pot.order;
    const double pi=std::acos(-1.), R2=R_*R_;
    std::vector<double> u(n), a(n), b(n), W(n*n,0);
    for(int i=0;i<n;++i) u[i]=.5*(1+std::cos(pi*i/(n-1)));
    auto cardinal=[&](double x,std::vector<double>& v)
    {
        double sum=0;
        for(int j=0;j<n;++j)
        {
            if(std::abs(x-u[j])<1.e-14)
            {
                std::fill(v.begin(),v.end(),0.);
                v[j]=1;
                return;
            }
            v[j]=(j%2?-1.:1.)*(j==0||j==n-1?.5:1.)/(x-u[j]);
            sum+=v[j];
        }
        for(double& w:v) w/=sum;
    };
    for(std::size_t k=0;k<pot.speed.x.size();++k)
    {
        const double r=pot.speed.x[k], rad=2*pi*R2*R2*r*r*r*pot.speed.w[k];
        pot.each(R2*r*r/(4*pot.epsilonR),[&](double c,double area)
        {
            cardinal(.5*r*r*(1+c),a);
            cardinal(.5*r*r*(1-c),b);
            for(int i=0;i<n;++i)
            for(int j=0;j<n;++j) W[i*n+j]+=rad*area*a[i]*b[j];
        });
    }
    for(int i=0;i<n;++i)
    for(int j=0;j<i;++j) W[i*n+j]=W[j*n+i]=.5*(W[i*n+j]+W[j*n+i]);

    // Cubic interpolation of the one-dimensional multipliers. The
    // leading negative sample makes the interpolation symmetric at 0.
    const double scale=pi*R_/L_, dz=.025;
    const int rows=5+int(scale*std::sqrt(3.)*.5*N_/dz);
    std::vector<double> along(rows*n), across(rows*n);
    for(int k=0;k<rows;++k)
    {
        for(int j=0;j<n;++j)
        {
            double z=(k-1)*dz*std::sqrt(u[j]);
            along[k*n+j]=std::cos(z);
            b[j]=::j0(z);
        }
        for(int i=0;i<n;++i)
        {
            double sum=0;
            for(int j=0;j<n;++j) sum+=W[i*n+j]*b[j];
            across[k*n+i]=sum;
        }
    }
    auto sample=[&](double z,const std::vector<double>& t,std::vector<double>& out)
    {
        const double x=z/dz;
        const int k=int(x);
        const double f=x-k, d0=-f*(f-1)*(f-2)/6, d1=(f+1)*(f-1)*(f-2)/2;
        const double d2=-(f+1)*f*(f-2)/2, d3=(f+1)*f*(f-1)/6;
        const double* p=&t[k*n];
        for(int j=0;j<n;++j)
            out[j]=d0*p[j]+d1*p[n+j]+d2*p[2*n+j]+d3*p[3*n+j];
    };
    const std::size_t nc=std::size_t(N_)*N_*Nh_, nd=weight_.size();
    const std::vector<double> initial(weight_);
    weight_.resize(n*nd);
    for(int j=0;j<n;++j)
        std::copy(initial.begin(),initial.end(),weight_.begin()+j*nd);
    phi_.assign(n*nd*nc,0);
    psi_.assign(n*nd*nc,0);
    std::vector<double> beta(nc,0);
    for(std::size_t p=0;p<rule_.size();++p)
    {
        const auto& e=rule_.e[p];
        for(int i1=0;i1<N_;++i1)
        for(int i2=0;i2<N_;++i2)
        for(int i3=0;i3<Nh_;++i3)
        {
            const int x=wrap(i1,N_), y=wrap(i2,N_), z=i3;
            if(x==N_/2 || y==N_/2 || z==N_/2)continue;
            const double dot=x*e[0]+y*e[1]+z*e[2];
            sample(scale*std::abs(dot),along,a);
            sample(scale*std::sqrt(std::max(0.,x*x+y*y+z*z-dot*dot)),across,b);
            const std::size_t m=(std::size_t(i1)*N_+i2)*Nh_+i3;
            double loss=0;
            for(int j=0;j<n;++j)
            {
                if(slot[p]>=0)
                {
                    const std::size_t index=(j*nd+slot[p])*nc+m;
                    phi_[index]=a[j];
                    psi_[index]=b[j];
                }
                loss+=a[j]*b[j];
            }
            beta[m]+=Bt_*rule_.w[p]*loss;
        }
    }
    beta_.assign(beta.begin(),beta.end());
    setShift();
}
