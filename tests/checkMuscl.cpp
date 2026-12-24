#include "muscl.hpp"
using namespace eb;
struct Link {int peer;Vec S;};
static void check(bool ok,const char* why){if(!ok)throw std::runtime_error(why);}
static double exponential(int n){
    double dx=1./n;
    Arr f(n);
    for(int i=0;i<n;++i)f[i]=std::exp(i*dx)*std::expm1(dx)/dx;
    double e=0;
    for(int i=0;i<n;++i){
        std::vector<Side> s{
            {i==0?-1:i-1,{{-dx*.5,0,0}},{{-dx,0,0}}},
            {i==n-1?-2:i+1,{{dx*.5,0,0}},{{dx,0,0}}}};
        for(int k=0;k<2;++k){
            double z=0;
            Slope(s,s[k]).increment(f.data(),i,1,&z);
            e+=std::abs(f[i]+z-std::exp(dx*(i+k)));
        }
    }
    return e/(2*n);
}
int main(){
    std::cout<<std::setprecision(10);
    double prev=0;
    for(int n:{16,32,64,128,256}){
        const double e=exponential(n);
        std::cout<<"exp(x) face mean absolute error, cells="<<n<<" error="<<e;
        if(prev>0){
            double p=std::log2(prev/e);
            std::cout<<" order="<<p;
            check(p>1.9,"insufficient order of smooth reconstruction");
            if(n>=128)check(std::abs(p-2)<.1,"asymptotic order is not two");
        }
        std::cout<<"\n";
        prev=e;
    }
    std::vector<Side> tet{
        {1,{{.2,.1,-.05}},{{1,.15,-.05}}},
        {2,{{0,.35,.05}},{{.07,.9,.1}}},
        {3,{{.06,0,.4}},{{0,-.1,.8}}},
        {4,{{-.19,-.23,-.12}},{{-.6,-.7,-.5}}}};
    const Vec m={{.1,.2,-.3}};
    Arr f{2};
    for(auto& s:tet)f.push_back(2+dot(m,s.neighbourOffset));
    for(auto& s:tet){
        double z=0;
        Slope(tet,s).increment(f.data(),0,1,&z);
        check(std::abs(z-dot(m,s.toFace))<1e-14,"affine skew stencil");
    }
    std::cout<<"PASS affine field on a nonorthogonal 3D stencil\n";
    std::vector<std::vector<Side>> geom(9);
    std::vector<std::vector<Link>> links(9);
    const std::vector<Vec> v{{{1,0,0}},{{-2,0,0}},{{0,0,0}}};
    Arr vol(9),vals;
    for(int i=0;i<9;++i)vol[i]=(1+i%3)*.4;
    for(int i=0;i<9;++i){
        for(int k:{-1,1}){
            int peer=(i+k+9)%9;
            geom[i].push_back({peer,{{.5*k*vol[i],0,0}},{{.5*k*(vol[i]+vol[peer]),0,0}}});
            links[i].push_back({peer,{{k/vol[i],0,0}}});
        }
        vals.insert(vals.end(),{std::exp(i*.2),std::exp(-i*.3),i%2?0.:10.});
    }
    Muscl mus(3,geom,0);
    mus.refresh(vals,links,vol,v);
    for(int j=0;j<3;++j){
        double sum=0,tot=0;
        for(int i=0;i<9;++i){
            sum+=mus.source[i*3+j]*vol[i];
            tot+=std::abs(mus.source[i*3+j]*vol[i]);
            for(const auto& s:mus.slopes[i]){
                double z[3];
                s.increment(vals.data(),i,3,z);
                check(vals[i*3+j]+z[j]>=0,"negative reconstruction");
            }
        }
        check(j==2?tot==0:tot>.01,"inactive or spurious correction");
        check(std::abs(sum)<1e-13,"non-conservative correction");
    }
    std::cout<<"PASS periodic conservative scattering on unequal volumes, both directions\n";
    std::fill(vals.begin(),vals.end(),.09);
    mus.refresh(vals,links,vol,v);
    for(auto x:mus.source)check(x==0,"uniform field");
    geom[0][0].peer=-1;
    links[0][0].peer=-1;
    Muscl wall(3,geom,1);
    vals[0]=.01;vals[3]=2;
    wall.refresh(vals,links,vol,v);
    check(wall.frozenBoundary(0)[0]==0,"negative extrapolation not limited");
    const double* b=wall.boundary(vals,0);
    for(int j=0;j<3;++j)check(b[j]==wall.frozenBoundary(0)[j],"inconsistent patch trace");
    Muscl blend(3,geom,1,.5);
    blend.refresh(vals,links,vol,v);
    check(blend.boundary(vals,0)[0]==.005 && blend.frozenBoundary(0)[0]==.005,"inconsistent blended wall");
    for(std::size_t k=0;k<wall.source.size();++k)
        check(std::abs(blend.source[k]-.5*wall.source[k])<1e-15,"inconsistent blended flux");
    std::cout<<"PASS constant states, positivity and consistent wall traces\n";
}
