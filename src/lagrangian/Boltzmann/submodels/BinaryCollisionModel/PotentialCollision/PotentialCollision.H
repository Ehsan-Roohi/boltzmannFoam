// boltzmannFoam. Elastic, monatomic, single-species pair models.
#ifndef Foam_PotentialCollision_H
#define Foam_PotentialCollision_H
#include "BinaryCollisionModel.H"
#include "fastSpectralHardSphere.H"
#include <memory>

namespace Foam
{
template<class CloudType>
class PotentialCollision : public BinaryCollisionModel<CloudType>
{
    typedef typename CloudType::real real;
    typedef ::kinetic::fastSpectralHardSphere<real> fsm;
    std::unique_ptr<::kinetic::pairPotential> pot_;
    std::unique_ptr<fsm> op_;
    std::unique_ptr<typename fsm::workspace> ws_;
    mutable List<real> gain_,loss_,M_,GM_,nuM_;
    const label modes_;
    mutable label count_;

    void raw(const real* f,real* G,real* nu) const
    {
        const auto& grid=this->owner().velocityGrid();
        grid.scatter(f,ws_->cube());
        op_->evaluate(*ws_,gain_.data(),loss_.data());
        grid.gather(gain_.cdata(),G);
        grid.gather(loss_.cdata(),nu);
        ++count_;
    }

    void gainLoss(const real* f,const gasState& s,real* G,real* nu) const override
    {
        const auto& grid=this->owner().velocityGrid();
        raw(f,G,nu);
        // Subtract the discrete equilibrium residual at the same resolution.
        // The base class subsequently projects the five invariants.
        grid.maxwellian(s,M_.data());
        raw(M_.cdata(),GM_.data(),nuM_.data());
        // The base conservation routine bounds the gain before projection.
        forAll(M_,k)
        {
            const double corrected=double(G[k])-GM_[k]+double(nuM_[k])*M_[k];
            G[k]=corrected;
            nu[k]=std::max(real(0),nu[k]);
        }
    }

protected:
    PotentialCollision(const dictionary& dict,CloudType& cloud,const word& model,bool lj)
    :
        BinaryCollisionModel<CloudType>(dict,cloud,model,"weighted"),
        modes_(this->coeffDict().template getOrDefault<label>
            ("collisionModes",cloud.velocityGrid().nodes())),
        count_(0)
    {
        const auto& grid=cloud.velocityGrid();
        const auto& cp=cloud.constProps(0);
        const dictionary& c=this->coeffDict();
        const scalar eps=c.get<scalar>("epsilonOverK");
        const scalar cutoff=c.getOrDefault<scalar>("cutoff",1.5*grid.radius());
        if (grid.lattice() || !(cp.d()>0 && cp.mass()>0 && cutoff>0)
            || !std::isfinite(cutoff) || (lj && c.found("scatteringAlpha"))
            || (!lj && c.found("bMaxSigma"))
            || dict.subOrEmptyDict("solution").template getOrDefault<word>
                ("surrogate","none")!="none")
        {
            FatalIOErrorInFunction(c)
                << "Use a spectral grid, positive diameter (sigma), mass and cutoff, "
                << "surrogate none, scatteringAlpha only for GSS and bMaxSigma only for LJ"
                << exit(FatalIOError);
        }
        try
        {
            pot_.reset(new ::kinetic::pairPotential
            (
                lj,cp.R()*eps,this->scatteringAlpha(),
                c.getOrDefault<scalar>("bMaxSigma",3.5),
                c.getOrDefault<label>("radialNodes",36),
                c.getOrDefault<label>("speedNodes",96),
                c.getOrDefault<label>("impactNodes",112),
                c.getOrDefault<label>("orbitNodes",80)
            ));
            op_.reset(new fsm
            (
                grid.nodes(),modes_,grid.halfWidth(),cutoff,
                sqr(cp.d())/cp.mass()*grid.f0(),
                ::kinetic::angularRule::lebedev(c.getOrDefault<label>("angularRule",50)),
                {{grid.even(0),grid.even(1),grid.even(2)}},0.,1,1.,pot_.get()
            ));
            ws_.reset(new typename fsm::workspace(grid.nodes(),modes_));
        }
        catch(const std::exception& err)
        {
            FatalIOErrorInFunction(c) << err.what() << exit(FatalIOError);
        }
        gain_.setSize(grid.cubeSize());
        loss_.setSize(grid.cubeSize());
        M_.setSize(grid.size());
        GM_.setSize(grid.size());
        nuM_.setSize(grid.size());
        Info<< "    " << model << " sigma " << cp.d() << " m, epsilon/k "
            << eps << " K, modes " << modes_ << ", radial nodes " << pot_->order
            << ", cutoff " << cutoff << " m/s";
        if(lj) Info<< ", bMax/sigma " << pot_->bMax;
        else Info<< ", scatteringAlpha " << pot_->alpha;
        Info<< endl;
    }

public:
    bool active() const override {return true;}
    bool full() const override {return true;}
    scalar heatRate() const override {return 2./3.;}
    label cellModes() const override {return modes_;}
    scalar mu(const scalar theta) const override
    {
        const auto& cp=this->owner().constProps(0);
        return (5./16)*cp.mass()*std::sqrt(theta/std::acos(-1.))
            /(sqr(cp.d())*pot_->omega22(theta/pot_->epsilonR));
    }
    List<labelPair> evaluations() const override
    {
        List<labelPair> calls(1,labelPair(modes_,count_));
        count_=0;
        return calls;
    }
};

template<class CloudType>
class GeneralizedSoftSphere : public PotentialCollision<CloudType>
{
public:
    TypeName("GeneralizedSoftSphere");
    GeneralizedSoftSphere(const dictionary& d,CloudType& c)
    : PotentialCollision<CloudType>(d,c,typeName,false) {}
};

template<class CloudType>
class LennardJones : public PotentialCollision<CloudType>
{
public:
    TypeName("LennardJones");
    LennardJones(const dictionary& d,CloudType& c)
    : PotentialCollision<CloudType>(d,c,typeName,true) {}
};
}
#endif
