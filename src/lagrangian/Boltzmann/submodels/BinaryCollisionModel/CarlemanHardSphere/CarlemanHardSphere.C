/*---------------------------------------------------------------------------*\
  boltzmannFoam: deterministic Boltzmann solver for OpenFOAM
-------------------------------------------------------------------------------
License
    This file is part of boltzmannFoam, which is free software: you can
    redistribute it and/or modify it under the terms of the GNU General Public
    License as published by the Free Software Foundation, either version 3 of
    the License, or (at your option) any later version. It comes without any
    warranty; see <http://www.gnu.org/licenses/>.
\*---------------------------------------------------------------------------*/

#include "CarlemanHardSphere.H"
#include "constants.H"
#include <algorithm>
#include <cmath>

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

template<class CloudType>
void Foam::CarlemanHardSphere<CloudType>::toCube(const real* f) const
{
    const labelList& cube = this->owner().velocityGrid().cube();
    forAll(cube, k) p_[cube[k]] = f[k];
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class CloudType>
Foam::CarlemanHardSphere<CloudType>::CarlemanHardSphere
(
    const dictionary& dict,
    CloudType& cloud
)
:
    BinaryCollisionModel<CloudType>(dict, cloud, typeName, "none"),
    rate_
    (
        Foam::sqrt(2.0)*constant::mathematical::pi*sqr(cloud.constProps(0).d())
       *cloud.velocityGrid().w()/cloud.constProps(0).mass()
    ),
    predictorRate_(0),
    n_(0)
{
    const VelocityGrid<real>& grid = cloud.velocityGrid();

    if (!grid.lattice())
    {
        FatalIOErrorInFunction(dict)
            << "CarlemanHardSphere needs a velocityGrid of type lattice"
            << exit(FatalIOError);
    }
    if (mag(cloud.constProps(0).omega() - 0.5) > 1e-9)
    {
        FatalIOErrorInFunction(dict)
            << "hard spheres have omega 0.5, not "
            << cloud.constProps(0).omega() << exit(FatalIOError);
    }

    const int n = grid.nodes();
    const scalar h = grid.spacing(), shift = grid.centre().x();
    try
    {
        lattice_.reset(new eb::Lattice(n, h, shift));

        const word surrogate
        (
            dict.subOrEmptyDict("solution").template getOrDefault<word>
            (
                "surrogate", "none"
            )
        );
        if (surrogate != "none")
        {
            const scalar a = grid.thermalSpeed();
            scaled_.reset(new eb::Lattice(n, h/a, shift/a));
            predictor_.reset
            (
                new eb::Shakhov
                (
                    *scaled_,
                    this->coeffDict().template getOrDefault<scalar>
                    (
                        "shakhovBeta", 2
                    )
                )
            );
            predictorRate_ = a*rate_;
            target_.resize(lattice_->N);
            defect_.setSize(lattice_->N);
        }
    }
    catch (const std::exception& err)
    {
        FatalIOErrorInFunction(this->coeffDict())
            << err.what() << exit(FatalIOError);
    }

    p_.resize(lattice_->N);
    gain_.resize(lattice_->N);
    loss_.resize(lattice_->N);

    Info<< "    Carleman hard spheres: 13 lines of the 26-point rule, "
        << label(lattice_->planes.size()) << " planes with "
        << label(lattice_->edges.size()) << " pairs of nodes, mean free path "
        << 1/(Foam::sqrt(2.0)*constant::mathematical::pi
             *sqr(cloud.constProps(0).d())
             *cloud.scales().freeStream.rho/cloud.constProps(0).mass())
        << " m in the free stream" << endl;
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class CloudType>
void Foam::CarlemanHardSphere<CloudType>::gainLoss
(
    const real* f,
    const gasState& s,
    real* G,
    real* nu
) const
{
    const labelList& cube = this->owner().velocityGrid().cube();

    toCube(f);
    lattice_->collide(p_.data(), gain_.data(), loss_.data());
    ++n_;

    forAll(cube, k)
    {
        G[k] = rate_*gain_[cube[k]];
        nu[k] = rate_*loss_[cube[k]];
    }

    if (predictor_)
    {
        const scalar v =
            predictorRate_*predictor_->target(p_.data(), target_.data());
        if (v > 0)
        {
            defect_.setSize(cube.size());
            forAll(cube, k)
            {
                const label j = cube[k];
                defect_[k] =
                    rate_*(gain_[j] - loss_[j]*p_[j]) - v*(target_[j] - p_[j]);
            }
        }
        else defect_.clear();       // a gas that the lattice does not resolve
    }
}


template<class CloudType>
void Foam::CarlemanHardSphere<CloudType>::remember
(
    const real* f,
    const gasState& s,
    const real* nu,
    collisionRecord& r
) const
{
    BinaryCollisionModel<CloudType>::remember(f, s, nu, r);
    if (predictor_)
    {
        r.defect.setSize(defect_.size());
        std::copy(defect_.begin(), defect_.end(), r.defect.begin());
    }
}


template<class CloudType>
bool Foam::CarlemanHardSphere<CloudType>::follow
(
    const real* f,
    const gasState& s,
    collisionRecord& r,
    real* G,
    real* nu
) const
{
    if (predictor_ && r.made && r.defect.size())
    {
        toCube(f);
        const scalar v =
            predictorRate_*predictor_->target(p_.data(), target_.data());
        if (v > 0)
        {
            const labelList& cube = this->owner().velocityGrid().cube();
            forAll(cube, k)
            {
                G[k] = v*target_[cube[k]] + r.defect[k];
                nu[k] = v;
            }
            return false;
        }
    }
    return BinaryCollisionModel<CloudType>::follow(f, s, r, G, nu);
}


template<class CloudType>
Foam::List<Foam::labelPair>
Foam::CarlemanHardSphere<CloudType>::evaluations() const
{
    const List<labelPair> l(1, labelPair(lattice_->n, n_));
    n_ = 0;
    return l;
}


// ************************************************************************* //
