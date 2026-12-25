/*---------------------------------------------------------------------------*\
  boltzmannFoam: deterministic Boltzmann solver for OpenFOAM
-------------------------------------------------------------------------------
    Class structure after the DSMC library of OpenFOAM,
    Copyright (C) 2011-2017 OpenFOAM Foundation
-------------------------------------------------------------------------------
License
    This file is part of boltzmannFoam, which is free software: you can
    redistribute it and/or modify it under the terms of the GNU General Public
    License as published by the Free Software Foundation, either version 3 of
    the License, or (at your option) any later version. It comes without any
    warranty; see <http://www.gnu.org/licenses/>.
\*---------------------------------------------------------------------------*/

#include "EllipsoidalBGK.H"
#include "mathematicalConstants.H"
#include <algorithm>
#include <cmath>

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class CloudType>
Foam::EllipsoidalBGK<CloudType>::EllipsoidalBGK
(
    const dictionary& dict,
    CloudType& cloud
)
:
    BinaryCollisionModel<CloudType>(dict, cloud, typeName)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class CloudType>
void Foam::EllipsoidalBGK<CloudType>::gainLoss
(
    const typename CloudType::real* f,
    const gasState& s,
    typename CloudType::real* G,
    typename CloudType::real* nu
) const
{
    this->gainLossOf(f, s, G, nu);
}


template<class CloudType>
void Foam::EllipsoidalBGK<CloudType>::describe
(
    const typename CloudType::real* f,
    const gasState& s,
    cellTerm& t
) const
{
    const VelocityGrid<typename CloudType::real>& grid =
        this->owner().velocityGrid();
    const scalar Pr = 2.0/3.0;
    const symmTensor A
    (
        s.theta/Pr*symmTensor::I
      + (1 - 1/Pr)/s.rho*grid.moments(f).P
    );
    t.S = s;
    t.B = inv(A);
    t.v = Pr*s.rho*s.theta/this->mu(s.theta);
    t.a =
        t.v*s.rho
       /(
            Foam::sqrt(pow3(constant::mathematical::twoPi)*det(A))*grid.f0()
        );
}


template<class CloudType>
void Foam::EllipsoidalBGK<CloudType>::gainAt
(
    const cellTerm& t,
    const typename CloudType::real*,
    const label k0,
    const label n,
    typename CloudType::real* __restrict__ G
) const
{
    typedef typename CloudType::real real;
    const VelocityGrid<real>& grid = this->owner().velocityGrid();
    const gasState& s = t.S;
    const symmTensor& B = t.B;
    const real amp = t.a;

    const real* __restrict__ x = grid.rx().cdata() + k0;
    const real* __restrict__ y = grid.ry().cdata() + k0;
    const real* __restrict__ z = grid.rz().cdata() + k0;
    const real ux = s.U.x(), uy = s.U.y(), uz = s.U.z();
    const real bxx = B.xx(), byy = B.yy(), bzz = B.zz();
    const real bxy = 2*B.xy(), bxz = 2*B.xz(), byz = 2*B.yz();

    for (label k = 0; k < n; ++k)
    {
        const real a = x[k] - ux, b = y[k] - uy, c = z[k] - uz;
        G[k] = amp*std::exp
        (
            real(-0.5)
           *(
                bxx*a*a + byy*b*b + bzz*c*c + bxy*a*b + bxz*a*c + byz*b*c
            )
        );
    }
}


// ************************************************************************* //
