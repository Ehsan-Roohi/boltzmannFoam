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

#include "BGK.H"
#include <algorithm>

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class CloudType>
Foam::BGK<CloudType>::BGK
(
    const dictionary& dict,
    CloudType& cloud
)
:
    BinaryCollisionModel<CloudType>(dict, cloud, typeName)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class CloudType>
void Foam::BGK<CloudType>::gainLoss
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
void Foam::BGK<CloudType>::describe
(
    const typename CloudType::real*,
    const gasState& s,
    cellTerm& t
) const
{
    t.S = s;
    t.v = s.rho*s.theta/this->mu(s.theta);
}


template<class CloudType>
void Foam::BGK<CloudType>::gainAt
(
    const cellTerm& t,
    const typename CloudType::real* g,
    const label k0,
    const label n,
    typename CloudType::real* G
) const
{
    gasState e(t.S);
    e.rho *= t.S.rho*t.S.theta/this->mu(t.S.theta);
    this->owner().velocityGrid().maxwellian(e, g, k0, n, G);
}


template<class CloudType>
void Foam::BGK<CloudType>::gain
(
    const gasState& s,
    const vector&,
    typename CloudType::real* G
) const
{
    gasState e(s);
    e.rho *= s.rho*s.theta/this->mu(s.theta);
    this->owner().velocityGrid().maxwellian(e, G);
}


// ************************************************************************* //
