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

#include "NoBinaryCollision.H"
#include <algorithm>

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class CloudType>
Foam::NoBinaryCollision<CloudType>::NoBinaryCollision
(
    const dictionary& dict,
    CloudType& cloud
)
:
    BinaryCollisionModel<CloudType>(cloud)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class CloudType>
void Foam::NoBinaryCollision<CloudType>::gainLoss
(
    const typename CloudType::real*,
    const gasState&,
    typename CloudType::real* G,
    typename CloudType::real* nu
) const
{
    const label n = this->owner().velocityGrid().size();
    std::fill(G, G + n, typename CloudType::real(0));
    std::fill(nu, nu + n, typename CloudType::real(0));
}


// ************************************************************************* //
