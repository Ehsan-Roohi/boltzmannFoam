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

#include "MixedDiffuseSpecular.H"
#include <algorithm>

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class CloudType>
Foam::MixedDiffuseSpecular<CloudType>::MixedDiffuseSpecular
(
    const dictionary& dict,
    CloudType& cloud
)
:
    WallInteractionModel<CloudType>(dict, cloud, typeName),
    diffuseFraction_(this->coeffDict().getScalar("diffuseFraction")),
    diffuse_(dict, cloud)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class CloudType>
void Foam::MixedDiffuseSpecular<CloudType>::correct
(
    const label patchi,
    const label facei,
    typename CloudType::real* f
) const
{
    typedef typename CloudType::real real;
    const label n = this->owner().velocityGrid().size();

    List<real> d(n);
    std::copy(f, f + n, d.begin());
    diffuse_.correct(patchi, facei, d.data());
    this->owner().reflect(patchi, facei, f);

    // The entries of the arriving molecules are the same in both
    const real a = diffuseFraction_;
    for (label k = 0; k < n; ++k) f[k] += a*(d[k] - f[k]);
}


// ************************************************************************* //
