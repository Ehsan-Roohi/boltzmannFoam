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

#include "NoInflow.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class CloudType>
Foam::NoInflow<CloudType>::NoInflow
(
    const dictionary& dict,
    CloudType& cloud
)
:
    InflowBoundaryModel<CloudType>(cloud)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class CloudType>
Foam::gasState Foam::NoInflow<CloudType>::state
(
    const label,
    const label
) const
{
    gasState s;
    s.rho = 0;
    s.U = vector::zero;
    s.theta = 0;
    return s;
}


template<class CloudType>
void Foam::NoInflow<CloudType>::inflow()
{
    CloudType& cloud = this->owner();
    const label nk = cloud.velocityGrid().size();

    for (const label patchi : cloud.inflowPatches())
    {
        const vectorField& S = cloud.mesh().boundary()[patchi].Sf();
        forAll(S, facei)
        {
            typename CloudType::real* f = cloud.boundaryF(patchi, facei);
            for (label k = 0; k < nk; ++k)
            {
                if ((cloud.velocityGrid().c(k) & S[facei]) < 0) f[k] = 0;
            }
        }
    }
}


// ************************************************************************* //
