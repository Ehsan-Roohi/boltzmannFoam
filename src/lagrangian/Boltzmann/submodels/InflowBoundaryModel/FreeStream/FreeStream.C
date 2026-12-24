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

#include "FreeStream.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class CloudType>
Foam::FreeStream<CloudType>::FreeStream
(
    const dictionary& dict,
    CloudType& cloud
)
:
    InflowBoundaryModel<CloudType>(dict, cloud, typeName),
    numberDensity_(0)
{
    const IOobject io
    (
        "boundaryRhoN", cloud.mesh().time().timeName(), cloud.mesh(),
        IOobject::MUST_READ, IOobject::NO_WRITE
    );

    if (IOobject(io).typeHeaderOk<volScalarField>(true))
    {
        Info<< "    number density from the field boundaryRhoN" << endl;
        boundaryRhoN_.reset(new volScalarField(io, cloud.mesh()));
        return;
    }

    const dictionary& nDict = this->coeffDict().subDict("numberDensities");
    const wordList molecules(nDict.toc());
    if (molecules.size() != 1 || molecules[0] != cloud.typeIdList()[0])
    {
        FatalIOErrorInFunction(nDict)
            << "numberDensities " << molecules << " does not match typeIdList "
            << cloud.typeIdList() << exit(FatalIOError);
    }
    numberDensity_ = nDict.get<scalar>(molecules[0]);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class CloudType>
Foam::gasState Foam::FreeStream<CloudType>::state
(
    const label patchi,
    const label facei
) const
{
    const CloudType& cloud = this->owner();
    const typename CloudType::parcelType::constantProperties& cP =
        cloud.constProps(0);

    gasState s;
    s.rho =
        cP.mass()
       *(
            boundaryRhoN_.valid()
          ? boundaryRhoN_().boundaryField()[patchi][facei]
          : numberDensity_
        );
    s.U = cloud.boundaryU().boundaryField()[patchi][facei];
    s.theta = cP.R()*cloud.boundaryT().boundaryField()[patchi][facei];
    return s;
}


template<class CloudType>
void Foam::FreeStream<CloudType>::inflow()
{
    typedef typename CloudType::real real;
    CloudType& cloud = this->owner();
    const VelocityGrid<real>& grid = cloud.velocityGrid();
    const label nk = grid.size();
    List<real> M(nk);

    for (const label patchi : cloud.inflowPatches())
    {
        const vectorField& S = cloud.mesh().boundary()[patchi].Sf();
        forAll(S, facei)
        {
            grid.maxwellian(state(patchi, facei), M.data());
            real* f = cloud.boundaryF(patchi, facei);
            for (label k = 0; k < nk; ++k)
            {
                if ((grid.c(k) & S[facei]) < 0) f[k] = M[k];
            }
        }
    }
}


// ************************************************************************* //
