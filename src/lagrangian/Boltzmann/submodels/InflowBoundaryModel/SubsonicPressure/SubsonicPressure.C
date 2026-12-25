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

#include "SubsonicPressure.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class CloudType>
Foam::SubsonicPressure<CloudType>::SubsonicPressure
(
    const dictionary& dict,
    CloudType& cloud
)
:
    InflowBoundaryModel<CloudType>(dict, cloud, typeName),
    p_(cloud.mesh().boundary().size(), Zero),
    theta_(cloud.mesh().boundary().size(), -1)
{
    const scalar R = cloud.constProps(0).R();

    for (const label patchi : cloud.inflowPatches())
    {
        const word& name = cloud.mesh().boundary()[patchi].name();
        const dictionary& d = this->coeffDict().subDict(name);

        p_[patchi] = d.get<scalar>("pressure");
        if (!(p_[patchi] > 0))
        {
            FatalIOErrorInFunction(d)
                << "the pressure must be positive" << exit(FatalIOError);
        }
        if (d.found("temperature"))
        {
            theta_[patchi] = R*d.get<scalar>("temperature");
            if (!(theta_[patchi] > 0))
            {
                FatalIOErrorInFunction(d)
                    << "the temperature must be positive" << exit(FatalIOError);
            }
        }

        Info<< "    " << name << ": pressure " << p_[patchi] << " Pa, ";
        if (theta_[patchi] > 0) Info<< theta_[patchi]/R << " K" << endl;
        else Info<< "density and temperature of the gas that leaves" << endl;
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class CloudType>
Foam::gasState Foam::SubsonicPressure<CloudType>::state
(
    const label patchi,
    const label facei
) const
{
    const CloudType& cloud = this->owner();
    const fvPatch& patch = cloud.mesh().boundary()[patchi];
    const gasState c(cloud.gas(patch.faceCells()[facei]));
    const scalar p = p_[patchi];

    gasState s(c);
    if (theta_[patchi] > 0)
    {
        s.theta = theta_[patchi];
        s.rho = p/s.theta;
    }
    else
    {
        // At most half of the density and a third of the speed of sound in a
        // step: the start may be far from the solution
        const scalar pc = c.rho*c.theta, a2 = 5*c.theta/3, a = Foam::sqrt(a2);
        const vector n(patch.Sf()[facei]/patch.magSf()[facei]);
        s.rho = max(min(c.rho + (p - pc)/a2, 1.5*c.rho), 0.5*c.rho);
        s.theta = p/s.rho;
        s.U += max(min((pc - p)/(c.rho*a), a/3), -a/3)*n;
    }
    return s;
}


template<class CloudType>
void Foam::SubsonicPressure<CloudType>::inflow()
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
