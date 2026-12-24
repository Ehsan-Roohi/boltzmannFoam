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

#include "MaxwellianThermal.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class CloudType>
Foam::MaxwellianThermal<CloudType>::MaxwellianThermal
(
    const dictionary& dict,
    CloudType& cloud
)
:
    WallInteractionModel<CloudType>(dict, cloud, typeName)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class CloudType>
void Foam::MaxwellianThermal<CloudType>::correct
(
    const label patchi,
    const label facei,
    typename CloudType::real* f
) const
{
    typedef typename CloudType::real real;
    const CloudType& cloud = this->owner();
    const VelocityGrid<real>& grid = cloud.velocityGrid();
    const label nk = grid.size();

    const vector n(normalised(cloud.mesh().boundary()[patchi].Sf()[facei]));

    gasState s;
    s.rho = cloud.scales().freeStream.rho;
    s.U = cloud.boundaryU().boundaryField()[patchi][facei];
    s.U -= (s.U & n)*n;             // only tangential motion is meaningful
    s.theta =
        cloud.constProps(0).R()*cloud.boundaryT().boundaryField()[patchi][facei];
    M_.setSize(nk);
    grid.maxwellian(s, M_.data());

    const scalar* __restrict__ x = grid.cx().cdata();
    const scalar* __restrict__ y = grid.cy().cdata();
    const scalar* __restrict__ z = grid.cz().cdata();
    const real* __restrict__ M = M_.cdata();
    const scalar tol = 1e-12*grid.thermalSpeed();

    scalar in = 0, out = 0;
    #pragma omp simd reduction(+:in,out)
    for (label k = 0; k < nk; ++k)
    {
        const scalar cn = x[k]*n.x() + y[k]*n.y() + z[k]*n.z();
        in += cn > tol ? cn*f[k] : scalar(0);
        out -= cn < -tol ? cn*M[k] : scalar(0);
    }

    if (!(out > 0) || in != in)
    {
        FatalErrorInFunction
            << "patch " << cloud.mesh().boundary()[patchi].name() << ", face "
            << facei << ": " << (out > 0 ? "no number for the flux onto it" :
               "no node of the velocity grid leaves the wall")
            << exit(FatalError);
    }

    // In the first steps f can be a little below zero where nothing arrives yet
    in = max(in, scalar(0));

    const real a = in/out;
    #pragma omp simd
    for (label k = 0; k < nk; ++k)
    {
        const scalar cn = x[k]*n.x() + y[k]*n.y() + z[k]*n.z();
        f[k] = cn < -tol ? a*M[k] : f[k];
    }

    // With corrected one-sided fluxes the jump of f at the wall has a share in
    // the flux. It depends on the emission, but only by a few per cent.
    scalar emitted = a*out;
    for (label it = 0; it < 6; ++it)
    {
        const scalar jump = cloud.jumpFlux(patchi, facei, f);
        if (jump == 0) return;
        const scalar more = 1 + (in - emitted + jump)/max(emitted, VSMALL);
        if (!(more > 0.5 && more < 2)) return;
        emitted *= more;
        #pragma omp simd
        for (label k = 0; k < nk; ++k)
        {
            const scalar cn = x[k]*n.x() + y[k]*n.y() + z[k]*n.z();
            f[k] *= cn < -tol ? real(more) : real(1);
        }
        if (mag(more - 1) < 1e-7) return;
    }
}


// ************************************************************************* //
