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

#include "Shakhov.H"
#include <algorithm>

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class CloudType>
Foam::Shakhov<CloudType>::Shakhov
(
    const dictionary& dict,
    CloudType& cloud
)
:
    BinaryCollisionModel<CloudType>(dict, cloud, typeName),
    Pr_(this->coeffDict().template getOrDefault<scalar>("Pr", 2.0/3.0))
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class CloudType>
void Foam::Shakhov<CloudType>::gainLoss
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
void Foam::Shakhov<CloudType>::describe
(
    const typename CloudType::real* f,
    const gasState& s,
    cellTerm& t
) const
{
    t.S = s;
    t.q = this->owner().velocityGrid().heatFlux(f, s);
    t.v = s.rho*s.theta/this->mu(s.theta);
}


template<class CloudType>
void Foam::Shakhov<CloudType>::gain
(
    const gasState& s,
    const vector& q,
    typename CloudType::real* __restrict__ G
) const
{
    typedef typename CloudType::real real;
    const VelocityGrid<real>& grid = this->owner().velocityGrid();
    FixedList<real, 1536> g;
    cellTerm t;
    t.S = s;
    t.q = q;
    grid.maxwellianFactors(s, g.data());
    gainAt(t, g.cdata(), 0, grid.size(), G);
}


template<class CloudType>
void Foam::Shakhov<CloudType>::gainAt
(
    const cellTerm& t,
    const typename CloudType::real* g0,
    const label k0,
    const label n,
    typename CloudType::real* __restrict__ G
) const
{
    typedef typename CloudType::real real;
    const VelocityGrid<real>& grid = this->owner().velocityGrid();
    const gasState& s = t.S;
    const vector& q = t.q;

    const real* __restrict__ x = grid.rx().cdata() + k0;
    const real* __restrict__ y = grid.ry().cdata() + k0;
    const real* __restrict__ z = grid.rz().cdata() + k0;
    const real ux = s.U.x(), uy = s.U.y(), uz = s.U.z();

    const scalar p = s.rho*s.theta;
    const scalar g = (1 - Pr_)/(5*p*s.theta);
    const real r = 1/s.theta;
    const real qx = g*q.x(), qy = g*q.y(), qz = g*q.z();

    gasState e(s);
    e.rho *= p/this->mu(s.theta);
    grid.maxwellian(e, g0, k0, n, G);

    #pragma omp simd
    for (label k = 0; k < n; ++k)
    {
        const real a = x[k] - ux, b = y[k] - uy, c = z[k] - uz;
        G[k] *= 1 + (qx*a + qy*b + qz*c)*(r*(a*a + b*b + c*c) - 5);
    }
}


// ************************************************************************* //
