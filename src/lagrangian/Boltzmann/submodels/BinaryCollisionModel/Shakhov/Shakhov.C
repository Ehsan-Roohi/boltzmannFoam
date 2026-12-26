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

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class CloudType>
Foam::Shakhov<CloudType>::Shakhov
(
    const dictionary& dict,
    CloudType& cloud
)
:
    BinaryCollisionModel<CloudType>(dict, cloud, typeName),
    Pr_(this->coeffDict().template getOrDefault<scalar>("Pr", 2.0/3.0)),
    keepFluxes_
    (
        this->coeffDict().template getOrDefault<bool>("keepFluxes", false)
    )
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
    t.B = Zero;
    if (keepFluxes_) keepFluxes(s, t);
}


template<class CloudType>
void Foam::Shakhov<CloudType>::keepFluxes
(
    const gasState& s,
    cellTerm& t
) const
{
    // Density, velocity, temperature and heat flux to put into the formula, in
    // units of the gas, and the factor b of (C.e)^2 - |C|^2/3, so that the
    // gain has the density, the momentum, the energy, the heat flux and the
    // stress (none) of the model after its negative part has been cut off.
    // They depend on Q = |q|/(p sqrt(R T)) alone, here in steps of 1/4 for
    // Pr = 2/3. Beyond Q = 3.4 no positive gain of this form can do that.
    static const label last = 13;
    static const scalar table[last + 1][5] =
    {
        {1.00000, 0.00000, 1.00000, 0.00000, 0.00000},
        {0.99997, 0.00002, 0.99998, 0.25060, -0.00005},
        {0.99981, 0.00061, 0.99913, 0.51261, -0.00092},
        {0.99910, 0.00287, 0.99617, 0.79838, -0.00373},
        {0.99752, 0.00749, 0.99052, 1.10920, -0.00885},
        {0.99487, 0.01472, 0.98214, 1.44128, -0.01625},
        {0.99109, 0.02453, 0.97133, 1.78907, -0.02574},
        {0.98618, 0.03671, 0.95850, 2.14685, -0.03705},
        {0.98018, 0.05099, 0.94410, 2.50943, -0.04992},
        {0.97318, 0.06706, 0.92856, 2.87259, -0.06410},
        {0.96244, 0.08343, 0.91162, 3.25481, -0.08298},
        {0.94109, 0.09770, 0.89205, 3.69771, -0.11498},
        {0.89880, 0.10781, 0.86784, 4.24596, -0.17365},
        {0.80856, 0.10953, 0.83387, 5.00017, -0.30342}
    };

    const scalar r = Foam::sqrt(s.theta), unit = s.rho*s.theta*r;
    const scalar q = mag(t.q), part = 3*(1 - Pr_), Q = part*q/unit;
    if (!(Q > 1e-6)) return;

    const scalar u = min(4*Q, scalar(last));
    const label i = min(label(u), last - 1);
    scalar a[5];
    for (label k = 0; k < 5; ++k)
    {
        a[k] = table[i][k] + (u - i)*(table[i + 1][k] - table[i][k]);
    }
    const vector e(t.q/q);
    t.S.rho = a[0]*s.rho;
    t.S.U = s.U + a[1]*r*e;
    t.S.theta = a[2]*s.theta;
    t.q = a[3]/part*unit*e;
    t.B = a[4]/t.S.theta*dev(sqr(e));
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
    t.v = s.rho*s.theta/this->mu(s.theta);
    t.B = Zero;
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
    e.rho *= t.v;
    grid.maxwellian(e, g0, k0, n, G);

    const real xx = t.B.xx(), yy = t.B.yy(), zz = t.B.zz();
    const real xy = 2*t.B.xy(), xz = 2*t.B.xz(), yz = 2*t.B.yz();

    #pragma omp simd
    for (label k = 0; k < n; ++k)
    {
        const real a = x[k] - ux, b = y[k] - uy, c = z[k] - uz;
        G[k] *=
            1 + (qx*a + qy*b + qz*c)*(r*(a*a + b*b + c*c) - 5)
          + a*(xx*a + xy*b + xz*c) + b*(yy*b + yz*c) + zz*c*c;
    }
}


// ************************************************************************* //
