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

#include "BinaryCollisionModel.H"
#include <algorithm>
#include <cmath>

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class CloudType>
Foam::BinaryCollisionModel<CloudType>::BinaryCollisionModel(CloudType& owner)
:
    dict_(dictionary::null),
    owner_(owner),
    coeffDict_(dictionary::null),
    Tref_(273),
    projection_(collisionProjection::none),
    rawDefect_(0),
    cellDefect_(0),
    leftDefect_(0),
    limited_(0),
    failed_(0)
{}


template<class CloudType>
Foam::BinaryCollisionModel<CloudType>::BinaryCollisionModel
(
    const dictionary& dict,
    CloudType& owner,
    const word& type,
    const word& projection
)
:
    dict_(dict),
    owner_(owner),
    coeffDict_(dict.subOrEmptyDict(type + "Coeffs")),
    Tref_(coeffDict_.getOrDefault<scalar>("Tref", 273)),
    projection_
    (
        collisionProjectionNames
        [
            coeffDict_.getOrDefault<word>("projection", projection)
        ]
    ),
    rawDefect_(0),
    cellDefect_(0),
    leftDefect_(0),
    limited_(0),
    failed_(0),
    work_(owner.velocityGrid().size())
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class CloudType>
const CloudType& Foam::BinaryCollisionModel<CloudType>::owner() const
{
    return owner_;
}


template<class CloudType>
CloudType& Foam::BinaryCollisionModel<CloudType>::owner()
{
    return owner_;
}


template<class CloudType>
const Foam::dictionary& Foam::BinaryCollisionModel<CloudType>::dict() const
{
    return dict_;
}


template<class CloudType>
const Foam::dictionary& Foam::BinaryCollisionModel<CloudType>::coeffDict() const
{
    return coeffDict_;
}


template<class CloudType>
Foam::scalar Foam::BinaryCollisionModel<CloudType>::mu(const scalar theta) const
{
    const typename CloudType::parcelType::constantProperties& cP =
        owner_.constProps(0);

    return cP.muRef(Tref_)*::pow(theta/(cP.R()*Tref_), cP.omega());
}


template<class CloudType>
bool Foam::BinaryCollisionModel<CloudType>::solveWeights
(
    const real* __restrict__ W,
    const gasState& S,
    const scalar* d,
    scalar* L
) const
{
    const VelocityGrid<real>& grid = owner_.velocityGrid();
    const label n = grid.size();
    const scalar* __restrict__ x = grid.cx().cdata();
    const scalar* __restrict__ y = grid.cy().cdata();
    const scalar* __restrict__ z = grid.cz().cdata();
    const scalar s = 1/std::sqrt(S.theta);
    const scalar ux = S.U.x(), uy = S.U.y(), uz = S.U.z();

    // Gram matrix (upper triangle)
    scalar a00 = 0, a01 = 0, a02 = 0, a03 = 0, a04 = 0;
    scalar a11 = 0, a12 = 0, a13 = 0, a14 = 0;
    scalar a22 = 0, a23 = 0, a24 = 0, a33 = 0, a34 = 0, a44 = 0;

    #pragma omp simd reduction(+:a00,a01,a02,a03,a04,a11,a12,a13,a14,a22,a23,a24,a33,a34,a44)
    for (label k = 0; k < n; ++k)
    {
        const scalar a = s*(x[k] - ux), b = s*(y[k] - uy), c = s*(z[k] - uz);
        const scalar e = 0.5*(a*a + b*b + c*c) - 1.5;
        const scalar g = scalar(W[k]);
        a00 += g; a01 += g*a; a02 += g*b; a03 += g*c; a04 += g*e;
        a11 += g*a*a; a12 += g*a*b; a13 += g*a*c; a14 += g*a*e;
        a22 += g*b*b; a23 += g*b*c; a24 += g*b*e;
        a33 += g*c*c; a34 += g*c*e;
        a44 += g*e*e;
    }

    const scalar v = 1/grid.w();
    scalar A[5][6] =
    {
        {a00, a01, a02, a03, a04, v*d[0]},
        {a01, a11, a12, a13, a14, v*d[1]},
        {a02, a12, a22, a23, a24, v*d[2]},
        {a03, a13, a23, a33, a34, v*d[3]},
        {a04, a14, a24, a34, a44, v*d[4]}
    };

    // In an even direction the odd sums vanish by symmetry
    for (label e = 0; e < 3; ++e)
    {
        if (grid.even(e))
        {
            const label r = e + 1;
            for (label j = 0; j < 6; ++j) { A[r][j] = 0; if (j < 5) A[j][r] = 0; }
            A[r][r] = 1;
        }
    }

    // Gauss elimination with row pivoting
    for (label i = 0; i < 5; ++i)
    {
        label p = i;
        for (label r = i + 1; r < 5; ++r)
        {
            if (std::abs(A[r][i]) > std::abs(A[p][i])) p = r;
        }
        if (std::abs(A[p][i]) < VSMALL) return false;
        if (p != i) for (label j = i; j < 6; ++j) std::swap(A[p][j], A[i][j]);
        for (label r = i + 1; r < 5; ++r)
        {
            const scalar q = A[r][i]/A[i][i];
            for (label j = i; j < 6; ++j) A[r][j] -= q*A[i][j];
        }
    }
    for (label i = 4; i >= 0; --i)
    {
        scalar t = A[i][5];
        for (label j = i + 1; j < 5; ++j) t -= A[i][j]*L[j];
        L[i] = t/A[i][i];
    }
    return true;
}


template<class CloudType>
Foam::scalar Foam::BinaryCollisionModel<CloudType>::invariantDefect
(
    const real* __restrict__ f,
    const gasState& S,
    const real* __restrict__ G,
    const real* __restrict__ nu,
    scalar* d
) const
{
    const VelocityGrid<real>& grid = owner_.velocityGrid();
    const label n = grid.size();
    const scalar* __restrict__ x = grid.cx().cdata();
    const scalar* __restrict__ y = grid.cy().cdata();
    const scalar* __restrict__ z = grid.cz().cdata();
    const scalar s = 1/std::sqrt(S.theta);
    const scalar ux = S.U.x(), uy = S.U.y(), uz = S.U.z();

    scalar d0 = 0, d1 = 0, d2 = 0, d3 = 0, d4 = 0, gross = 0;

    #pragma omp simd reduction(+:d0,d1,d2,d3,d4,gross)
    for (label k = 0; k < n; ++k)
    {
        const scalar a = s*(x[k] - ux), b = s*(y[k] - uy), c = s*(z[k] - uz);
        const scalar e = 0.5*(a*a + b*b + c*c) - 1.5;
        const scalar l = scalar(nu[k])*scalar(f[k]);
        const scalar q = scalar(G[k]) - l;
        gross += l;
        d0 += q; d1 += q*a; d2 += q*b; d3 += q*c; d4 += q*e;
    }
    const scalar w = grid.w();
    d[0] = w*d0; d[1] = w*d1; d[2] = w*d2; d[3] = w*d3; d[4] = w*d4;
    for (label e = 0; e < 3; ++e) if (grid.even(e)) d[e + 1] = 0;

    scalar big = 0;
    for (label r = 0; r < 5; ++r) big = std::max(big, std::abs(d[r]));
    return gross > 0 ? big/(w*gross) : 0;
}


template<class CloudType>
void Foam::BinaryCollisionModel<CloudType>::conserve
(
    const real* __restrict__ f,
    const gasState& gas,
    real* __restrict__ G,
    real* __restrict__ nu
) const
{
    const VelocityGrid<real>& grid = owner_.velocityGrid();
    const gasState S(wide(gas));
    const label n = grid.size();
    const scalar* __restrict__ x = grid.cx().cdata();
    const scalar* __restrict__ y = grid.cy().cdata();
    const scalar* __restrict__ z = grid.cz().cdata();
    const scalar s = 1/std::sqrt(S.theta);
    const scalar ux = S.U.x(), uy = S.U.y(), uz = S.U.z();

    // No molecule leaves by a gain. The ringing of a spectral gain and the
    // tails of the Shakhov model may say so; with such nodes f would become
    // negative there.
    #pragma omp simd
    for (label k = 0; k < n; ++k) G[k] = G[k] > 0 ? G[k] : 0;

    scalar d[5];
    cellDefect_ = invariantDefect(f, S, G, nu, d);
    rawDefect_ = std::max(rawDefect_, cellDefect_);
    last_ = collisionRecord();
    last_.S = S;
    if (projection_ == collisionProjection::none)
    {
        leftDefect_ = std::max(leftDefect_, cellDefect_);
        return;
    }

    // Weight W of the correction, in units of the stored f
    real* __restrict__ W = work_.data();
    if (projection_ == collisionProjection::uniform)
    {
        for (label k = 0; k < n; ++k) W[k] = S.rho*s*s*s/grid.f0();
    }
    else
    {
        grid.maxwellian(S, W);
    }

    if (projection_ == collisionProjection::weighted)
    {
        // f M/(f + M) follows f in the bulk of the gas. In a tail that has
        // nothing to do with the temperature of the gas (the few molecules
        // that a hot wall sends into a cold beam) it follows M.
        #pragma omp simd
        for (label k = 0; k < n; ++k)
        {
            const real g = f[k] > 0 ? f[k] : 0;
            W[k] *= g/(g + W[k] + real(1e-36));
        }
    }

    scalar L[5];
    if (!solveWeights(W, S, d, L))
    {
        keepsDefect(cellDefect_);
        return;
    }

    if (projection_ == collisionProjection::weighted)
    {
        std::copy(L, L + 5, last_.L);
        const scalar L0 = L[0], L1 = L[1], L2 = L[2], L3 = L[3], L4 = L[4];
        scalar d0 = 0, d1 = 0, d2 = 0, d3 = 0, d4 = 0, gross = 0, at = 0;

        #pragma omp simd reduction(+:d0,d1,d2,d3,d4,gross,at)
        for (label k = 0; k < n; ++k)
        {
            const scalar a = s*(x[k]-ux), b = s*(y[k]-uy), c = s*(z[k]-uz);
            const scalar e = 0.5*(a*a + b*b + c*c) - 1.5;
            const scalar p = L0 + L1*a + L2*b + L3*c + L4*e;
            const scalar g = f[k] > 0 ? scalar(f[k]) : scalar(0);
            const scalar v = nu[k], m = v + p*W[k]/(g + 1e-36), low = 0.1*v;

            // G - nu f changes by - p W at every node. A frequency that would
            // fall below a tenth of its value stops there, and the gain takes
            // the rest.
            const real v1 = m > low ? m : low;
            const real g1 = scalar(G[k]) + (m > low ? scalar(0) : (low - m)*g);
            nu[k] = v1;
            G[k] = g1;
            at += m > low ? scalar(0) : scalar(1);

            // What is left, with the numbers as they are stored
            const scalar l = scalar(v1)*scalar(f[k]), q = scalar(g1) - l;
            gross += l;
            d0 += q; d1 += q*a; d2 += q*b; d3 += q*c; d4 += q*e;
        }
        scalar left[5] = {d0, d1, d2, d3, d4}, big = 0;
        for (label e = 0; e < 3; ++e) if (grid.even(e)) left[e + 1] = 0;
        for (const scalar q : left) big = std::max(big, std::abs(q));
        if (gross > 0) keepsDefect(big/gross);
        if (at > 0) ++limited_;
    }
    else
    {
        #pragma omp simd
        for (label k = 0; k < n; ++k)
        {
            const scalar a = s*(x[k]-ux), b = s*(y[k]-uy), c = s*(z[k]-uz);
            const scalar e = 0.5*(a*a + b*b + c*c) - 1.5;
            G[k] -= W[k]*(L[0] + L[1]*a + L[2]*b + L[3]*c + L[4]*e);
        }
        keepsDefect(invariantDefect(f, S, G, nu, d));
    }
}


template<class CloudType>
void Foam::BinaryCollisionModel<CloudType>::addConserved
(
    real* __restrict__ f,
    const gasState& S,
    const scalar dRho,
    const vector& dMom,
    const scalar dE
) const
{
    const VelocityGrid<real>& grid = owner_.velocityGrid();
    const label n = grid.size();
    const scalar* __restrict__ x = grid.cx().cdata();
    const scalar* __restrict__ y = grid.cy().cdata();
    const scalar* __restrict__ z = grid.cz().cdata();
    const scalar s = 1/std::sqrt(S.theta);
    const scalar ux = S.U.x(), uy = S.U.y(), uz = S.U.z();

    // Changes of the moments of psi in the frame of the gas
    const vector dC(dMom - dRho*S.U);
    const scalar dEC = dE - (S.U & dMom) + 0.5*magSqr(S.U)*dRho;
    const scalar d[5] =
    {
        dRho, s*dC.x(), s*dC.y(), s*dC.z(), s*s*dEC - 1.5*dRho
    };

    real* __restrict__ W = work_.data();
    grid.maxwellian(S, W);
    #pragma omp simd
    for (label k = 0; k < n; ++k)
    {
        const real g = f[k] > 0 ? f[k] : 0;
        W[k] *= g/(g + W[k] + real(1e-36));
    }
    scalar L[5];
    if (!solveWeights(W, S, d, L)) return;

    #pragma omp simd
    for (label k = 0; k < n; ++k)
    {
        const scalar a = s*(x[k]-ux), b = s*(y[k]-uy), c = s*(z[k]-uz);
        const scalar e = 0.5*(a*a + b*b + c*c) - 1.5;
        f[k] += W[k]*(L[0] + L[1]*a + L[2]*b + L[3]*c + L[4]*e);
    }
}


template<class CloudType>
bool Foam::BinaryCollisionModel<CloudType>::makePositive
(
    const real* __restrict__ old,
    const gasState& gas,
    real* __restrict__ f
) const
{
    const VelocityGrid<real>& grid = owner_.velocityGrid();
    const gasState S(wide(gas));
    const label n = grid.size();
    const scalar* __restrict__ x = grid.cx().cdata();
    const scalar* __restrict__ y = grid.cy().cdata();
    const scalar* __restrict__ z = grid.cz().cdata();
    const scalar s = 1/std::sqrt(S.theta), w = grid.w();
    const scalar ux = S.U.x(), uy = S.U.y(), uz = S.U.z();
    const scalar enough = sizeof(real) < 8 ? 5e-8 : 1e-13;

    #pragma omp simd
    for (label k = 0; k < n; ++k) f[k] = old[k] > 0 ? old[k] : 0;

    // The factor of a node cannot change its sign. Where it would have to, the
    // node is empty, and the next pass makes up for what is missing.
    for (label pass = 0; pass < 9; ++pass)
    {
        scalar d0 = 0, d1 = 0, d2 = 0, d3 = 0, d4 = 0, gross = 0;
        #pragma omp simd reduction(+:d0,d1,d2,d3,d4,gross)
        for (label k = 0; k < n; ++k)
        {
            const scalar a = s*(x[k]-ux), b = s*(y[k]-uy), c = s*(z[k]-uz);
            const scalar q = scalar(f[k]) - scalar(old[k]);
            gross += std::abs(scalar(old[k]));
            d0 += q; d1 += q*a; d2 += q*b; d3 += q*c;
            d4 += q*(0.5*(a*a + b*b + c*c) - 1.5);
        }
        scalar d[5] = {w*d0, w*d1, w*d2, w*d3, w*d4}, L[5], big = 0;
        for (label e = 0; e < 3; ++e) if (grid.even(e)) d[e + 1] = 0;
        for (const scalar q : d) big = std::max(big, std::abs(q));
        if (big <= enough*w*gross) return true;
        if (!solveWeights(f, S, d, L)) return false;

        #pragma omp simd
        for (label k = 0; k < n; ++k)
        {
            const scalar a = s*(x[k]-ux), b = s*(y[k]-uy), c = s*(z[k]-uz);
            const scalar p =
                1 - L[0] - L[1]*a - L[2]*b - L[3]*c
              - L[4]*(0.5*(a*a + b*b + c*c) - 1.5);
            f[k] *= p > 0 ? p : 0;
        }
    }
    return false;
}


template<class CloudType>
void Foam::BinaryCollisionModel<CloudType>::collide
(
    const real* f,
    const gasState& s,
    real* G,
    real* nu
) const
{
    gainLoss(f, s, G, nu);
    conserve(f, s, G, nu);
}


template<class CloudType>
void Foam::BinaryCollisionModel<CloudType>::prepare
(
    const real* f,
    const gasState& s,
    cellTerm& t,
    real* g
) const
{
    const VelocityGrid<real>& grid = owner_.velocityGrid();
    const label n = grid.size();
    workG_.setSize(n);
    workNu_.setSize(n);

    describe(f, s, t);
    t.W = wide(s);
    grid.maxwellianFactors(t.S, g);
    grid.maxwellianFactors(t.W, g + 3*grid.nodes());

    gainAt(t, g, 0, n, workG_.data());
    std::fill(workNu_.begin(), workNu_.end(), real(t.v));
    conserve(f, s, workG_.data(), workNu_.data());
    std::copy(last_.L, last_.L + 5, t.L);
}


template<class CloudType>
void Foam::BinaryCollisionModel<CloudType>::collideAt
(
    const real* __restrict__ f,
    const cellTerm& t,
    const real* g0,
    const label k0,
    const label n,
    real* __restrict__ G,
    real* __restrict__ nu
) const
{
    const VelocityGrid<real>& grid = owner_.velocityGrid();
    gainAt(t, g0, k0, n, G);

    #pragma omp simd
    for (label k = 0; k < n; ++k) G[k] = G[k] > 0 ? G[k] : 0;

    if (projection_ == collisionProjection::none)
    {
        std::fill(nu, nu + n, real(t.v));
        return;
    }

    // As in conserve()
    real* __restrict__ W = work_.data();
    grid.maxwellian(t.W, g0 + 3*grid.nodes(), k0, n, W);

    const scalar* __restrict__ x = grid.cx().cdata() + k0;
    const scalar* __restrict__ y = grid.cy().cdata() + k0;
    const scalar* __restrict__ z = grid.cz().cdata() + k0;
    const scalar s = 1/std::sqrt(t.W.theta);
    const scalar ux = t.W.U.x(), uy = t.W.U.y(), uz = t.W.U.z();
    const scalar L0 = t.L[0], L1 = t.L[1], L2 = t.L[2], L3 = t.L[3];
    const scalar L4 = t.L[4], v = real(t.v);

    #pragma omp simd
    for (label k = 0; k < n; ++k)
    {
        const real g = f[k] > 0 ? f[k] : 0;
        const real w = W[k]*(g/(g + W[k] + real(1e-36)));
        const scalar a = s*(x[k]-ux), b = s*(y[k]-uy), c = s*(z[k]-uz);
        const scalar e = 0.5*(a*a + b*b + c*c) - 1.5;
        const scalar p = L0 + L1*a + L2*b + L3*c + L4*e;
        const scalar m = v + p*w/(scalar(g) + 1e-36), low = 0.1*v;
        nu[k] = m > low ? m : low;
        G[k] += m > low ? scalar(0) : (low - m)*g;
    }
}


template<class CloudType>
void Foam::BinaryCollisionModel<CloudType>::audit
(
    const gasState& s,
    Ostream& os
) const
{
    if (!active()) return;

    const VelocityGrid<real>& grid = owner_.velocityGrid();
    const label n = grid.size();
    const scalar r = 1/std::sqrt(s.theta), eps = 0.03;

    realList M(n), f(n), G(n), nu(n);
    scalarField Q0(n);

    grid.maxwellian(s, M.data());
    collide(M.cdata(), grid.state(M.cdata()), G.data(), nu.data());
    scalar qMax = 0, lMax = 0;
    forAll(M, k)
    {
        const scalar l = scalar(nu[k])*M[k];
        Q0[k] = G[k] - l;
        qMax = max(qMax, mag(Q0[k]));
        lMax = max(lMax, l);
    }

    // A direction that is not empty, and a second one for the shear mode
    label d1 = -1, d2 = -1;
    for (label d = 0; d < 3; ++d)
    {
        if (!grid.even(d)) { if (d1 < 0) d1 = d; else if (d2 < 0) d2 = d; }
    }

    auto rate = [&](const bool heat)
    {
        scalarField p(n);
        forAll(p, k)
        {
            const vector C(r*(grid.c(k) - s.U));
            const scalar c2 = magSqr(C);
            p[k] =
                heat ? C[d1]*(0.5*c2 - 2.5)
              : d2 >= 0 ? C[d1]*C[d2] : sqr(C[d1]) - c2/3;
            f[k] = M[k]*(1 + eps*p[k]);
        }
        collide(f.cdata(), grid.state(f.cdata()), G.data(), nu.data());
        scalar num = 0, den = 0;
        forAll(p, k)
        {
            num += p[k]*(G[k] - scalar(nu[k])*f[k] - Q0[k]);
            den += p[k]*(scalar(f[k]) - M[k]);
        }
        return -num/den;
    };

    const scalar nuS = s.rho*s.theta/mu(s.theta);
    const scalar r1 = rate(false)/nuS/stressRate();
    const scalar r2 = rate(true)/nuS/heatRate();

    os  << "    at T = " << s.theta/owner_.constProps(0).R()
        << ": stress relaxation " << r1 << ", heat-flux relaxation " << r2
        << " of the exact rate, residue at equilibrium " << qMax/lMax << endl;
    if (max(mag(r1 - 1), mag(r2 - 1)) > 0.05)
    {
        os  << "    --> more than 5 % off for gas of this temperature at the"
            << " centre of the velocityGrid: radius " << grid.radius()*r
            << " (4.5 or more wanted), spacing " << grid.spacing()*r
            << " (0.8 or less), halfWidth " << grid.halfWidth()*r
            << " (1.65 radii) in units of sqrt(R T)" << endl;
    }

    clearDefects();
    evaluations();
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "BinaryCollisionModelNew.C"

// ************************************************************************* //
