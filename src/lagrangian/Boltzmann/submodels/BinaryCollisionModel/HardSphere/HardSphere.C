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

#include "HardSphere.H"
#include "labelPair.H"
#include "quickMath.H"
#include "DynamicList.H"
#include <algorithm>
#include <cmath>

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

template<class CloudType>
::kinetic::angularRule Foam::HardSphere<CloudType>::rule(const dictionary& dict)
{
    const entry* e = dict.findEntry("angularRule");
    if (e && e->stream().size() && e->stream()[0].isPunctuation())
    {
        const labelPair n(dict.get<labelPair>("angularRule"));
        return ::kinetic::angularRule::product(n.first(), n.second());
    }
    return ::kinetic::angularRule::lebedev
    (
        dict.getOrDefault<label>("angularRule", 50)
    );
}


template<class CloudType>
typename Foam::HardSphere<CloudType>::level&
Foam::HardSphere<CloudType>::operatorFor(const label N) const
{
    for (level& l : levels_) if (l.N == N) return l;

    const VelocityGrid<real>& grid = this->owner().velocityGrid();
    const typename CloudType::parcelType::constantProperties& cP =
        this->owner().constProps(0);

    level l;
    l.N = N;
    l.n = 0;
    try
    {
        l.op.reset
        (
            new fsm
            (
                grid.nodes(), N, grid.halfWidth(), cutoff_,
                sqr(cP.d())/cP.mass()*grid.f0()*kernel_,
                rule(this->coeffDict()),
                {{grid.even(0), grid.even(1), grid.even(2)}},
                soft_, terms_, this->scatteringAlpha()
            )
        );
        l.ws.reset(new typename fsm::workspace(grid.nodes(), N));
    }
    catch (const std::exception& err)
    {
        FatalIOErrorInFunction(this->coeffDict())
            << err.what() << exit(FatalIOError);
    }

    if (beam_)
    {
        realList nu(grid.size());
        l.D0.setSize(grid.size());
        apply(l, M0_.cdata(), l.D0.data(), nu.data());
        forAll(nu, k) l.D0[k] -= nu[k]*M0_[k];
        l.n = 0;
    }
    levels_.push_back(std::move(l));
    return levels_.back();
}


template<class CloudType>
void Foam::HardSphere<CloudType>::apply
(
    level& l,
    const real* f,
    real* G,
    real* nu
) const
{
    const VelocityGrid<real>& grid = this->owner().velocityGrid();
    grid.scatter(f, l.ws->cube());

    l.op->evaluate(*l.ws, Gc_.data(), nuc_.data());

    grid.gather(Gc_.cdata(), G);
    grid.gather(nuc_.cdata(), nu);
    ++l.n;
}


template<class CloudType>
void Foam::HardSphere<CloudType>::fillNegative(const label N, real* G) const
{
    // Ripples of a spectral gain are positive and negative in turn. In a tail
    // that is nearly empty the positive half alone would be a source of fast
    // molecules, so what is cut off is taken from the neighbours: blocks as wide
    // as the shortest wave keep their sum.
    const VelocityGrid<real>& grid = this->owner().velocityGrid();
    const label Nv = grid.nodes(), n = grid.size();
    const label width = max(label(4), label(std::ceil(2.0*Nv/N)));

    if (blockWidth_ != width)
    {
        blockWidth_ = width;
        block_.setSize(n);
        const label m = (Nv + width - 1)/width;
        const scalar h = grid.spacing();
        const vector O(grid.centre());
        for (label k = 0; k < n; ++k)
        {
            const vector c(grid.c(k) - O);
            label id = 0;
            for (direction d = 0; d < 3; ++d)
            {
                const label i = label((c[d] + grid.halfWidth())/h);
                id = id*m + i/width;
            }
            block_[k] = id;
        }
        up_.setSize(m*m*m);
        down_.setSize(m*m*m);
    }
    up_ = 0;
    down_ = 0;
    for (label k = 0; k < n; ++k)
    {
        if (G[k] > 0) up_[block_[k]] += G[k]; else down_[block_[k]] -= G[k];
    }
    forAll(up_, i)
    {
        up_[i] = up_[i] > down_[i] ? 1 - down_[i]/up_[i] : 0;
    }
    for (label k = 0; k < n; ++k)
    {
        G[k] = G[k] > 0 ? G[k]*up_[block_[k]] : 0;
    }
}


template<class CloudType>
Foam::scalar Foam::HardSphere<CloudType>::amplitude(const real* f) const
{
    // Least-squares fit in the core
    if (!beam_) return 0;
    scalar s = 0;
    forAll(core_, i) s += scalar(f[core_[i]])*M0_[core_[i]];
    return max(s/coreNorm_, scalar(0));
}


template<class CloudType>
Foam::scalar Foam::HardSphere<CloudType>::noise
(
    const real* __restrict__ f,
    const gasState& s,
    const real* __restrict__ G,
    const real* __restrict__ nu
) const
{
    const VelocityGrid<real>& grid = this->owner().velocityGrid();
    const label n = grid.size();
    const scalar* __restrict__ x = grid.cx().cdata();
    const scalar* __restrict__ y = grid.cy().cdata();
    const scalar* __restrict__ z = grid.cz().cdata();
    const scalar e = 1/(2*s.theta);
    const scalar ux = s.U.x(), uy = s.U.y(), uz = s.U.z();

    // Counted with the energy: ripples far out in an empty tail are small in
    // number and still carry heat
    scalar below = 0, loss = 0;
    #pragma omp simd reduction(+:below,loss)
    for (label k = 0; k < n; ++k)
    {
        const scalar t = 1 + e*(sqr(x[k]-ux) + sqr(y[k]-uy) + sqr(z[k]-uz));
        below += G[k] < 0 ? -t*G[k] : scalar(0);
        loss += scalar(nu[k])*scalar(f[k]);
    }
    scalar d[5];
    return max(below/max(loss, VSMALL), this->invariantDefect(f, s, G, nu, d));
}


template<class CloudType>
void Foam::HardSphere<CloudType>::shakhovForm
(
    const gasState& s,
    const real* __restrict__ M,
    const vector& q,
    real* __restrict__ G,
    const scalar keep,
    const scalar share
) const
{
    const VelocityGrid<real>& grid = this->owner().velocityGrid();
    const label n = grid.size();
    const real* __restrict__ x = grid.rx().cdata();
    const real* __restrict__ y = grid.ry().cdata();
    const real* __restrict__ z = grid.rz().cdata();
    const real ux = s.U.x(), uy = s.U.y(), uz = s.U.z();

    const scalar p = s.rho*s.theta;
    const scalar g = 1/(15*p*s.theta);          // (1 - Pr)/5
    const real v = share*p/this->mu(s.theta), r = 1/s.theta, old = keep;
    const real qx = g*q.x(), qy = g*q.y(), qz = g*q.z();

    // G may not have been set yet, and zero times anything is not always zero
    if (keep == 0) std::fill(G, G + n, real(0));

    #pragma omp simd
    for (label k = 0; k < n; ++k)
    {
        const real a = x[k] - ux, b = y[k] - uy, c = z[k] - uz;
        const real t = (qx*a + qy*b + qz*c)*(r*(a*a + b*b + c*c) - 5);
        G[k] = old*G[k] + v*M[k]*(1 + (t > -1 ? t : -1));
    }
}


template<class CloudType>
bool Foam::HardSphere<CloudType>::findBeam
(
    const real* __restrict__ f,
    const gasState& s,
    const scalar limit,
    beam& b,
    const bool had
) const
{
    const VelocityGrid<real>& grid = this->owner().velocityGrid();
    const scalarField& x = grid.cx();
    const scalarField& y = grid.cy();
    const scalarField& z = grid.cz();
    const label n = grid.size();
    const scalar h = grid.spacing();

    label top = 0;
    for (label k = 1; k < n; ++k) if (f[k] > f[top]) top = k;
    const vector C(grid.c(top));

    near_.clear();
    const scalar reach = sqr(6*h);
    for (label k = 0; k < n; ++k)
    {
        if (sqr(x[k] - C.x()) + sqr(y[k] - C.y()) + sqr(z[k] - C.z()) < reach)
        {
            near_.append(k);
        }
    }

    // Neighbours of the top. In an even direction the node next to the plane of
    // symmetry has itself as neighbour.
    scalar side[3][2] = {{0, 0}, {0, 0}, {0, 0}};
    for (direction d = 0; d < 3; ++d)
    {
        if (grid.even(d) && C[d] < 0.75*h) side[d][0] = f[top];
    }
    for (const label k : near_)
    {
        const vector e(grid.c(k) - C);
        if (mag(mag(e) - h) > 0.01*h) continue;
        for (direction d = 0; d < 3; ++d)
        {
            if (mag(e[d]) > 0.99*h) side[d][e[d] > 0] = f[k];
        }
    }

    // Width from the second differences of log f at the top, above the level
    // around the peak: exact for a Maxwellian, however narrow, and blind to a
    // halo. The beam is what stands out of the level within 4.2 widths.
    scalar level = 0, R = 0;
    vector U(C);
    for (direction d = 0; d < 3; ++d) if (grid.even(d)) U[d] = 0;

    for (label it = 0; it < 4; ++it)
    {
        const scalar t = f[top] - level;
        if (!(t > 0)) return false;
        const scalar least = std::log(1e-6*t);
        scalar curvature = 0;
        for (direction d = 0; d < 3; ++d)
        {
            for (const scalar v : side[d])
            {
                curvature +=
                    std::log(t)
                  - (v > level ? max(std::log(v - level), least) : least);
            }
        }
        if (!(curvature > 0)) return false;
        const scalar width = h*Foam::sqrt(3/curvature);
        if (h < limit*width) return false;
        R = min(max(4.2*width, 2.2*h), 4.5*h);

        scalar shell = 0;
        label m = 0;
        for (const label k : near_)
        {
            const scalar d = mag(grid.c(k) - U);
            if (d > R && d <= R + h) { shell += f[k]; ++m; }
        }
        level = m ? max(shell/m, scalar(0)) : 0;

        scalar m0 = 0, e = 0;
        vector m1(Zero);
        b.k.clear();
        b.f.clear();
        for (const label k : near_)
        {
            const vector c(grid.c(k));
            const scalar g = f[k] - level;
            if (g > 0 && mag(c - U) <= R)
            {
                m0 += g; m1 += g*c; e += g*magSqr(c);
                b.k.append(k);
                b.f.append(g);
            }
        }
        if (!(m0 > 0)) return false;
        U = m1/m0;
        for (direction d = 0; d < 3; ++d) if (grid.even(d)) U[d] = 0;
        b.U = U;
        b.theta = (e/m0 - magSqr(U))/3;
        b.rho = grid.w()*m0;
    }

    return
        b.theta > 0 && f[top] > (had ? 2 : 2.5)*level
     && b.rho > (had ? 2e-3 : 3e-3)*s.rho;
}


template<class CloudType>
bool Foam::HardSphere<CloudType>::exactMoments
(
    level& l,
    const real* __restrict__ r,
    const real* __restrict__ nu,
    const beam* b,
    const real* __restrict__ out,
    real* __restrict__ G
) const
{
    const VelocityGrid<real>& grid = this->owner().velocityGrid();
    const label n = grid.size();
    const scalar* __restrict__ x = grid.cx().cdata();
    const scalar* __restrict__ y = grid.cy().cdata();
    const scalar* __restrict__ z = grid.cz().cdata();

    // Frame and unit of velocity: those of the molecules that collide
    scalar m0 = 0, m1 = 0, m2 = 0, m3 = 0, m4 = 0;
    #pragma omp simd reduction(+:m0,m1,m2,m3,m4)
    for (label k = 0; k < n; ++k)
    {
        const scalar g = out[k];
        m0 += g; m1 += g*x[k]; m2 += g*y[k]; m3 += g*z[k];
        m4 += g*(sqr(x[k]) + sqr(y[k]) + sqr(z[k]));
    }
    if (!(m0 > 0)) return false;
    vector U(m1/m0, m2/m0, m3/m0);
    label images = 1;
    for (direction d = 0; d < 3; ++d) if (grid.even(d)) { U[d] = 0; images *= 2; }
    const scalar theta = (m4/m0 - magSqr(U))/3;
    if (!(theta > 0)) return false;
    const scalar unit = std::sqrt(theta), u1 = 1/unit;

    // What collisions of r with itself do to the sums of a_i a_j, a_i |a|^2 and
    // |a|^4. A pair with the relative velocity g and the mean velocity V leaves
    // its stress - g_i g_j/2 and its heat flux behind, apart from the isotropic
    // part, and changes the last sum by 2 (g^2 V^2/3 - (g.V)^2).
    scalar xx = 0, yy = 0, zz = 0, xy = 0, xz = 0, yz = 0, qx = 0, qy = 0, qz = 0;
    scalar four = 0;
    #pragma omp simd reduction(+:xx,yy,zz,xy,xz,yz,qx,qy,qz,four)
    for (label k = 0; k < n; ++k)
    {
        const scalar a = u1*(x[k] - U.x()), c = u1*(y[k] - U.y());
        const scalar e = u1*(z[k] - U.z()), g = scalar(r[k])*nu[k];
        const scalar q = a*a + c*c + e*e;
        xx += g*a*a; yy += g*c*c; zz += g*e*e;
        xy += g*a*c; xz += g*a*e; yz += g*c*e;
        qx += g*a*q; qy += g*c*q; qz += g*e*q;
        four += g*q*q;
    }

    std::vector<double> a[3];
    const label Nv = grid.nodes();
    for (direction d = 0; d < 3; ++d)
    {
        a[d].resize(Nv);
        for (label i = 0; i < Nv; ++i)
        {
            a[d][i] =
                u1*(grid.centre()[d] - grid.halfWidth()
              + (i + 0.5)*grid.spacing() - U[d]);
        }
    }
    double S[6], E[3], C[3], F;
    grid.scatter(r, l.ws->cube());
    l.op->pairSums(*l.ws, a, unit, S, E, C, F);
    const scalar w = 1.0/images;            // stored nodes count for their images

    scalar N[14] = {0};
    xx = -0.5*(xx - w*S[0]); yy = -0.5*(yy - w*S[1]);
    zz = -0.5*(zz - w*S[2]);
    xy = -0.5*(xy - w*S[3]); xz = -0.5*(xz - w*S[4]); yz = -0.5*(yz - w*S[5]);
    qx = 0.5*(w*(E[0] + C[0]/3) - qx);
    qy = 0.5*(w*(E[1] + C[1]/3) - qy);
    qz = 0.5*(w*(E[2] + C[2]/3) - qz);
    four = 0.5*(w*F - four);

    // Without the trace: the energy of a pair does not change
    const scalar trace = (xx + yy + zz)/3;
    xx -= trace; yy -= trace;

    // Collisions of r with the beam: 15 points of degree five stand for its
    // Maxwellian
    if (b)
    {
        const typename CloudType::parcelType::constantProperties& cP =
            this->owner().constProps(0);
        const scalar sigma =
            cP.sigmaT()/cP.mass()*kernel_*b->rho*std::pow(unit, 1 - 2*soft_);
        const float soft = -soft_;
        const scalar aB = std::sqrt(b->theta)*u1;
        const vector B(u1*(b->U - U));
        const scalar p5 = std::sqrt(5.0), p3 = std::sqrt(5.0/3.0);

        for (label j = 0; j < 15; ++j)
        {
            vector v(Zero);
            scalar W = 0.4;
            if (j > 6)
            {
                const label i = j - 7;
                v = vector(i & 1 ? p3 : -p3, i & 2 ? p3 : -p3, i & 4 ? p3 : -p3);
                W = 0.045;
            }
            else if (j > 0)
            {
                v[(j - 1)/2] = j % 2 ? p5 : -p5;
                W = 0.04;
            }
            W *= sigma;
            v = B + aB*v;
            const scalar vx = v.x(), vy = v.y(), vz = v.z();
            scalar sxx = 0, syy = 0, szz = 0, sxy = 0, sxz = 0, syz = 0;
            scalar tx = 0, ty = 0, tz = 0, t4 = 0;

            #pragma omp simd reduction(+:sxx,syy,szz,sxy,sxz,syz,tx,ty,tz,t4)
            for (label k = 0; k < n; ++k)
            {
                const scalar ax = u1*(x[k] - U.x()), gx = ax - vx;
                const scalar ay = u1*(y[k] - U.y()), gy = ay - vy;
                const scalar az = u1*(z[k] - U.z()), gz = az - vz;
                const scalar g2 = gx*gx + gy*gy + gz*gz;
                const scalar q = scalar(r[k])*std::sqrt(g2)
                   *quickMath::exp(soft*quickMath::ln(float(g2) + 1e-12f));
                const scalar hx = 0.5*(ax + vx), hy = 0.5*(ay + vy);
                const scalar hz = 0.5*(az + vz), s = gx*hx + gy*hy + gz*hz;
                sxx += q*gx*gx; syy += q*gy*gy; szz += q*gz*gz;
                sxy += q*gx*gy; sxz += q*gx*gz; syz += q*gy*gz;
                tx += q*(g2*hx/3 - gx*s);
                ty += q*(g2*hy/3 - gy*s);
                tz += q*(g2*hz/3 - gz*s);
                t4 += 2*q*(g2*(hx*hx + hy*hy + hz*hz)/3 - s*s);
            }
            const scalar t = (sxx + syy + szz)/3;
            xx -= 0.5*W*(sxx - t); yy -= 0.5*W*(syy - t);
            xy -= 0.5*W*sxy; xz -= 0.5*W*sxz; yz -= 0.5*W*syz;
            qx += W*tx; qy += W*ty; qz += W*tz;
            four += W*t4;
        }
    }
    N[5] = xx; N[6] = yy; N[7] = xy; N[8] = xz; N[9] = yz;
    N[10] = 0.5*qx; N[11] = 0.5*qy; N[12] = 0.5*qz;
    N[13] = 0.125*four;

    // The change of each of these pair moments is linear in the
    // deviatoric second moment of the outgoing relative velocity.
    // Apply the same factor to bulk and split-beam contributions.
    for (label i = 5; i < 14; ++i) N[i] *= this->angularTransport();

    // Functions that do not vanish by symmetry
    label use[14], m = 0;
    static const bool odd[14][3] =
    {
        {0,0,0}, {1,0,0}, {0,1,0}, {0,0,1}, {0,0,0}, {0,0,0}, {0,0,0},
        {1,1,0}, {1,0,1}, {0,1,1}, {1,0,0}, {0,1,0}, {0,0,1}, {0,0,0}
    };
    for (label i = 0; i < 14; ++i)
    {
        bool in = true;
        for (direction d = 0; d < 3; ++d) in = in && !(odd[i][d] && grid.even(d));
        if (in) use[m++] = i;
    }

    const label block = 256;
    scalar phi[14][block], wg[block];
    auto functions = [&](const label k0, const label nk)
    {
        #pragma omp simd
        for (label i = 0; i < nk; ++i)
        {
            const scalar ax = u1*(x[k0+i] - U.x()), ay = u1*(y[k0+i] - U.y());
            const scalar az = u1*(z[k0+i] - U.z());
            const scalar q = ax*ax + ay*ay + az*az, h = 0.5*q - 2.5;
            phi[0][i] = 1;
            phi[1][i] = ax; phi[2][i] = ay; phi[3][i] = az;
            phi[4][i] = 0.5*q - 1.5;
            phi[5][i] = ax*ax - q/3; phi[6][i] = ay*ay - q/3;
            phi[7][i] = ax*ay; phi[8][i] = ax*az; phi[9][i] = ay*az;
            phi[10][i] = ax*h; phi[11][i] = ay*h; phi[12][i] = az*h;
            phi[13][i] = 0.125*q*q - 1.25*q + 1.875;
        }
    };

    // The transforms leave their rounding at all nodes alike, and in the tail it
    // counts most, above all in the fourth moment. A defect of that size stays:
    // the bulk of the gas would have to make it good, with new noise each time.
    const scalar rounding = sizeof(real) < 8 ? 1e-5 : 1e-12;

    for (label pass = 0; pass < 8; ++pass)
    {
        scalar A[14][15] = {{0}};
        for (label k0 = 0; k0 < n; k0 += block)
        {
            const label nk = min(block, n - k0);
            functions(k0, nk);
            for (label i = 0; i < m; ++i)
            {
                const scalar* __restrict__ p = phi[use[i]];
                scalar d = 0;
                #pragma omp simd reduction(+:d)
                for (label q = 0; q < nk; ++q)
                {
                    wg[q] = scalar(G[k0+q])*p[q];
                    d += wg[q] - scalar(out[k0+q])*p[q];
                }
                A[i][m] += d;
                for (label j = i; j < m; ++j)
                {
                    const scalar* __restrict__ c = phi[use[j]];
                    scalar t = 0;
                    #pragma omp simd reduction(+:t)
                    for (label q = 0; q < nk; ++q) t += wg[q]*c[q];
                    A[i][j] += t;
                }
            }
        }
        scalar big = 0;
        for (label i = 0; i < m; ++i)
        {
            A[i][m] -= N[use[i]];
            if (!pass)
            {
                const scalar q = (use[i] == 13 ? 10 : 1)*rounding*m0;
                const scalar rest = A[i][m]/(1 + sqr(A[i][m]/q));
                N[use[i]] += rest;
                A[i][m] -= rest;
            }
            big = max(big, mag(A[i][m]));
            for (label j = 0; j < i; ++j) A[i][j] = A[j][i];
        }
        if (big < 1e-2*rounding*m0) return true;

        // Gauss elimination; the matrix is symmetric and positive
        for (label i = 0; i < m; ++i)
        {
            if (!(A[i][i] > 1e-10*m0)) return pass > 0;
            for (label q = i + 1; q < m; ++q)
            {
                const scalar t = A[q][i]/A[i][i];
                for (label j = i; j <= m; ++j) A[q][j] -= t*A[i][j];
            }
        }
        scalar L[14] = {0};
        for (label i = m - 1; i >= 0; --i)
        {
            scalar t = A[i][m];
            for (label j = i + 1; j < m; ++j) t -= A[i][j]*L[j];
            L[i] = t/A[i][i];
        }

        for (label k0 = 0; k0 < n; k0 += block)
        {
            const label nk = min(block, n - k0);
            functions(k0, nk);
            for (label q = 0; q < nk; ++q) wg[q] = 1;
            for (label i = 0; i < m; ++i)
            {
                const scalar* __restrict__ p = phi[use[i]];
                const scalar t = L[i];
                #pragma omp simd
                for (label q = 0; q < nk; ++q) wg[q] -= t*p[q];
            }
            #pragma omp simd
            for (label q = 0; q < nk; ++q)
            {
                G[k0+q] *= wg[q] > 0 ? wg[q] : 0;
            }
        }
    }
    return true;
}


template<class CloudType>
void Foam::HardSphere<CloudType>::addBeamGain
(
    const real* __restrict__ r,
    const beam& b,
    real* __restrict__ G
) const
{
    const VelocityGrid<real>& grid = this->owner().velocityGrid();
    const typename CloudType::parcelType::constantProperties& cP =
        this->owner().constProps(0);
    const label n = grid.size(), Nv = grid.nodes();
    const scalar h = grid.spacing(), aB = std::sqrt(2*b.theta);
    const scalar reach = grid.radius()/h + 1;
    const label stride[3] = {Nv*Nv, Nv, 1};
    const vector O(grid.centre());
    const scalar mid = grid.halfWidth()/h - 0.5;    // index of the centre
    // (g^2)^(-soft_) with g^2 in units of h^2, thermal motion of the beam added
    const scalar C =
        2*cP.sigmaT()/cP.mass()*kernel_*b.rho/M_PI*h*h*std::pow(h, -2*soft_);
    const float soft = -soft_;
    const scalar warm = 3*b.theta/(h*h) + 1e-6;
    std::vector<float> buffer(2*Nv + 32);
    float* __restrict__ weight = buffer.data();
    float* __restrict__ few = weight + Nv + 16;

    for (label k = 0; k < n; ++k)
    {
        const vector c(grid.c(k)), e(c - b.U);
        const scalar p = mag(e);

        // Mean of 1/|c - u| over the molecules u of the beam
        const scalar t = p/aB;
        const scalar mean =
            t > 3 ? 1/p : t > 1e-3 ? std::erf(t)/p : 2/(std::sqrt(M_PI)*aB);

        // The normal of the plane, and the axis closest to it: along that the
        // values are interpolated, the sums over the other two hit the nodes
        const vector m(p > 1e-3*h ? vector(e/p) : vector(1, 0, 0));
        label d = 0;
        if (mag(m.y()) > mag(m[d])) d = 1;
        if (mag(m.z()) > mag(m[d])) d = 2;
        const label d1 = d == 0 ? 1 : 0, d2 = d == 2 ? 1 : 2;
        const scalar s1 = -m[d1]/m[d], s2 = -m[d2]/m[d];

        // Indices relative to the centre of the ball
        const scalar i0 = (c[d] - O[d])/h;
        const scalar i1 = (c[d1] - O[d1])/h, i2 = (c[d2] - O[d2])/h;
        const label S = stride[d], S1 = stride[d1], S2 = stride[d2];
        const scalar A = 1 + s2*s2;

        scalar sum = 0;
        const label a1 = label(mid + reach);
        for (label a = max(label(mid - reach) + 1, label(0)); a <= a1; ++a)
        {
            const scalar u = a - mid;
            if (a >= Nv) break;
            const scalar v0 = i0 + s1*(u - i1) - s2*i2;     // at i2 = 0
            const scalar D = sqr(v0*s2) - A*(u*u + v0*v0 - reach*reach);
            if (D <= 0) continue;
            const scalar q = std::sqrt(D);
            const label b0 = max(label(std::ceil(mid + (-v0*s2 - q)/A)), label(0));
            const label b1 = min(label(std::floor(mid + (-v0*s2 + q)/A)), Nv - 1);
            const float t0 = v0 - s2*mid + mid, ts = s2;
            const real* __restrict__ row = r + a*S1;
            float part = 0;
            if (soft_ > 0 || this->scatteringAlpha() != 1)
            {
                // Weight (g^2)^(-soft_) of the nodes, g^2 = A + B (j - jm)^2
                // along the row; from every fourth node where it is smooth
                const label nj = b1 - b0 + 1;
                const scalar B = 1 + s2*s2;
                const scalar jm = (mid + i2 + s2*(mid + i0 - t0))/B;
                const scalar A =
                    sqr(u - i1) + sqr(p/h) + warm
                  + sqr(jm - mid - i2) + sqr(t0 + s2*jm - mid - i0);
                const float fa = A, fb = B, x0 = b0 - jm;
                if (A < 48)
                {
                    #pragma omp simd
                    for (label i = 0; i < nj; ++i)
                    {
                        const float x = x0 + i;
                        weight[i] =
                            quickMath::exp(soft*quickMath::ln(fa + fb*x*x));
                    }
                }
                else
                {
                    const label m = (nj + 7)/8;
                    #pragma omp simd
                    for (label i = 0; i <= 2*m; ++i)
                    {
                        const float x = x0 + 4*i;
                        few[i] =
                            quickMath::exp(soft*quickMath::ln(fa + fb*x*x));
                    }
                    for (label q = 0; q < m; ++q)
                    {
                        const float w0 = few[2*q], d0 = few[2*q + 1] - w0;
                        const float e0 =
                            0.5f*(few[2*q + 2] - 2*few[2*q + 1] + w0);
                        #pragma omp simd
                        for (label i = 0; i < 8; ++i)
                        {
                            const float t = 0.25f*i;
                            weight[8*q + i] = w0 + t*(d0 + (t - 1)*e0);
                        }
                    }
                }
                // Both orderings of the cold beam and the smooth gas
                // contribute to the same outgoing molecule. Symmetrise
                // over the two orthogonal Carleman legs before summing.
                const scalar alpha = this->scatteringAlpha();
                if (alpha != 1)
                {
                    const scalar e2 = sqr(p/h) + warm;
                    for (label i = 0; i < nj; ++i)
                    {
                        const scalar z = min(scalar(1), e2/(A + B*sqr(x0 + i)));
                        weight[i] *= 0.5*alpha*
                            (std::pow(z, alpha - 1) + std::pow(1 - z, alpha - 1));
                    }
                }
                #pragma omp simd reduction(+:part)
                for (label i = 0; i < nj; ++i)
                {
                    const label j = b0 + i;
                    const float w = t0 + ts*j;
                    const label g = label(w);
                    const float f1 = w - g;
                    const real* __restrict__ cell = row + j*S2 + g*S;
                    part += weight[i]
                       *((1 - f1)*float(cell[0]) + f1*float(cell[S]));
                }
                sum += part;
                continue;
            }
            #pragma omp simd reduction(+:part)
            for (label j = b0; j <= b1; ++j)
            {
                const float w = t0 + ts*j;
                const label g = label(w);
                const float f1 = w - g;
                const real* __restrict__ cell = row + j*S2 + g*S;
                part += (1 - f1)*float(cell[0]) + f1*float(cell[S]);
            }
            sum += part;
        }
        G[k] += C*mean/mag(m[d])*sum;
    }
}


template<class CloudType>
void Foam::HardSphere<CloudType>::beamGainLoss
(
    const real* __restrict__ f,
    const gasState& s,
    const beam& b,
    real* __restrict__ G,
    real* __restrict__ nu
) const
{
    const VelocityGrid<real>& grid = this->owner().velocityGrid();
    const label n = grid.size();
    const scalar* __restrict__ x = grid.cx().cdata();
    const scalar* __restrict__ y = grid.cy().cdata();
    const scalar* __restrict__ z = grid.cz().cdata();

    // f = B + r
    real* __restrict__ r = r_.data();
    real* __restrict__ nuP = nuM_.data();
    std::copy(f, f + n, r);
    forAll(b.k, j) r[b.k[j]] = f[b.k[j]] - b.f[j];

    // Collisions of r with itself: modes that are fine enough for r
    const scalar rest = max(s.rho - b.rho, 1e-6*s.rho);
    const vector Ur((s.rho*s.U - b.rho*b.U)/rest);
    const scalar thetaR =
    (
        s.rho*(magSqr(s.U)/3 + s.theta) - b.rho*(magSqr(b.U)/3 + b.theta)
    )/rest - magSqr(Ur)/3;
    const scalar h = modeSpacing_*Foam::sqrt(max(thetaR, b.theta));
    label i = modes_.size() - 1;
    while (i > 0 && modes_[i - 1]*h >= 2*grid.halfWidth()) --i;

    // One step less than last time is not worth the change
    if (i < modes_.size() - 1 && modes_[i + 1] == beamModes_) ++i;
    level& l = operatorFor(modes_[i]);
    lastModes_ = -modes_[i];
    apply(l, r, G, nu);

    fillNegative(modes_[i], G);

    #pragma omp simd
    for (label k = 0; k < n; ++k) nu[k] = nu[k] > 0 ? nu[k] : 0;

    // Collisions of r with the beam
    grid.scatter(r, l.ws->cube());
    addBeamGain(l.ws->cube(), b, G);
    frequencyWith(b, nuP);

    if (exact_)
    {
        real* __restrict__ out = out_.data();
        #pragma omp simd
        for (label k = 0; k < n; ++k) out[k] = nu[k]*f[k] + nuP[k]*r[k];
        exactMoments(l, r, nu, &b, out, G);
    }

    const scalar w = grid.w(), sb = 1/std::sqrt(s.theta);
    const scalar ux = s.U.x(), uy = s.U.y(), uz = s.U.z();

    // Mass, momentum and energy of the scattered molecules are those of the
    // colliding ones. A factor that would be negative is set to zero, and the
    // rest is corrected again.
    for (label pass = 0; pass < 6; ++pass)
    {
        scalar d0 = 0, d1 = 0, d2 = 0, d3 = 0, d4 = 0, gross = 0;
        #pragma omp simd reduction(+:d0,d1,d2,d3,d4,gross)
        for (label k = 0; k < n; ++k)
        {
            const scalar out =
                scalar(nu[k])*scalar(f[k]) + scalar(nuP[k])*scalar(r[k]);
            const scalar g = scalar(G[k]) - out;
            const scalar a = sb*(x[k]-ux), e = sb*(y[k]-uy), c = sb*(z[k]-uz);
            gross += out;
            d0 += g; d1 += g*a; d2 += g*e; d3 += g*c;
            d4 += g*(0.5*(a*a + e*e + c*c) - 1.5);
        }
        scalar d[5] = {w*d0, w*d1, w*d2, w*d3, w*d4}, L[5], big = 0;
        for (label e = 0; e < 3; ++e) if (grid.even(e)) d[e + 1] = 0;
        for (const scalar q : d) big = max(big, mag(q));
        if (big < 1e-5*w*gross || !this->solveWeights(G, s, d, L)) break;

        #pragma omp simd
        for (label k = 0; k < n; ++k)
        {
            const scalar a = sb*(x[k]-ux), e = sb*(y[k]-uy), c = sb*(z[k]-uz);
            const scalar p =
                1 - L[0] - L[1]*a - L[2]*e - L[3]*c
              - L[4]*(0.5*(a*a + e*e + c*c) - 1.5);
            G[k] *= p > 0 ? p : 0;
        }
    }

    // Collisions inside the beam
    gasState sB;
    sB.rho = b.rho;
    sB.U = b.U;
    sB.theta = b.theta;
    real* __restrict__ MB = M_.data();
    grid.maxwellian(sB, MB);
    shakhovForm(sB, MB, beamHeatFlux(b, MB), G, 1);

    totalFrequency(f, b, nuP, nu);
}


template<class CloudType>
void Foam::HardSphere<CloudType>::setMeanPower()
{
    // <|v - u|^a> = Gamma(3/2 + a/2)/Gamma(3/2) 1F1(-a/2; 3/2; -t^2), and
    // 1F1(-a/2; 3/2; -x) = exp(-x) 1F1(3/2 + a/2; 3/2; x) with positive terms
    const scalar a = 1 - 2*soft_;
    const scalar c = std::tgamma(1.5 + 0.5*a)/std::tgamma(1.5);
    meanPower_.setSize(label(8/speedStep) + 2);
    forAll(meanPower_, i)
    {
        const scalar x = sqr(i*speedStep);
        scalar term = 1, sum = 1;
        for (label k = 0; k < 400 && term > 1e-12*sum; ++k)
        {
            term *= (1.5 + 0.5*a + k)*x/((1.5 + k)*(k + 1));
            sum += term;
        }
        meanPower_[i] = c*std::exp(-x)*sum;
    }
}


template<class CloudType>
void Foam::HardSphere<CloudType>::frequencyWith
(
    const beam& b,
    real* __restrict__ nu
) const
{
    const VelocityGrid<real>& grid = this->owner().velocityGrid();
    const label n = grid.size();
    const scalar* __restrict__ x = grid.cx().cdata();
    const scalar* __restrict__ y = grid.cy().cdata();
    const scalar* __restrict__ z = grid.cz().cdata();
    const scalar bx = b.U.x(), by = b.U.y(), bz = b.U.z();
    const scalar e2 = 1/(2*b.theta);
    const scalar c =
        b.rho*this->owner().constProps(0).sigmaT()
       /this->owner().constProps(0).mass()*std::sqrt(2*b.theta/M_PI);
    const scalar rootPi = std::sqrt(M_PI);

    if (soft_ > 0)
    {
        const scalar a = 1 - 2*soft_;
        const scalar cv =
            b.rho*this->owner().constProps(0).sigmaT()*kernel_
           /this->owner().constProps(0).mass()*std::pow(2*b.theta, 0.5*a);
        const label last = meanPower_.size() - 2;
        for (label k = 0; k < n; ++k)
        {
            const scalar t = std::sqrt
            (
                e2*(sqr(x[k] - bx) + sqr(y[k] - by) + sqr(z[k] - bz))
            );
            const scalar u = t/speedStep;
            const label i = u;
            nu[k] =
                i > last ? cv*std::pow(t, a)*(1 + a*(a + 1)/(4*t*t))
              : cv*(meanPower_[i] + (u - i)*(meanPower_[i + 1] - meanPower_[i]));
        }
        return;
    }

    // Mean relative speed of a Maxwellian and a molecule of speed t
    for (label k = 0; k < n; ++k)
    {
        const scalar t2 = e2*
        (
            sqr(x[k] - bx) + sqr(y[k] - by) + sqr(z[k] - bz)
        );
        const scalar t = std::sqrt(t2);
        nu[k] =
            t < 1e-3 ? 2*c
          : t > 6 ? c*rootPi*(t + 0.5/t)
          : c*(std::exp(-t2) + rootPi*(t + 0.5/t)*std::erf(t));
    }
}


template<class CloudType>
void Foam::HardSphere<CloudType>::totalFrequency
(
    const real* __restrict__ f,
    const beam& b,
    const real* __restrict__ nuB,
    real* __restrict__ nu
) const
{
    // Molecules of the beam meet each other at the rate of the Shakhov form
    const real v = b.rho*b.theta/this->mu(b.theta);
    const label n = this->owner().velocityGrid().size();

    #pragma omp simd
    for (label k = 0; k < n; ++k) nu[k] += nuB[k];
    forAll(b.k, j)
    {
        const label k = b.k[j];
        nu[k] += b.f[j]/f[k]*(v - nuB[k]);
    }
}


template<class CloudType>
void Foam::HardSphere<CloudType>::coldGainLoss
(
    const real* __restrict__ f,
    const gasState& s,
    const beam& b,
    real* __restrict__ G,
    real* __restrict__ nu,
    const bool relaxed
) const
{
    const VelocityGrid<real>& grid = this->owner().velocityGrid();

    // Spread of the other molecules about the beam. Below 1.7 spacings the cell
    // holds nothing but cold gas close to equilibrium, which the nodes do not
    // resolve: the Shakhov form is then the better one.
    const scalar rest = max(s.rho - b.rho, scalar(0));
    const scalar spread =
        s.rho*(s.theta + magSqr(s.U - b.U)/3) - b.rho*b.theta;

    if
    (
        rest < (relaxed ? 2e-4 : 1e-4)*s.rho
     || spread < rest*sqr((relaxed ? 2 : 1.7)*grid.spacing())
    )
    {
        real* __restrict__ M = M_.data();
        grid.maxwellian(s, M);
        shakhovForm(s, M, grid.heatFlux(f, s) - grid.heatFlux(M, s), G);
        std::fill
        (
            nu, nu + grid.size(), real(s.rho*s.theta/this->mu(s.theta))
        );
        lastModes_ = 0;
    }
    else
    {
        beamGainLoss(f, s, b, G, nu);
    }
}


template<class CloudType>
void Foam::HardSphere<CloudType>::gainLoss
(
    const real* __restrict__ f,
    const gasState& s,
    real* __restrict__ G,
    real* __restrict__ nu
) const
{
    const VelocityGrid<real>& grid = this->owner().velocityGrid();
    const label n = grid.size();
    real* __restrict__ M = M_.data();
    lastModes_ = 0;
    lastNoise_ = 0;
    const label begin = begin_, last = previous_;
    const way before = before_;
    const bool direct = before == way::finest;
    begin_ = previous_ = 0;
    before_ = way::unknown;
    beamModes_ = before == way::beam ? begin : 0;
    const bool split = split_;
    split_ = false;

    if (!direct && eqTol_ > 0)
    {
        // Close to equilibrium the Shakhov form is as good as the full one:
        // the difference is below eqTol nu f
        grid.maxwellian(s, M);
        scalar d = 0;
        #pragma omp simd reduction(+:d)
        for (label k = 0; k < n; ++k) d += std::abs(f[k] - M[k]);

        if (grid.w()*d < (before == way::relaxation ? 1.5 : 1)*eqTol_*s.rho)
        {
            shakhovForm(s, M, grid.heatFlux(f, s) - grid.heatFlux(M, s), G);
            std::fill(nu, nu + n, real(s.rho*s.theta/this->mu(s.theta)));
            return;
        }
    }

    // A cell that had a beam keeps it a little longer
    const bool had = before == way::beam || split;
    const scalar limit = split ? 0.4 : (had ? 0.9 : 1)*beamLimit_;
    if (!direct && beamLimit_ > 0 && findBeam(f, s, limit, peak_, had))
    {
        coldGainLoss(f, s, peak_, G, nu, before == way::relaxation);
        return;
    }

    // Thermal energy of the molecules that do not belong to the free stream,
    // and the spacing of the modes that they need
    const scalar a = amplitude(f), rest = s.rho - a;
    scalar h = modeSpacing_*Foam::sqrt(s.theta);
    if (a > 0.02*s.rho)
    {
        const scalar hb = 1.1*Foam::sqrt(b_.theta);
        h = hb;
        if (rest > 0.02*s.rho)
        {
            const vector U((s.rho*s.U - a*b_.U)/rest);
            const scalar theta =
            (
                s.rho*(magSqr(s.U)/3 + s.theta)
              - a*(magSqr(b_.U)/3 + b_.theta)
            )/rest - magSqr(U)/3;
            h = min(hb, modeSpacing_*Foam::sqrt(max(theta, b_.theta)));
        }
    }

    // The number of the last evaluation stays unless the gas has become clearly
    // warmer or colder; a cell on the edge would change it every time
    const scalar width = 2*grid.halfWidth();
    label i = modes_.size() - 1;
    while (!direct && i > 0 && modes_[i - 1]*h >= width) --i;
    if (before == way::full)
    {
        while (i > 0 && modes_[i] > last && modes_[i - 1]*1.1*h >= width) --i;
        while
        (
            i < modes_.size() - 1
         && (modes_[i] < begin || (modes_[i] < last && modes_[i]*h < 1.1*width))
        ) ++i;
    }

    for (;; ++i)
    {
        level& l = operatorFor(modes_[i]);
        apply(l, f, G, nu);

        if (a > 0)
        {
            const real a2 = a*a;
            const real* __restrict__ D = l.D0.cdata();
            #pragma omp simd
            for (label k = 0; k < n; ++k) G[k] -= a2*D[k];
        }

        lastNoise_ = noise(f, s, G, nu);
        const scalar most = (modes_[i] < last ? 0.5 : 1)*defectTol_;
        if (i == modes_.size() - 1 || lastNoise_ < most) break;
    }

    lastModes_ = modes_[i];

    // Too few modes: less what they give for the Maxwellian, which should be
    // zero. Not with molecules of the free stream, which have the same done to
    // them above; in between a part of it, since a cell on an edge would go to
    // and fro.
    const real part = min(max(1.5 - 10*a/s.rho, scalar(0)), scalar(1));
    if (modes_[i]*h < 2*grid.halfWidth() && part > 0)
    {
        // Q(f) - Q(M) = [G - GM + nuM M] - nu f
        real* __restrict__ GM = GM_.data();
        real* __restrict__ nM = nuM_.data();

        grid.maxwellian(s, M);
        apply(operatorFor(modes_[i]), M, GM, nM);

        #pragma omp simd
        for (label k = 0; k < n; ++k) G[k] += part*(nM[k]*M[k] - GM[k]);
    }

    // The operator itself tells whether the gas is too cold for its modes. A
    // cell keeps its way unless the answer is clear.
    const scalar cold = (before == way::full ? 14 : had ? 7 : 10)*defectTol_;
    if
    (
        !direct && beamLimit_ > 0 && noise(f, s, G, nu) > cold
     && findBeam(f, s, 0.4, peak_, had)
    )
    {
        coldGainLoss(f, s, peak_, G, nu, false);
        return;
    }

    fillNegative(modes_[i], G);
    if (exact_)
    {
        real* __restrict__ out = out_.data();
        #pragma omp simd
        for (label k = 0; k < n; ++k) out[k] = nu[k]*f[k];
        exactMoments(operatorFor(modes_[i]), f, nu, nullptr, out, G);
    }
}


template<class CloudType>
bool Foam::HardSphere<CloudType>::frequency
(
    const real* __restrict__ f,
    const gasState& s,
    const label modes,
    real* __restrict__ nu
) const
{
    if (!modes) return false;

    const VelocityGrid<real>& grid = this->owner().velocityGrid();
    const label n = grid.size();
    level& l = operatorFor(mag(modes));

    if (modes < 0)
    {
        if (!findBeam(f, s, 0.4, peak_, true)) return false;
        std::copy(f, f + n, r_.data());
        forAll(peak_.k, j) r_[peak_.k[j]] = f[peak_.k[j]] - peak_.f[j];
    }
    grid.scatter(modes < 0 ? r_.cdata() : f, l.ws->cube());
    l.op->frequency(*l.ws, nuc_.data());
    grid.gather(nuc_.cdata(), nu);

    #pragma omp simd
    for (label k = 0; k < n; ++k) nu[k] = nu[k] > 0 ? nu[k] : 0;

    if (modes < 0)
    {
        frequencyWith(peak_, nuM_.data());
        totalFrequency(f, peak_, nuM_.cdata(), nu);
    }
    return true;
}


template<class CloudType>
Foam::vector Foam::HardSphere<CloudType>::beamHeatFlux
(
    const beam& b,
    const real* MB
) const
{
    const VelocityGrid<real>& grid = this->owner().velocityGrid();
    vector q(Zero);
    forAll(b.k, j)
    {
        const vector C(grid.c(b.k[j]) - b.U);
        q += 0.5*grid.w()*(b.f[j] - MB[b.k[j]])*magSqr(C)*C;
    }
    for (direction e = 0; e < 3; ++e) if (grid.even(e)) q[e] = 0;
    return q;
}


template<class CloudType>
Foam::gasMoments Foam::HardSphere<CloudType>::lost
(
    const real* __restrict__ f,
    const real* __restrict__ nu,
    const label modes
) const
{
    const VelocityGrid<real>& grid = this->owner().velocityGrid();
    const label n = grid.size();
    real* __restrict__ d = r_.data();

    #pragma omp simd
    for (label k = 0; k < n; ++k) d[k] = nu[k]*f[k];
    if (modes < 0)
    {
        const scalar v = peak_.rho*peak_.theta/this->mu(peak_.theta);
        forAll(peak_.k, j) d[peak_.k[j]] -= v*peak_.f[j];
    }
    return grid.moments(d);
}


template<class CloudType>
void Foam::HardSphere<CloudType>::addModelGain
(
    const gasMoments& lost,
    const scalar share,
    real* __restrict__ G
) const
{
    // The scattered molecules have the mass, momentum and energy of the
    // colliding ones. In a gas close to equilibrium they also keep 0.385 of
    // their stress and 0.621 of their heat flux (the numbers follow from the
    // linear hard-sphere operator).
    const gasState& s = lost.s;
    if (!(s.rho > 0) || !(s.theta > 0)) return;

    const VelocityGrid<real>& grid = this->owner().velocityGrid();
    const label n = grid.size();
    const real* __restrict__ x = grid.rx().cdata();
    const real* __restrict__ y = grid.ry().cdata();
    const real* __restrict__ z = grid.rz().cdata();
    const real ux = s.U.x(), uy = s.U.y(), uz = s.U.z();
    const scalar p = s.rho*s.theta;
    const symmTensor S((0.385/(2*p*s.theta))*dev(lost.P));
    const vector Q((0.621/(p*s.theta))*lost.q);
    const real sxx = S.xx(), syy = S.yy(), szz = S.zz();
    const real sxy = 2*S.xy(), sxz = 2*S.xz(), syz = 2*S.yz();
    const real qx = Q.x(), qy = Q.y(), qz = Q.z(), r = 1/(5*s.theta), a = share;

    real* __restrict__ M = M_.data();
    grid.maxwellian(s, M);

    #pragma omp simd
    for (label k = 0; k < n; ++k)
    {
        const real u = x[k] - ux, v = y[k] - uy, w = z[k] - uz;
        const real t =
            sxx*u*u + syy*v*v + szz*w*w + sxy*u*v + sxz*u*w + syz*v*w
          + (qx*u + qy*v + qz*w)*(r*(u*u + v*v + w*w) - 1);
        G[k] += a*M[k]*(1 + (t > -1 ? t : -1));
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class CloudType>
Foam::HardSphere<CloudType>::HardSphere
(
    const dictionary& dict,
    CloudType& cloud,
    const word& type
)
:
    BinaryCollisionModel<CloudType>(dict, cloud, type),
    modeSpacing_
    (
        this->coeffDict().template getOrDefault<scalar>("modeSpacing", 0.65)
    ),
    cutoff_
    (
        this->coeffDict().template getOrDefault<scalar>
        (
            "cutoff", 1.5*cloud.velocityGrid().radius()
        )
    ),
    eqTol_
    (
        this->coeffDict().template getOrDefault<scalar>
        (
            "equilibriumTolerance", 1e-5
        )
    ),
    defectTol_
    (
        this->coeffDict().template getOrDefault<scalar>
        (
            "defectTolerance", 2e-3
        )
    ),
    beamLimit_
    (
        this->coeffDict().template getOrDefault<scalar>("beamLimit", 1.05)
    ),
    exact_
    (
        this->coeffDict().template getOrDefault<Switch>("exactMoments", true)
    ),
    soft_(type == typeName ? 0 : cloud.constProps(0).omega() - 0.5),
    kernel_
    (
        // Bird's diameter d belongs to the temperature Tref
        std::pow(4*cloud.constProps(0).R()*this->Tref(), soft_)
       /std::tgamma(2 - soft_)
    ),
    terms_
    (
        this->coeffDict().template getOrDefault<label>
        (
            "kernelTerms", this->scatteringAlpha() == 1 ? 1 : 12
        )
    ),
    blockWidth_(0),
    lastModes_(0),
    lastNoise_(0),
    begin_(0),
    previous_(0),
    beamModes_(0),
    before_(way::unknown),
    split_(false),
    beam_(false),
    coreNorm_(0)
{
    const VelocityGrid<real>& grid = cloud.velocityGrid();
    const label n = grid.size();

    if (grid.lattice())
    {
        FatalIOErrorInFunction(dict)
            << "HardSphere, the fast spectral method, needs a velocityGrid of "
            << "type ball" << exit(FatalIOError);
    }
    const scalar omega = cloud.constProps(0).omega();
    if (type == typeName && mag(omega - 0.5) > 1e-9)
    {
        FatalIOErrorInFunction(dict)
            << "hard spheres have the viscosity index omega 0.5; the molecule "
            << "has " << omega << ", for which there is VariableHardSphere"
            << exit(FatalIOError);
    }
    if (omega < 0.5 || omega > 1)
    {
        FatalIOErrorInFunction(dict)
            << "the viscosity index omega lies between 0.5, hard spheres, and "
            << "1, Maxwell molecules; the molecule has " << omega
            << exit(FatalIOError);
    }
    if (soft_ > 0) setMeanPower();

    // Sizes with fast transforms, up to the nodes of the velocity grid
    label N = 0;
    if (this->coeffDict().readIfPresent("modes", N))
    {
        modes_ = labelList(1, min(N, grid.nodes()));
    }
    else
    {
        DynamicList<label> m;
        for (const label i : {16, 24, 32, 40, 48, 64, 80, 96, 128, 160, 192, 256})
        {
            if (i < grid.nodes()) m.append(i);
        }
        m.append(grid.nodes());
        modes_ = m;
    }

    Gc_.setSize(grid.cubeSize());
    nuc_.setSize(grid.cubeSize());
    GM_.setSize(n);
    nuM_.setSize(n);
    M_.setSize(n);
    r_.setSize(n);
    out_.setSize(n);

    if (cloud.scales().inflow && cloud.scales().uniform)
    {
        b_ = cloud.scales().freeStream;
        gasState unit(b_);
        unit.rho = 1;
        M0_.setSize(n);
        grid.maxwellian(unit, M0_.data());

        DynamicList<label> core;
        forAll(M0_, k)
        {
            if (magSqr(grid.c(k) - b_.U) < 2*b_.theta)
            {
                core.append(k);
                coreNorm_ += sqr(scalar(M0_[k]));
            }
        }
        core_ = core;
        beam_ = core_.size();
    }

    Info<< "    fast spectral method: modes per direction " << flatOutput(modes_)
        << ", cutoff " << cutoff_ << " m/s, Lebedev or product rule with "
        << label(rule(this->coeffDict()).size())
        << " directions on the half sphere" << endl;
    if (soft_ > 0 || type == "VariableSoftSphere")
    {
        if (type == "VariableSoftSphere")
            Info<< "    variable soft spheres: scatteringAlpha "
                << this->scatteringAlpha() << ", angular transport "
                << this->angularTransport() << ", omega ";
        else Info<< "    variable hard spheres: omega ";
        Info<< omega << ", diameter "
            << cloud.constProps(0).d() << " m at " << this->Tref() << " K, "
            << terms_ << (terms_ > 1 ? " terms" : " term") << " of the kernel"
            << endl;
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class CloudType>
void Foam::HardSphere<CloudType>::expect(const collisionRecord& r) const
{
    before_ = r.finest ? way::finest : wayOf(r);
    split_ = r.switches > 4;
    begin_ = previous_ = mag(r.modes);

    if (r.modes > 0 && r.noise < 0.1*defectTol_)
    {
        label i = 0;
        while (i < modes_.size() - 1 && modes_[i] < r.modes) ++i;
        if (i > 0) begin_ = modes_[i - 1];
    }
}


template<class CloudType>
void Foam::HardSphere<CloudType>::remember
(
    const real* f,
    const gasState& s,
    const real* nu,
    collisionRecord& r
) const
{
    const way old = wayOf(r);
    const label n = r.switches;
    const bool finest = r.finest;
    r = this->last_;
    r.finest = finest;
    r.made = true;
    r.modes = lastModes_;
    r.noise = lastNoise_;
    r.switches = n + (old != way::unknown && wayOf(r) != old);
    if (!r.modes) return;

    r.lost = lost(f, nu, r.modes);
    if (r.modes < 0)
    {
        r.beam.rho = peak_.rho;
        r.beam.U = peak_.U;
        r.beam.theta = peak_.theta;
        this->owner().velocityGrid().maxwellian(r.beam, M_.data());
        r.qBeam = beamHeatFlux(peak_, M_.cdata());
    }
}


template<class CloudType>
bool Foam::HardSphere<CloudType>::matchGain
(
    const gasState& s,
    const real* __restrict__ out,
    real* __restrict__ G
) const
{
    const VelocityGrid<real>& grid = this->owner().velocityGrid();
    const label n = grid.size();
    const scalar* __restrict__ x = grid.cx().cdata();
    const scalar* __restrict__ y = grid.cy().cdata();
    const scalar* __restrict__ z = grid.cz().cdata();
    const scalar w = grid.w(), sb = 1/std::sqrt(s.theta);
    const scalar ux = s.U.x(), uy = s.U.y(), uz = s.U.z();

    #pragma omp simd
    for (label k = 0; k < n; ++k) G[k] = G[k] > 0 ? G[k] : 0;

    // G is multiplied with a polynomial. An amount that is added would have to
    // be cut off again where G is small, and did not converge.
    for (label pass = 0; pass < 12; ++pass)
    {
        scalar d0 = 0, d1 = 0, d2 = 0, d3 = 0, d4 = 0, gross = 0;
        #pragma omp simd reduction(+:d0,d1,d2,d3,d4,gross)
        for (label k = 0; k < n; ++k)
        {
            const scalar g = scalar(G[k]) - scalar(out[k]);
            const scalar a = sb*(x[k]-ux), b = sb*(y[k]-uy), c = sb*(z[k]-uz);
            gross += out[k];
            d0 += g; d1 += g*a; d2 += g*b; d3 += g*c;
            d4 += g*(0.5*(a*a + b*b + c*c) - 1.5);
        }
        scalar d[5] = {w*d0, w*d1, w*d2, w*d3, w*d4}, L[5], big = 0;
        for (label e = 0; e < 3; ++e) if (grid.even(e)) d[e + 1] = 0;
        for (const scalar q : d) big = max(big, mag(q));
        if (!(gross > 0)) return false;
        if (big < 1e-5*w*gross) return true;
        if (!this->solveWeights(G, s, d, L)) return false;

        #pragma omp simd
        for (label k = 0; k < n; ++k)
        {
            const scalar a = sb*(x[k]-ux), b = sb*(y[k]-uy), c = sb*(z[k]-uz);
            const scalar p =
                1 - L[0] - L[1]*a - L[2]*b - L[3]*c
              - L[4]*(0.5*(a*a + b*b + c*c) - 1.5);
            G[k] *= p > 0 ? p : 0;
        }
        if (pass == 11 && big > 1e-2*w*gross) return false;
    }
    return true;
}


template<class CloudType>
bool Foam::HardSphere<CloudType>::follow
(
    const real* __restrict__ f,
    const gasState& s,
    collisionRecord& r,
    real* __restrict__ G,
    real* __restrict__ nu
) const
{
    // The Shakhov form costs next to nothing, and a beam may have gone
    if (!r.modes || !frequency(f, s, r.modes, nu))
    {
        expect(r);
        this->collide(f, s, G, nu);
        remember(f, s, nu, r);
        return true;
    }

    const VelocityGrid<real>& grid = this->owner().velocityGrid();
    const label n = grid.size();
    const scalar* __restrict__ x = grid.cx().cdata();
    const scalar* __restrict__ y = grid.cy().cdata();
    const scalar* __restrict__ z = grid.cz().cdata();
    real* __restrict__ W = GM_.data();
    real* __restrict__ M = M_.data();

    // nu with the correction that the last evaluation has made
    {
        const scalar q = 1/std::sqrt(r.S.theta);
        const scalar ux = r.S.U.x(), uy = r.S.U.y(), uz = r.S.U.z();
        const scalar* L = r.L;
        grid.maxwellian(r.S, W);

        #pragma omp simd
        for (label k = 0; k < n; ++k)
        {
            const scalar a = q*(x[k]-ux), b = q*(y[k]-uy), c = q*(z[k]-uz);
            const scalar e = 0.5*(a*a + b*b + c*c) - 1.5;
            const scalar p = L[0] + L[1]*a + L[2]*b + L[3]*c + L[4]*e;
            const scalar g = f[k] > 0 ? scalar(f[k]) : scalar(0);
            const scalar v = nu[k], m = v + p*W[k]/(g + W[k] + 1e-36);
            nu[k] = m > 0.1*v ? m : 0.1*v;
        }
    }

    // A beam sits on a few nodes. Its own collisions are taken out of the last
    // gain and put back at the end, so that the corrections in between act on
    // the other molecules only
    if (r.modes < 0)
    {
        grid.maxwellian(r.beam, M);
        shakhovForm(r.beam, M, r.qBeam, G, 1, -1);

        #pragma omp simd
        for (label k = 0; k < n; ++k) G[k] = G[k] > 0 ? G[k] : 0;
    }

    // The last gain, and the change of its model since
    const gasMoments now(lost(f, nu, r.modes));
    addModelGain(now, 1, G);
    addModelGain(r.lost, -1, G);
    r.lost = now;

    if (r.modes < 0)
    {
        // r_ holds the molecules that the loss removes
        if (!matchGain(s, r_.cdata(), G))
        {
            expect(r);
            this->collide(f, s, G, nu);
            remember(f, s, nu, r);
            return true;
        }

        r.beam.rho = peak_.rho;
        r.beam.U = peak_.U;
        r.beam.theta = peak_.theta;
        grid.maxwellian(r.beam, M);
        r.qBeam = beamHeatFlux(peak_, M);
        shakhovForm(r.beam, M, r.qBeam, G, 1, 1);
        this->conserve(f, s, G, nu);
        return false;
    }

    #pragma omp simd
    for (label k = 0; k < n; ++k) G[k] = G[k] > 0 ? G[k] : 0;

    // The rest that is missing in mass, momentum and energy. The gain stays
    // positive: what is cut off is made up for in the next pass, and
    // conserve() has the last word.
    const gasState w(this->wide(s));
    const scalar q = 1/std::sqrt(w.theta);
    const scalar ux = s.U.x(), uy = s.U.y(), uz = s.U.z();
    grid.maxwellian(w, W);
    #pragma omp simd
    for (label k = 0; k < n; ++k) W[k] *= nu[k];

    for (label pass = 0; pass < 6; ++pass)
    {
        scalar d[5], L[5];
        if (this->invariantDefect(f, w, G, nu, d) < 1e-6) break;
        if (!this->solveWeights(W, w, d, L)) break;

        #pragma omp simd
        for (label k = 0; k < n; ++k)
        {
            const scalar a = q*(x[k]-ux), b = q*(y[k]-uy), c = q*(z[k]-uz);
            const scalar e = 0.5*(a*a + b*b + c*c) - 1.5;
            const scalar g =
                G[k] - W[k]*(L[0] + L[1]*a + L[2]*b + L[3]*c + L[4]*e);
            G[k] = g > 0 ? g : 0;
        }
    }
    this->conserve(f, s, G, nu);
    return false;
}


template<class CloudType>
Foam::List<Foam::labelPair> Foam::HardSphere<CloudType>::evaluations() const
{
    List<labelPair> e(modes_.size());
    forAll(modes_, i)
    {
        e[i] = labelPair(modes_[i], 0);
        for (level& l : levels_)
        {
            if (l.N == modes_[i]) { e[i].second() = l.n; l.n = 0; }
        }
    }
    return e;
}


// ************************************************************************* //
