/*---------------------------------------------------------------------------*\
  boltzmannFoam: deterministic Boltzmann solver for OpenFOAM
-------------------------------------------------------------------------------
License
    This file is part of boltzmannFoam, which is free software: you can
    redistribute it and/or modify it under the terms of the GNU General Public
    License as published by the Free Software Foundation, either version 3 of
    the License, or (at your option) any later version. It comes without any
    warranty; see <http://www.gnu.org/licenses/>.

Description
    Residual and implicit sweeps of one direction bin, and the exchange
    across processor and cyclic patches. All velocities of a bin travel in one
    message per neighbour.
\*---------------------------------------------------------------------------*/

#include "meshWavePatchDistMethod.H"
#include "syncTools.H"
#include "processorFvPatch.H"
#include "cyclicFvPatch.H"
#include "UIPstream.H"
#include "UOPstream.H"

// * * * * * * * * * * * * * * * Local Functions * * * * * * * * * * * * * * //

namespace Foam
{
    //- Geometry vector in the precision of the phase-space loops
    template<class Real>
    struct faceVector
    {
        Real x, y, z;
        explicit faceVector(const vector& v): x(v.x()), y(v.y()), z(v.z()) {}
    };

    //- Difference between the face value of vanAlbada or vanLeer and that of the
    //  upwind cell, as in residualBin()
    template<class Real>
    struct limitedIncrement
    {
        const bool albada;
        const Real eps2;
        limitedIncrement(const transportScheme s, const Real e)
        :
            albada(s == transportScheme::vanAlbada), eps2(e)
        {}
        static Real bounded(const Real y, const Real f)
        {
            const Real ay = std::abs(y), af = std::abs(f);
            const Real r = 1/((ay > af ? ay : af) + Real(1e-30));
            const Real a = ay*r, b = af*r, a2 = a*a, b2 = b*b;
            return y*b/std::sqrt(std::sqrt(a2*a2 + b2*b2 + Real(1e-20)));
        }
        Real operator()(const Real a, const Real d, const Real f, const Real g) const
        {
            if (albada)
            {
                const Real e2 = eps2*f*f + Real(1e-36), a2 = a*a, d2 = d*d;
                return bounded(g*(a*(d2 + e2) + d*(a2 + e2))/(a2 + d2 + 2*e2), f);
            }
            const Real ad = a*d, s = a + d;
            return bounded(g*2*(ad > 0 ? ad : Real(0))*s/(s*s + Real(1e-36)), f);
        }
    };

    inline void checkCoupled(const fvPatch& p)
    {
        const bool ok =
            isA<processorFvPatch>(p)
         || (
                isA<cyclicFvPatch>(p)
             && refCast<const cyclicFvPatch>(p).cyclicPatch().parallel()
            );
        if (!ok)
        {
            FatalErrorInFunction
                << "coupled patch " << p.name() << " of type " << p.type()
                << " is not supported (processor and translational cyclic are)"
                << exit(FatalError);
        }
    }
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::moveBin
(
    const label b,
    const scalar rDeltaT
)
{
    collideBin(b);
    residualBin
    (
        b,
        scheme_ != transportScheme::upwind
     && (restarted_ || nIter_ >= startUpwind_)
    );
    if (positiveStep_)
    {
        limitIncrements
        (
            b,
            scheme_ != transportScheme::upwind
         && (restarted_ || nIter_ >= startUpwind_),
            rDeltaT
        );
    }
    sweepBin(b, rDeltaT);
}


template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::residualBin
(
    const label b,
    const bool second
)
{
    typedef faceVector<real> vec;
    const label k0 = grid_->binStart(b), nk = grid_->binStart(b + 1) - k0;
    const std::size_t nK = grid_->size();
    const label nC = mesh_.nCells(), nI = mesh_.nInternalFaces();

    const real* __restrict__ cx = grid_->rx().cdata() + k0;
    const real* __restrict__ cy = grid_->ry().cdata() + k0;
    const real* __restrict__ cz = grid_->rz().cdata() + k0;

    const labelUList& own = mesh_.owner();
    const labelUList& nei = mesh_.neighbour();
    const surfaceVectorField& Sf = mesh_.Sf();
    const vectorField& C = mesh_.C().primitiveField();
    const surfaceVectorField& Cf = mesh_.Cf();
    const surfaceScalarField& wt = mesh_.weights();
    const scalarField& V = mesh_.V();
    const fvBoundaryMesh& bm = mesh_.boundary();

    auto cell = [&](const label c) { return f_.data() + c*nK + k0; };
    auto grd = [&](const label c) { return grad_.data() + std::size_t(3)*c*nk; };
    auto res = [&](const label c) { return res_.data() + std::size_t(c)*nk; };
    auto bnd = [&](const label i) { return fb_.data() + i*nK + k0; };
    auto img = [&](const label i) { return image_.cdata() + i*nK + k0; };
    // Cell behind the upwind one on its line of cells, see setLines()
    auto behind = [&](const lineOfCells& l) -> const real*
    {
        return
            l.behind >= 0 ? cell(l.behind)
          : halo_.cdata() + std::size_t(-2 - l.behind)*nk;
    };

    // Face correction from the differences a (upwind side) and d (across the
    // face); f is the value of the upwind cell, g its share of the distance.
    //
    // vanAlbada: limited mean with the threshold e = limiterEpsilon |f|.
    // Differences below e are averaged, which is linear upwinding; steep ones
    // are limited. The function is smooth, so steady iterations converge
    // (vanLeer has a kink and stalls in small limit cycles).
    //
    // bounded(): y |f|/(f^4 + y^4)^(1/4) keeps a correction y between -|f| and
    // |f| and is y + O(y^5/f^4). The face value is then between 0 and 2 f, so
    // that the converged f = (V G + inflow)/(V nu + outflow) cannot be
    // negative where the gain is not, also at the edge of a shadow or a beam.
    //
    // Differences below about 1e-18 f0 count as zero (single precision).
    //
    // limitedLinear: the reconstruction of boltzmannFoam HS 0.7, muscl.hpp. Every
    // cell reconstructs what leaves it through each of its faces.
    const transportScheme lim = scheme_;
    const bool own1 = second && lim == transportScheme::limitedLinear;
    const real eps2 = sqr(limiterEps_);

    // Written so that no lane can overflow or divide by zero, also where the
    // result is not used: OpenFOAM traps floating-point exceptions.
    auto bounded = [](const real y, const real f) -> real
    {
        const real ay = std::abs(y), af = std::abs(f);
        const real r = 1/((ay > af ? ay : af) + real(1e-30));
        const real a = ay*r, b = af*r, a2 = a*a, b2 = b*b;
        return y*b/std::sqrt(std::sqrt(a2*a2 + b2*b2 + real(1e-20)));
    };
    auto limited =
        [lim, eps2, bounded]
        (const real a, const real d, const real f, const real g) -> real
    {
        if (lim == transportScheme::vanAlbada || kineticFaces::width(lim))
        {
            const real e2 = eps2*f*f + real(1e-36), a2 = a*a, d2 = d*d;
            return bounded(g*(a*(d2 + e2) + d*(a2 + e2))/(a2 + d2 + 2*e2), f);
        }
        const real ad = a*d, s = a + d;
        return bounded(g*2*(ad > 0 ? ad : real(0))*s/(s*s + real(1e-36)), f);
    };

    if (nHalo_) exchangeCells(f_.cdata(), nK, k0, nk, halo_.data());


    // Gradients

    if (second && !own1)
    {
        if (!lsP_.valid()) { setGradientVectors(); setLines(); }
        const surfaceVectorField& pV = lsP_();
        const surfaceVectorField& nV = lsN_();

        std::fill(grad_.begin(), grad_.end(), real(0));

        for (label i = 0; i < nI; ++i)
        {
            const real* __restrict__ fP = cell(own[i]);
            const real* __restrict__ fN = cell(nei[i]);
            real* __restrict__ gP = grd(own[i]);
            real* __restrict__ gN = grd(nei[i]);
            const vec p(pV[i]), n(nV[i]);

            #pragma omp simd
            for (label k = 0; k < nk; ++k)
            {
                const real d = fN[k] - fP[k];
                gP[k] += p.x*d; gP[nk + k] += p.y*d; gP[2*nk + k] += p.z*d;
                gN[k] -= n.x*d; gN[nk + k] -= n.y*d; gN[2*nk + k] -= n.z*d;
            }
        }

        forAll(bm, patchi)
        {
            if (bStart_[patchi] < 0 && hStart_[patchi] < 0) continue;
            const labelUList& fc = bm[patchi].faceCells();
            const vectorField& p = pV.boundaryField()[patchi];

            forAll(fc, i)
            {
                const real* __restrict__ fP = cell(fc[i]);
                const real* __restrict__ fN =
                    iStart_[patchi] >= 0
                  ? img(iStart_[patchi] + i)
                  : bStart_[patchi] >= 0
                  ? bnd(bStart_[patchi] + i)
                  : halo_.cdata() + std::size_t(hStart_[patchi] + i)*nk;
                real* __restrict__ g = grd(fc[i]);
                const vec pi(p[i]);

                #pragma omp simd
                for (label k = 0; k < nk; ++k)
                {
                    const real d = fN[k] - fP[k];
                    g[k] += pi.x*d; g[nk + k] += pi.y*d; g[2*nk + k] += pi.z*d;
                }
            }
        }

        // What leaves through an uncoupled face is extrapolated from the cell
        // and says nothing about the gradient. Its last value is taken out
        // again and replaced by the one that the other neighbours give: with
        // e = a.g + (a.p) e, a from the cell to the face, e = a.g/(1 - a.p).
        // Left in, it follows its own extrapolation, slowly.
        forAll(bm, patchi)
        {
            if (bStart_[patchi] < 0 || iStart_[patchi] >= 0) continue;
            const labelUList& fc = bm[patchi].faceCells();
            const vectorField& p = pV.boundaryField()[patchi];
            const vectorField& S = Sf.boundaryField()[patchi];
            const vectorField& X = Cf.boundaryField()[patchi];

            forAll(fc, i)
            {
                const real* __restrict__ fP = cell(fc[i]);
                const real* __restrict__ fN = bnd(bStart_[patchi] + i);
                real* __restrict__ g = grd(fc[i]);
                const vector to(X[i] - C[fc[i]]);
                const scalar own = to & p[i];
                const vec pi(p[i]), a(to), s(S[i]);
                const real w = real(own);
                const real m = real(own < 0.999 ? 1/(1 - own) : 0);

                #pragma omp simd
                for (label k = 0; k < nk; ++k)
                {
                    const real phi = s.x*cx[k] + s.y*cy[k] + s.z*cz[k];
                    const real old = fN[k] - fP[k];
                    const real e = a.x*g[k] + a.y*g[nk + k] + a.z*g[2*nk + k];
                    const real d = phi > 0 ? (e - w*old)*m - old : real(0);
                    g[k] += pi.x*d; g[nk + k] += pi.y*d; g[2*nk + k] += pi.z*d;
                }
            }
        }
    }


    // Residual: collisions

    for (label c = 0; c < nC; ++c)
    {
        const real* __restrict__ f = cell(c);
        const real* __restrict__ G = ofBin(gain_, c, k0, nk);
        const real* __restrict__ nu = ofBin(nu_, c, k0, nk);
        real* __restrict__ r = res(c);
        const real v = V[c];

        #pragma omp simd
        for (label k = 0; k < nk; ++k) r[k] = v*(G[k] - nu[k]*f[k]);
    }


    // Residual: outgoing fluxes with limited linear face values

    if (own1)
    {
        realList delta(nk);
        real* __restrict__ e = delta.data();
        const real share = linearFraction_;
        auto neighbour = [&](const int i) -> const real*
        {
            return
                i < nC ? cell(i)
              : halo_.cdata() + (std::size_t(i) - nC)*nk;
        };

        for (label c = 0; c < nC; ++c)
        {
            const real* __restrict__ f = cell(c);
            real* __restrict__ r = res(c);

            for (label p = csrStart_[c]; p < csrStart_[c + 1]; ++p)
            {
                const label nb = csrNbr_[p];
                const vec S(csrArea_[p]);

                slopes_[p].incrementFrom(neighbour, c, nk, e);

                if (nb >= 0)
                {
                    real* __restrict__ rN = res(nb);
                    #pragma omp simd
                    for (label k = 0; k < nk; ++k)
                    {
                        const real phi = S.x*cx[k] + S.y*cy[k] + S.z*cz[k];
                        const real q = (phi > 0 ? phi : 0)*(f[k] + share*e[k]);
                        r[k] -= q; rN[k] += q;
                    }
                }
                else if (nb == -1)
                {
                    real* __restrict__ fF = bnd(csrBnd_[p]);
                    #pragma omp simd
                    for (label k = 0; k < nk; ++k)
                    {
                        const real phi = S.x*cx[k] + S.y*cy[k] + S.z*cz[k];
                        fF[k] = phi > 0 ? f[k] + share*e[k] : fF[k];
                        r[k] -= phi*fF[k];
                    }
                }
                else
                {
                    real* __restrict__ out =
                        sendFace_.data() + std::size_t(-2 - nb)*nk;
                    for (label k = 0; k < nk; ++k) out[k] = f[k] + share*e[k];
                }
            }
        }
    }


    // Residual: fluxes through internal faces

    for (label i = 0; i < (own1 ? 0 : nI); ++i)
    {
        const label P = own[i], N = nei[i];
        const real* __restrict__ fP = cell(P);
        const real* __restrict__ fN = cell(N);
        real* __restrict__ rP = res(P);
        real* __restrict__ rN = res(N);
        const vec S(Sf[i]);

        if (!second)
        {
            #pragma omp simd
            for (label k = 0; k < nk; ++k)
            {
                const real phi = S.x*cx[k] + S.y*cy[k] + S.z*cz[k];
                const real q = phi*(phi > 0 ? fP[k] : fN[k]);
                rP[k] -= q; rN[k] += q;
            }
            continue;
        }

        if (!kineticLines_.empty() && kineticLines_[i][3]>=0)
        {
            const auto& ids=kineticLines_[i];
            const int radius=kineticFaces::width(lim);
            const real* left[8]={};
            const real* right[8]={};
            for (int j=4-radius;j<4+radius;++j)
            {
                left[j]=cell(ids[j]);
                right[7-j]=left[j];
            }
            for (label k=0;k<nk;++k)
            {
                const real phi=S.x*cx[k]+S.y*cy[k]+S.z*cz[k];
                const real out=kineticFaces::outgoing(lim,phi>0 ? left+3 : right+3,k);
                const real q=phi*out;
                rP[k]-=q;
                rN[k]+=q;
            }
            continue;
        }

        const real* __restrict__ gP = grd(P);
        const real* __restrict__ gN = grd(N);

        if (lim == transportScheme::linearUpwind)
        {
            const vec a(Cf[i] - C[P]), n(Cf[i] - C[N]);

            #pragma omp simd
            for (label k = 0; k < nk; ++k)
            {
                const real phi = S.x*cx[k] + S.y*cy[k] + S.z*cz[k];
                const real eP =
                    fP[k] + a.x*gP[k] + a.y*gP[nk+k] + a.z*gP[2*nk+k];
                const real eN =
                    fN[k] + n.x*gN[k] + n.y*gN[nk+k] + n.z*gN[2*nk+k];
                const real q = phi*(phi > 0 ? eP : eN);
                rP[k] -= q; rN[k] += q;
            }
        }
        else
        {
            const vec d(C[N] - C[P]);
            const real wP = wt[i], wN = 1 - wP;
            const real tP = lineP_[i].share, tN = lineN_[i].share;

            // At a corner in layers of stretched cells, see setLines()
            if (tP > 0 || tN > 0)
            {
                const real mP = lineP_[i].ratio, mN = lineN_[i].ratio;
                const real* __restrict__ bP = tP > 0 ? behind(lineP_[i]) : fP;
                const real* __restrict__ bN = tN > 0 ? behind(lineN_[i]) : fN;

                #pragma omp simd
                for (label k = 0; k < nk; ++k)
                {
                    const real phi = S.x*cx[k] + S.y*cy[k] + S.z*cz[k];
                    const real df = fN[k] - fP[k];
                    real sP =
                        2*(d.x*gP[k] + d.y*gP[nk+k] + d.z*gP[2*nk+k]) - df;
                    real sN =
                        2*(d.x*gN[k] + d.y*gN[nk+k] + d.z*gN[2*nk+k]) - df;
                    sP += tP*(mP*(fP[k] - bP[k]) - sP);
                    sN += tN*(mN*(bN[k] - fN[k]) - sN);
                    const real eP = fP[k] + limited(sP, df, fP[k], wN);
                    const real eN = fN[k] - limited(sN, df, fN[k], wP);
                    const real q = phi*(phi > 0 ? eP : eN);
                    rP[k] -= q; rN[k] += q;
                }
                continue;
            }

            #pragma omp simd
            for (label k = 0; k < nk; ++k)
            {
                const real phi = S.x*cx[k] + S.y*cy[k] + S.z*cz[k];
                const real df = fN[k] - fP[k];
                const real sP =
                    2*(d.x*gP[k] + d.y*gP[nk+k] + d.z*gP[2*nk+k]) - df;
                const real sN =
                    2*(d.x*gN[k] + d.y*gN[nk+k] + d.z*gN[2*nk+k]) - df;
                const real eP = fP[k] + limited(sP, df, fP[k], wN);
                const real eN = fN[k] - limited(sN, df, fN[k], wP);
                const real q = phi*(phi > 0 ? eP : eN);
                rP[k] -= q; rN[k] += q;
            }
        }
    }


    // Residual: uncoupled boundary faces. The outgoing face value is stored in
    // fb_ and used by the boundary conditions and the wall loads.

    forAll(bm, patchi)
    {
        if (bStart_[patchi] < 0 || own1) continue;
        const labelUList& fc = bm[patchi].faceCells();
        const vectorField& S = Sf.boundaryField()[patchi];
        const vectorField& X = Cf.boundaryField()[patchi];

        forAll(fc, i)
        {
            const label P = fc[i];
            const real* __restrict__ fP = cell(P);
            real* __restrict__ fF = bnd(bStart_[patchi] + i);
            real* __restrict__ r = res(P);
            const vec s(S[i]);

            if
            (
                second && iStart_[patchi] >= 0
             && lim != transportScheme::linearUpwind
            )
            {
                // As on an internal face half way to the image
                const real* __restrict__ g = grd(P);
                const real* __restrict__ fN = img(iStart_[patchi] + i);
                const vec d(2*((X[i] - C[P]) & S[i])/magSqr(S[i])*S[i]);

                #pragma omp simd
                for (label k = 0; k < nk; ++k)
                {
                    const real phi = s.x*cx[k] + s.y*cy[k] + s.z*cz[k];
                    const real df = fN[k] - fP[k];
                    const real sP =
                        2*(d.x*g[k] + d.y*g[nk+k] + d.z*g[2*nk+k]) - df;
                    const real eP = fP[k] + limited(sP, df, fP[k], real(0.5));
                    fF[k] = phi > 0 ? eP : fF[k];
                    r[k] -= phi*fF[k];
                }
            }
            else if (second)
            {
                const real* __restrict__ g = grd(P);
                const vec a(X[i] - C[P]);
                const bool bound = lim != transportScheme::linearUpwind;

                #pragma omp simd
                for (label k = 0; k < nk; ++k)
                {
                    const real phi = s.x*cx[k] + s.y*cy[k] + s.z*cz[k];
                    const real e =
                        a.x*g[k] + a.y*g[nk+k] + a.z*g[2*nk+k];
                    const real eb = bound ? bounded(e, fP[k]) : e;
                    fF[k] = phi > 0 ? fP[k] + eb : fF[k];
                    r[k] -= phi*fF[k];
                }
            }
            else
            {
                #pragma omp simd
                for (label k = 0; k < nk; ++k)
                {
                    const real phi = s.x*cx[k] + s.y*cy[k] + s.z*cz[k];
                    fF[k] = phi > 0 ? fP[k] : fF[k];
                    r[k] -= phi*fF[k];
                }
            }
        }
    }


    // Residual: coupled faces. Each side reconstructs what flows out of it.

    if (nHalo_)
    {
        forAll(bm, patchi)
        {
            if (hStart_[patchi] < 0 || own1) continue;
            const labelUList& fc = bm[patchi].faceCells();
            const vectorField delta(bm[patchi].delta());
            const vectorField& X = Cf.boundaryField()[patchi];
            const scalarField& wp = wt.boundaryField()[patchi];

            forAll(fc, i)
            {
                const label P = fc[i];
                const std::size_t h = std::size_t(hStart_[patchi] + i)*nk;
                const real* __restrict__ fP = cell(P);
                const real* __restrict__ fN = halo_.cdata() + h;
                real* __restrict__ e = sendFace_.data() + h;

                if (!second)
                {
                    for (label k = 0; k < nk; ++k) e[k] = fP[k];
                    continue;
                }
                const real* __restrict__ g = grd(P);
                const vec d(delta[i]), a(X[i] - C[P]);
                const real wN = 1 - wp[i];

                if (lim == transportScheme::linearUpwind)
                {
                    for (label k = 0; k < nk; ++k)
                    {
                        e[k] =
                            fP[k] + a.x*g[k] + a.y*g[nk+k] + a.z*g[2*nk+k];
                    }
                }
                else
                {
                    const lineOfCells& l = lineH_[hStart_[patchi] + i];
                    const real t = l.share, m = l.ratio;
                    const real* __restrict__ fB = t > 0 ? behind(l) : fP;

                    for (label k = 0; k < nk; ++k)
                    {
                        const real df = fN[k] - fP[k];
                        real s =
                            2*(d.x*g[k] + d.y*g[nk+k] + d.z*g[2*nk+k]) - df;
                        s += t*(m*(fP[k] - fB[k]) - s);
                        e[k] = fP[k] + limited(s, df, fP[k], wN);
                    }
                }
            }
        }

        exchangeFaces(nk, sendFace_.cdata(), haloFace_.data());

        forAll(bm, patchi)
        {
            if (hStart_[patchi] < 0) continue;
            const labelUList& fc = bm[patchi].faceCells();
            const vectorField& S = Sf.boundaryField()[patchi];

            forAll(fc, i)
            {
                const std::size_t h = std::size_t(hStart_[patchi] + i)*nk;
                const real* __restrict__ eP = sendFace_.cdata() + h;
                const real* __restrict__ eN = haloFace_.cdata() + h;
                real* __restrict__ r = res(fc[i]);
                const vec s(S[i]);

                #pragma omp simd
                for (label k = 0; k < nk; ++k)
                {
                    const real phi = s.x*cx[k] + s.y*cy[k] + s.z*cz[k];
                    r[k] -= phi*(phi > 0 ? eP[k] : eN[k]);
                }
            }
        }
    }
    if (limited_) limitedJumpFluxes(b);
    else if (corrected_) jumpFluxes(b);
}


// Build each face stencil once. A wider line is only valid for matching
// normal, face-centred prisms. Never follow invalid or remote cell labels.
template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::setKineticLines()
{
    const int r=kineticFaces::width(scheme_);
    if (!r) return;
    if (!steady_ || limited_)
    {
        FatalErrorInFunction
            << "Extended transport requires steady yes and oneSidedFluxes corrected"
            << exit(FatalError);
    }
    // Even the far-field cells of a snapped mesh can shift slightly. Use
    // the uniform reconstruction as a local approximation on these lines.
    const scalar tol=solution_.getOrDefault<scalar>("lineTolerance",0.005);
    if (!(tol>=0 && tol<=0.005))
    {
        FatalErrorInFunction << "Choose lineTolerance from 0 to 0.005"
            << exit(FatalError);
    }
    const label n=mesh_.nInternalFaces();
    const auto& C=mesh_.C().primitiveField();
    const auto& Cf=mesh_.Cf().primitiveField();
    const auto& Sf=mesh_.Sf().primitiveField();
    const auto& V=mesh_.V();
    const auto& own=mesh_.owner();
    const auto& nei=mesh_.neighbour();
    const auto& cells=mesh_.cells();
    kineticLines_.resize(n);
    label used=0, total=n;
    for (label facei=0;facei<n;++facei)
    {
        auto& ids=kineticLines_[facei];
        ids.fill(-1);
        const label P=own[facei], N=nei[facei];
        const vector dx=C[N]-C[P];
        const scalar h=mag(dx);
        if (h<=VSMALL) continue;
        auto valid = [&](label f, label a, label b, const vector& step)
        {
            return mag(C[b]-C[a]-step)<=tol*h
                && mag(Cf[f]-C[a]-0.5*step)<=tol*h
                && mag(V[a]-V[b])<=tol*V[P]
                && mag(V[P]-mag(Sf[f])*h)<=tol*V[P]
                && mag(Sf[f] ^ step)<=tol*V[P];
        };
        if (!valid(facei,P,N,dx)) continue;
        ids[3]=P; ids[4]=N;
        bool ok=true;
        for (int sign=-1;sign<=1;sign+=2)
        {
            const vector step=scalar(sign)*dx;
            int index=sign>0 ? 4 : 3;
            for (int j=1;j<r;++j)
            {
                const label a=ids[index];
                label next=-1;
                for (const label f:cells[a])
                {
                    if (f>=n) continue;
                    const label b=own[f]==a ? nei[f] : own[f];
                    if (!valid(f,a,b,step)) continue;
                    if (next>=0) {next=-1;break;}
                    next=b;
                }
                if (next<0) {ok=false;break;}
                index+=sign;
                ids[index]=next;
            }
            if (!ok) break;
        }
        if (ok) ++used;
        else ids[3]=-1;
    }
    reduce(used,sumOp<label>());
    reduce(total,sumOp<label>());
    Info<< "Extended transport: " << transportSchemeNames[scheme_]
        << " on " << used << " of " << total << " internal faces; "
        << "relative line tolerance " << tol
        << "; vanAlbada closure elsewhere including interfaces between ranks"
        << endl;
    if (!used)
    {
        FatalErrorInFunction
            << "No complete uniform stencils for " << transportSchemeNames[scheme_]
            << ". Refine the mesh, reduce the number of partitions, or use vanAlbada."
            << exit(FatalError);
    }
}

template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::setGradientVectors()
{
    // The weights are those of leastSquaresVectors: area/distance^2, times the
    // share of the other cell. That class puts an uncoupled face at the foot of
    // the normal from the cell centre. In a cell that is not above the middle of
    // its wall face, as at a sharp edge where layers of cells run out, the value
    // at the face centre then turns the gradient, and the gradient the value.
    lsP_.reset
    (
        new surfaceVectorField
        (
            IOobject
            (
                "gradientP", mesh_.time().timeName(), mesh_,
                IOobject::NO_READ, IOobject::NO_WRITE, false
            ),
            mesh_,
            dimensionedVector("zero", dimless/dimLength, Zero)
        )
    );
    lsN_.reset(new surfaceVectorField("gradientN", lsP_()));
    surfaceVectorField& P = lsP_();
    surfaceVectorField& N = lsN_();

    const labelUList& own = mesh_.owner();
    const labelUList& nei = mesh_.neighbour();
    const vectorField& C = mesh_.C().primitiveField();
    const surfaceScalarField& w = mesh_.weights();
    const surfaceScalarField& A = mesh_.magSf();
    const fvBoundaryMesh& bm = mesh_.boundary();

    // To the cell behind a coupled face, to the image behind a symmetry plane,
    // to the centre of any other face; and the share of the gradient that the
    // value there has
    auto toFace = [&](const label patchi) -> tmp<vectorField>
    {
        if (bm[patchi].coupled()) return bm[patchi].delta();
        tmp<vectorField> d
        (
            bm[patchi].Cf() - vectorField(C, bm[patchi].faceCells())
        );
        if (iStart_[patchi] < 0) return d;
        const vectorField n(bm[patchi].nf());
        return 2*(d & n)*n;
    };
    auto shareOf = [&](const label patchi, const scalar wp) -> scalar
    {
        return bm[patchi].coupled() ? 1 - wp : iStart_[patchi] < 0 ? 1 : 0.5;
    };

    symmTensorField dd(mesh_.nCells(), Zero);
    forAll(own, i)
    {
        const vector d(C[nei[i]] - C[own[i]]);
        const symmTensor t((A[i]/magSqr(d))*sqr(d));
        dd[own[i]] += (1 - w[i])*t;
        dd[nei[i]] += w[i]*t;
    }
    forAll(bm, patchi)
    {
        const vectorField d(toFace(patchi));
        const scalarField& a = A.boundaryField()[patchi];
        const scalarField& wp = w.boundaryField()[patchi];
        const labelUList& fc = bm[patchi].faceCells();
        forAll(d, i)
        {
            const scalar share = shareOf(patchi, wp[i]);
            dd[fc[i]] += (share*a[i]/magSqr(d[i]))*sqr(d[i]);
        }
    }

    const symmTensorField I(inv(dd));
    forAll(own, i)
    {
        const vector d(C[nei[i]] - C[own[i]]);
        const scalar t = A[i]/magSqr(d);
        P[i] = (1 - w[i])*t*(I[own[i]] & d);
        N[i] = -w[i]*t*(I[nei[i]] & d);
    }
    forAll(bm, patchi)
    {
        const vectorField d(toFace(patchi));
        const scalarField& a = A.boundaryField()[patchi];
        const scalarField& wp = w.boundaryField()[patchi];
        const labelUList& fc = bm[patchi].faceCells();
        vectorField& p = P.boundaryFieldRef()[patchi];
        forAll(d, i)
        {
            const scalar share = shareOf(patchi, wp[i]);
            p[i] = (share*a[i]/magSqr(d[i]))*(I[fc[i]] & d[i]);
        }
    }
}


template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::setImages()
{
    // At a symmetry plane the molecules that come back are those that arrive,
    // mirrored. That alone leaves the face value of the arriving ones to an
    // extrapolation from one side, while every other face has a cell on both.
    // At the stagnation point of a blunt body, where the velocity along the
    // wall changes its sign, the difference is of the order of the flow itself:
    // the heat to the first cell was 4 % too low on a cylinder at Mach 10 and
    // Kn 0.01, and right without the plane, on the whole circle.
    //
    // So behind each face lies the image of the cell in front of it, f with the
    // velocity normal to the plane reversed. It takes part in the gradient and
    // in the limiter like a cell of the other half of the gas. The images are
    // those of the f at the start of a step, for all bins.
    if (image_.empty()) return;
    const std::size_t nk = grid_->size();
    forAll(iStart_, patchi)
    {
        if (iStart_[patchi] < 0) continue;
        const labelList& mirror = grid_->mirror(patchAxis_[patchi]);
        const labelUList& fc = mesh_.boundary()[patchi].faceCells();
        forAll(fc, i)
        {
            const real* __restrict__ f = f_.cdata() + std::size_t(fc[i])*nk;
            real* __restrict__ to =
                image_.data() + std::size_t(iStart_[patchi] + i)*nk;
            for (std::size_t k = 0; k < nk; ++k)
            {
                to[k] = mirror[k] >= 0 ? f[mirror[k]] : real(0);
            }
        }
    }
}


template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::setLines()
{
    // Next to a wall f changes across the layers of cells and hardly along
    // them. At a corner of the wall, as at the end of a ramp, the next cell of
    // a layer is off the straight line through the last two. A gradient takes
    // that for a change of f along the layer. With cells of 26 mm x 0.5 mm and
    // a corner of 10 degrees the next cell is five cells nearer to the wall
    // than the line, the values at both ends of the cell come out wrong, and
    // the heat to the wall was 10 % too high in the last cell before the
    // corner. There the difference to the cell behind, on the same line of
    // cells, takes the place of the one from the gradient.
    //
    // Its share grows from 0 to 1 as the next cell is 0.2 to 0.6 times the
    // width of the layer off the line, as the cell is 2.5 to 5 times as long as
    // the layer is wide, and as the line turns 50 to 100 % more or less in this
    // cell than in the next or the last one. Nothing changes on straight lines,
    // in cells that are not stretched, where a gradient is right for every
    // linear f, and in layers around a cylinder, which turn by about the same
    // angle in every cell: there the errors at both ends of a cell cancel.
    //
    // What is left at a corner is the turn of the flow itself. Near the wall it
    // is shorter than the cells, and an upwind flux carries the flow through
    // the face as it was before the turn: the normal stress is too high before
    // the corner and too low behind it, by 2 to 3 % with 26 mm and 1 % with
    // 3.5 mm. Only shorter cells help there.
    const label nI = mesh_.nInternalFaces();
    const labelUList& own = mesh_.faceOwner();
    const labelUList& nei = mesh_.faceNeighbour();
    const vectorField& C = mesh_.C().primitiveField();
    const vectorField& Cf = mesh_.faceCentres();
    const vectorField& S = mesh_.faceAreas();
    const scalarField& V = mesh_.V();
    const fvBoundaryMesh& bm = mesh_.boundary();

    // Vectors to the cells behind coupled faces
    vectorField halo(nHalo_);
    forAll(bm, patchi)
    {
        if (hStart_[patchi] < 0) continue;
        SubField<vector>(halo, bm[patchi].size(), hStart_[patchi]) =
            bm[patchi].delta();
    }

    // Cell on the other side of a face, and the vector to it
    auto across = [&](const label f, const label c, label& cell, vector& to)
    {
        if (f < nI)
        {
            cell = own[f] == c ? nei[f] : own[f];
            to = C[cell] - C[c];
            return true;
        }
        const label patchi = mesh_.boundaryMesh().whichPatch(f);
        if (hStart_[patchi] < 0) return false;
        const label h =
            hStart_[patchi] + f - mesh_.boundaryMesh()[patchi].start();
        cell = -2 - h;
        to = halo[h];
        return true;
    };

    // A line of three cells: from the one behind to c, and on through face f
    struct lineOfThree { label opposite, behind; vector last, next; };
    auto through = [&](const label f, const label c, lineOfThree& l)
    {
        l.opposite = mesh_.cells()[c].opposingFaceLabel(f, mesh_.faces());
        label cell;
        if
        (
            l.opposite < 0 || !across(f, c, cell, l.next)
         || !across(l.opposite, c, l.behind, l.last)
        ) return false;
        l.last = -l.last;
        return (l.next & l.last) > 0;
    };

    // Turn of the line in the cell, the same for both ways through it; on the
    // side of the owner and on that of the neighbour of a face
    const vector none(GREAT, 0, 0);
    vectorField turnP(mesh_.nFaces(), none), turnN(mesh_.nFaces(), none);
    lineOfThree l;
    auto turn = [&](const label f, const label c)
    {
        return through(f, c, l) ? normalised(l.next) - normalised(l.last) : none;
    };
    forAll(turnP, f)
    {
        turnP[f] = turn(f, own[f]);
        if (f < nI) turnN[f] = turn(f, nei[f]);
    }
    if (nHalo_)
    {
        List<vector> other(SubList<vector>(turnP, mesh_.nFaces() - nI, nI));
        syncTools::swapBoundaryFaceList(mesh_, other);
        forAll(bm, patchi)
        {
            if (hStart_[patchi] < 0) continue;
            const label start = mesh_.boundaryMesh()[patchi].start();
            forAll(bm[patchi], i) turnN[start + i] = other[start + i - nI];
        }
    }

    label n = 0;
    auto line = [&](const label f, const label c)
    {
        lineOfCells s;
        if (!through(f, c, l)) return s;
        const vector off
        (
            l.next - ((l.next & l.last)/magSqr(l.last))*l.last
        );
        const scalar size = mag(off);
        if (size < 1e-6*mag(l.next)) return s;

        const scalar length = mag(Cf[f] - Cf[l.opposite]);
        scalar width = 0;
        for (const label i : mesh_.cells()[c]) width += 0.5*mag(S[i] & off)/size;
        width = V[c]/width;

        const vector here(normalised(l.next) - normalised(l.last));
        scalar corner = 0;
        for (const label i : {f, l.opposite})
        {
            const vector& there = i < nI && own[i] != c ? turnP[i] : turnN[i];
            if (there != none) corner = max(corner, mag(there - here)/mag(here));
        }

        auto ramp = [](const scalar x, const scalar a, const scalar b)
        {
            return min(max((x - a)/(b - a), scalar(0)), scalar(1));
        };
        s.behind = l.behind;
        s.ratio = mag(l.next)/mag(l.last);
        s.share =
            ramp(size/width, 0.2, 0.6)*ramp(length/width, 2.5, 5)
           *ramp(corner, 0.5, 1);
        if (s.share > 0) ++n;
        return s;
    };

    lineP_ = List<lineOfCells>(nI);
    lineN_ = List<lineOfCells>(nI);
    lineH_ = List<lineOfCells>(nHalo_);
    if (!solution_.getOrDefault<Switch>("cornerLayers", true)) return;
    for (label f = 0; f < nI; ++f)
    {
        lineP_[f] = line(f, own[f]);
        lineN_[f] = line(f, nei[f]);
    }
    forAll(bm, patchi)
    {
        if (hStart_[patchi] < 0) continue;
        forAll(bm[patchi], i)
        {
            const label f = mesh_.boundaryMesh()[patchi].start() + i;
            lineH_[hStart_[patchi] + i] = line(f, own[f]);
        }
    }
    reduce(n, sumOp<label>());
    if (n)
    {
        Info<< "    Corners of stretched layers     = " << n
            << " sides of faces with differences along the layers" << endl;
    }
}


template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::setJumpPlanes()
{
    // Normal of the nearest diffuse wall; zero without a wall
    vectorField normal(mesh_.nCells(), Zero);
    labelHashSet patches;
    label n = 0;
    for (const label patchi : wallPatches_)
    {
        if (wallInteraction(patchi).diffuseFraction() > 0)
        {
            patches.insert(patchi);
            n += mesh_.boundary()[patchi].size();
        }
    }
    if (returnReduce(n, sumOp<label>()))
    {
        const IOobject io
        (
            "wall", mesh_.time().timeName(), mesh_,
            IOobject::NO_READ, IOobject::NO_WRITE, false
        );
        volScalarField y
        (
            IOobject(io, "yWall"), mesh_,
            dimensionedScalar("yWall", dimLength, SMALL),
            patchDistMethod::patchTypes<scalar>(mesh_, patches)
        );
        volVectorField to
        (
            IOobject(io, "nWall"), mesh_,
            dimensionedVector("nWall", dimless, Zero),
            patchDistMethod::patchTypes<vector>(mesh_, patches)
        );
        for (const label patchi : patches)
        {
            to.boundaryFieldRef()[patchi] == mesh_.boundary()[patchi].nf();
        }
        patchDistMethods::meshWave(mesh_, patches).correct(y, to);
        normal = to.primitiveField();
    }

    // One object for all normals that agree to 1e-4; n and -n are the same, and
    // so are all axes
    std::map<labelVector, label, bool(*)(const labelVector&, const labelVector&)>
        known
        (
            [](const labelVector& a, const labelVector& b)
            {
                for (label d = 0; d < 3; ++d) if (a[d] != b[d]) return a[d] < b[d];
                return false;
            }
        );
    DynamicList<vector> normals;
    auto planeOf = [&](vector v) -> label
    {
        const scalar size = mag(v);
        if (size > 0.5) v /= size;
        label a = 0;
        for (label d = 1; d < 3; ++d) if (mag(v[d]) > mag(v[a])) a = d;
        labelVector key(0, 0, 0);
        if (size < 0.5 || mag(v[a]) > 1 - 1e-8) v = Zero;
        else
        {
            if (v[a] < 0) v = -v;
            for (label d = 0; d < 3; ++d) key[d] = label(std::lround(v[d]*1e4));
        }
        const auto found = known.find(key);
        if (found != known.end()) return found->second;
        const label id = normals.size();
        normals.append(v);
        known.emplace(key, id);
        return id;
    };

    cellPlane_.setSize(mesh_.nCells());
    forAll(cellPlane_, c) cellPlane_[c] = planeOf(normal[c]);

    vectorField behind(nHalo_, Zero);
    if (nHalo_) exchangeCells(normal.cdata(), 1, 0, 1, behind.data());
    haloPlane_.setSize(nHalo_);
    forAll(haloPlane_, i) haloPlane_[i] = planeOf(behind[i]);

    facePlane_.setSize(nBnd_);
    forAll(mesh_.boundary(), patchi)
    {
        if (bStart_[patchi] < 0) continue;
        const fvPatch& patch = mesh_.boundary()[patchi];
        const vectorField nf(patch.nf());
        forAll(patch, i)
        {
            facePlane_[bStart_[patchi] + i] =
                patches.found(patchi)
              ? planeOf(nf[i])
              : cellPlane_[patch.faceCells()[i]];
        }
    }

    planes_.setSize(normals.size());
    nJumps_ = 0;
    forAll(planes_, i)
    {
        planes_.set(i, new VelocityJumps<real>(grid_(), normals[i]));
        nJumps_ = max(nJumps_, planes_[i].size());
    }
    reduce(nJumps_, maxOp<label>());
}


template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::updateJumps()
{
    if (!corrected_) return;
    if (planes_.empty()) setJumpPlanes();

    const std::size_t nJ = nJumps_, nk = grid_->size();
    jump_.setSize(rho_.size()*nJ);
    jumpHalo_.setSize(nHalo_*nJ);
    jumpFace_.setSize(nBnd_*nJ);

    forAll(rho_, c)
    {
        planes_[cellPlane_[c]].jumps
        (
            f_.cdata() + c*nk, jump_.data() + c*nJ
        );
    }
    if (nHalo_) exchangeCells(jump_.cdata(), nJ, 0, nJ, jumpHalo_.data());

    realList J;
    forAll(mesh_.boundary(), patchi)
    {
        if (bStart_[patchi] < 0) continue;
        forAll(mesh_.boundary()[patchi], i)
        {
            const std::size_t face = bStart_[patchi] + i;
            faceJumps(patchi, i, fb_.cdata() + face*nk, J);
            std::copy(J.cbegin(), J.cend(), jumpFace_.data() + face*nJ);
        }
    }
}


template<class ParcelType>
const Foam::VelocityJumps<typename Foam::BoltzmannCloud<ParcelType>::real>*
Foam::BoltzmannCloud<ParcelType>::faceJumps
(
    const label patchi,
    const label facei,
    const real* f,
    realList& J
) const
{
    if (planes_.empty()) return nullptr;

    // f is symmetric at a specular face. On a partly specular face that is not
    // normal to an axis the lines do not see that, and the wall would let
    // molecules through.
    if
    (
        symmetryPatches_.found(patchi)
     || (
            wallPatches_.found(patchi)
         && wallInteraction(patchi).diffuseFraction() < 1
         && patchAxis_[patchi] < 0
        )
    )
    {
        J.setSize(nJumps_);
        J = real(0);
        return nullptr;
    }

    const VelocityJumps<real>& plane =
        planes_[facePlane_[bStart_[patchi] + facei]];
    J.setSize(nJumps_);
    plane.jumps(f, J.data());
    return &plane;
}


template<class ParcelType>
Foam::scalar Foam::BoltzmannCloud<ParcelType>::jumpFlux
(
    const label patchi,
    const label facei,
    const real* f
) const
{
    if (!corrected_) return 0;
    realList J;
    const VelocityJumps<real>* plane = faceJumps(patchi, facei, f, J);
    return
        plane
      ? plane->sum
        (
            J.cdata(),
            normalised(mesh_.boundary()[patchi].Sf()[facei])
        )
      : 0;
}


template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::normalFlux
(
    const label patchi,
    const label facei,
    scalarField& g
) const
{
    const std::size_t nk = grid_->size();
    const vector n(normalised(mesh_.boundary()[patchi].Sf()[facei]));
    const real* f = fb_.cdata() + std::size_t(bStart_[patchi] + facei)*nk;

    g.setSize(nk);
    forAll(g, k) g[k] = (grid_->c(k) & n)*f[k];

    if (corrected_)
    {
        realList J;
        const VelocityJumps<real>* plane = faceJumps(patchi, facei, f, J);
        if (plane) plane->add(J.cdata(), n, g.data());
    }
}


template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::jumpFluxes(const label b)
{
    const std::size_t nJ = nJumps_;
    const label k0 = grid_->binStart(b);
    const std::size_t nk = grid_->binStart(b + 1) - k0;
    const labelUList& own = mesh_.owner();
    const labelUList& nei = mesh_.neighbour();
    const surfaceVectorField& Sf = mesh_.Sf();
    const surfaceScalarField& wt = mesh_.weights();
    const fvBoundaryMesh& bm = mesh_.boundary();
    real* res = res_.data();

    for (label i = 0; i < mesh_.nInternalFaces(); ++i)
    {
        const label P = own[i], N = nei[i];
        planes_[cellPlane_[P]].addToBin
        (
            b, k0, jump_.cdata() + P*nJ, -wt[i]*Sf[i], res + P*nk, res + N*nk
        );
        planes_[cellPlane_[N]].addToBin
        (
            b, k0, jump_.cdata() + N*nJ, (wt[i] - 1)*Sf[i], res + P*nk,
            res + N*nk
        );
    }

    forAll(bm, patchi)
    {
        const bool open = bStart_[patchi] >= 0;
        if (!open && hStart_[patchi] < 0) continue;
        const labelUList& fc = bm[patchi].faceCells();
        const vectorField& S = Sf.boundaryField()[patchi];
        const scalarField& wp = wt.boundaryField()[patchi];

        forAll(fc, i)
        {
            real* r = res + fc[i]*nk;
            if (open)
            {
                const std::size_t f = bStart_[patchi] + i;
                planes_[facePlane_[f]].addToBin
                (
                    b, k0, jumpFace_.cdata() + f*nJ, -S[i], r, nullptr
                );
                continue;
            }
            const std::size_t h = hStart_[patchi] + i;
            planes_[cellPlane_[fc[i]]].addToBin
            (
                b, k0, jump_.cdata() + fc[i]*nJ, -wp[i]*S[i], r, nullptr
            );
            planes_[haloPlane_[h]].addToBin
            (
                b, k0, jumpHalo_.cdata() + h*nJ, (wp[i] - 1)*S[i], r, nullptr
            );
        }
    }
}


template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::limitedJumpFluxes(const label b)
{
    // The jump on a face is the mean of those in the two cells. Where f falls
    // steeply from one cell to the next, it can take more from a node of the
    // emptier cell than arrives there. The steady f would then be negative.
    // Holding it at zero instead leaves a source of mass, momentum and energy.
    //
    // Here the flux itself is limited, as in flux-corrected transport (S. T.
    // Zalesak, J. Comput. Phys. 31 (1979) 335). A node of a cell can give away
    //
    //     budget = V G + arriving fluxes - (outgoing ones beyond those of f)
    //
    // which is the residual before the jumps plus the diagonal of the sweep
    // times f. If the faces ask for more, all of them get the same share of it.
    // What a face takes from one cell it gives to the other, so the sums of
    // mass, momentum and energy stay exact. The first pass counts nothing that
    // the jumps bring, the second what they bring for certain. Fluxes through
    // the uncoupled boundary faces are those of the walls and are not changed.

    typedef faceVector<real> vec;
    const std::size_t nJ = nJumps_;
    const label nC = mesh_.nCells(), nI = mesh_.nInternalFaces();
    const label k0 = grid_->binStart(b);
    const label nk = grid_->binStart(b + 1) - k0;
    const labelUList& own = mesh_.owner();
    const labelUList& nei = mesh_.neighbour();
    const surfaceVectorField& Sf = mesh_.Sf();
    const surfaceScalarField& wt = mesh_.weights();
    const fvBoundaryMesh& bm = mesh_.boundary();
    const real* __restrict__ cx = grid_->rx().cdata() + k0;
    const real* __restrict__ cy = grid_->ry().cdata() + k0;
    const real* __restrict__ cz = grid_->rz().cdata() + k0;

    const std::size_t block = std::size_t(nC)*nk;
    real* budget = grad_.data();
    real* taken = budget + block;
    real* share = taken + block;
    std::fill(taken, taken + block, real(0));

    auto row = [nk](real* a, const label c) { return a + std::size_t(c)*nk; };
    auto residual = [&](const label c) { return row(res_.data(), c); };

    forAll(bm, patchi)
    {
        if (bStart_[patchi] < 0) continue;
        const labelUList& fc = bm[patchi].faceCells();
        const vectorField& S = Sf.boundaryField()[patchi];
        forAll(fc, i)
        {
            const std::size_t f = bStart_[patchi] + i;
            planes_[facePlane_[f]].addToBin
            (
                b, k0, jumpFace_.cdata() + f*nJ, -S[i], residual(fc[i]), nullptr
            );
        }
    }

    for (label c = 0; c < nC; ++c)
    {
        const real* __restrict__ f = f_.cdata() + c*grid_->size() + k0;
        const real* __restrict__ nu = ofBin(nu_, c, k0, nk);
        const real* __restrict__ r = residual(c);
        real* __restrict__ D = row(budget, c);
        const real v = mesh_.V()[c];

        #pragma omp simd
        for (label k = 0; k < nk; ++k) D[k] = v*nu[k];
        for (label p = csrStart_[c]; p < csrStart_[c + 1]; ++p)
        {
            const vec S(csrArea_[p]);
            #pragma omp simd
            for (label k = 0; k < nk; ++k)
            {
                const real phi = S.x*cx[k] + S.y*cy[k] + S.z*cz[k];
                D[k] += phi > 0 ? phi : 0;
            }
        }
        #pragma omp simd
        for (label k = 0; k < nk; ++k) D[k] = D[k]*f[k] + r[k];
    }

    // Flux of the jumps into cell P through an internal face, and into the cell
    // at a coupled one. The other side finds the same with the opposite sign.
    realList flux(nk);
    real* __restrict__ q = flux.data();

    auto internalFlux = [&](const label i)
    {
        const label P = own[i], N = nei[i];
        flux = real(0);
        planes_[cellPlane_[P]].addToBin
        (
            b, k0, jump_.cdata() + P*nJ, -wt[i]*Sf[i], flux.data(), nullptr
        );
        planes_[cellPlane_[N]].addToBin
        (
            b, k0, jump_.cdata() + N*nJ, (wt[i] - 1)*Sf[i], flux.data(), nullptr
        );
    };
    auto coupledFlux = [&](const label patchi, const label i)
    {
        const label P = bm[patchi].faceCells()[i];
        const std::size_t h = hStart_[patchi] + i;
        const vector& S = Sf.boundaryField()[patchi][i];
        const scalar w = wt.boundaryField()[patchi][i];
        flux = real(0);
        planes_[cellPlane_[P]].addToBin
        (
            b, k0, jump_.cdata() + P*nJ, -w*S, flux.data(), nullptr
        );
        planes_[haloPlane_[h]].addToBin
        (
            b, k0, jumpHalo_.cdata() + h*nJ, (w - 1)*S, flux.data(), nullptr
        );
    };

    // What the faces ask for
    for (label i = 0; i < nI; ++i)
    {
        internalFlux(i);
        real* __restrict__ tP = row(taken, own[i]);
        real* __restrict__ tN = row(taken, nei[i]);
        #pragma omp simd
        for (label k = 0; k < nk; ++k)
        {
            tP[k] += q[k] < 0 ? -q[k] : 0;
            tN[k] += q[k] > 0 ? q[k] : 0;
        }
    }
    forAll(bm, patchi)
    {
        if (hStart_[patchi] < 0) continue;
        forAll(bm[patchi], i)
        {
            coupledFlux(patchi, i);
            real* __restrict__ tP = row(taken, bm[patchi].faceCells()[i]);
            #pragma omp simd
            for (label k = 0; k < nk; ++k) tP[k] += q[k] < 0 ? -q[k] : 0;
        }
    }

    // Cells, also those behind coupled faces, with a share below one. Only their
    // faces need the passes below.
    boolList few(nC), fewHalo(nHalo_);
    auto anyBelowOne = [nk](const real* __restrict__ a) -> bool
    {
        real least = 1;
        #pragma omp simd reduction(min:least)
        for (label k = 0; k < nk; ++k) least = a[k] < least ? a[k] : least;
        return least < 1;
    };
    auto setShares = [&]()
    {
        #pragma omp simd
        for (std::size_t j = 0; j < block; ++j)
        {
            const real most = budget[j] > 0 ? budget[j] : 0;
            share[j] = taken[j] > most ? most/taken[j] : 1;
        }
        // The values of f behind the coupled faces are no longer needed
        if (nHalo_) exchangeCells(share, nk, 0, nk, halo_.data());
        forAll(few, c) few[c] = anyBelowOne(row(share, c));
        forAll(fewHalo, h) fewHalo[h] = anyBelowOne(row(halo_.data(), h));
    };
    setShares();

    for (const bool last : {false, true})
    {
        real* to = last ? res_.data() : budget;
        for (label i = 0; i < nI; ++i)
        {
            const label P = own[i], N = nei[i];
            if (!few[P] && !few[N])
            {
                if (!last) continue;
                planes_[cellPlane_[P]].addToBin
                (
                    b, k0, jump_.cdata() + P*nJ, -wt[i]*Sf[i], residual(P),
                    residual(N)
                );
                planes_[cellPlane_[N]].addToBin
                (
                    b, k0, jump_.cdata() + N*nJ, (wt[i] - 1)*Sf[i], residual(P),
                    residual(N)
                );
                continue;
            }
            internalFlux(i);
            const real* __restrict__ sP = row(share, P);
            const real* __restrict__ sN = row(share, N);
            real* __restrict__ tP = row(to, P);
            real* __restrict__ tN = row(to, N);
            if (last)
            {
                #pragma omp simd
                for (label k = 0; k < nk; ++k)
                {
                    const real x = q[k]*(q[k] < 0 ? sP[k] : sN[k]);
                    tP[k] += x; tN[k] -= x;
                }
                continue;
            }
            #pragma omp simd
            for (label k = 0; k < nk; ++k)
            {
                tP[k] += q[k] > 0 ? q[k]*sN[k] : 0;
                tN[k] -= q[k] < 0 ? q[k]*sP[k] : 0;
            }
        }
        forAll(bm, patchi)
        {
            if (hStart_[patchi] < 0) continue;
            forAll(bm[patchi], i)
            {
                const label P = bm[patchi].faceCells()[i];
                if (!last && !few[P] && !fewHalo[hStart_[patchi] + i]) continue;
                coupledFlux(patchi, i);
                const real* __restrict__ sP = row(share, P);
                const real* __restrict__ sN =
                    halo_.cdata() + std::size_t(hStart_[patchi] + i)*nk;
                real* __restrict__ tP = row(to, P);
                #pragma omp simd
                for (label k = 0; k < nk; ++k)
                {
                    const real x = q[k]*(q[k] < 0 ? sP[k] : sN[k]);
                    tP[k] += last || q[k] > 0 ? x : 0;
                }
            }
        }
        if (!last) setShares();
    }

    if (b == 0) nLimitedJumps_ = 0;
    for (std::size_t j = 0; j < block; ++j) nLimitedJumps_ += share[j] < 1;
}


template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::sweepBin
(
    const label b,
    const scalar rDeltaT
)
{
    // Implicit upwind sweeps for the correction

    typedef faceVector<real> vec;
    const label k0 = grid_->binStart(b), nk = grid_->binStart(b + 1) - k0;
    const std::size_t nK = grid_->size();
    const label nC = mesh_.nCells();

    const real* __restrict__ cx = grid_->rx().cdata() + k0;
    const real* __restrict__ cy = grid_->ry().cdata() + k0;
    const real* __restrict__ cz = grid_->rz().cdata() + k0;

    const surfaceVectorField& Sf = mesh_.Sf();
    const scalarField& V = mesh_.V();
    const fvBoundaryMesh& bm = mesh_.boundary();

    auto cell = [&](const label c) { return f_.data() + c*nK + k0; };
    auto res = [&](const label c) { return res_.data() + std::size_t(c)*nk; };
    auto bnd = [&](const label i) { return fb_.data() + i*nK + k0; };

    std::fill(df_.begin(), df_.end(), real(0));
    std::fill(halo_.begin(), halo_.end(), real(0));
    realList diag(nk), rhs(nk);
    const real dtInv = rDeltaT;
    const real theta = centred_ ? 0.5 : 1;  // share of the new time level
    real* __restrict__ D = diag.data();
    real* __restrict__ R = rhs.data();

    // Values behind coupled patches lag by one sweep. A steady iteration can
    // live with that; a time step cannot and repeats the sweep until they agree.
    const bool agree = !steady_ && returnReduce(nLag_, sumOp<label>()) > 0;
    // With positiveTimeStep what they differ by, as mass is lost with it, is
    // as small as rounding allows
    const label nSweeps =
        agree ? max(nSweeps_, label(positiveStep_ ? 500 : 20)) : nSweeps_;
    const scalar same =
        positiveStep_
      ? max(scalar(1e-10), 10*scalar(std::numeric_limits<real>::epsilon()))
      : 1e-5;

    bool agreed = !agree;
    for (label sweep = 0; sweep < nSweeps; ++sweep)
    {
        if (sweep && (nHalo_ || agree))
        {
            scalar lag = 0, size = 0;
            if (agree)
            {
                std::copy
                (
                    halo_.cbegin(), halo_.cbegin() + std::size_t(nHalo_)*nk,
                    haloFace_.begin()
                );
            }
            if (nHalo_) exchangeCells(df_.cdata(), nk, 0, nk, halo_.data());
            if (agree)
            {
                const std::size_t n = std::size_t(nHalo_)*nk;
                for (std::size_t j = 0; j < n; ++j)
                {
                    lag = max(lag, scalar(mag(halo_[j] - haloFace_[j])));
                    size = max(size, scalar(mag(halo_[j])));
                }
                reduce(lag, maxOp<scalar>());
                reduce(size, maxOp<scalar>());
                if (lag <= same*size)
                {
                    agreed = true;
                    break;
                }
            }
        }

        for (const label c : order_[b])
        {
            const real* __restrict__ nu = ofBin(nu_, c, k0, nk);
            const real* __restrict__ r = res(c);
            real* __restrict__ d = df_.data() + std::size_t(c)*nk;
            const real v = V[c];

            #pragma omp simd
            for (label k = 0; k < nk; ++k)
            {
                D[k] = v*(theta*nu[k] + dtInv);
                R[k] = r[k];
            }

            for (label p = csrStart_[c]; p < csrStart_[c + 1]; ++p)
            {
                const label nb = csrNbr_[p];
                const vec S(csrArea_[p]);

                if (nb == -1)
                {
                    #pragma omp simd
                    for (label k = 0; k < nk; ++k)
                    {
                        const real phi = S.x*cx[k] + S.y*cy[k] + S.z*cz[k];
                        D[k] += phi > 0 ? theta*phi : 0;
                    }
                }
                else
                {
                    const real* __restrict__ dn =
                        nb >= 0
                      ? df_.cdata() + std::size_t(nb)*nk
                      : halo_.cdata() + std::size_t(-2 - nb)*nk;

                    #pragma omp simd
                    for (label k = 0; k < nk; ++k)
                    {
                        const real phi = S.x*cx[k] + S.y*cy[k] + S.z*cz[k];
                        D[k] += phi > 0 ? theta*phi : 0;
                        R[k] -= phi > 0 ? 0 : theta*phi*dn[k];
                    }
                }
            }

            #pragma omp simd
            for (label k = 0; k < nk; ++k) d[k] = R[k]/(D[k] + real(1e-36));
        }
    }


    if (positiveStep_ && !agreed)
    {
        FatalErrorInFunction
            << "Coupled boundary sweeps did not agree within " << nSweeps
            << " iterations in velocity bin " << b
            << ". Reduce deltaT or increase nSweeps." << exit(FatalError);
    }

    // Update. In a steady run the first steps after a change of scheme can
    // overshoot below zero; such a node keeps a tenth of its value instead. The
    // converged f is not negative beyond the small ringing of the spectral
    // gain, which is let through, so this acts on the path only. A time step
    // is never changed, since that would add mass and energy. With a face value
    // beta f_cell, 0 < beta < 2, the local iteration factor is
    // 1 - relaxation*beta: a value below one is needed where beta comes close
    // to 2.

    const bool keep = steady_;
    if (b == 0) nHeld_ = 0;

    for (label c = 0; c < nC; ++c)
    {
        real* __restrict__ f = cell(c);
        real* __restrict__ d = df_.data() + std::size_t(c)*nk;
        const real floor =
            -1e-6*rho_[c]/(::pow(theta_[c], 1.5)*grid_->f0());
        const real relax = damp_.size() ? relax_*damp_[c] : relax_;

        label held = 0;
        #pragma omp simd reduction(+:held)
        for (label k = 0; k < nk; ++k)
        {
            const real dk = relax*d[k];
            const bool over = keep && f[k] > 0 && f[k] + dk < floor;
            d[k] = over ? real(-0.9)*f[k] : dk;
            f[k] += d[k];
            held += over;
        }
        nHeld_ += held;
        if (positiveStep_)
        {
            // Rounding: a node that is left empty may be below zero by it
            const real tiny = std::numeric_limits<real>::epsilon()*32;
            const real* __restrict__ f0 = fStart_.cdata() + c*nK + k0;
            #pragma omp simd
            for (label k = 0; k < nk; ++k)
            {
                const bool none = f[k] < 0 && f[k] >= -tiny*f0[k];
                f[k] = none ? 0 : f[k];
                d[k] = none ? -f0[k] : d[k];
            }
        }
        addDrift(c, d, nk);

        if (dfMom_.size())
        {
            addMoments(c, k0, nk, d, dfMom_.data() + nMom_*c);
        }
        else if (lag_.size())
        {
            // V int (1, c, c^2/2) nu df: what the new f is short of
            // conservation, because the gain lags behind the loss. With a
            // centred step the collision term itself is extrapolated in time
            // and no longer exactly conservative for f.
            const real* __restrict__ nu = ofBin(nu_, c, k0, nk);
            const real* __restrict__ G = ofBin(gain_, c, k0, nk);
            // So it is for the later passes of a step that is repeated.
            const bool centred = centred_ || stepPass_ > 1;
            const scalar half = centred_ ? 0.5 : 0;
            scalar m0 = 0, mx = 0, my = 0, mz = 0, me = 0;

            #pragma omp simd reduction(+:m0,mx,my,mz,me)
            for (label k = 0; k < nk; ++k)
            {
                const scalar g =
                    centred
                  ? scalar(nu[k])*(f[k] - half*scalar(d[k])) - scalar(G[k])
                  : scalar(nu[k])*d[k];
                const scalar x = cx[k], y = cy[k], z = cz[k];
                m0 += g; mx += g*x; my += g*y; mz += g*z;
                me += g*(x*x + y*y + z*z);
            }
            const scalar w = grid_->w()*V[c];
            scalar* m = lag_.data() + 5*c;
            m[0] += w*m0; m[1] += w*mx; m[2] += w*my; m[3] += w*mz;
            m[4] += 0.5*w*me;
        }
    }

    forAll(bm, patchi)
    {
        if (bStart_[patchi] < 0) continue;
        const labelUList& fc = bm[patchi].faceCells();
        const vectorField& S = Sf.boundaryField()[patchi];

        forAll(fc, i)
        {
            const real* __restrict__ d = df_.cdata() + std::size_t(fc[i])*nk;
            real* __restrict__ fF = bnd(bStart_[patchi] + i);
            const vec s(S[i]);

            #pragma omp simd
            for (label k = 0; k < nk; ++k)
            {
                const real phi = s.x*cx[k] + s.y*cy[k] + s.z*cz[k];
                fF[k] += phi > 0 ? d[k] : 0;
            }
        }
    }
}


template<class ParcelType>
template<class Type>
void Foam::BoltzmannCloud<ParcelType>::exchangeCells
(
    const Type* cellData,
    const label stride,
    const label offset,
    const label nk,
    Type* halo
) const
{
    const fvBoundaryMesh& bm = mesh_.boundary();
    List<Type> send(nHalo_*nk);

    forAll(bm, patchi)
    {
        if (hStart_[patchi] < 0) continue;
        checkCoupled(bm[patchi]);

        // A cyclic patch sends the cells of its neighbour patch to itself
        const labelUList& fc =
            isA<cyclicFvPatch>(bm[patchi])
          ? refCast<const cyclicFvPatch>(bm[patchi]).neighbFvPatch().faceCells()
          : bm[patchi].faceCells();

        forAll(fc, i)
        {
            const Type* p = cellData + std::size_t(fc[i])*stride + offset;
            std::copy
            (
                p, p + nk, send.data() + std::size_t(hStart_[patchi] + i)*nk
            );
        }
    }

    const label nReq = Pstream::nRequests();
    forAll(bm, patchi)
    {
        if (hStart_[patchi] < 0 || !bm[patchi].size()) continue;
        const std::size_t h = std::size_t(hStart_[patchi])*nk;
        const std::size_t n = std::size_t(bm[patchi].size())*nk;

        if (isA<processorFvPatch>(bm[patchi]))
        {
            const processorPolyPatch& pp =
                refCast<const processorFvPatch>(bm[patchi]).procPolyPatch();
            UIPstream::read
            (
                Pstream::commsTypes::nonBlocking, pp.neighbProcNo(),
                reinterpret_cast<char*>(halo + h), n*sizeof(Type),
                pp.tag(), pp.comm()
            );
            UOPstream::write
            (
                Pstream::commsTypes::nonBlocking, pp.neighbProcNo(),
                reinterpret_cast<const char*>(send.cdata() + h),
                n*sizeof(Type), pp.tag(), pp.comm()
            );
        }
        else
        {
            std::copy(send.cdata() + h, send.cdata() + h + n, halo + h);
        }
    }
    Pstream::waitRequests(nReq);
}


template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::exchangeFaces
(
    const label nk,
    const real* send,
    real* recv
) const
{
    const fvBoundaryMesh& bm = mesh_.boundary();
    const label nReq = Pstream::nRequests();

    forAll(bm, patchi)
    {
        if (hStart_[patchi] < 0 || !bm[patchi].size()) continue;
        const std::size_t h = std::size_t(hStart_[patchi])*nk;
        const std::size_t n = std::size_t(bm[patchi].size())*nk;

        if (isA<processorFvPatch>(bm[patchi]))
        {
            const processorPolyPatch& pp =
                refCast<const processorFvPatch>(bm[patchi]).procPolyPatch();
            UIPstream::read
            (
                Pstream::commsTypes::nonBlocking, pp.neighbProcNo(),
                reinterpret_cast<char*>(recv + h), n*sizeof(real),
                pp.tag(), pp.comm()
            );
            UOPstream::write
            (
                Pstream::commsTypes::nonBlocking, pp.neighbProcNo(),
                reinterpret_cast<const char*>(send + h), n*sizeof(real),
                pp.tag(), pp.comm()
            );
        }
        else
        {
            const label nbr =
                refCast<const cyclicFvPatch>(bm[patchi]).neighbPatchID();
            const std::size_t hn = std::size_t(hStart_[nbr])*nk;
            std::copy(send + hn, send + hn + n, recv + h);
        }
    }
    Pstream::waitRequests(nReq);
}


// ************************************************************************* //
