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

#include "BoltzmannCloud.H"
#include "quietFpe.H"
#include "BinaryCollisionModel.H"
#include "WallInteractionModel.H"
#include "InflowBoundaryModel.H"
#include "constants.H"
#include "wallPolyPatch.H"
#include "emptyPolyPatch.H"
#include "symmetryPolyPatch.H"
#include "symmetryPlanePolyPatch.H"
#include "cyclicFvPatch.H"
#include "Switch.H"
#include "Tuple2.H"
#include "cpuTime.H"
#include <algorithm>
#include <cmath>
#include <queue>
#include <vector>
#if defined(__SSE2__)
    #include <xmmintrin.h>
#endif

using namespace Foam::constant;

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::buildConstProps()
{
    Info<< nl << "Constructing constant properties for" << endl;
    constProps_.setSize(typeIdList_.size());

    const dictionary& moleculeProperties =
        particleProperties_.subDict("moleculeProperties");

    forAll(typeIdList_, i)
    {
        const word& id = typeIdList_[i];

        Info<< "    " << id << endl;

        constProps_[i] = typename ParcelType::constantProperties
        (
            moleculeProperties.subDict(id)
        );
    }

    if (typeIdList_.size() != 1)
    {
        FatalIOErrorInFunction(particleProperties_)
            << "one species only for now; typeIdList " << typeIdList_
            << exit(FatalIOError);
    }
}


template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::sortPatches()
{
    const polyBoundaryMesh& pbm = mesh_.boundaryMesh();
    DynamicList<label> walls, inflow, symmetry;
    patchAxis_.setSize(pbm.size(), -1);

    forAll(pbm, patchi)
    {
        const polyPatch& pp = pbm[patchi];

        if (isA<wallPolyPatch>(pp)) walls.append(patchi);
        else if (isA<symmetryPolyPatch>(pp) || isA<symmetryPlanePolyPatch>(pp))
        {
            symmetry.append(patchi);
        }
        else if (isType<polyPatch>(pp)) inflow.append(patchi);
        else if (!pp.coupled() && !isA<emptyPolyPatch>(pp))
        {
            FatalErrorInFunction
                << "patch " << pp.name() << " of type " << pp.type()
                << " is not supported" << exit(FatalError);
        }

        // Axis of a plane patch, the same on all processes
        label axis = -1;
        const vectorField n(mesh_.boundary()[patchi].nf());
        forAll(n, i)
        {
            label a = 0;
            for (label d = 1; d < 3; ++d) if (mag(n[i][d]) > mag(n[i][a])) a = d;
            if (mag(mag(n[i][a]) - 1) > 1e-6 || (axis >= 0 && axis != a)) a = 3;
            axis = max(axis, a);
            if (axis == 3) break;
        }
        patchAxis_[patchi] = axis == 3 ? -1 : axis;
    }

    wallPatches_ = walls;
    inflowPatches_ = inflow;
    symmetryPatches_ = symmetry;
}


template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::setScales()
{
    const scalar R = constProps_[0].R();

    // Start state
    scalar tMax = 0, tMin = GREAT, m0 = 0;
    vector uMax(Zero), mU(Zero);
    scalar mT = 0;
    forAll(rho_, c)
    {
        tMax = max(tMax, theta_[c] + magSqr(U_[c])/5);
        tMin = min(tMin, theta_[c]);
        if (mag(U_[c]) > mag(uMax)) uMax = U_[c];
        const scalar m = rho_[c]*mesh_.V()[c];
        m0 += m; mU += m*U_[c]; mT += m*theta_[c];
    }

    // Free stream, mean over the faces
    scales_.inflow = false;
    scalar sA = 0, sR = 0, sT = 0;
    vector sU(Zero);
    if (inflowBoundaryModel_.valid())
    {
        for (const label patchi : inflowPatches_)
        {
            const scalarField& S = mesh_.magSf().boundaryField()[patchi];
            forAll(S, i)
            {
                const gasState s(inflowBoundaryModel_->state(patchi, i));
                if (!(s.rho > 0)) continue;
                sA += S[i]; sR += S[i]*s.rho; sU += S[i]*s.U; sT += S[i]*s.theta;
                tMax = max(tMax, s.theta + magSqr(s.U)/5);
                tMin = min(tMin, s.theta);
                if (mag(s.U) > mag(uMax)) uMax = s.U;
            }
        }
    }

    scalar tWall = GREAT;
    for (const label patchi : wallPatches_)
    {
        const scalarField& T = boundaryT_.boundaryField()[patchi];
        const vectorField& U = boundaryU_.boundaryField()[patchi];
        forAll(T, i)
        {
            if (!(T[i] > 0))
            {
                FatalErrorInFunction
                    << "boundaryT is " << T[i] << " K on wall "
                    << mesh_.boundary()[patchi].name() << exit(FatalError);
            }
            tWall = min(tWall, R*T[i]);
            tMax = max(tMax, R*T[i] + magSqr(U[i])/5);
        }
    }

    reduce(tMax, maxOp<scalar>());
    reduce(tMin, minOp<scalar>());
    reduce(tWall, minOp<scalar>());
    reduce(m0, sumOp<scalar>());
    reduce(mU, sumOp<vector>());
    reduce(mT, sumOp<scalar>());
    reduce(sA, sumOp<scalar>());
    reduce(sR, sumOp<scalar>());
    reduce(sU, sumOp<vector>());
    reduce(sT, sumOp<scalar>());
    reduce(uMax, maxMagSqrOp<vector>());

    scales_.thetaMax = tMax;
    scales_.walls = tWall < GREAT;
    scales_.thetaWall = scales_.walls ? tWall : tMin;
    scales_.inflow = sA > 0;
    scales_.freeStream.rho = scales_.inflow ? sR/sA : m0/gSum(mesh_.V());
    scales_.freeStream.U = scales_.inflow ? sU/sA : mU/m0;
    scales_.freeStream.theta = scales_.inflow ? sT/sA : mT/m0;
    scales_.U = uMax;

    scalar spread = 0;
    if (scales_.inflow)
    {
        const gasState& m = scales_.freeStream;
        for (const label patchi : inflowPatches_)
        {
            forAll(mesh_.magSf().boundaryField()[patchi], i)
            {
                const gasState s(inflowBoundaryModel_->state(patchi, i));
                if (!(s.rho > 0)) continue;
                spread = max(spread, mag(s.theta/m.theta - 1));
                spread = max(spread, mag(s.U - m.U)/Foam::sqrt(m.theta));
            }
        }
        reduce(spread, maxOp<scalar>());
    }
    scales_.uniform = spread < 1e-3;
}


template<class ParcelType>
Foam::FixedList<bool, 3>
Foam::BoltzmannCloud<ParcelType>::evenDirections() const
{
    // f is even in an empty mesh direction if nothing moves along it
    const labelVector geom(mesh_.geometricD());
    FixedList<bool, 3> even(false);

    for (direction d = 0; d < 3; ++d)
    {
        scalar um = 0;
        forAll(U_, c) um = max(um, mag(U_[c][d]));
        forAll(boundaryU_.boundaryField(), patchi)
        {
            const vectorField& ub = boundaryU_.boundaryField()[patchi];
            forAll(ub, i) um = max(um, mag(ub[i][d]));
        }
        reduce(um, maxOp<scalar>());
        even[d] = geom[d] < 0 && um < 1e-9*Foam::sqrt(scales_.thetaMax);
    }
    return even;
}


template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::setVelocityGrid()
{
    // Every collision model can bring its own grid
    const word model(particleProperties_.get<word>("BinaryCollisionModel"));
    const dictionary coeffs(particleProperties_.subOrEmptyDict(model + "Coeffs"));
    const dictionary dict
    (
        coeffs.found("velocityGrid")
      ? coeffs.subDict("velocityGrid")
      : particleProperties_.subOrEmptyDict("velocityGrid")
    );
    const word type(dict.getOrDefault<word>("type", "ball"));
    if (type != "ball" && type != "lattice")
    {
        FatalIOErrorInFunction(dict)
            << "type " << type << ": choose ball or lattice"
            << exit(FatalIOError);
    }
    const caseScales& s = scales_;
    const scalar aMax = Foam::sqrt(s.thetaMax);
    const scalar aFree = Foam::sqrt(s.freeStream.theta);

    // 1 in isothermal flow, 0 in the hypersonic limit
    const scalar iso = min(s.freeStream.theta/s.thetaMax, scalar(1));

    velocityGridSize size;
    size.centre = s.U/8;
    size.nodes = 0;

    // Planes of symmetry normal to an axis are exact on a grid that is
    // symmetric about them
    boolList plane(3, false);
    for (const label patchi : symmetryPatches_)
    {
        if (patchAxis_[patchi] >= 0) plane[patchAxis_[patchi]] = true;
    }
    for (direction d = 0; d < 3; ++d)
    {
        if (returnReduce(bool(plane[d]), orOp<bool>())) size.centre[d] = 0;
    }
    dict.readIfPresent("centre", size.centre);

    // A gas at rest leaves the rounding of its momentum here. The nodes of the
    // distribution that is read from a file must be the same to the last digit
    for (direction d = 0; d < 3; ++d)
    {
        if (mag(size.centre[d]) < 1e-9*aMax) size.centre[d] = 0;
    }

    size.radius = max
    (
        (4.5 + 1.5*iso)*aMax + mag(s.U)/8,
        mag(s.U - size.centre) + (4.5 + 1.5*iso)*aFree
    );
    dict.readIfPresent("radius", size.radius);

    size.spacing = (1.2 - 0.55*iso)*aFree;
    if (s.walls) size.spacing = min(size.spacing, 0.65*Foam::sqrt(s.thetaWall));
    dict.readIfPresent("spacing", size.spacing);

    size.halfWidth = 1.65*size.radius;
    dict.readIfPresent("halfWidth", size.halfWidth);

    size.refineBins =
        dict.getOrDefault<Switch>("refineBins", mesh_.nGeometricD() == 3);
    size.blockNodes = dict.getOrDefault<label>("blockNodes", 512);
    const word fluxes(dict.getOrDefault<word>("oneSidedFluxes", "corrected"));
    if (fluxes != "plain" && fluxes != "corrected" && fluxes != "limited")
    {
        FatalIOErrorInFunction(dict)
            << "oneSidedFluxes " << fluxes
            << ": choose plain, corrected or limited" << exit(FatalIOError);
    }
    limited_ = fluxes == "limited";
    corrected_ = limited_ || fluxes == "corrected";
    // Limit cycles on a coarse wedge can survive the usual 0.7 relaxation.
    // Only the optional limited flux changes the default. Respect user input.
    if (limited_ && steady_)
    {
        relax_ = solution_.getOrDefault<scalar>("relaxation", 0.5);
        Info<< "Limited one-sided fluxes, relaxation = " << relax_ << endl;
    }
    if (limited_ && !steady_)
    {
        FatalIOErrorInFunction(dict)
            << "oneSidedFluxes limited is for steady runs. Choose corrected"
            << " for time steps" << exit(FatalIOError);
    }

    if (type == "lattice")
    {
        size.nodes = dict.get<label>("nodes");
        size.spacing = dict.get<scalar>("spacing");
        size.centre = vector(dict.getOrDefault<scalar>("shift", 0), 0, 0);
    }

    grid_.reset
    (
        new VelocityGrid<real>
        (
            size, mesh_.geometricD(), evenDirections(), s.freeStream.theta,
            max(gMax(rho_), s.freeStream.rho)
        )
    );
    grid_->write(Info);
    if (!size.nodes && size.spacing > 1.7*aFree)
    {
        Info<< "    --> the spacing is " << size.spacing/aFree
            << " sqrt(R T) of the free stream; above 1.7 the nodes hold its"
            << " temperature poorly, above 2 not at all" << endl;
    }

    if (size.nodes)
    {
        // Some densities, velocities and temperatures do not exist on a lattice
        realList M(grid_->size());
        for (const bool wall : {false, true})
        {
            if (wall && !s.walls) continue;
            gasState e(s.freeStream);
            if (wall) { e.U = Zero; e.theta = s.thetaWall; }
            grid_->maxwellian(e, M.data());
            const gasState g(grid_->state(M.cdata()));
            const scalar off =
                mag(g.rho/e.rho - 1) + mag(g.U - e.U)/Foam::sqrt(e.theta)
              + mag(g.theta/e.theta - 1);
            if (!(off < 1e-4))
            {
                FatalErrorInFunction
                    << "the lattice cannot hold a gas of " << e.theta
                      /constProps_[0].R() << " K at " << e.U << " m/s ("
                    << (wall ? "wall" : "free stream") << "): it has "
                    << g.theta/constProps_[0].R() << " K at " << g.U << nl
                    << "Use a finer spacing or more nodes." << exit(FatalError);
            }
        }
    }

    const scalar nDof = scalar(returnReduce(mesh_.nCells(), sumOp<label>()))
       *grid_->size();
    Info<< "    " << returnReduce(mesh_.nCells(), sumOp<label>())
        << " cells x " << grid_->size() << " parcels = " << nDof
        << " unknowns" << endl;
}


template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::setGeometry()
{
    const fvBoundaryMesh& bm = mesh_.boundary();
    bStart_.setSize(bm.size(), -1);
    hStart_.setSize(bm.size(), -1);
    nBnd_ = 0;
    nHalo_ = 0;
    nLag_ = 0;

    for (const labelList* l : {&wallPatches_, &inflowPatches_, &symmetryPatches_})
    {
        for (const label patchi : *l)
        {
            bStart_[patchi] = nBnd_;
            nBnd_ += bm[patchi].size();
        }
    }
    forAll(bm, patchi)
    {
        if (bm[patchi].coupled())
        {
            hStart_[patchi] = nHalo_;
            nHalo_ += bm[patchi].size();
        }
    }
    facePatch_.setSize(nBnd_, -1);
    forAll(bm, patchi)
    {
        if (bStart_[patchi] < 0) continue;
        forAll(bm[patchi], i) facePatch_[bStart_[patchi] + i] = patchi;
    }

    // Faces of each cell: internal, boundary and coupled; not the empty ones
    const label nC = mesh_.nCells();
    const labelUList& own = mesh_.owner();
    const labelUList& nei = mesh_.neighbour();

    labelList count(nC, 0);
    for (label i = 0; i < mesh_.nInternalFaces(); ++i)
    {
        ++count[own[i]];
        ++count[nei[i]];
    }
    forAll(bm, patchi)
    {
        if (bStart_[patchi] < 0 && hStart_[patchi] < 0) continue;
        const labelUList& fc = bm[patchi].faceCells();
        forAll(fc, i) ++count[fc[i]];
    }

    csrStart_.setSize(nC + 1);
    csrStart_[0] = 0;
    for (label c = 0; c < nC; ++c) csrStart_[c + 1] = csrStart_[c] + count[c];
    csrNbr_.setSize(csrStart_[nC]);
    csrArea_.setSize(csrStart_[nC]);
    csrBnd_.setSize(csrStart_[nC], -1);
    csrDist_.setSize(csrStart_[nC], 0.0);

    labelList pos(csrStart_);
    for (label i = 0; i < mesh_.nInternalFaces(); ++i)
    {
        const vector& S = mesh_.Sf()[i];
        const scalar d = mag((mesh_.C()[nei[i]] - mesh_.C()[own[i]]) & S)/mag(S);
        label p = pos[own[i]]++;
        csrNbr_[p] = nei[i];
        csrArea_[p] = S;
        csrDist_[p] = d;
        p = pos[nei[i]]++;
        csrNbr_[p] = own[i];
        csrArea_[p] = -S;
        csrDist_[p] = d;
    }
    forAll(bm, patchi)
    {
        if (bStart_[patchi] < 0 && hStart_[patchi] < 0) continue;
        const labelUList& fc = bm[patchi].faceCells();
        const vectorField& S = mesh_.Sf().boundaryField()[patchi];
        const vectorField delta(bm[patchi].delta());

        // Behind a cyclic face of a mesh one cell thick lies the same cell:
        // what leaves through one face comes in through the other, and the
        // sweeps need not see either
        const labelUList* self =
            isA<cyclicFvPatch>(bm[patchi])
          ? &refCast<const cyclicFvPatch>(bm[patchi]).neighbFvPatch().faceCells()
          : nullptr;

        forAll(fc, i)
        {
            const label p = pos[fc[i]]++;
            const bool same = self && (*self)[i] == fc[i];
            if (hStart_[patchi] >= 0 && !same) ++nLag_;
            csrArea_[p] = same ? vector(Zero) : S[i];
            csrDist_[p] = mag(delta[i] & S[i])/mag(S[i]);
            if (hStart_[patchi] >= 0) csrNbr_[p] = -2 - (hStart_[patchi] + i);
            else
            {
                csrNbr_[p] = -1;
                csrBnd_[p] = bStart_[patchi] + i;
            }
        }
    }

    // Stencils of the limited linear face values: the faces and neighbours of
    // the cell, those behind coupled patches numbered from nC on
    slopes_.clear();
    if (scheme_ == transportScheme::limitedLinear)
    {
        if (!(linearFraction_ > 0 && linearFraction_ <= 1))
        {
            FatalIOErrorInFunction(particleProperties_)
                << "linearFraction must lie in (0, 1]" << exit(FatalIOError);
        }
        auto triplet = [](const vector& v)
        {
            return eb::Vec{{v.x(), v.y(), v.z()}};
        };
        const eb::Vec none{{0, 0, 0}};
        std::vector<eb::Side> side(csrNbr_.size(), eb::Side{-1, none, none});

        pos = SubList<label>(csrStart_, nC);
        for (label i = 0; i < mesh_.nInternalFaces(); ++i)
        {
            for (const labelPair& e : {labelPair(own[i], nei[i]), labelPair(nei[i], own[i])})
            {
                const label c = e.first(), nb = e.second();
                side[pos[c]++] = eb::Side
                {
                    int(nb), triplet(mesh_.Cf()[i] - mesh_.C()[c]),
                    triplet(mesh_.C()[nb] - mesh_.C()[c])
                };
            }
        }
        forAll(bm, patchi)
        {
            if (bStart_[patchi] < 0 && hStart_[patchi] < 0) continue;
            const labelUList& fc = bm[patchi].faceCells();
            const vectorField& X = mesh_.Cf().boundaryField()[patchi];
            const vectorField delta(bm[patchi].delta());
            forAll(fc, i)
            {
                const label p = pos[fc[i]]++;
                const eb::Vec toFace(triplet(X[i] - mesh_.C()[fc[i]]));
                if (hStart_[patchi] < 0) side[p] = eb::Side{-1, toFace, none};
                else if (magSqr(csrArea_[p]) > 0)
                {
                    side[p] = eb::Side
                    {
                        int(nC + hStart_[patchi] + i), toFace, triplet(delta[i])
                    };
                }
            }
        }

        slopes_.reserve(side.size());
        for (label c = 0; c < nC; ++c)
        {
            std::vector<eb::Side> all;
            for (label p = csrStart_[c]; p < csrStart_[c + 1]; ++p)
            {
                if (magSqr(csrArea_[p]) > 0) all.push_back(side[p]);
            }
            for (label p = csrStart_[c]; p < csrStart_[c + 1]; ++p)
            {
                slopes_.emplace_back(all, side[p]);
            }
        }
    }

    // Arrays
    nkMax_ = 0;
    for (label b = 0; b < grid_->nBins(); ++b)
    {
        nkMax_ = max(nkMax_, grid_->binStart(b + 1) - grid_->binStart(b));
    }

    const std::size_t nk = grid_->size();
    if (std::size_t(nC)*nk > std::size_t(labelMax))
    {
        FatalErrorInFunction
            << nC << " cells x " << label(nk) << " parcels exceed the "
            << "address range of 32-bit labels on one process." << nl
            << "Use more processes or a 64-bit label build (WM_LABEL_SIZE=64)."
            << exit(FatalError);
    }
    f_.setSize(nC*nk);

    // Relaxation models and free flight: gain and loss of one bin at a time
    binwise_ =
        steady_ && !surrogateModel_.valid()
     && (!binaryCollision().active() || binaryCollision().pointwise());
    gain_.setSize(nC*(binwise_ ? std::size_t(nkMax_) : nk));
    nu_.setSize(gain_.size());
    if (binwise_ && binaryCollision().active())
    {
        terms_.setSize(nC);
        factors_.setSize(std::size_t(6)*grid_->nodes()*nC);
    }
    fb_.setSize(nBnd_*nk, real(0));

    const bool gradients =
        scheme_ != transportScheme::upwind
     && scheme_ != transportScheme::limitedLinear;

    // Mirror images behind symmetry planes, on nodes that map onto each other
    iStart_.setSize(bm.size(), -1);
    label nImages = 0;
    if (gradients && solution_.getOrDefault<Switch>("imageCells", true))
    {
        for (const label patchi : symmetryPatches_)
        {
            const label a = patchAxis_[patchi];
            if (a < 0 || grid_->mirror(a).empty()) continue;
            iStart_[patchi] = nImages;
            nImages += bm[patchi].size();
        }
    }
    image_.setSize(std::size_t(nImages)*nk);
    // limitedJumpFluxes() works in the room of the gradients
    grad_.setSize(gradients || limited_ ? 3*nC*nkMax_ : 0);
    res_.setSize(nC*nkMax_);
    df_.setSize(nC*nkMax_);
    halo_.setSize(nHalo_*nkMax_);
    haloFace_.setSize(nHalo_*nkMax_);
    sendFace_.setSize(nHalo_*nkMax_);

    const scalar bytes =
        sizeof(real)
       *(
            scalar(f_.size()) + gain_.size() + nu_.size() + fb_.size()
          + image_.size()
          + grad_.size() + res_.size() + df_.size() + 3.0*halo_.size()
        );
    Info<< "    arrays of the parcels: "
        << returnReduce(bytes, sumOp<scalar>())/1e9 << " GB in all" << endl;
}


template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::setSweepOrder()
{
    // Topological order of the upwind graph for the mean direction of each
    // bin; cycles are cut at the most upstream cell that is left.
    const label nC = mesh_.nCells(), nI = mesh_.nInternalFaces();
    const labelUList& own = mesh_.owner();
    const labelUList& nei = mesh_.neighbour();
    const vectorField& S = mesh_.Sf().primitiveField();
    const vectorField& C = mesh_.C().primitiveField();

    order_.setSize(grid_->nBins());
    label nCut = 0;

    forAll(order_, b)
    {
        const vector d(grid_->binDirection(b));
        const scalarField proj(C & d);

        labelList wait(nC, 0);
        for (label i = 0; i < nI; ++i)
        {
            const scalar p = S[i] & d;
            if (p > 0) ++wait[nei[i]]; else if (p < 0) ++wait[own[i]];
        }

        typedef std::pair<scalar, label> item;
        std::priority_queue<item, std::vector<item>, std::greater<item>> ready;
        forAll(wait, c) if (wait[c] == 0) ready.push(item(proj[c], c));

        labelList byProj;
        sortedOrder(proj, byProj);
        label next = 0;
        boolList done(nC, false);
        labelList& o = order_[b];
        o.setSize(nC);

        for (label n = 0; n < nC; )
        {
            label c = -1;
            if (!ready.empty())
            {
                c = ready.top().second;
                ready.pop();
                if (done[c]) continue;
            }
            else
            {
                while (done[byProj[next]]) ++next;
                c = byProj[next];
                ++nCut;
            }
            done[c] = true;
            o[n++] = c;

            for (label p = csrStart_[c]; p < csrStart_[c + 1]; ++p)
            {
                const label nb = csrNbr_[p];
                if (nb < 0 || done[nb]) continue;
                if ((csrArea_[p] & d) > 0 && --wait[nb] == 0)
                {
                    ready.push(item(proj[nb], nb));
                }
            }
        }
    }

    reduce(nCut, sumOp<label>());
    if (nCut)
    {
        Info<< "    " << nCut << " cyclic dependencies of the sweeps cut"
            << endl;
    }
}


template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::initialise
(
    const dictionary& dict
)
{
    Info<< nl << "Initialising parcels" << endl;

    const dictionary& numberDensitiesDict = dict.subDict("numberDensities");
    const wordList molecules(numberDensitiesDict.toc());
    if (molecules.size() != 1 || molecules[0] != typeIdList_[0])
    {
        FatalIOErrorInFunction(numberDensitiesDict)
            << "numberDensities " << molecules << " does not match typeIdList "
            << typeIdList_ << exit(FatalIOError);
    }

    rho_ =
        constProps_[0].mass()*numberDensitiesDict.get<scalar>(molecules[0]);
    U_ = dict.get<vector>("velocity");
    theta_ = constProps_[0].R()*dict.get<scalar>("temperature");
}


template<class ParcelType>
Foam::gasState
Foam::BoltzmannCloud<ParcelType>::state(const label celli) const
{
    gasState s;
    s.rho = rho_[celli];
    s.U = U_[celli];
    s.theta = theta_[celli];
    return s;
}


template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::setDistribution()
{
    const label nk = grid_->size();
    mass0_ = gSum(rho_*mesh_.V());

    const word check(initialMomentsMode());
    std::vector<initialMoments::record> cells;
    scalar seconds = 0;

    restarted_ = readParcels();
    if (restarted_)
    {
        Info<< "Parcels read from time " << mesh_.time().timeName() << endl;
        if (check != "off")
        {
            Info<< "Initial moments: mode " << check << " skipped, only a start"
                << " from the fields is a Maxwellian" << endl;
        }
    }
    else
    {
        forAll(rho_, c)
        {
            grid_->maxwellian(state(c), f_.data() + std::size_t(c)*nk);
        }
        if (check != "off")
        {
            const cpuTime timer;
            matchInitialMoments(check, cells);
            seconds = timer.elapsedCpuTime();
        }
    }

    // First face values: those of the cell for the molecules that arrive
    forAll(bStart_, patchi)
    {
        if (bStart_[patchi] < 0) continue;
        const labelUList& fc = mesh_.boundary()[patchi].faceCells();
        forAll(fc, i)
        {
            const real* f = f_.cdata() + std::size_t(fc[i])*nk;
            std::copy(f, f + nk, boundaryF(patchi, i));
        }
    }
    inflowBoundary().inflow();
    wallInteractions();
    fixMass();
    if (!restarted_ && check != "off")
    {
        reportInitialMoments(check, cells, seconds);
    }
    updateState();
}


template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::updateState()
{
    const label nk = grid_->size();
    scalar neg = 0, pos = 0;
    label nEmptied = 0;

    forAll(rho_, c)
    {
        const real* f = f_.cdata() + std::size_t(c)*nk;
        gasState s(grid_->state(f));

        if (steady_ && !(s.rho > 0 && s.theta > 0))
        {
            // On the way to the steady state a cell can lose nearly all of its
            // gas in one step, behind a body for instance. The small values
            // below zero that an update lets through, measured by the gas
            // before the step, then outweigh the rest: they go.
            real* g = f_.data() + std::size_t(c)*nk;
            for (label k = 0; k < nk; ++k) g[k] = max(g[k], real(0));
            s = grid_->state(f);
            ++nEmptied;
        }

        if (!(s.rho > 0) || !(s.theta > 0))
        {
            FatalErrorInFunction
                << "cell " << c << " at " << mesh_.C()[c] << ": density "
                << s.rho << ", temperature " << s.theta/constProps_[0].R()
                << exit(FatalError);
        }
        rho_[c] = s.rho;
        U_[c] = s.U;
        theta_[c] = s.theta;

        scalar n = 0;
        #pragma omp simd reduction(+:n)
        for (label k = 0; k < nk; ++k) n += f[k] < 0 ? -scalar(f[k]) : scalar(0);
        neg += n*grid_->w()*mesh_.V()[c];
        pos += s.rho*mesh_.V()[c];
    }
    if (steady_ && returnReduce(nEmptied, sumOp<label>()))
    {
        Info<< "    Emptied in this step            = "
            << returnReduce(nEmptied, sumOp<label>())
            << " cells, values below zero dropped there" << endl;
    }
    negative_ =
        returnReduce(neg, sumOp<scalar>())/returnReduce(pos, sumOp<scalar>());
}


template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::collisions()
{
    full_ = true;
    if (!binaryCollision().active())
    {
        std::fill(gain_.begin(), gain_.end(), real(0));
        std::fill(nu_.begin(), nu_.end(), real(0));
        return;
    }

    const label nk = grid_->size();
    const bool two = surrogateModel_.valid();

    // The surrogate until the flow is there, or until it gets no further
    // because some cell does not come to rest; then the full integral, and
    // again when the change has dropped far enough or after fullInterval steps.
    // While more gas enters than leaves the flow is still on its way, and the
    // full integral would only make the way expensive
    const bool underway =
        massBalance_ > 0.01 && macroStart_ < macroCFL_
     && nIter_ < 5*surrogateStart_;
    const bool there =
        change_ < max(surrogateTol_, 1e-3*changeMax_)
     || (startBest_ < 0.1 && nIter_ - startBestAt_ >= 12 && !underway);
    const bool alone =
        two && lastFull_ < 0 && (nIter_ < surrogateStart_ || underway)
     && !(there && nIter_ > startUpwind_);
    full_ =
        !two
     || (
            !alone
         && (
                lastFull_ < 0
             || nIter_ - lastFull_ >= fullInterval_
             || change_ < fullReduction_*changeFull_
            )
        );

    if (two && drift_.empty())
    {
        drift_ = scalarField(rho_.size(), GREAT);
        record_.setSize(rho_.size());
    }
    const BinaryCollisionModel<BoltzmannCloud<ParcelType>>& used =
        alone ? surrogateModel_() : binaryCollision();
    used.clearDefects();

    // Only cells in which f has changed need the full integral again
    scalar enough = -1;
    label nCells = 0;
    if (full_ && two)
    {
        enough = max(0.5*tolerance_, fullShare_*gMax(drift_));
        driftLeft_ = 0;
    }

    forAll(rho_, c)
    {
        const std::size_t p = std::size_t(c)*nk;
        const real* f = f_.cdata() + p;
        if (binwise_)
        {
            prepareCollisions(c);
            collisionDefect_[c] = binaryCollision().cellDefect();
            collisionModes_[c] = binaryCollision().cellModes();
            ++nCells;
            continue;
        }
        real* __restrict__ G = gain_.data() + p;
        real* nu = nu_.data() + p;
        const gasState s(state(c));

        if (alone)
        {
            surrogateModel_->collide(f, s, G, nu);
            continue;
        }

        bool evaluated = !two || drift_[c] > enough;

        // A cell that does not come to rest gets the full integral in every step
        const bool retry = two && auditRefresh_.size() && auditRefresh_[c];
        const bool again =
            retry || (two && !full_ && refreshCap_.size() && refreshCap_[c] < 1
         && drift_[c] > 0.1*tolerance_);
        if (again) evaluated = true;

        if ((full_ && evaluated) || again)
        {
            // A cell that each evaluation throws to the other side takes a
            // mean of the new gain and the last one, brought up to date. Both
            // keep the five invariants for this f, and so does the mean
            collisionRecord last;
            scalar part = 1;
            if (two && !retry && gainShare_.size() && gainShare_[c] < 1 && record_[c].made)
            {
                last = record_[c];
                if
                (
                    last.modes && last.defect.empty()
                 && !binaryCollision().follow(f, s, last, G, nu)
                )
                {
                    lastGain_.setSize(2*nk);
                    std::copy(G, G + nk, lastGain_.data());
                    std::copy(nu, nu + nk, lastGain_.data() + nk);
                    part = gainShare_[c];
                }
            }

            if (two) binaryCollision().expect(record_[c]);
            binaryCollision().collide(f, s, G, nu);

            const label modes = binaryCollision().cellModes();
            if (!modes || (modes < 0) != (last.modes < 0)) part = 1;
            if (part < 1)
            {
                const real* __restrict__ G0 = lastGain_.cdata();
                const real* __restrict__ v0 = G0 + nk;
                const real a = part, b = 1 - part;
                #pragma omp simd
                for (std::size_t k = 0; k < nk; ++k)
                {
                    G[k] = a*G[k] + b*G0[k];
                    nu[k] = a*nu[k] + b*v0[k];
                }
            }
            if (two) binaryCollision().remember(f, s, nu, record_[c]);
            if (part < 1)
            {
                scalar* L = record_[c].L;
                for (label i = 0; i < 5; ++i) L[i] = part*L[i] + (1 - part)*last.L[i];
            }
            ++nCells;
        }
        else
        {
            evaluated = binaryCollision().follow(f, s, record_[c], G, nu);
        }

        if (evaluated)
        {
            collisionDefect_[c] = binaryCollision().cellDefect();
            collisionModes_[c] = binaryCollision().cellModes();
            if (two) drift_[c] = 0;
        }
        else if (full_)
        {
            driftLeft_ = max(driftLeft_, drift_[c]);
        }
    }

    if (centred_)
    {
        // Value at the middle of the step from this level and the last one
        if (gainOld_.empty())
        {
            gainOld_ = gain_;
            nuOld_ = nu_;
        }
        forAll(gain_, i)
        {
            const real G = gain_[i], v = nu_[i];
            gain_[i] = real(1.5)*G - real(0.5)*gainOld_[i];
            nu_[i] = real(1.5)*v - real(0.5)*nuOld_[i];
            gainOld_[i] = G;
            nuOld_[i] = v;
        }
    }

    nEvaluated_ = 0;
    if (full_)
    {
        lastFull_ = nIter_;
        reduce(driftLeft_, maxOp<scalar>());
    }
    reduce(nCells, sumOp<label>());
    if (!alone) nEvaluated_ = nCells;

    Info<< "    Collision term                  = "
        << (
               full_ ? binaryCollision().type()
             : alone ? surrogateModel_->type()
             : word("last gain, brought up to date")
           );
    if (full_)
    {
        Info<< " in " << nCells << " cells";

        // modes x evaluations
        for (const labelPair& e : binaryCollision().evaluations())
        {
            const label n = returnReduce(e.second(), sumOp<label>());
            if (n) Info<< ", " << e.first() << "^3 x " << n;
        }
    }
    else if (nCells && !alone)
    {
        Info<< "; anew in " << nCells << " cells";
    }

    // The five sums, whichever way a cell has taken: the full integral, a cold
    // beam, a state close to equilibrium, the last gain or the relaxation model
    Info<< nl << "    Defect of the invariants        = "
        << returnReduce(used.defect(), maxOp<scalar>())
        << " before the correction, "
        << returnReduce(used.defectLeft(), maxOp<scalar>()) << " after it" << nl;
    const label nLimited = returnReduce(used.limited(), sumOp<label>());
    const label nFailed = returnReduce(used.failed(), sumOp<label>());
    if (nLimited)
    {
        Info<< "    Loss frequency at its limit     = in " << nLimited
            << " cells, the gain takes the rest" << nl;
    }
    if (nFailed)
    {
        Info<< "    Correction has failed           = in " << nFailed
            << " cells, see the defect after it" << nl;
    }
    Info<< flush;
}


template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::prepareCollisions(const label c)
{
    binaryCollision().prepare
    (
        f_.cdata() + std::size_t(c)*grid_->size(),
        state(c),
        terms_[c],
        factors_.data() + std::size_t(6)*grid_->nodes()*c
    );
}


template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::collideBin(const label b)
{
    if (!binwise_ || !binaryCollision().active()) return;

    const std::size_t nK = grid_->size(), nF = 6*grid_->nodes();
    const label k0 = grid_->binStart(b);
    const std::size_t nk = grid_->binStart(b + 1) - k0;
    forAll(terms_, c)
    {
        binaryCollision().collideAt
        (
            f_.cdata() + c*nK + k0, terms_[c], factors_.cdata() + c*nF, k0, nk,
            gain_.data() + c*nk, nu_.data() + c*nk
        );
    }
}


template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::move()
{
    const scalar rDeltaT = steady_ ? 0 : 1/mesh_.time().deltaTValue();
    dfMom_ = 0;
    lag_ = 0;

    updateJumps();
    setImages();
    if (positiveStep_) positiveTimeStep(rDeltaT);
    else for (label b = 0; b < grid_->nBins(); ++b) moveBin(b, rDeltaT);

    if (positiveStep_)
    {
        // Has given back all
    }
    else if (!steady_)
    {
        conserveTimeStep();
    }
    else if (acceleration_ == steadyAcceleration::kinetic)
    {
        forAll(rho_, c) cleanMoments(dfMom_.data() + nMom_*c);
        accelerateKinetic();
    }
    else if (acceleration_ == steadyAcceleration::macroscopic)
    {
        updateState();
        accelerateMacroscopic();
    }

    if (positive_) keepPositive();
    wallInteractions();
}


template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::wallInteractions()
{
    for (const label patchi : wallPatches_)
    {
        forAll(mesh_.boundary()[patchi], facei)
        {
            wallInteraction(patchi).correct
            (
                patchi, facei, boundaryF(patchi, facei)
            );
        }
    }
    for (const label patchi : symmetryPatches_)
    {
        forAll(mesh_.boundary()[patchi], facei)
        {
            reflect(patchi, facei, boundaryF(patchi, facei));
        }
    }
}


template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::reflect
(
    const label patchi,
    const label facei,
    real* f
) const
{
    const vector n(normalised(mesh_.boundary()[patchi].Sf()[facei]));
    label a = 0;
    for (label d = 1; d < 3; ++d) if (mag(n[d]) > mag(n[a])) a = d;

    if (mag(n[a]) < 1 - 1e-12 || grid_->mirror(a).empty())
    {
        reflectOblique(n, f);
        return;
    }

    const labelList& mirror = grid_->mirror(a);
    const scalarField& c = a == 0 ? grid_->cx() : a == 1 ? grid_->cy() : grid_->cz();
    const bool up = n[a] > 0;

    forAll(c, k)
    {
        if (c[k] != 0 && (c[k] > 0) != up)
        {
            f[k] = mirror[k] >= 0 ? f[mirror[k]] : real(0);
        }
    }
}


template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::reflectOblique
(
    const vector& n,
    real* f
) const
{
    const label nk = grid_->size();
    const scalar a = grid_->thermalSpeed();

    if (mirrorNodes_.v.empty())
    {
        mirrorNodes& m = mirrorNodes_;
        m.N = nk;
        m.n = grid_->nodes();
        m.h = grid_->spacing()/a;
        m.grid = &grid_();
        for (label d = 0; d < 3; ++d) m.first[d] = grid_->line(d, 0)/a;
        m.v.resize(nk);
        m.t.resize(nk);
        forAll(grid_->cx(), k)
        {
            const vector c(grid_->c(k)/a);
            m.t[k] = m.v[k] = eb::Vec{{c.x(), c.y(), c.z()}};
        }

        // Exponent of the Maxwellian of the free stream temperature as it is on
        // these nodes, from two of them on a line through the middle
        realList M(nk);
        gasState s(scales_.freeStream);
        s.U = Zero;
        grid_->maxwellian(s, M.data());
        const label q = m.n/2;
        const label i = grid_->stored(q, q, q), j = grid_->stored(q, q + 1, q);
        mirrorBeta_ =
            Foam::log(scalar(M[i])/scalar(M[j]))
           /(eb::dot(m.v[j], m.v[j]) - eb::dot(m.v[i], m.v[i]));
    }

    try
    {
        const eb::Vec key{{n.x(), n.y(), n.z()}};
        auto known = mirrors_.find(key);
        std::shared_ptr<eb::Mirror> plan;
        if (known != mirrors_.end()) plan = known->second;
        else
        {
            plan = std::make_shared<eb::Mirror>(mirrorNodes_, key, mirrorBeta_);

            // About 100 bytes a node; more normals than that are set up anew
            if (scalar(mirrors_.size() + 1)*nk < 5e6) mirrors_.emplace(key, plan);
        }
        plan->reflect(f, f);
    }
    catch (const std::exception& err)
    {
        FatalErrorInFunction
            << "specular reflection from a face with the normal " << n << ": "
            << err.what() << exit(FatalError);
    }
}


template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::conserveTimeStep()
{
    // The loss of a time step is implicit and the gain is not. Give back the
    // mass, momentum and energy that each cell lost by this.
    if (!binaryCollision().active()) return;

    const scalar dt = mesh_.time().deltaTValue();
    const label nk = grid_->size();
    forAll(rho_, c)
    {
        real* f = f_.data() + std::size_t(c)*nk;
        const scalar a = dt/mesh_.V()[c];
        scalar* r = lag_.data() + 5*c;
        for (label d = 0; d < 3; ++d) if (grid_->even(d)) r[d + 1] = 0;
        binaryCollision().addConserved
        (
            f, grid_->state(f), a*r[0], a*vector(r[1], r[2], r[3]), a*r[4]
        );
    }
}


template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::keepPositive()
{
    // The gain is not negative and the loss is implicit, but the increments of
    // the second-order scheme can still take f below zero at a few nodes
    const label nk = grid_->size();
    realList old;
    label nCells = 0, nLeft = 0;
    scalar most = 0;
    forAll(rho_, c)
    {
        real* f = f_.data() + std::size_t(c)*nk;
        scalar below = 0;
        #pragma omp simd reduction(+:below)
        for (label k = 0; k < nk; ++k) below += f[k] < 0 ? -scalar(f[k]) : scalar(0);
        if (!(below > 0)) continue;

        const gasState s(grid_->state(f));
        ++nCells;
        most = max(most, below*grid_->w()/max(s.rho, scales_.freeStream.rho));
        old.setSize(nk);
        std::copy(f, f + nk, old.begin());
        if (s.theta > 0 && binaryCollision().makePositive(old.cdata(), s, f))
        {
            for (label k = 0; k < nk; ++k) old[k] = f[k] - old[k];
            addDrift(c, old.cdata(), nk);
        }
        else
        {
            std::copy(old.begin(), old.end(), f);
            ++nLeft;
        }
    }
    reduce(nCells, sumOp<label>());
    reduce(nLeft, sumOp<label>());
    reduce(most, maxOp<scalar>());
    if (nCells)
    {
        Info<< "    f below zero                    = in " << nCells
            << " cells, at most " << most << " of the density, set to zero";
        if (nLeft) Info<< " but for " << nLeft << " cells";
        Info<< endl;
    }
}


template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::fixMass()
{
    // The steady iteration leaves the total mass of a closed domain free; in a
    // time step the wall emission lags the implicit outflow.
    if (!closed_) return;

    const label nk = grid_->size();
    scalar mass = 0;
    forAll(rho_, c)
    {
        const real* __restrict__ f = f_.cdata() + std::size_t(c)*nk;
        scalar s = 0;
        #pragma omp simd reduction(+:s)
        for (label k = 0; k < nk; ++k) s += f[k];
        mass += grid_->w()*s*mesh_.V()[c];
    }
    reduce(mass, sumOp<scalar>());

    const real a = mass0_/mass;
    massDrift_ = mag(mass/mass0_ - 1);
    for (real& v : f_) v *= a;
    for (real& v : fb_) v *= a;
}


template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::calculateFields()
{
    const label nk = grid_->size();
    const scalar m = constProps_[0].mass();

    // boltzmannInitialise stores one distribution function for all cells
    const bool one = mesh_.nCells() > 1 && f_.size() == nk;

    forAll(rho_, c)
    {
        if (one && c > 0)
        {
            rhoM_[c] = rhoM_[0];
            rhoN_[c] = rhoN_[0];
            momentum_[c] = momentum_[0];
            linearKE_[c] = linearKE_[0];
            stress_[c] = stress_[0];
            heatFlux_[c] = heatFlux_[0];
            continue;
        }
        const gasMoments g(grid_->moments(f_.cdata() + std::size_t(c)*nk));
        rhoM_[c] = g.s.rho;
        rhoN_[c] = g.s.rho/m;
        momentum_[c] = g.s.rho*g.s.U;
        linearKE_[c] = 0.5*g.s.rho*(magSqr(g.s.U) + 3*g.s.theta);
        stress_[c] = dev(g.P);
        heatFlux_[c] = g.q;
    }

    rhoN_.correctBoundaryConditions();
    rhoM_.correctBoundaryConditions();
    momentum_.correctBoundaryConditions();
    linearKE_.correctBoundaryConditions();
    stress_.correctBoundaryConditions();
    heatFlux_.correctBoundaryConditions();

    // Walls and open boundaries: the gas on the face, arriving and leaving
    // molecules together. The velocity slip and the temperature jump follow from
    // these values, as in dsmcFoam. The start fields, written without a
    // distribution function, get the values of the cells. Molecules that move
    // exactly along a wall have no value of their own there and get that of the
    // cell.
    const bool faces = fb_.size();
    realList fw(nk);
    for (const labelList* patches : {&wallPatches_, &inflowPatches_})
    {
        for (const label patchi : *patches)
        {
            fvPatchScalarField& rn = rhoN_.boundaryFieldRef()[patchi];
            fvPatchScalarField& rm = rhoM_.boundaryFieldRef()[patchi];
            fvPatchScalarField& ke = linearKE_.boundaryFieldRef()[patchi];
            fvPatchVectorField& mo = momentum_.boundaryFieldRef()[patchi];

            if (!faces)
            {
                rn = rn.patchInternalField();
                rm = rm.patchInternalField();
                ke = ke.patchInternalField();
                mo = mo.patchInternalField();
                continue;
            }
            const bool wall = wallPatches_.found(patchi);
            const vectorField nf(mesh_.boundary()[patchi].nf());
            const labelUList& fc = mesh_.boundary()[patchi].faceCells();

            forAll(rm, i)
            {
                const real* fF = boundaryF(patchi, i);
                if (wall)
                {
                    const real* f = f_.cdata() + std::size_t(fc[i])*nk;
                    const scalar tol = 1e-9*grid_->spacing();
                    for (label k = 0; k < nk; ++k)
                    {
                        fw[k] = mag(grid_->c(k) & nf[i]) > tol ? fF[k] : f[k];
                    }
                }
                const gasMoments g
                (
                    wall ? grid_->moments(fw.cdata(), nf[i]) : grid_->moments(fF)
                );
                rm[i] = g.s.rho;
                rn[i] = g.s.rho/m;
                mo[i] = g.s.rho*g.s.U;
                ke[i] = 0.5*g.s.rho*(magSqr(g.s.U) + 3*g.s.theta);
                stress_.boundaryFieldRef()[patchi][i] = dev(g.P);
                heatFlux_.boundaryFieldRef()[patchi][i] = g.q;
            }
        }
    }

    // What the molecules exchange with a wall
    for (const label patchi : wallPatches_)
    {
        if (!faces) continue;

        scalarField g;
        forAll(mesh_.boundary()[patchi], i)
        {
            normalFlux(patchi, i, g);
            vector F(Zero);
            scalar Q = 0;
            for (label k = 0; k < nk; ++k)
            {
                const vector c(grid_->c(k));
                F += g[k]*c;
                Q += g[k]*magSqr(c);
            }
            for (direction d = 0; d < 3; ++d) if (grid_->even(d)) F[d] = 0;

            fD_.boundaryFieldRef()[patchi][i] = grid_->w()*F;
            q_.boundaryFieldRef()[patchi][i] = 0.5*grid_->w()*Q;
        }
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class ParcelType>
Foam::BoltzmannCloud<ParcelType>::BoltzmannCloud
(
    const word& cloudName,
    const fvMesh& mesh,
    const dictionary* initialiseDict
)
:
    cloud(mesh, cloudName),
    BoltzmannBaseCloud(),
    cloudName_(cloudName),
    mesh_(mesh),
    particleProperties_
    (
        IOobject
        (
            cloudName + "Properties",
            mesh_.time().constant(),
            mesh_,
            IOobject::MUST_READ_IF_MODIFIED,
            IOobject::NO_WRITE
        )
    ),
    typeIdList_(particleProperties_.lookup("typeIdList")),
    q_
    (
        IOobject
        (
            "q", mesh_.time().timeName(), mesh_,
            IOobject::NO_READ, IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedScalar(dimensionSet(1, 0, -3, 0, 0), Zero)
    ),
    fD_
    (
        IOobject
        (
            "fD", mesh_.time().timeName(), mesh_,
            IOobject::NO_READ, IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedVector(dimensionSet(1, -1, -2, 0, 0), Zero)
    ),
    rhoN_
    (
        IOobject
        (
            "rhoN", mesh_.time().timeName(), mesh_,
            initialiseDict ? IOobject::NO_READ : IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedScalar(dimensionSet(0, -3, 0, 0, 0), Zero)
    ),
    rhoM_
    (
        IOobject
        (
            "rhoM", mesh_.time().timeName(), mesh_,
            IOobject::NO_READ, IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedScalar(dimensionSet(1, -3, 0, 0, 0), Zero)
    ),
    linearKE_
    (
        IOobject
        (
            "linearKE", mesh_.time().timeName(), mesh_,
            initialiseDict ? IOobject::NO_READ : IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedScalar(dimensionSet(1, -1, -2, 0, 0), Zero)
    ),
    momentum_
    (
        IOobject
        (
            "momentum", mesh_.time().timeName(), mesh_,
            initialiseDict ? IOobject::NO_READ : IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedVector(dimensionSet(1, -2, -1, 0, 0), Zero)
    ),
    stress_
    (
        IOobject
        (
            "stress", mesh_.time().timeName(), mesh_,
            IOobject::NO_READ, IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedSymmTensor(dimensionSet(1, -1, -2, 0, 0), Zero)
    ),
    heatFlux_
    (
        IOobject
        (
            "heatFlux", mesh_.time().timeName(), mesh_,
            IOobject::NO_READ, IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedVector(dimensionSet(1, 0, -3, 0, 0), Zero)
    ),
    collisionDefect_
    (
        IOobject
        (
            "collisionDefect", mesh_.time().timeName(), mesh_,
            IOobject::NO_READ, IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedScalar(dimless, Zero)
    ),
    collisionModes_
    (
        IOobject
        (
            "collisionModes", mesh_.time().timeName(), mesh_,
            IOobject::NO_READ, IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedScalar(dimless, Zero)
    ),
    boundaryT_
    (
        IOobject
        (
            "boundaryT", mesh_.time().timeName(), mesh_,
            IOobject::MUST_READ, IOobject::AUTO_WRITE
        ),
        mesh_
    ),
    boundaryU_
    (
        IOobject
        (
            "boundaryU", mesh_.time().timeName(), mesh_,
            IOobject::MUST_READ, IOobject::AUTO_WRITE
        ),
        mesh_
    ),
    rho_(mesh_.nCells()),
    theta_(mesh_.nCells()),
    U_(mesh_.nCells()),
    solution_(particleProperties_.subOrEmptyDict("solution")),
    steady_(solution_.getOrDefault<Switch>("steady", true)),
    centred_
    (
        !steady_
     && solution_.getOrDefault<word>("timeScheme", "Euler") == "CrankNicolson"
    ),
    scheme_
    (
        transportSchemeNames
        [
            solution_.getOrDefault<word>("scheme", "vanAlbada")
        ]
    ),
    limiterEps_(solution_.getOrDefault<scalar>("limiterEpsilon", 0.5)),
    linearFraction_(solution_.getOrDefault<scalar>("linearFraction", 1)),
    tolerance_(solution_.getOrDefault<scalar>("tolerance", 1e-5)),
    nSweeps_
    (
        solution_.getOrDefault<label>("nSweeps", Pstream::parRun() ? 2 : 1)
    ),
    relax_
    (
        // A time step is taken in full
        steady_ ? solution_.getOrDefault<scalar>("relaxation", 0.7) : 1
    ),
    startUpwind_
    (
        // First steps with upwind faces: robust from an impulsive start
        solution_.getOrDefault<label>("startUpwind", steady_ ? 10 : 0)
    ),
    writeParcels_(solution_.getOrDefault<Switch>("writeParcels", false)),
    surrogateStart_(solution_.getOrDefault<label>("surrogateStart", 200)),
    fullInterval_(solution_.getOrDefault<label>("fullInterval", 10)),
    surrogateTol_
    (
        solution_.getOrDefault<scalar>("surrogateTolerance", 1e-4)
    ),
    fullReduction_(solution_.getOrDefault<scalar>("fullReduction", 0.1)),
    fullShare_(solution_.getOrDefault<scalar>("fullShare", 0.01)),
    auditOn_(solution_.getOrDefault<Switch>("audit", true)),
    auditTol_
    (
        // The transforms round to 1e-7. In single precision that leaves a
        // residual of 1e-6 to 3e-6 in some cell at any time.
        max
        (
            solution_.getOrDefault<scalar>("auditTolerance", tolerance_),
            sizeof(real) < 8 ? scalar(5e-6) : scalar(0)
        )
    ),
    residualTol_
    (
        solution_.getOrDefault<scalar>("hsResidualTolerance", 0)
    ),
    massTol_(solution_.getOrDefault<scalar>("massTolerance", tolerance_)),
    referenceLength_(solution_.getOrDefault<scalar>("referenceLength", 1)),
    fluxTol_(solution_.getOrDefault<scalar>("steadyFluxTolerance", 0)),
    positive_(solution_.getOrDefault<Switch>("positiveDistribution", false)),
    positiveStep_(solution_.getOrDefault<Switch>("positiveTimeStep", false)),
    maxStepPasses_(solution_.getOrDefault<label>("maxTimeStepPasses", 200)),
    acceleration_
    (
        steadyAccelerationNames
        [
            solution_.getOrDefault<word>("acceleration", "macroscopic")
        ]
    ),
    patience_(solution_.getOrDefault<label>("accelerationPatience", 25)),
    changeBest_(GREAT),
    bestAt_(0),
    unbalancedAt_(0),
    turning_(1),
    nInner_(solution_.getOrDefault<label>("innerIterations", 60)),
    innerTol_(solution_.getOrDefault<scalar>("innerTolerance", 0.05)),
    macroCFL_(solution_.getOrDefault<scalar>("macroCFL", 1000)),
    macroStart_
    (
        min(solution_.getOrDefault<scalar>("macroCFLStart", 10), macroCFL_)
    ),
    cfl_(macroStart_),
    cflTop_(macroCFL_),
    nIter_(0),
    restarted_(false),
    closed_(false),
    mass0_(0),
    lastFull_(-1),
    nEvaluated_(0),
    changeFull_(GREAT),
    changeMax_(0),
    startBest_(GREAT),
    startBestAt_(0),
    full_(false),
    fullSeen_(false),
    driftLeft_(0),
    change_(GREAT),
    negative_(0),
    auditDiagonal_(0),
    auditDensity_(0),
    audited_(false),
    converged_(false),
    nextAudit_(0),
    massBalance_(0),
    massDrift_(0),
    innerCount_(0),
    innerSize_(0),
    innerCFL_(0),
    nBnd_(0),
    nHalo_(0),
    nLag_(0),
    nkMax_(0)
{
    mirrorBeta_ = 0;
    limited_ = false;
    nLimitedJumps_ = nHeld_ = 0;
    stepPass_ = nCutFluxes_ = 0;
    checkPositiveTimeStep();
    binwise_ = false;
    if (!(macroStart_ > 0))
    {
        FatalIOErrorInFunction(solution_)
            << "macroCFL and macroCFLStart have to be above zero"
            << exit(FatalIOError);
    }
    if (steady_) lastChange_.setSize(5*mesh_.nCells(), 0.0);
    if (steady_ && solution_.getOrDefault<Switch>("cellDamping", true))
    {
        damp_.setSize(mesh_.nCells(), 1.0);
        swings_.setSize(mesh_.nCells(), 0);
        if (solution_.getOrDefault<Switch>("gainDamping", true))
        {
            gainShare_.setSize(mesh_.nCells(), 1.0);
            fullChange_.setSize(5*mesh_.nCells(), 0.0);
        }
        if (solution_.getOrDefault<Switch>("refreshStalledCells", false))
        {
            lastRefresh_.setSize(mesh_.nCells(), GREAT);
            refreshCap_.setSize(mesh_.nCells(), 1.0);
            stalls_.setSize(mesh_.nCells(), 0);
            auditRefresh_.setSize(mesh_.nCells(), 0);
        }
    }
    #if defined(__SSE2__)
    // Numbers below the range of the phase-space precision count as zero;
    // denormal arithmetic is slow (flush to zero, denormals are zero)
    _mm_setcsr(_mm_getcsr() | 0x8040);
    #endif

    // Patch values that are computed, e.g. a velocity profile on a lid
    boundaryT_.correctBoundaryConditions();
    boundaryU_.correctBoundaryConditions();

    buildConstProps();
    sortPatches();
}


template<class ParcelType>
Foam::BoltzmannCloud<ParcelType>::BoltzmannCloud
(
    const word& cloudName,
    const fvMesh& mesh
)
:
    BoltzmannCloud(cloudName, mesh, nullptr)
{
    const quietFpe quiet;
    // Start state from the fields that boltzmannInitialise, dsmcFoam or an
    // earlier run have written
    const scalar m = constProps_[0].mass();
    forAll(rho_, c)
    {
        rho_[c] = m*rhoN_[c];
        U_[c] = momentum_[c]/max(rho_[c], ROOTVSMALL);
        theta_[c] =
            (2*linearKE_[c]/max(rho_[c], ROOTVSMALL) - magSqr(U_[c]))/3;
    }
    if (!(gMin(rho_) > 0) || !(gMin(theta_) > 0))
    {
        FatalErrorInFunction
            << "the start fields rhoN, momentum and linearKE hold no gas; run "
            << "boltzmannInitialise first" << exit(FatalError);
    }

    inflowBoundaryModel_ =
        InflowBoundaryModel<BoltzmannCloud<ParcelType>>::New
        (
            particleProperties_, *this
        );
    setScales();
    setVelocityGrid();

    binaryCollisionModel_ =
        BinaryCollisionModel<BoltzmannCloud<ParcelType>>::New
        (
            particleProperties_, *this
        );
    if (binaryCollision().active())
    {
        gasState s(scales_.freeStream);
        s.U = grid_->centre();
        s.theta = scales_.thetaWall;
        binaryCollision().audit(s, Info);
        if (scales_.thetaMax > 2*scales_.thetaWall)
        {
            s.theta = 0.8*scales_.thetaMax;
            binaryCollision().audit(s, Info);
        }
    }
    else
    {
        acceleration_ = steadyAcceleration::none;
    }
    if (!steady_) acceleration_ = steadyAcceleration::none;

    // The full collision integral gets a surrogate in steady runs
    const word surrogate
    (
        solution_.getOrDefault<word>
        (
            "surrogate",
            // The Carleman kernel is cheap on the lattices that it is used on
            binaryCollision().type() == "HardSphere"
         || binaryCollision().type() == "VariableHardSphere"
         || binaryCollision().type() == "VariableSoftSphere"
          ? "Shakhov" : "none"
        )
    );
    if (steady_ && surrogate != "none" && binaryCollision().active())
    {
        dictionary d(particleProperties_);
        d.set("surrogate", surrogate);

        // Same viscosity as that of the full integral
        const word name(surrogate + "Coeffs");
        dictionary coeffs(d.subOrEmptyDict(name));
        if (!coeffs.found("Tref")) coeffs.set("Tref", binaryCollision().Tref());
        if (binaryCollision().type() == "VariableSoftSphere")
        {
            coeffs.set("scatteringAlpha", binaryCollision().scatteringAlpha());
        }
        d.set(name, coeffs);
        surrogateModel_ =
            BinaryCollisionModel<BoltzmannCloud<ParcelType>>::New
            (
                d, *this, "surrogate"
            );
    }

    wallInteractionModel_ =
        WallInteractionModel<BoltzmannCloud<ParcelType>>::New
        (
            particleProperties_, *this
        );

    // Other models on single wall patches
    patchWallDict_.setSize(mesh_.boundary().size());
    patchWallModel_.setSize(mesh_.boundary().size());
    const dictionary single
    (
        particleProperties_.subOrEmptyDict("patchWallInteractionModels")
    );
    for (const entry& e : single)
    {
        const label patchi = mesh_.boundaryMesh().findPatchID(e.keyword());
        if (wallPatches_.find(patchi) < 0)
        {
            FatalIOErrorInFunction(single)
                << e.keyword() << " is not a wall patch" << exit(FatalIOError);
        }
        patchWallDict_.set(patchi, new dictionary(particleProperties_));
        patchWallDict_[patchi].set
        (
            "WallInteractionModel", single.get<word>(e.keyword())
        );
        Info<< "    " << e.keyword() << ": ";
        patchWallModel_.set
        (
            patchi,
            WallInteractionModel<BoltzmannCloud<ParcelType>>::New
            (
                patchWallDict_[patchi], *this
            )
        );
    }

    closed_ = !scales_.inflow && inflowPatches_.empty();
    setGeometry();
    setKineticLines();
    setSweepOrder();
    dfMom_.setSize
    (
        acceleration_ == steadyAcceleration::kinetic ? nMom_*mesh_.nCells() : 0
    );
    lag_.setSize
    (
        binaryCollision().active()
     && (!steady_ || acceleration_ == steadyAcceleration::macroscopic)
      ? 5*mesh_.nCells() : 0
    );
    setDistribution();

    Info<< (steady_ ? "Steady run" : "Time-accurate run") << ": scheme "
        << transportSchemeNames[scheme_] << ", acceleration "
        << steadyAccelerationNames[acceleration_] << ", "
        << (closed_ ? "closed domain, total mass is kept" : "open domain")
        << endl;
}


template<class ParcelType>
Foam::BoltzmannCloud<ParcelType>::BoltzmannCloud
(
    const word& cloudName,
    const fvMesh& mesh,
    const IOdictionary& boltzmannInitialiseDict
)
:
    BoltzmannCloud(cloudName, mesh, &boltzmannInitialiseDict)
{
    const quietFpe quiet;
    initialise(boltzmannInitialiseDict);
    inflowBoundaryModel_ =
        InflowBoundaryModel<BoltzmannCloud<ParcelType>>::New
        (
            particleProperties_, *this
        );
    setScales();
    setVelocityGrid();

    const label nk = grid_->size();

    // A sum of Maxwellians about the start velocity instead of one:
    //     beams ( (share (ux uy uz) temperature) ... );
    typedef Tuple2<scalar, Tuple2<vector, scalar>> beam;
    List<beam> beams;
    if (boltzmannInitialiseDict.readIfPresent("beams", beams))
    {
        if (scalar(mesh_.nCells())*nk > scalar(labelMax))
        {
            FatalErrorInFunction
                << mesh_.nCells() << " cells x " << nk << " parcels exceed the "
                << "address range of 32-bit labels on one process." << nl
                << "Run boltzmannInitialise -parallel on more processes."
                << exit(FatalError);
        }
        f_.setSize(std::size_t(mesh_.nCells())*nk);
        realList M(nk);
        forAll(rho_, c)
        {
            real* f = f_.data() + std::size_t(c)*nk;
            std::fill(f, f + nk, real(0));
            for (const beam& b : beams)
            {
                gasState s(state(c));
                s.rho *= b.first();
                s.U += b.second().first();
                s.theta = constProps_[0].R()*b.second().second();
                grid_->maxwellian(s, M.data());
                for (label k = 0; k < nk; ++k) f[k] += M[k];
            }
        }
        writeResults();
        Info<< "    start from " << beams.size() << " beams" << endl;
    }
    else if (mesh_.nCells())
    {
        // The same state everywhere: one function does for a mesh of any size
        f_.setSize(nk);
        grid_->maxwellian(state(0), f_.data());
    }

    // Fields of the start state
    calculateFields();
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

template<class ParcelType>
Foam::BoltzmannCloud<ParcelType>::~BoltzmannCloud()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class ParcelType>
Foam::label Foam::BoltzmannCloud<ParcelType>::nParcels() const
{
    return f_.size();
}


template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::evolve()
{
    const quietFpe quiet;
    const scalarField rhoOld(rho_), thetaOld(theta_);
    const vectorField UOld(U_);

    // Introduce molecules through the inflow boundary
    this->inflowBoundary().inflow();

    // Calculate the collision term
    collisions();

    // Move the molecules with the velocities of the parcels
    move();

    fixMass();
    updateState();

    // Calculate the volume and surface field data
    calculateFields();

    // Changes of density, momentum and pressure in units of the free stream.
    // Velocity and temperature themselves are poor measures where the gas is
    // almost a vacuum.
    const gasState& s = scales_.freeStream;
    scalar dr = 0, du = 0, dp = 0;
    vector withLast(Zero);
    Tuple2<scalar, point> most(0, point::zero);
    forAll(rho_, c)
    {
        const scalar r = mag(rho_[c] - rhoOld[c])/s.rho;
        const scalar u =
            mag(rho_[c]*U_[c] - rhoOld[c]*UOld[c])
           /(s.rho*Foam::sqrt(s.theta));
        const scalar p =
            mag(rho_[c]*theta_[c] - rhoOld[c]*thetaOld[c])/(s.rho*s.theta);
        dr = max(dr, r);
        du = max(du, u);
        dp = max(dp, p);
        const scalar m = max(r, max(u, p));
        if (m > most.first()) most = Tuple2<scalar, point>(m, mesh_.C()[c]);

        if (lastChange_.size())
        {
            // A cell whose change has turned round three times without getting
            // smaller would swing for ever: it takes less of the next ones
            const vector dm(rho_[c]*U_[c] - rhoOld[c]*UOld[c]);
            const scalar q = Foam::sqrt(s.theta);
            const scalar now[5] =
            {
                (rho_[c] - rhoOld[c])/s.rho,
                dm.x()/(s.rho*q), dm.y()/(s.rho*q), dm.z()/(s.rho*q),
                (rho_[c]*theta_[c] - rhoOld[c]*thetaOld[c])/(s.rho*s.theta)
            };
            scalar* before = lastChange_.data() + 5*c;
            scalar nn = 0, nb = 0, bb = 0;
            for (label i = 0; i < 5; ++i)
            {
                nn += now[i]*now[i];
                nb += now[i]*before[i];
                bb += before[i]*before[i];
                before[i] = now[i];
            }
            withLast[0] += mesh_.V()[c]*nn;
            withLast[1] += mesh_.V()[c]*nb;
            withLast[2] += mesh_.V()[c]*bb;
            if (damp_.size() && (restarted_ || nIter_ > startUpwind_))
            {
                const bool turned =
                    nb < -0.5*Foam::sqrt(nn*bb) && nn > 0.36*bb;
                swings_[c] = turned ? swings_[c] + 1 : 0;
                if (swings_[c] > 2) damp_[c] = max(0.6*damp_[c], 0.2);
                else if (nb > 0) damp_[c] = min(1.1*damp_[c], 1.0);

                if (full_ && gainShare_.size() && surrogateModel_.valid())
                {
                    // The change after an evaluation against that after the
                    // one before: how much of it comes back
                    scalar* last = fullChange_.data() + 5*c;
                    scalar nl = 0, ll = 0;
                    for (label i = 0; i < 5; ++i)
                    {
                        nl += now[i]*last[i];
                        ll += last[i]*last[i];
                        last[i] = now[i];
                    }
                    if (ll > 0 && m > 0.25*tolerance_)
                    {
                        const scalar back = min(max(-nl/ll, -0.2), 2.0);
                        gainShare_[c] =
                            min(max(gainShare_[c]/(1 + back), 0.2), 1.0);
                    }
                }

                if (refreshCap_.size() && surrogateModel_.valid())
                {
                    // The change at a full evaluation against that at the one
                    // before: twice hardly smaller, and the cell is stuck
                    if (full_)
                    {
                        const bool stuck =
                            m > tolerance_ && m >= 0.8*lastRefresh_[c];
                        lastRefresh_[c] = m;
                        stalls_[c] = stuck ? stalls_[c] + 1 : 0;
                        if (stalls_[c] > 1)
                        {
                            refreshCap_[c] = max(0.5*refreshCap_[c], 0.25);
                            stalls_[c] = 0;
                        }
                    }
                    damp_[c] = min(damp_[c], refreshCap_[c]);
                }
            }
        }
    }
    reduce(dr, maxOp<scalar>());
    reduce(du, maxOp<scalar>());
    reduce(dp, maxOp<scalar>());
    reduce(withLast, sumOp<vector>());
    if (withLast[0]*withLast[2] > 0)
    {
        // 1: the flow goes on as in the step before; -1: it goes back. A mean
        // over some ten steps.
        turning_ =
            0.9*turning_
          + 0.1*withLast[1]/Foam::sqrt(withLast[0]*withLast[2]);
    }
    combineReduce(most, maxFirstEqOp<scalar>());
    change_ = max(dr, max(du, dp));
    changeMax_ = max(changeMax_, change_);

    ++nIter_;
    if (scheme_ != transportScheme::upwind && !restarted_ && nIter_ <= startUpwind_)
    {
        change_ = max(change_, scalar(1));      // not yet the final scheme
    }
    if (full_) changeFull_ = change_;
    if (change_ < 0.8*startBest_)
    {
        startBest_ = change_;
        startBestAt_ = nIter_;
    }
    balanceMass();

    // Give up an acceleration that keeps the flow from settling. The first
    // full evaluation starts a new count: the flow changes once more.
    if (acceleration_ != steadyAcceleration::none && patience_ > 0)
    {
        const bool fresh = nIter_ <= startUpwind_ || (full_ && !fullSeen_);
        fullSeen_ = fullSeen_ || full_;
        const bool macro = acceleration_ == steadyAcceleration::macroscopic;
        if (massBalance_ > 0.01) unbalancedAt_ = nIter_;
        if (fresh || change_ < 0.8*changeBest_)
        {
            changeBest_ = fresh ? GREAT : change_;
            bestAt_ = nIter_;
        }
        else if (nIter_ - bestAt_ < patience_)
        {}
        else if
        (
            nIter_ - unbalancedAt_ < patience_
         && !(macro && macroStart_ >= macroCFL_)
         && (turning_ >= 0.5 || (macro && cflTop_ > macroStart_))
        )
        {
            // More gas enters than leaves, or less: the flow is still on its
            // way, and without the acceleration it would take for ever. If it
            // swings instead, shorter steps will calm it.
            bestAt_ = nIter_;
            changeBest_ = change_;
            if (turning_ < 0.5)
            {
                cflTop_ = max(macroStart_, cflTop_/3);
                cfl_ = min(cfl_, cflTop_);
                Info<< "    The flow swings: steps of the acceleration of at "
                    << "most CFL " << cflTop_ << endl;
            }
        }
        else
        {
            acceleration_ = steadyAcceleration::none;
            innerCount_ = 0;
            dfMom_.clear();
            lag_.clear();
            Info<< "    The change has not fallen for " << patience_
                << " steps: going on without the acceleration" << endl;
        }
    }

    if (acceleration_ != steadyAcceleration::none)
    {
        Info<< "    Acceleration (steps, size)      = " << innerCount_ << ' '
            << innerSize_;
        if (innerCFL_ > 0) Info<< " at CFL " << innerCFL_;
        Info<< endl;
    }
    Info<< "    Change (rhoN, momentum, p)      = " << dr << ' ' << du << ' '
        << dp << " largest at " << most.second() << nl
        << "    Mass balance                    = " << massBalance_ << endl;

    // The end of a steady run: small changes right after an evaluation, the
    // balance of mass, and the residual of the full equation. Short steps of
    // the acceleration make small changes too: it has to be at its longest ones.
    audited_ = false;
    const bool longSteps =
        acceleration_ != steadyAcceleration::macroscopic
     || innerCFL_ > 0.99*cflTop_;
    converged_ =
        steady_ && full_ && change_ < tolerance_ && driftLeft_ < tolerance_
     && massBalance_ < massTol_ && longSteps;
    if (converged_ && auditOn_)
    {
        converged_ = false;
        if (nIter_ >= nextAudit_)
        {
            auditResidual();
            audited_ = true;
            nextAudit_ = nIter_ + 4;
            converged_ =
                auditDiagonal_ < auditTol_
             && (!(residualTol_ > 0) || auditDensity_ < residualTol_);
        }
    }
    if (converged_ && fluxTol_ > 0) converged_ = fluxesBalanced();
    writeHistory(dr, du, dp, nEvaluated_);
}


template<class ParcelType>
bool Foam::BoltzmannCloud<ParcelType>::converged() const
{
    return converged_;
}


template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::info() const
{
    const scalarField& V = mesh_.V();
    const scalar mass = gSum(rho_*V);
    const scalar nMol = mass/constProps_[0].mass();
    const vector linearMomentum(gSum(rho_*U_*V));
    const scalar linearKineticEnergy =
        gSum(0.5*rho_*(magSqr(U_) + 3*theta_)*V);

    Info<< "Cloud name: " << this->name() << nl
        << "    Number of parcels               = "
        << scalar(returnReduce(mesh_.nCells(), sumOp<label>()))*grid_->size()
        << nl
        << "    Number of molecules             = " << nMol << nl
        << "    Mass in system                  = " << mass << nl
        << "    Average linear momentum         = "
        << linearMomentum/nMol << nl
        << "   |Average linear momentum|        = "
        << mag(linearMomentum)/nMol << nl
        << "    Average linear kinetic energy   = "
        << linearKineticEnergy/nMol << endl;

    for (const label patchi : wallPatches_)
    {
        const scalarField& S = mesh_.magSf().boundaryField()[patchi];
        Info<< "    " << mesh_.boundary()[patchi].name()
            << ": force " << gSum(fD_.boundaryField()[patchi]*S)
            << "  heat " << gSum(q_.boundaryField()[patchi]*S) << endl;
    }
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "BoltzmannCloudMove.C"
#include "BoltzmannCloudKinetic.C"
#include "BoltzmannCloudMacroscopic.C"
#include "BoltzmannCloudAudit.C"
#include "BoltzmannCloudIO.C"
#include "BoltzmannCloudInitial.C"
#include "BoltzmannCloudTimeStep.C"

// ************************************************************************* //
