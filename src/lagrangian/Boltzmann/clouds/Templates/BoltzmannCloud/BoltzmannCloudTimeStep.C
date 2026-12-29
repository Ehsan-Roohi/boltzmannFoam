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
    Time steps of any length that keep f positive as well as mass, momentum and
    energy: solution { positiveTimeStep yes; } in constant/boltzmannProperties.

    A time step takes the loss with the new f, the gain with the old one. What
    the cell loses by that is given back at the end (conserveTimeStep). The
    nodes where the change p of that step is below -(1 + f/M) become negative.
    There are two reasons, with b = dt*nu and l the Courant number.

    1. The change has the wrong shape for the tail, but there is an f >= 0 with
       the moments that are asked for. BinaryCollisionModel::addPositive then
       takes f exp(L.psi), psi = 1, c, c^2.

    2. There is none. Beyond l b = 1 + b an emptying cell has given away more
       than it holds, because part of what leaves is gain whose loss has not
       been taken. Nothing done at the end of the step can help. In the same
       range the step is explicit in effect (l < 1 for large b), and unstable.

    In such cells, and where 1. finds nothing, the step is repeated from the
    same f with the gain G exp(L.psi) that has the mass, momentum and energy of
    what the last pass has lost to collisions. It is positive, so each pass is
    nonnegative for every length of the step. The amount to give back shrinks
    from pass to pass. It goes back as in 1. once it is less than a fifth of
    the change of the cell in the whole step: small enough for the step to damp
    what the original one would amplify, and nothing in a steady state, which
    so remains one. A step without such cells, and with nothing negative, is
    the step without this option.

    Second-order parts of the fluxes are explicit. They are limited as in
    flux-corrected transport (S. T. Zalesak, J. Comput. Phys. 31 (1979) 335) so
    that no node gives away more than it has. With a limited scheme and a
    Courant number below one that concerns the tails. The jumps of f at walls
    are not limited, they belong to the mass balance of the wall.

    The proofs are in docs/positive-time-steps.md.
\*---------------------------------------------------------------------------*/

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::checkPositiveTimeStep()
{
    if (!positiveStep_) return;
    if (maxStepPasses_ < 1)
    {
        FatalIOErrorInFunction(solution_)
            << "maxTimeStepPasses must be positive" << exit(FatalIOError);
    }
    if (steady_ || solution_.getOrDefault<word>("timeScheme", "Euler") != "Euler"
        || scheme_ == transportScheme::limitedLinear)
    {
        FatalIOErrorInFunction(solution_)
            << "positiveTimeStep is for time steps (steady no) with"
            << " timeScheme Euler and any scheme but limitedLinear"
            << exit(FatalIOError);
    }
}


template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::nextGain(const label c, const scalar dt)
{
    // Gain m = (mass, momentum, energy) of the pass and loss F of its f. The
    // next gain is F and somewhat more of the change F - m, since the f of the
    // cell follows its gain with b/(1 + b + l), b = dt*nu, l the Courant
    // number of the flux out of the cell. That alone would be a Jacobi step
    // for the cells together; it is damped, because in a dense gas an error of
    // alternating sign from cell to cell would grow

    const scalar* r = lag_.cdata() + 5*c;       // F - m, times dt
    real* G = gain_.data() + std::size_t(c)*grid_->size();
    const gasState g(grid_->state(G));
    const gasState s(grid_->state(f_.cdata() + std::size_t(c)*grid_->size()));

    scalar out = 0;
    for (label p = csrStart_[c]; p < csrStart_[c + 1]; ++p)
    {
        out +=
            max(csrArea_[p] & s.U, scalar(0))
          + mag(csrArea_[p])*Foam::sqrt(s.theta/constant::mathematical::twoPi);
    }

    auto next = [&](const scalar q)
    {
        const scalar rho = g.rho + q/dt*r[0];
        const vector U((g.rho*g.U + q/dt*vector(r[1], r[2], r[3]))/rho);
        const scalar E = 0.5*g.rho*(3*g.theta + magSqr(g.U)) + q/dt*r[4];
        return gasState{rho, U, (2*E/rho - magSqr(U))/3};
    };
    const gasState F(next(1));
    if (!(F.rho > 0 && F.theta > 0)) return;

    scalar more = 0.6*dt*F.rho/s.rho/(1 + dt*out/mesh_.V()[c]);
    gasState m(next(1 + more));
    while (!(m.rho > 0.5*F.rho && m.theta > 0.5*F.theta) && more > 1e-3)
    {
        more *= 0.5;
        m = next(1 + more);
    }
    if (!(m.rho > 0 && m.theta > 0)) m = F;
    if (!binaryCollision().rescale(G, m)) binaryCollision().rescale(G, F);
}


template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::positiveTimeStep(const scalar rDeltaT)
{
    const bool active = binaryCollision().active();
    const label nk = grid_->size();
    const scalar dt = 1/rDeltaT;
    const scalarField& V = mesh_.V();

    fStart_ = f_;
    fbStart_ = fb_;
    DynamicList<label> repeat;
    label nCells = 0;

    // Cells where l b > 1 + b, l with the speed of sound
    boolList stiff(rho_.size(), false);
    scalarField noise(rho_.size(), 0);          // rounding in what they lose
    const scalar tiny =
        max(1e-8, 50*scalar(std::numeric_limits<real>::epsilon()));
    List<gasState> start(rho_.size());
    if (active) forAll(rho_, c)
    {
        const std::size_t i = std::size_t(c)*nk;
        const gasState s(grid_->state(f_.cdata() + i));
        start[c] = s;
        const scalar b = dt*grid_->state(gain_.cdata() + i).rho/s.rho;
        noise[c] = tiny*(1 + b);
        scalar l = 0;
        for (label p = csrStart_[c]; p < csrStart_[c + 1]; ++p)
        {
            l +=
                mag(csrArea_[p] & s.U)
              + mag(csrArea_[p])*Foam::sqrt(5*s.theta/3);
        }
        stiff[c] = 0.5*dt/V[c]*l*b > 1 + b;
    }

    scalarField left(rho_.size(), 0), change(rho_.size(), 0);
    stepPass_ = 0;

    while (true)
    {
        ++stepPass_;
        lag_ = 0;
        nCutFluxes_ = 0;
        for (label b = 0; b < grid_->nBins(); ++b) moveBin(b, rDeltaT);
        if (!active)
        {
            label invalid = 0;
            for (const real v : f_)
                if (!(v >= 0 && std::isfinite(v))) { invalid = 1; break; }
            if (returnReduce(invalid, maxOp<label>()))
            {
                FatalErrorInFunction
                    << "Negative or nonfinite distribution after collisionless transport."
                    << " Reduce deltaT or review the boundary fluxes."
                    << exit(FatalError);
            }
            break;
        }

        // Size of the changes of density, momentum and energy in stiff cells:
        // of the amount to give back, and of the whole step
        scalar sum = 0;
        label nStiff = 0;
        forAll(rho_, c)
        {
            scalar* r = lag_.data() + 5*c;
            for (label d = 0; d < 5; ++d) r[d] *= dt/V[c];
            for (label d = 0; d < 3; ++d) if (grid_->even(d)) r[d + 1] = 0;
            if (!stiff[c]) continue;

            const gasState& a = start[c];
            const gasState s(grid_->state(f_.cdata() + std::size_t(c)*nk));
            const scalar e = 0.5*a.rho*(3*a.theta + magSqr(a.U));
            const vector p(r[1], r[2], r[3]);
            const auto size = [&](scalar dRho, const vector& dP, scalar dE)
            {
                return
                    max(mag(dRho)/a.rho, max(mag(dE)/e, mag(dP)/sqrt(a.rho*e)));
            };
            left[c] = size(r[0], p, r[4]);
            change[c] =
                size
                (
                    s.rho + r[0] - a.rho,
                    s.rho*s.U + p - a.rho*a.U,
                    0.5*s.rho*(3*s.theta + magSqr(s.U)) + r[4] - e
                );
            sum += sqr(change[c]);
            ++nStiff;
        }
        reduce(sum, sumOp<scalar>());
        const scalar mean =
            Foam::sqrt(sum/max(returnReduce(nStiff, sumOp<label>()), label(1)));

        // Give back what the cells have lost, where they can take it
        repeat.clear();
        forAll(rho_, c)
        {
            real* f = f_.data() + std::size_t(c)*nk;
            const scalar* r = lag_.cdata() + 5*c;
            const bool done =
                (!stiff[c] || left[c] <= 0.2*max(change[c], mean) + noise[c])
             && binaryCollision().addPositive
                (
                    f, grid_->state(f), r[0], vector(r[1], r[2], r[3]), r[4]
                );
            if (!done) repeat.append(c);
        }
        const label nBad = returnReduce(repeat.size(), sumOp<label>());
        if (stepPass_ == 1) nCells = nBad;
        if (!nBad) break;
        if (stepPass_ >= maxStepPasses_)
        {
            FatalErrorInFunction
                << "after " << stepPass_ << " passes " << nBad
                << " cells still have more to give back than they hold."
                << " Choose a smaller deltaT or a larger maxTimeStepPasses"
                << exit(FatalError);
        }
        for (const label c : repeat) nextGain(c, dt);
        std::copy(fStart_.cbegin(), fStart_.cend(), f_.begin());
        std::copy(fbStart_.cbegin(), fbStart_.cend(), fb_.begin());
    }

    Info<< "    Positive time step              = " << stepPass_ << " passes, "
        << nCells << " cells repeated, fluxes cut at "
        << returnReduce(nCutFluxes_, sumOp<label>()) << " nodes" << endl;
}


template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::limitIncrements
(
    const label b,
    const bool second,
    const scalar rDeltaT
)
{
    // The sweep solves, for one node,
    //
    //     D f = B - (what the increments take) + (what they bring) + inflow,
    //     D = V(1/dt + nu) + outflow,  B = V f0/dt + V G + known inflow
    //
    // with the increments, the fluxes beyond the upwind ones, from f0. A node
    // has at least low = (B - all that is asked of it)/D in the end, if this
    // is positive, so B' = B + sum(inflow of low) is there for certain. If the
    // increments ask for T > B', each gets the share B'/T of what it asks.

    if (!second && !corrected_) return;

    typedef faceVector<real> vec;
    const std::size_t nJ = nJumps_;
    const label nC = mesh_.nCells(), nI = mesh_.nInternalFaces();
    const label k0 = grid_->binStart(b);
    const label nk = grid_->binStart(b + 1) - k0;
    const std::size_t nK = grid_->size();
    const labelUList& own = mesh_.owner();
    const labelUList& nei = mesh_.neighbour();
    const surfaceVectorField& Sf = mesh_.Sf();
    const surfaceVectorField& Cf = mesh_.Cf();
    const vectorField& C = mesh_.C().primitiveField();
    const surfaceScalarField& wt = mesh_.weights();
    const scalarField& V = mesh_.V();
    const fvBoundaryMesh& bm = mesh_.boundary();
    const real* __restrict__ cx = grid_->rx().cdata() + k0;
    const real* __restrict__ cy = grid_->ry().cdata() + k0;
    const real* __restrict__ cz = grid_->rz().cdata() + k0;

    const std::size_t block = std::size_t(nC)*nk;
    increments_.setSize(std::size_t(nI + nHalo_)*nkMax_);
    stepWork_.setSize(std::size_t(3*nC)*nkMax_);
    real* there = stepWork_.data();             // B, then B'
    real* asked = there + block;                // T
    real* low = asked + block;                  // low, then the share
    std::fill(asked, asked + block, real(0));

    auto row = [nk](real* a, const label i) { return a + std::size_t(i)*nk; };
    auto cell = [&](const label c) { return f_.cdata() + c*nK + k0; };
    auto grd = [&](const label c) { return grad_.cdata() + std::size_t(3)*c*nk; };
    // Cell behind the upwind one on its line of cells, see setLines()
    auto behind = [&](const lineOfCells& l) -> const real*
    {
        return
            l.behind >= 0 ? cell(l.behind)
          : halo_.cdata() + std::size_t(-2 - l.behind)*nk;
    };
    const limitedIncrement<real> limited(scheme_, sqr(limiterEps_));


    // Increments out of the owner, or out of the cell at a coupled face

    for (label i = 0; i < nI; ++i)
    {
        const label P = own[i], N = nei[i];
        real* __restrict__ A = row(increments_.data(), i);
        std::fill(A, A + nk, real(0));

        if (corrected_)
        {
            planes_[cellPlane_[P]].addToBin
            (
                b, k0, jump_.cdata() + P*nJ, wt[i]*Sf[i], A, nullptr
            );
            planes_[cellPlane_[N]].addToBin
            (
                b, k0, jump_.cdata() + N*nJ, (1 - wt[i])*Sf[i], A, nullptr
            );
        }
        if (!second) continue;

        const real* __restrict__ fP = cell(P);
        const real* __restrict__ fN = cell(N);
        const real* __restrict__ gP = grd(P);
        const real* __restrict__ gN = grd(N);
        const vec S(Sf[i]);

        if (scheme_ == transportScheme::linearUpwind)
        {
            const vec a(Cf[i] - C[P]), n(Cf[i] - C[N]);
            #pragma omp simd
            for (label k = 0; k < nk; ++k)
            {
                const real phi = S.x*cx[k] + S.y*cy[k] + S.z*cz[k];
                A[k] +=
                    phi
                   *(
                        phi > 0
                      ? a.x*gP[k] + a.y*gP[nk+k] + a.z*gP[2*nk+k]
                      : n.x*gN[k] + n.y*gN[nk+k] + n.z*gN[2*nk+k]
                    );
            }
        }
        else
        {
            const vec d(C[N] - C[P]);
            const real wP = wt[i], wN = 1 - wP;
            const real tP = lineP_[i].share, tN = lineN_[i].share;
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
                const real eP = limited(sP, df, fP[k], wN);
                const real eN = -limited(sN, df, fN[k], wP);
                A[k] += phi*(phi > 0 ? eP : eN);
            }
        }
    }
    forAll(bm, patchi)
    {
        if (hStart_[patchi] < 0) continue;
        const labelUList& fc = bm[patchi].faceCells();
        forAll(fc, i)
        {
            const std::size_t h = hStart_[patchi] + i;
            const vector& Si = Sf.boundaryField()[patchi][i];
            const scalar w = wt.boundaryField()[patchi][i];
            const vec S(Si);
            real* __restrict__ A = row(increments_.data(), nI + h);
            const real* __restrict__ fP = cell(fc[i]);
            const real* __restrict__ fN = row(halo_.data(), h);
            const real* __restrict__ eP = row(sendFace_.data(), h);
            const real* __restrict__ eN = row(haloFace_.data(), h);
            #pragma omp simd
            for (label k = 0; k < nk; ++k)
            {
                const real phi = S.x*cx[k] + S.y*cy[k] + S.z*cz[k];
                A[k] = phi*(phi > 0 ? eP[k] - fP[k] : eN[k] - fN[k]);
            }
            if (!corrected_) continue;
            planes_[cellPlane_[fc[i]]].addToBin
            (
                b, k0, jump_.cdata() + fc[i]*nJ, w*Si, A, nullptr
            );
            planes_[haloPlane_[h]].addToBin
            (
                b, k0, jumpHalo_.cdata() + h*nJ, (1 - w)*Si, A, nullptr
            );
        }
    }


    // What is there, and what is asked for

    for (label c = 0; c < nC; ++c)
    {
        const real* __restrict__ f = cell(c);
        const real* __restrict__ G = ofBin(gain_, c, k0, nk);
        real* __restrict__ B = row(there, c);
        const real v = V[c], a = rDeltaT;
        #pragma omp simd
        for (label k = 0; k < nk; ++k) B[k] = v*(a*f[k] + G[k]);
    }
    forAll(bm, patchi)
    {
        if (bStart_[patchi] < 0) continue;
        const labelUList& fc = bm[patchi].faceCells();
        forAll(fc, i)
        {
            const std::size_t face = bStart_[patchi] + i;
            const vector& Si = Sf.boundaryField()[patchi][i];
            const vec S(Si);
            const real* __restrict__ fP = cell(fc[i]);
            const real* __restrict__ fF = fb_.cdata() + face*nK + k0;
            real* __restrict__ B = row(there, fc[i]);
            real* __restrict__ T = row(asked, fc[i]);
            #pragma omp simd
            for (label k = 0; k < nk; ++k)
            {
                const real phi = S.x*cx[k] + S.y*cy[k] + S.z*cz[k];
                const real more = phi*(fF[k] - fP[k]);
                B[k] -= phi > 0 ? 0 : phi*fF[k];
                T[k] += phi > 0 && more > 0 ? more : 0;
            }
            if (corrected_)
            {
                planes_[facePlane_[face]].addToBin
                (
                    b, k0, jumpFace_.cdata() + face*nJ, -Si, B, nullptr
                );
            }
        }
    }
    for (label i = 0; i < nI; ++i)
    {
        const real* __restrict__ A = row(increments_.data(), i);
        real* __restrict__ tP = row(asked, own[i]);
        real* __restrict__ tN = row(asked, nei[i]);
        #pragma omp simd
        for (label k = 0; k < nk; ++k)
        {
            tP[k] += A[k] > 0 ? A[k] : 0;
            tN[k] += A[k] < 0 ? -A[k] : 0;
        }
    }
    forAll(bm, patchi)
    {
        if (hStart_[patchi] < 0) continue;
        const labelUList& fc = bm[patchi].faceCells();
        forAll(fc, i)
        {
            const real* __restrict__ A =
                row(increments_.data(), nI + hStart_[patchi] + i);
            real* __restrict__ T = row(asked, fc[i]);
            #pragma omp simd
            for (label k = 0; k < nk; ++k) T[k] += A[k] > 0 ? A[k] : 0;
        }
    }


    // The least that each node will have, and what its neighbours send of that

    realList diag(nk);
    real* __restrict__ D = diag.data();
    for (label c = 0; c < nC; ++c)
    {
        const real* __restrict__ nu = ofBin(nu_, c, k0, nk);
        const real* __restrict__ B = row(there, c);
        const real* __restrict__ T = row(asked, c);
        real* __restrict__ l = row(low, c);
        const real v = V[c], a = rDeltaT;
        #pragma omp simd
        for (label k = 0; k < nk; ++k) D[k] = v*(a + nu[k]);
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
        for (label k = 0; k < nk; ++k)
        {
            l[k] = B[k] > T[k] ? (B[k] - T[k])/D[k] : 0;
        }
    }
    if (nHalo_) exchangeCells(low, nk, 0, nk, halo_.data());
    for (label c = 0; c < nC; ++c)
    {
        real* __restrict__ B = row(there, c);
        for (label p = csrStart_[c]; p < csrStart_[c + 1]; ++p)
        {
            const label nb = csrNbr_[p];
            if (nb == -1) continue;
            const real* __restrict__ l =
                nb >= 0 ? row(low, nb) : row(halo_.data(), -2 - nb);
            const vec S(csrArea_[p]);
            #pragma omp simd
            for (label k = 0; k < nk; ++k)
            {
                const real phi = S.x*cx[k] + S.y*cy[k] + S.z*cz[k];
                B[k] -= phi > 0 ? 0 : phi*l[k];
            }
        }
    }


    // Shares, and the part of the increments that is taken back

    real* share = low;
    label nCut = 0;
    #pragma omp simd reduction(+:nCut)
    for (std::size_t j = 0; j < block; ++j)
    {
        const real most = there[j] > 0 ? there[j] : 0;
        const bool cut = asked[j] > most;
        share[j] = cut ? most/asked[j] : 1;
        nCut += cut;
    }
    nCutFluxes_ += nCut;
    if (!returnReduce(nCut, sumOp<label>())) return;
    if (nHalo_) exchangeCells(share, nk, 0, nk, halo_.data());

    for (label i = 0; i < nI; ++i)
    {
        const real* __restrict__ A = row(increments_.data(), i);
        const real* __restrict__ sP = row(share, own[i]);
        const real* __restrict__ sN = row(share, nei[i]);
        real* __restrict__ rP = row(res_.data(), own[i]);
        real* __restrict__ rN = row(res_.data(), nei[i]);
        #pragma omp simd
        for (label k = 0; k < nk; ++k)
        {
            const real x = A[k]*(1 - (A[k] > 0 ? sP[k] : sN[k]));
            rP[k] += x;
            rN[k] -= x;
        }
    }
    forAll(bm, patchi)
    {
        const labelUList& fc = bm[patchi].faceCells();
        forAll(fc, i)
        {
            const real* __restrict__ s = row(share, fc[i]);
            real* __restrict__ r = row(res_.data(), fc[i]);
            if (hStart_[patchi] >= 0)
            {
                const std::size_t h = hStart_[patchi] + i;
                const real* __restrict__ A = row(increments_.data(), nI + h);
                const real* __restrict__ sN = row(halo_.data(), h);
                #pragma omp simd
                for (label k = 0; k < nk; ++k)
                {
                    r[k] += A[k]*(1 - (A[k] > 0 ? s[k] : sN[k]));
                }
            }
            else if (bStart_[patchi] >= 0)
            {
                const vec S(Sf.boundaryField()[patchi][i]);
                const real* __restrict__ fP = cell(fc[i]);
                real* __restrict__ fF =
                    fb_.data() + std::size_t(bStart_[patchi] + i)*nK + k0;
                #pragma omp simd
                for (label k = 0; k < nk; ++k)
                {
                    const real phi = S.x*cx[k] + S.y*cy[k] + S.z*cz[k];
                    const real e = fF[k] - fP[k];
                    const real x = phi > 0 && e > 0 ? (1 - s[k])*e : 0;
                    fF[k] -= x;
                    r[k] += phi*x;
                }
            }
        }
    }
}


// ************************************************************************* //
