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
    Synthetic acceleration of the steady iteration by a linear Shakhov model.

    Source iteration carries information over one mean free path per step and
    needs O(Kn^-2) steps; every step costs one full collision evaluation. After
    a step f -> f + df, the error e of the new iterate obeys

        (T + nu - K) e = K df ,

    T: transport, K: linearised gain. Replacing the collision terms by those of
    the linear Shakhov model about the local Maxwellian M gives

        T e + nuS e = nuS M P8[e + df] ,

    whose right side depends on eight moments per cell only (rho, U, T, q). It
    is solved by sweeps that keep these moments and one amplitude per wall
    face, never e itself, so no storage of the size of f is needed. Only the
    13-moment part of e is added to f:

        f -> f + M P13[e] .

    e tends to zero with df, so the converged solution is still that of the
    full collision integral. Every inner iteration costs about one transport
    step; the macroscopic acceleration is much cheaper and is the default.

    \verbatim
    solution
    {
        acceleration        kinetic;
        innerIterations     60;
        innerTolerance      0.05;
    }
    \endverbatim
\*---------------------------------------------------------------------------*/

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::addMoments
(
    const label c,
    const label k0,
    const label nk,
    const real* __restrict__ e,
    scalar* __restrict__ m
) const
{
    // Moments of a perturbation in the frame of the local gas:
    // e, C e, (C^2/3 - theta) e, C C e (6), C C^2/2 e
    const vector U(U_[c]);
    const scalar ux = U.x(), uy = U.y(), uz = U.z(), th = theta_[c];
    const scalar* __restrict__ x = grid_->cx().cdata() + k0;
    const scalar* __restrict__ y = grid_->cy().cdata() + k0;
    const scalar* __restrict__ z = grid_->cz().cdata() + k0;
    const scalar w = grid_->w();

    scalar r = 0, mx = 0, my = 0, mz = 0, t = 0;
    scalar xx = 0, xy = 0, xz = 0, yy = 0, yz = 0, zz = 0;
    scalar qx = 0, qy = 0, qz = 0;

    #pragma omp simd reduction(+:r,mx,my,mz,t,xx,xy,xz,yy,yz,zz,qx,qy,qz)
    for (label k = 0; k < nk; ++k)
    {
        const scalar a = x[k] - ux, b = y[k] - uy, g = z[k] - uz, v = e[k];
        const scalar c2 = a*a + b*b + g*g, h = 0.5*c2*v;
        r += v; mx += a*v; my += b*v; mz += g*v;
        t += (c2/3 - th)*v;
        xx += a*a*v; xy += a*b*v; xz += a*g*v;
        yy += b*b*v; yz += b*g*v; zz += g*g*v;
        qx += a*h; qy += b*h; qz += g*h;
    }

    m[0] += w*r; m[1] += w*mx; m[2] += w*my; m[3] += w*mz; m[4] += w*t;
    m[5] += w*xx; m[6] += w*xy; m[7] += w*xz;
    m[8] += w*yy; m[9] += w*yz; m[10] += w*zz;
    m[11] += w*qx; m[12] += w*qy; m[13] += w*qz;
}


template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::cleanMoments(scalar* m) const
{
    // Sums that vanish by symmetry when only one half of the nodes is stored
    if (grid_->even(0)) m[1] = m[6] = m[7] = m[11] = 0;
    if (grid_->even(1)) m[2] = m[6] = m[9] = m[12] = 0;
    if (grid_->even(2)) m[3] = m[7] = m[9] = m[13] = 0;
}


template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::accelerateKinetic()
{
    const label nC = mesh_.nCells(), nk = grid_->size();
    const scalarField& V = mesh_.V();
    const fvBoundaryMesh& bm = mesh_.boundary();
    const label nM = nMom_;
    const scalar Pr = 2.0/3.0;
    auto mu = [&](const scalar th) { return binaryCollision().mu(th); };

    scalarField e(nM*nC, 0.0), eNew(nM*nC);
    scalarField wallA(nBnd_, 0.0), wallJ(nBnd_), wallK(nBnd_, 1.0);
    realList haloE(std::size_t(nHalo_)*nk, real(0));

    // Specular faces return what left the gas in the previous inner iteration
    labelList specStart(bm.size(), -1);
    label nSpec = 0;
    for (const label patchi : symmetryPatches_)
    {
        specStart[patchi] = nSpec;
        nSpec += bm[patchi].size();
    }
    realList spec(std::size_t(nSpec)*nk, real(0)), specNew(spec.size());

    boolList isWall(bm.size(), false);
    for (const label patchi : wallPatches_) isWall[patchi] = true;

    // Half-range flux emitted per unit amplitude at the diffuse walls
    // Walls count as fully diffuse here
    realList M(nk);
    const scalar R = constProps_[0].R();
    auto wallState = [&](const label patchi, const label i)
    {
        gasState s;
        s.rho = 1;
        s.U = boundaryU_.boundaryField()[patchi][i];
        s.theta = R*boundaryT_.boundaryField()[patchi][i];
        return s;
    };
    for (const label patchi : wallPatches_)
    {
        const vectorField& S = mesh_.Sf().boundaryField()[patchi];
        forAll(S, i)
        {
            grid_->maxwellian(wallState(patchi, i), M.data());
            scalar K = 0;
            for (label k = 0; k < nk; ++k)
            {
                K += grid_->w()*max(-(grid_->c(k) & S[i]), scalar(0))*M[k];
            }
            wallK[bStart_[patchi] + i] = K;
        }
    }

    scalarField norm(nC), nuS(nC);
    forAll(norm, c)
    {
        const scalar th = theta_[c];
        nuS[c] = rho_[c]*th/mu(th);
        norm[c] =
            rho_[c]
           /(::pow(constant::mathematical::twoPi*th, 1.5)*grid_->f0());
    }

    realList Mrow(nkMax_), rhs(nkMax_), diag(nkMax_), eb(nkMax_);
    label it = 0;
    scalar ratio = 1;

    // In a closed domain a uniform change of the density is a null mode of the
    // error equation; keep the total mass of the source zero
    const scalar totalMass = gSum(rho_*V);
    auto removeMass = [&](scalarField& m)
    {
        if (!closed_) return;
        scalar s = 0;
        for (label c = 0; c < nC; ++c) s += m[nM*c]*V[c];
        reduce(s, sumOp<scalar>());
        for (label c = 0; c < nC; ++c) m[nM*c] -= rho_[c]*s/totalMass;
    };
    removeMass(dfMom_);

    for (; it < nInner_ && ratio > innerTol_; ++it)
    {
        eNew = 0;
        wallJ = 0;

        for (label b = 0; b < grid_->nBins(); ++b)
        {
            const label k0 = grid_->binStart(b);
            const label n = grid_->binStart(b + 1) - k0;
            const real* __restrict__ cx = grid_->rx().cdata() + k0;
            const real* __restrict__ cy = grid_->ry().cdata() + k0;
            const real* __restrict__ cz = grid_->rz().cdata() + k0;
            const scalar w = grid_->w();

            // Zero for upwind neighbours that come later in this order, which
            // happens on non-orthogonal meshes; it only weakens the correction
            std::fill(df_.begin(), df_.end(), real(0));

            for (const label c : order_[b])
            {
                // Source nuS M P8[e + df]
                const scalar* s0 = e.cdata() + nM*c;
                const scalar* s1 = dfMom_.cdata() + nM*c;
                const scalar th = theta_[c], rho = rho_[c];
                const scalar ux = U_[c].x(), uy = U_[c].y(), uz = U_[c].z();

                const scalar a0 = (s0[0] + s1[0])/rho;
                const scalar a1 = (s0[1] + s1[1])/(rho*th);
                const scalar a2 = (s0[2] + s1[2])/(rho*th);
                const scalar a3 = (s0[3] + s1[3])/(rho*th);
                const scalar a4 = (s0[4] + s1[4])/(rho*th);
                const scalar qf = (1 - Pr)/(5*rho*th*th);
                const scalar q1 = qf*(s0[11] + s1[11] - 2.5*th*(s0[1] + s1[1]));
                const scalar q2 = qf*(s0[12] + s1[12] - 2.5*th*(s0[2] + s1[2]));
                const scalar q3 = qf*(s0[13] + s1[13] - 2.5*th*(s0[3] + s1[3]));
                const scalar h = 1/th, vn = V[c]*nuS[c], amp = vn*norm[c];

                grid_->maxwellianBin(b, U_[c], th, Mrow.data());

                real* __restrict__ R = rhs.data();
                real* __restrict__ D = diag.data();
                const real* __restrict__ Mr = Mrow.cdata();

                #pragma omp simd
                for (label k = 0; k < n; ++k)
                {
                    const scalar x = cx[k]-ux, y = cy[k]-uy, z = cz[k]-uz;
                    const scalar c2 = h*(x*x + y*y + z*z);
                    R[k] = amp*Mr[k]*
                    (
                        a0 + a1*x + a2*y + a3*z + a4*(0.5*c2 - 1.5)
                      + (q1*x + q2*y + q3*z)*(c2 - 5)
                    );
                    D[k] = vn;
                }

                for (label p = csrStart_[c]; p < csrStart_[c + 1]; ++p)
                {
                    const label nb = csrNbr_[p];
                    const vector S(csrArea_[p]);
                    const real* __restrict__ in = nullptr;

                    if (nb >= 0)
                    {
                        in = df_.cdata() + std::size_t(nb)*n;
                    }
                    else if (nb <= -2)
                    {
                        in = haloE.cdata() + std::size_t(-2 - nb)*nk + k0;
                    }
                    else
                    {
                        const label bf = csrBnd_[p], patchi = facePatch_[bf];
                        const label i = bf - bStart_[patchi];

                        if (isWall[patchi])
                        {
                            const gasState s1(wallState(patchi, i));
                            const scalar th1 = s1.theta;
                            const scalar g =
                                wallA[bf]
                               /(
                                    ::pow(constant::mathematical::twoPi*th1, 1.5)
                                   *grid_->f0()
                                );
                            grid_->maxwellianBin
                            (
                                b, s1.U, th1, eb.data()
                            );
                            real* __restrict__ ebp = eb.data();
                            for (label k = 0; k < n; ++k) ebp[k] *= g;
                        }
                        else if (specStart[patchi] >= 0)
                        {
                            const real* sp =
                                spec.cdata()
                              + std::size_t(specStart[patchi] + i)*nk + k0;
                            std::copy(sp, sp + n, eb.data());
                        }
                        else
                        {
                            std::fill(eb.begin(), eb.begin() + n, real(0));
                        }
                        in = eb.cdata();
                    }

                    #pragma omp simd
                    for (label k = 0; k < n; ++k)
                    {
                        const scalar phi = S.x()*cx[k] + S.y()*cy[k] + S.z()*cz[k];
                        D[k] += phi > 0 ? phi : 0;
                        R[k] -= phi > 0 ? 0 : phi*in[k];
                    }
                }

                real* __restrict__ d = df_.data() + std::size_t(c)*n;
                #pragma omp simd
                for (label k = 0; k < n; ++k) d[k] = R[k]/(D[k] + real(1e-36));

                addMoments(c, k0, n, d, eNew.data() + nM*c);

                // What leaves through the boundary faces of this cell
                for (label p = csrStart_[c]; p < csrStart_[c + 1]; ++p)
                {
                    if (csrNbr_[p] != -1) continue;
                    const label bf = csrBnd_[p], patchi = facePatch_[bf];
                    const vector S(csrArea_[p]);

                    if (isWall[patchi])
                    {
                        scalar J = 0;
                        #pragma omp simd reduction(+:J)
                        for (label k = 0; k < n; ++k)
                        {
                            const scalar phi =
                                S.x()*cx[k] + S.y()*cy[k] + S.z()*cz[k];
                            J += phi > 0 ? w*phi*d[k] : 0;
                        }
                        wallJ[bf] += J;
                    }
                    else if (specStart[patchi] >= 0)
                    {
                        const label i = bf - bStart_[patchi];
                        std::copy
                        (
                            d, d + n,
                            specNew.data()
                          + std::size_t(specStart[patchi] + i)*nk + k0
                        );
                    }
                }
            }

            if (nHalo_)
            {
                exchangeCells(df_.cdata(), n, 0, n, halo_.data());
                for (label h = 0; h < nHalo_; ++h)
                {
                    const real* p = halo_.cdata() + std::size_t(h)*n;
                    std::copy
                    (
                        p, p + n, haloE.data() + std::size_t(h)*nk + k0
                    );
                }
            }
        }

        // Boundary state for the next inner iteration
        forAll(bm, patchi)
        {
            if (bStart_[patchi] < 0) continue;
            forAll(bm[patchi], i)
            {
                const label bf = bStart_[patchi] + i;
                if (isWall[patchi]) wallA[bf] = wallJ[bf]/wallK[bf];
                else if (specStart[patchi] >= 0)
                {
                    const vector& S = mesh_.Sf().boundaryField()[patchi][i];
                    const label a =
                        mag(S.x()) > 0.5*mag(S) ? 0
                      : mag(S.y()) > 0.5*mag(S) ? 1 : 2;
                    const labelList& mir = grid_->mirror(a);
                    const std::size_t s =
                        std::size_t(specStart[patchi] + i)*nk;
                    for (label k = 0; k < nk; ++k)
                    {
                        spec[s + k] = mir[k] >= 0 ? specNew[s + mir[k]] : real(0);
                    }
                }
            }
        }

        forAll(rho_, c) cleanMoments(eNew.data() + nM*c);
        removeMass(eNew);

        scalar dMax = 0, eMax = 0;
        forAll(rho_, c)
        {
            const scalar* m = eNew.cdata() + nM*c;
            const scalar s = Foam::sqrt(theta_[c]);
            const scalar* o = e.cdata() + nM*c;
            // density, velocity and temperature in comparable units
            dMax = max(dMax, mag(m[0] - o[0])/rho_[c]);
            eMax = max(eMax, mag(m[0])/rho_[c]);
            for (label j = 1; j < 4; ++j)
            {
                dMax = max(dMax, mag(m[j] - o[j])/(rho_[c]*s));
                eMax = max(eMax, mag(m[j])/(rho_[c]*s));
            }
            dMax = max(dMax, mag(m[4] - o[4])/(rho_[c]*s*s));
            eMax = max(eMax, mag(m[4])/(rho_[c]*s*s));
        }
        reduce(dMax, maxOp<scalar>());
        reduce(eMax, maxOp<scalar>());
        ratio = eMax > VSMALL ? dMax/eMax : 0;
        innerSize_ = eMax;
        e.transfer(eNew);
        eNew.setSize(nM*nC);
    }
    innerCount_ = it;

    // Limit the correction where the linear theory cannot hold
    const scalar fac = min(scalar(1), 0.2/max(innerSize_, VSMALL));

    auto addCorrection = [&](const label c, real* f)
    {
        const scalar* m = e.cdata() + nM*c;
        const scalar th = theta_[c], rho = rho_[c], h = 1/th;
        const scalar ux = U_[c].x(), uy = U_[c].y(), uz = U_[c].z();
        const scalar p = rho*th;
        const scalar a0 = m[0]/rho, a1 = m[1]/p, a2 = m[2]/p, a3 = m[3]/p;
        const scalar a4 = m[4]/p;
        const scalar tr = (m[5] + m[8] + m[10])/3, s2 = 0.5/(p*th);
        const scalar sxx = s2*(m[5] - tr), syy = s2*(m[8] - tr);
        const scalar szz = s2*(m[10] - tr);
        const scalar sxy = 2*s2*m[6], sxz = 2*s2*m[7], syz = 2*s2*m[9];
        const scalar qf = 1/(5*p*th);
        const scalar q1 = qf*(m[11] - 2.5*th*m[1]);
        const scalar q2 = qf*(m[12] - 2.5*th*m[2]);
        const scalar q3 = qf*(m[13] - 2.5*th*m[3]);

        gasState s(state(c));
        s.rho *= fac;
        grid_->maxwellian(s, M.data());

        const scalar* __restrict__ cx = grid_->cx().cdata();
        const scalar* __restrict__ cy = grid_->cy().cdata();
        const scalar* __restrict__ cz = grid_->cz().cdata();
        real* __restrict__ Mp = M.data();

        #pragma omp simd
        for (label k = 0; k < nk; ++k)
        {
            const scalar x = cx[k] - ux, y = cy[k] - uy, z = cz[k] - uz;
            const scalar c2 = h*(x*x + y*y + z*z);
            Mp[k] *=
                a0 + a1*x + a2*y + a3*z + a4*(0.5*c2 - 1.5)
              + sxx*x*x + syy*y*y + szz*z*z + sxy*x*y + sxz*x*z + syz*y*z
              + (q1*x + q2*y + q3*z)*(c2 - 5);
        }
        for (label k = 0; k < nk; ++k) f[k] += Mp[k];
    };

    forAll(rho_, c) addCorrection(c, f_.data() + std::size_t(c)*nk);

    // The same change for the molecules that arrive at the boundary
    forAll(bm, patchi)
    {
        if (bStart_[patchi] < 0) continue;
        const labelUList& fc = bm[patchi].faceCells();
        const vectorField& S = mesh_.Sf().boundaryField()[patchi];
        realList d(nk);
        forAll(fc, i)
        {
            std::fill(d.begin(), d.end(), real(0));
            addCorrection(fc[i], d.data());
            real* f = fb_.data() + std::size_t(bStart_[patchi] + i)*nk;
            for (label k = 0; k < nk; ++k)
            {
                if ((grid_->c(k) & S[i]) > 0) f[k] += d[k];
            }
        }
    }
}


// ************************************************************************* //
