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
    Macroscopic acceleration of the steady iteration.

    In a step f -> f + df the loss is implicit and the gain is not, so the new
    f violates the conservation laws of a cell by

        R = V int (1, c, c^2/2) nu df dc ,

    which is all that is left of source iteration once the transport sweeps
    are exact. In a collisional gas R is a small residue and it takes
    O(Kn^-2) steps to spread it. Here it is spread at once: find the change of
    density, velocity and temperature with

        sum_faces [F(W + dW) - F(W)] = R ,

    where F is a first-order flux of the conservation laws, and add the
    difference of the two local Maxwellians to f. This is the idea of the
    general synthetic iterative scheme (W. Su et al., J. Comput. Phys. 407,
    109245, 2020) in the form of a correction equation. R tends to zero with
    df: F shapes the path only, and the converged f solves the discrete
    Boltzmann equation exactly as without acceleration.

    F is the kinetic flux-vector splitting of a Maxwellian plus the viscous
    fluxes that its own numerical viscosity, 0.4 rho sqrt(theta) d, does not
    cover. It is linearised about W and solved with BiCGStab and block
    Gauss-Seidel preconditioning: five unknowns per cell, a small cost next to
    one transport step.

    Length of the step. The equation is linear in dW, and far from the solution
    a long step leads astray: in a channel with a throat at Mach 3 it asked for
    ten times what a cell may take in one step (30 % of density and temperature,
    half a thermal speed). Cut off cell by cell such a step balances nothing any
    more, and the next one is larger. So the step is that of an implicit time
    step of CFL cell crossings, d(V W)/dt being added to the left side. CFL
    starts at macroCFLStart. While a step asks for more than a cell may take it
    is computed again with a smaller CFL; after one that asks for less than half
    of it, CFL grows by a half, up to macroCFL. Near the solution nothing of this
    is left but the undamped step.

    \verbatim
    solution
    {
        acceleration        macroscopic;
        macroCFL            1000;       // of the implicit step, at most
        macroCFLStart       10;         // of the first one; as large as
                                        // macroCFL: the same in all steps
        innerIterations     60;         // of BiCGStab
        innerTolerance      0.05;
    }
    \endverbatim
\*---------------------------------------------------------------------------*/

#include <vector>

// * * * * * * * * * * * * * * * Local Functions * * * * * * * * * * * * * * //

namespace Foam
{
namespace macroscopic
{

//- Derivatives of the half-range fluxes int_{c.n>0} (c.n)(1, c, c^2/2) M dc
//  of a Maxwellian with respect to (rho, u, theta); row-major 5 x 5
inline void halfFlux
(
    const double* W,            // rho, u, theta
    const double* n,            // unit normal
    double* B,
    int variant = 0,
    const double* other = nullptr
)
{
    const double rho = W[0], th = W[4];
    const double* u = W + 1;
    const double un = u[0]*n[0] + u[1]*n[1] + u[2]*n[2];
    const double s = un/std::sqrt(2*th);
    const double Phi = 0.5*std::erfc(-s);
    const double g = std::sqrt(th/(2*M_PI))*std::exp(-s*s);
    const double t[3] = {u[0] - un*n[0], u[1] - un*n[1], u[2] - un*n[2]};
    const double e = 0.5*(t[0]*t[0] + t[1]*t[1] + t[2]*t[2]) + th;

    // Half-range moments of c_n; d/du m_k = k m_(k-1), and
    // d/dtheta m_k = k (k-1)/2 m_(k-2)
    const double J = un*Phi + g;
    const double P = (un*un + th)*Phi + un*g;
    const double H = (un*un + 3*th)*un*Phi + (un*un + 2*th)*g;
    const double Jt = g/(2*th);

    B[0] = J;
    B[4] = rho*Jt;
    for (int j = 0; j < 3; ++j) B[1 + j] = rho*Phi*n[j];

    for (int i = 0; i < 3; ++i)
    {
        double* r = B + 5*(i + 1);
        if (variant)
        {
            // Kinetic adaptation of Darbandi, Roohi & Mokarizadeh (2008),
            // Eq. 4.52. The half-range mass flux is rho J. Split momentum
            // as J (rho u_i) + n_i rho theta Phi. The pressure term stays
            // active in every run. Only the macroscopic Jacobian changes.
            // 1: full product rule. 2: lag J. 3: use a single face velocity
            // as the multiplier of dJ on internal faces, an extra experiment.
            const double ui = variant == 3 && other
                ? 0.5*(u[i] + other[1+i]) : u[i];
            const double factor = variant == 2 ? 0.0 : rho*ui;
            r[0] = J*u[i] + n[i]*th*Phi;
            for (int j = 0; j < 3; ++j)
            {
                r[1+j] = (i == j ? rho*J : 0.0)
                       + factor*Phi*n[j] + n[i]*rho*g*n[j];
            }
            r[4] = factor*Jt + n[i]*rho*(Phi - un*Jt);
            continue;
        }
        r[0] = t[i]*J + n[i]*P;
        for (int j = 0; j < 3; ++j)
        {
            r[1 + j] =
                rho*((i == j ? J : 0) + (t[i]*Phi + n[i]*J)*n[j]);
        }
        r[4] = rho*(t[i]*Jt + n[i]*Phi);
    }

    double* r = B + 20;
    r[0] = e*J + 0.5*H;
    for (int j = 0; j < 3; ++j) r[1 + j] = rho*(t[j]*J + (e*Phi + 1.5*P)*n[j]);
    r[4] = rho*(2.5*J + e*Jt);
}

//- In-place inverse of a 5 x 5 block, row pivoting
inline void invertBlock(double* A)
{
    double M[5][10];
    for (int i = 0; i < 5; ++i)
    for (int j = 0; j < 5; ++j)
    {
        M[i][j] = A[5*i + j];
        M[i][5 + j] = i == j;
    }
    for (int i = 0; i < 5; ++i)
    {
        int p = i;
        for (int r = i + 1; r < 5; ++r)
        {
            if (std::abs(M[r][i]) > std::abs(M[p][i])) p = r;
        }
        if (p != i) for (int j = 0; j < 10; ++j) std::swap(M[p][j], M[i][j]);
        const double d = 1/M[i][i];
        for (int j = 0; j < 10; ++j) M[i][j] *= d;
        for (int r = 0; r < 5; ++r)
        {
            if (r == i) continue;
            const double q = M[r][i];
            for (int j = 0; j < 10; ++j) M[r][j] -= q*M[i][j];
        }
    }
    for (int i = 0; i < 5; ++i)
    for (int j = 0; j < 5; ++j) A[5*i + j] = M[i][5 + j];
}

//- y -= A x
inline void subtractProduct(const double* __restrict__ A, const double* x, double* y)
{
    for (int i = 0; i < 5; ++i)
    {
        const double* r = A + 5*i;
        y[i] -= r[0]*x[0] + r[1]*x[1] + r[2]*x[2] + r[3]*x[3] + r[4]*x[4];
    }
}

} // End namespace macroscopic
} // End namespace Foam


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::accelerateMacroscopic()
{
    typedef std::vector<double> dvec;
    using namespace macroscopic;
    const int variant = solution_.getOrDefault<label>("macroVariant", 0);
    if (variant < 0 || variant > 3)
    {
        FatalErrorInFunction << "macroVariant must be 0, 1, 2 or 3"
            << exit(FatalError);
    }
    if (nIter_ <= 2) Info<< "MACRO_VARIANT=" << variant << endl;

    const label nC = mesh_.nCells();
    const scalarField& V = mesh_.V();
    const fvBoundaryMesh& bm = mesh_.boundary();

    // Right side; sums that vanish by symmetry on half a velocity grid
    scalarField& b = lag_;
    for (label c = 0; c < nC; ++c)
    {
        for (label d = 0; d < 3; ++d) if (grid_->even(d)) b[5*c + 1 + d] = 0;
    }
    if (closed_)
    {
        // A closed domain has no net source of mass
        scalar s = 0;
        for (label c = 0; c < nC; ++c) s += b[5*c];
        const scalar a =
            returnReduce(s, sumOp<scalar>())/gSum(rho_*V);
        for (label c = 0; c < nC; ++c) b[5*c] -= a*rho_[c]*V[c];
    }

    // State of the cells and of the neighbours across coupled patches
    scalarField W(5*nC), Wh(5*nHalo_);
    for (label c = 0; c < nC; ++c)
    {
        W[5*c] = rho_[c];
        for (label d = 0; d < 3; ++d) W[5*c + 1 + d] = U_[c][d];
        W[5*c + 4] = theta_[c];
    }
    if (nHalo_) this->template exchangeCells<scalar>(W.cdata(), 5, 0, 5, Wh.data());

    // Treatment of the boundary faces: 0 open, 1 wall, 2 symmetry
    labelList kind(bm.size(), 0);
    for (const label patchi : wallPatches_) kind[patchi] = 1;
    for (const label patchi : symmetryPatches_) kind[patchi] = 2;
    const scalar R = constProps_[0].R();


    // Matrix

    dvec A(25*std::size_t(csrNbr_.size()), 0.0), D(25*std::size_t(nC), 0.0);
    dvec rowScale(5*std::size_t(nC)), waves(nC);

    for (label c = 0; c < nC; ++c)
    {
        const double* w = W.cdata() + 5*c;
        const double a = std::sqrt(w[4]);
        double* d = &D[25*std::size_t(c)];
        double sumS = 0, wave = 0;

        for (label p = csrStart_[c]; p < csrStart_[c + 1]; ++p)
        {
            const double s = mag(csrArea_[p]);
            const double n[3] =
            {
                csrArea_[p].x()/s, csrArea_[p].y()/s, csrArea_[p].z()/s
            };
            const double m[3] = {-n[0], -n[1], -n[2]};
            const double un = w[1]*n[0] + w[2]*n[1] + w[3]*n[2];
            sumS += s;
            wave += s*(std::max(un, 0.0) + a);

            double B[25];
            const label nb = csrNbr_[p];
            const double* wn = nb == -1 ? nullptr :
                (nb >= 0 ? W.cdata() + 5*nb : Wh.cdata() + 5*(-2 - nb));
            halfFlux(w, n, B, variant, wn);

            if (nb == -1)
            {
                const label bf = csrBnd_[p], patchi = facePatch_[bf];
                if (kind[patchi])
                {
                    // Fluxes carried back into the gas, linear in those that
                    // leave it: diffuse with share alpha, specular the rest
                    const label i = bf - bStart_[patchi];
                    const bool wall = kind[patchi] == 1;
                    const double al =
                        wall ? wallInteraction(patchi).diffuseFraction() : 0;
                    vector uw(Zero);
                    double th = 0;
                    if (wall)
                    {
                        uw = boundaryU_.boundaryField()[patchi][i];
                        th = R*boundaryT_.boundaryField()[patchi][i];
                    }
                    const double cn = std::sqrt(0.5*M_PI*th);
                    const double ew = 0.5*magSqr(uw) + 2*th;

                    for (int j = 0; j < 5; ++j)
                    {
                        const double J = B[j];
                        double pn = 0;
                        for (int q = 0; q < 3; ++q) pn += n[q]*B[5*(q + 1) + j];

                        B[j] = 0;
                        for (int q = 0; q < 3; ++q)
                        {
                            const double mq = B[5*(q + 1) + j];
                            B[5*(q + 1) + j] =
                                al*(mq - uw[q]*J + cn*n[q]*J)
                              + (1 - al)*2*n[q]*pn;
                        }
                        B[20 + j] = al*(B[20 + j] - ew*J);
                    }
                }
                for (int q = 0; q < 25; ++q) d[q] += s*B[q];
                continue;
            }

            double* o = &A[25*std::size_t(p)];
            double N[25];
            halfFlux(wn, m, N, variant, w);

            for (int q = 0; q < 25; ++q)
            {
                d[q] += s*B[q];
                o[q] = -s*N[q];
            }

            // Viscous part beyond the numerical viscosity of the splitting
            const double th = 0.5*(w[4] + wn[4]), rho = 0.5*(w[0] + wn[0]);
            const double mu =
                binaryCollision().mu(th) - 0.4*rho*std::sqrt(th)*csrDist_[p];
            if (mu > 0)
            {
                const double k = mu*s/csrDist_[p];
                double* e = d + 20;
                double* eo = o + 20;
                for (int q = 0; q < 3; ++q)
                {
                    const double uf = 0.5*(w[1 + q] + wn[1 + q]);
                    for (int j = 0; j < 3; ++j)
                    {
                        const double v = k*((q == j) + n[q]*n[j]/3);
                        d[5*(q + 1) + 1 + j] += v;
                        o[5*(q + 1) + 1 + j] -= v;
                        e[1 + j] += uf*v;
                        eo[1 + j] -= uf*v;
                    }
                }
                e[4] += 3.75*k;
                eo[4] -= 3.75*k;
            }
        }

        waves[c] = wave;

        // Rows in units of rho a S, rho a^2 S and rho a^3 S
        double* rs = &rowScale[5*std::size_t(c)];
        rs[0] = 1/(w[0]*a*sumS);
        rs[1] = rs[2] = rs[3] = rs[0]/a;
        rs[4] = rs[0]/w[4];
    }

    // Unknowns x = (drho/rho, du/a, dtheta/theta), a = sqrt(theta)
    auto colScale = [](const double* w, const int j)
    {
        return j == 0 ? w[0] : j == 4 ? w[4] : std::sqrt(w[4]);
    };
    const label n5 = 5*nC;
    dvec x(n5), r(n5);

    for (label c = 0; c < nC; ++c)
    {
        const double* rs = &rowScale[5*std::size_t(c)];
        for (label p = csrStart_[c]; p < csrStart_[c + 1]; ++p)
        {
            const label nb = csrNbr_[p];
            if (nb == -1) continue;
            const double* wn =
                nb >= 0 ? W.cdata() + 5*nb : Wh.cdata() + 5*(-2 - nb);
            double* o = &A[25*std::size_t(p)];
            for (int i = 0; i < 5; ++i)
            for (int j = 0; j < 5; ++j) o[5*i + j] *= rs[i]*colScale(wn, j);
        }
    }

    // Diagonal of a step of cfl_ cell crossings, inverted
    const dvec D0(D);
    auto damp = [&]()
    {
        for (label c = 0; c < nC; ++c)
        {
            const double* w = W.cdata() + 5*c;
            const double* rs = &rowScale[5*std::size_t(c)];
            double* d = &D[25*std::size_t(c)];
            std::copy(&D0[25*std::size_t(c)], &D0[25*std::size_t(c)] + 25, d);

            const double dt = waves[c]/cfl_;
            d[0] += dt;
            double u2 = 0;
            for (int q = 0; q < 3; ++q)
            {
                d[5*(q + 1)] += dt*w[1 + q];
                d[5*(q + 1) + 1 + q] += dt*w[0];
                d[21 + q] += dt*w[0]*w[1 + q];
                u2 += w[1 + q]*w[1 + q];
            }
            d[20] += dt*(0.5*u2 + 1.5*w[4]);
            d[24] += dt*1.5*w[0];

            for (int i = 0; i < 5; ++i)
            for (int j = 0; j < 5; ++j) d[5*i + j] *= rs[i]*colScale(w, j);
            invertBlock(d);
        }
    };


    // BiCGStab, right preconditioned; the unknown of the block-Jacobi scaled
    // system has a unit diagonal

    scalarField xh(5*nHalo_), xs(n5);

    auto halo = [&](const dvec& v)
    {
        if (!nHalo_) return;
        std::copy(v.begin(), v.end(), xs.begin());
        this->template exchangeCells<scalar>(xs.cdata(), 5, 0, 5, xh.data());
    };

    // y = D^-1 A v
    auto multiply = [&](const dvec& v, dvec& y)
    {
        halo(v);
        for (label c = 0; c < nC; ++c)
        {
            double t[5] = {0, 0, 0, 0, 0};
            for (label p = csrStart_[c]; p < csrStart_[c + 1]; ++p)
            {
                const label nb = csrNbr_[p];
                if (nb == -1) continue;
                subtractProduct
                (
                    &A[25*std::size_t(p)],
                    nb >= 0 ? &v[5*nb] : xh.cdata() + 5*(-2 - nb), t
                );
            }
            double* o = &y[5*c];
            for (int i = 0; i < 5; ++i) o[i] = v[5*c + i];
            subtractProduct(&D[25*std::size_t(c)], t, o);
        }
    };

    // z = M^-1 v: symmetric Gauss-Seidel sweeps on the cells of this process
    auto precondition = [&](const dvec& v, dvec& z)
    {
        std::fill(z.begin(), z.end(), 0.0);
        auto relax = [&](const label c)
        {
            double t[5] = {0, 0, 0, 0, 0};
            for (label p = csrStart_[c]; p < csrStart_[c + 1]; ++p)
            {
                const label nb = csrNbr_[p];
                if (nb >= 0) subtractProduct(&A[25*std::size_t(p)], &z[5*nb], t);
            }
            double o[5] = {0, 0, 0, 0, 0};
            subtractProduct(&D[25*std::size_t(c)], t, o);
            for (int i = 0; i < 5; ++i) z[5*c + i] = v[5*c + i] - o[i];
        };
        for (label s = 0; s < 2; ++s)
        {
            for (label c = 0; c < nC; ++c) relax(c);
            for (label c = nC - 1; c >= 0; --c) relax(c);
        }
    };

    auto dot = [&](const dvec& u, const dvec& v)
    {
        scalar s = 0;
        for (label i = 0; i < n5; ++i) s += u[i]*v[i];
        reduce(s, sumOp<scalar>());
        return s;
    };

    // Solve for x; returns the number of steps
    auto solve = [&]()
    {
        std::fill(x.begin(), x.end(), 0.0);

        // Block-Jacobi scaled residual of x = 0
        for (label c = 0; c < nC; ++c)
        {
            const double* rs = &rowScale[5*std::size_t(c)];
            double g[5], t[5] = {0, 0, 0, 0, 0};
            for (int i = 0; i < 5; ++i) g[i] = rs[i]*b[5*c + i];
            subtractProduct(&D[25*std::size_t(c)], g, t);
            for (int i = 0; i < 5; ++i) r[5*c + i] = -t[i];
        }

        dvec r0(r), pv(n5, 0.0), v(n5, 0.0), y(n5), z(n5), t(n5);
        scalar rhoK = 1, alpha = 1, omega = 1;
        const scalar norm0 = std::sqrt(dot(r, r));
        label it = 0;

        for (; it < nInner_ && norm0 > 0; ++it)
        {
            const scalar rho1 = dot(r0, r);
            if (mag(rho1) < 1e-300) break;
            const scalar beta = rho1/rhoK*alpha/omega;
            rhoK = rho1;
            for (label i = 0; i < n5; ++i)
            {
                pv[i] = r[i] + beta*(pv[i] - omega*v[i]);
            }
            precondition(pv, y);
            multiply(y, v);
            const scalar rv = dot(r0, v);
            if (mag(rv) < 1e-300) break;
            alpha = rhoK/rv;
            for (label i = 0; i < n5; ++i)
            {
                x[i] += alpha*y[i];
                r[i] -= alpha*v[i];
            }
            if (std::sqrt(dot(r, r)) < innerTol_*norm0) { ++it; break; }
            precondition(r, z);
            multiply(z, t);
            const scalar tt = dot(t, t);
            if (tt < 1e-300) break;
            omega = dot(t, r)/tt;
            for (label i = 0; i < n5; ++i)
            {
                x[i] += omega*z[i];
                r[i] -= omega*t[i];
            }
            if (std::sqrt(dot(r, r)) < innerTol_*norm0) { ++it; break; }
            if (mag(omega) < 1e-300) break;
        }
        return it;
    };


    // Largest changes of a step: 30 % of density and temperature, half a
    // thermal speed. The CFL number is made smaller until the step keeps within
    // them; what is above them at the smallest one is cut off in its cell.
    scalarField share(nC);
    innerCount_ = 0;
    innerCFL_ = 0;
    const bool constant = macroStart_ >= macroCFL_;
    const scalar low = min(scalar(1), macroStart_);
    const gasState& ref = scales_.freeStream;

    for (;;)
    {
        damp();
        innerCount_ += solve();
        innerSize_ = 0;
        for (label c = 0; c < nC; ++c)
        {
            double* e = &x[5*c];
            if (!(mag(e[0] + e[1] + e[2] + e[3] + e[4]) < GREAT))
            {
                // Not a number: the solution has failed, no change here
                std::fill(e, e + 5, 0.0);
                share[c] = 0;
                innerSize_ = GREAT;
                continue;
            }
            const scalar s = max
            (
                max(mag(e[0]), mag(e[4]))/0.3,
                Foam::sqrt(sqr(e[1]) + sqr(e[2]) + sqr(e[3]))/0.5
            );
            share[c] = s > 1 ? 1/s : 1;
            if (damp_.size()) share[c] *= damp_[c];

            // In the wake of a body a cell is almost empty. What counts there
            // is the change in units of the free stream.
            const scalar rho = rho_[c]/ref.rho, th = theta_[c]/ref.theta;
            const scalar a = max
            (
                rho*max(mag(e[0]), th*mag(e[0] + e[4]))/0.3,
                rho*Foam::sqrt(th*(sqr(e[1]) + sqr(e[2]) + sqr(e[3])))/0.5
            );
            innerSize_ = max(innerSize_, min(s, a));
        }
        reduce(innerSize_, maxOp<scalar>());
        innerCFL_ = cfl_;

        if (constant || innerSize_ <= 1 || cfl_ <= low) break;
        cfl_ = max(low, cfl_*max(scalar(0.1), 0.7/innerSize_));
    }
    if (!constant && innerSize_ < 0.5) cfl_ = min(1.5*cfl_, cflTop_);
    if (innerSize_ >= GREAT)
    {
        Info<< "    No solution for the step of the acceleration in some cells: "
            << "they are left as they are" << endl;
    }


    // Add the difference of the Maxwellians

    const label nk = grid_->size();
    realList M0(nk), M1(nk);

    auto difference = [&](const label c)
    {
        const double* e = &x[5*c];
        const scalar s = share[c];
        gasState w(state(c));
        grid_->maxwellian(w, M0.data());
        w.rho *= 1 + s*e[0];
        w.U += s*Foam::sqrt(w.theta)*vector(e[1], e[2], e[3]);
        w.theta *= 1 + s*e[4];
        grid_->maxwellian(w, M1.data());
        real* __restrict__ m1 = M1.data();
        const real* __restrict__ m0 = M0.cdata();
        for (label k = 0; k < nk; ++k) m1[k] -= m0[k];
    };
    auto add = [&](real* __restrict__ f, const label k)
    {
        const real d = M1[k];
        f[k] += f[k] > 0 && f[k] + d < 0 ? real(-0.9)*f[k] : d;
    };

    for (label c = 0; c < nC; ++c)
    {
        difference(c);
        real* f = f_.data() + std::size_t(c)*nk;
        #pragma omp simd
        for (label k = 0; k < nk; ++k)
        {
            const real d = M1[k];
            f[k] += f[k] > 0 && f[k] + d < 0 ? real(-0.9)*f[k] : d;
        }
        addDrift(c, M1.cdata(), nk);
    }

    // The same change for the molecules that arrive at the boundary
    forAll(bm, patchi)
    {
        if (bStart_[patchi] < 0) continue;
        const labelUList& fc = bm[patchi].faceCells();
        const vectorField& S = mesh_.Sf().boundaryField()[patchi];
        forAll(fc, i)
        {
            difference(fc[i]);
            real* f = fb_.data() + std::size_t(bStart_[patchi] + i)*nk;
            for (label k = 0; k < nk; ++k)
            {
                if ((grid_->c(k) & S[i]) > 0) add(f, k);
            }
        }
    }
}


// ************************************************************************* //
