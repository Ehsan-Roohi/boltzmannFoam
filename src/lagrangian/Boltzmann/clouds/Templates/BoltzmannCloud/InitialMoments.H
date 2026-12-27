/*---------------------------------------------------------------------------*\
  boltzmannFoam: deterministic Boltzmann solver for OpenFOAM
-------------------------------------------------------------------------------
License
    This file is part of boltzmannFoam, which is free software: you can
    redistribute it and/or modify it under the terms of the GNU General Public
    License as published by the Free Software Foundation, either version 3 of
    the License, or (at your option) any later version. It comes without any
    warranty; see <http://www.gnu.org/licenses/>.

Class
    Foam::initialMoments::cellFit

Description
    Mass, momentum and energy of a sampled start distribution against those of
    the gas that was asked for, and the smallest change that makes them equal.

    A Maxwellian sampled on a ball of velocities has lost its tails, and a sum
    over nodes is not an integral. With the shares q_k = w f_k/rho of the mass
    and C = (v - U)/sqrt(theta) of the gas asked for, the five numbers

        r = sum_k q_k psi_k - (1, 0, 0, 0, 0),  psi = (1, C, (|C|^2 - 3)/2)

    are zero if and only if density, velocity and temperature are right.

    match() finds the shares p_k that have r = 0 and the smallest relative
    entropy sum p log(p/q) - p + q. They are p_k = q_k exp(lambda.psi_k), so
    no node changes its sign. The five lambda come from a Newton iteration with
    step halving. In a direction in which only one half of f is stored the
    momentum is zero by symmetry, and its equation is left out.

    Not every gas exists on a grid: the velocity must lie between the nodes, and
    3 theta between the smallest and the largest |v - U|^2. That is necessary,
    not sufficient. Whatever goes wrong has a name (outcome), and f is changed
    only after the stored numbers have been checked.

    This header needs nothing of OpenFOAM; tests/checkInitialMoments.cpp runs
    it alone. See docs/initial-moments.md.

\*---------------------------------------------------------------------------*/

#ifndef InitialMoments_H
#define InitialMoments_H

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <vector>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace initialMoments
{

enum class outcome
{
    unchanged,          // the sample is right as it is
    fitted,
    invalidInput,       // not a gas: NaN, negative f, no mass
    symmetryMismatch,   // velocity in a direction with one half of f
    outsideSupport,     // no distribution on the nodes has these moments
    boundarySupport,    // only one that leaves nodes empty has
    rankDeficient,      // the nodes do not tell the five moments apart
    iterationLimit,
    lineSearch,
    storage             // right in double, wrong as stored
};

inline const char* name(const outcome o)
{
    switch (o)
    {
        case outcome::unchanged: return "unchanged";
        case outcome::fitted: return "fitted";
        case outcome::invalidInput: return "invalid_input";
        case outcome::symmetryMismatch: return "symmetry_mismatch";
        case outcome::outsideSupport: return "outside_support";
        case outcome::boundarySupport: return "boundary_support";
        case outcome::rankDeficient: return "rank_deficient";
        case outcome::iterationLimit: return "iteration_limit";
        case outcome::lineSearch: return "line_search";
        case outcome::storage: return "storage";
    }
    return "unknown";
}

inline bool good(const outcome o)
{
    return o == outcome::unchanged || o == outcome::fitted;
}


//- The gas asked for
struct target
{
    double rho, U[3], theta;
};


//- What a distribution has too much, each in units of its own
struct deviation
{
    double r[5] = {0, 0, 0, 0, 0};      // shares: mass, momentum, energy
    double eta = 0;                     // largest of them
    double mass = 0;                    // of rho
    double momentum[3] = {0, 0, 0};     // of rho sqrt(theta)
    double energy = 0;                  // of rho (|U|^2 + 3 theta)/2
    double temperature = 0;             // of theta
    double fourth = 0;                  // of 15 theta^2, not fitted
};


//- One cell from the sample to the first time step
struct record
{
    outcome status = outcome::unchanged;
    deviation raw, stored, realized;
    double D1 = 0;                      // sum |p - q|
    double DE = 0;                      // energy that the fit has added
    double rcond = 1;                   // of the scaled Newton matrix
    double least = 0;                   // smallest share above zero
    int zeros = 0, iterations = 0, halvings = 0;
};


struct controls
{
    double tolerance = 1e-13;           // of eta in the iteration
    double storedTolerance = 1e-12;     // of eta as stored
    double decrease = 1e-4;             // of eta that a step must bring
    int maxIterations = 20;
    int maxHalvings = 16;
};


/*---------------------------------------------------------------------------*\
                          Class cellFit Declaration
\*---------------------------------------------------------------------------*/

class cellFit
{
    // Private data

        const controls control_;

        //- C, (|C|^2 - 3)/2, sampled shares and those of two trials
        std::vector<double> C_[3], e_, q_, p_, next_;
        std::vector<double> weight_;

        target t_;
        bool even_[3];
        int n_;

        //- Unknowns: 0 mass, 1 to 3 momentum, 4 energy
        int row_[5], nRows_;


    // Private Member Functions

        //- Sum of n terms in blocks, so that rounding does not grow with n
        template<class Term>
        static double sum(const int n, const Term& term)
        {
            double all = 0;
            for (int b = 0; b < n; b += 128)
            {
                const int end = std::min(b + 128, n);
                double s = 0;
                for (int k = b; k < end; ++k) s += term(k);
                all += s;
            }
            return all;
        }

        double psi(const int i, const int k) const
        {
            return i == 0 ? 1 : i == 4 ? e_[k] : C_[i - 1][k];
        }

        //- A share this small is left alone
        static bool active(const double q) { return q >= DBL_MIN; }

        //- The five residuals of shares p; largest one
        double residual(const std::vector<double>& p, double* r) const
        {
            double eta = 0;
            for (int i = 0; i < 5; ++i)
            {
                r[i] = 0;
                if (i > 0 && i < 4 && even_[i - 1]) continue;
                r[i] = sum(n_, [&](const int k) { return p[k]*psi(i, k); });
                if (i == 0) r[i] -= 1;
                eta = std::max(eta, std::fabs(r[i]));
            }
            return std::isfinite(r[0] + r[1] + r[2] + r[3] + r[4])
              ? eta : HUGE_VAL;
        }

        //- Shares q exp(lambda.psi); false if one leaves the range of numbers
        bool shares(const double* lambda, std::vector<double>& p) const
        {
            for (int k = 0; k < n_; ++k)
            {
                p[k] = q_[k];
                if (!active(q_[k])) continue;
                double x = 0;
                for (int i = 0; i < 5; ++i) x += lambda[i]*psi(i, k);
                const double l = std::log(q_[k]) + x;
                if (!(std::fabs(x) < 700) || !(l > -708) || !(l < 700)) return false;
                p[k] *= std::exp(x);
            }
            return true;
        }

        //- H step = -r with H = sum p psi psi^T; false if H has no full rank
        bool newtonStep(const double* r, double* step, double& rcond) const
        {
            double H[5][5], V[5][5], s[5];
            const int n = nRows_;

            // Rows that would be zero but for rounding
            double natural[5];
            const double c2 = sum(n_, [&](const int k)
            {
                return p_[k]*(2*e_[k] + 3);
            });
            for (int i = 1; i < 4; ++i) natural[i] = c2;
            natural[0] = sum(n_, [&](const int k) { return p_[k]; });
            natural[4] = sum(n_, [&](const int k)
            {
                return p_[k]*(e_[k] + 3)*(e_[k] + 3);
            });

            for (int a = 0; a < n; ++a)
            for (int b = a; b < n; ++b)
            {
                const int i = row_[a], j = row_[b];
                H[a][b] = H[b][a] =
                    sum(n_, [&](const int k) { return p_[k]*psi(i, k)*psi(j, k); });
            }
            const double small = 100*DBL_EPSILON;
            rcond = 0;
            for (int a = 0; a < n; ++a)
            {
                if (!(H[a][a] > small*small*natural[row_[a]])) return false;
                s[a] = 1/std::sqrt(H[a][a]);
            }
            for (int a = 0; a < n; ++a)
            for (int b = 0; b < n; ++b)
            {
                H[a][b] *= s[a]*s[b];
                V[a][b] = a == b;
            }

            // Eigenvalues of a matrix of five rows: Jacobi rotations
            for (int sweep = 0; sweep < 50; ++sweep)
            {
                double off = 0;
                for (int a = 0; a < n; ++a)
                for (int b = a + 1; b < n; ++b) off += H[a][b]*H[a][b];
                if (off < 1e-34) break;
                for (int a = 0; a < n; ++a)
                for (int b = a + 1; b < n; ++b)
                {
                    if (H[a][b] == 0) continue;
                    const double z = (H[b][b] - H[a][a])/(2*H[a][b]);
                    const double t =
                        (z < 0 ? -1 : 1)/(std::fabs(z) + std::sqrt(1 + z*z));
                    const double c = 1/std::sqrt(1 + t*t), d = c*t;
                    for (int k = 0; k < n; ++k)
                    {
                        const double x = H[k][a], y = H[k][b];
                        H[k][a] = c*x - d*y; H[k][b] = d*x + c*y;
                    }
                    for (int k = 0; k < n; ++k)
                    {
                        const double x = H[a][k], y = H[b][k];
                        H[a][k] = c*x - d*y; H[b][k] = d*x + c*y;
                        const double v = V[k][a], u = V[k][b];
                        V[k][a] = c*v - d*u; V[k][b] = d*v + c*u;
                    }
                }
            }
            double low = HUGE_VAL, high = 0;
            for (int a = 0; a < n; ++a)
            {
                low = std::min(low, H[a][a]);
                high = std::max(high, H[a][a]);
            }
            rcond = high > 0 ? std::max(low, 0.0)/high : 0;
            if (!(rcond > small)) return false;

            for (int i = 0; i < 5; ++i) step[i] = 0;
            for (int m = 0; m < n; ++m)
            {
                double x = 0;
                for (int a = 0; a < n; ++a) x -= V[a][m]*s[a]*r[row_[a]];
                for (int a = 0; a < n; ++a) step[row_[a]] += s[a]*V[a][m]*x/H[m][m];
            }
            return true;
        }

        //- Whether the nodes can hold the gas at all
        outcome support() const
        {
            double least = HUGE_VAL, most = 0;
            double a[3] = {HUGE_VAL, HUGE_VAL, HUGE_VAL};
            double b[3] = {-HUGE_VAL, -HUGE_VAL, -HUGE_VAL};
            for (int k = 0; k < n_; ++k)
            {
                if (!active(q_[k])) continue;
                const double c2 = 2*e_[k] + 3;
                least = std::min(least, c2);
                most = std::max(most, c2);
                for (int d = 0; d < 3; ++d)
                {
                    a[d] = std::min(a[d], C_[d][k]);
                    b[d] = std::max(b[d], C_[d][k]);
                }
            }
            const double tiny = 1e-12;
            bool edge = false;
            for (int d = 0; d < 3; ++d)
            {
                if (even_[d]) continue;
                if (a[d] > tiny || b[d] < -tiny) return outcome::outsideSupport;
                // All nodes in one plane through U is a matter of rank
                if (b[d] - a[d] > tiny && (a[d] > -tiny || b[d] < tiny)) edge = true;
            }
            if (least > 3 + tiny || most < 3 - tiny) return outcome::outsideSupport;
            if (most - least > tiny && (least > 3 - tiny || most < 3 + tiny)) edge = true;
            return edge ? outcome::boundarySupport : outcome::fitted;
        }


public:

    explicit cellFit(const controls& c = controls()) : control_(c), n_(0) {}


    // Member Functions

        //- The gas asked for, on nodes with the velocities v and the weights w
        //  (w f is a density of mass)
        template<class Velocity, class Weight>
        outcome setTarget
        (
            const target& t,
            const int n,
            const Velocity& v,          // v(k, d)
            const Weight& w,            // w(k)
            const bool even[3]
        )
        {
            t_ = t;
            n_ = n;
            nRows_ = 0;
            for (int i = 0; i < 5; ++i)
            {
                if (i > 0 && i < 4) even_[i - 1] = even[i - 1];
                if (i == 0 || i == 4 || !even[i - 1]) row_[nRows_++] = i;
            }
            for (std::vector<double>* a : {C_, C_ + 1, C_ + 2, &e_, &q_, &p_, &next_, &weight_})
            {
                a->resize(n);
            }
            if
            (
                n < 1 || !(t.rho > 0) || !(t.theta > 0)
             || !std::isfinite(t.rho + t.theta + t.U[0] + t.U[1] + t.U[2])
            )
            {
                return outcome::invalidInput;
            }
            const double s = 1/std::sqrt(t.theta);
            for (int d = 0; d < 3; ++d)
            {
                if (even_[d] && std::fabs(t.U[d])*s > 1e-12) return outcome::symmetryMismatch;
            }
            for (int k = 0; k < n; ++k)
            {
                double c2 = 0;
                for (int d = 0; d < 3; ++d)
                {
                    C_[d][k] = s*(v(k, d) - (even_[d] ? 0 : t.U[d]));
                    c2 += C_[d][k]*C_[d][k];
                }
                e_[k] = 0.5*(c2 - 3);
                weight_[k] = w(k);
                if (!(weight_[k] > 0) || !std::isfinite(weight_[k] + c2))
                {
                    return outcome::invalidInput;
                }
            }
            return outcome::unchanged;
        }


        //- What f has too much
        template<class Real>
        deviation measure(const Real* f)
        {
            for (int k = 0; k < n_; ++k) next_[k] = weight_[k]*double(f[k])/t_.rho;

            deviation x;
            x.eta = residual(next_, x.r);
            const double a = x.r[0], e = x.r[4], m = 1 + a;
            const double* d = x.r + 1;
            const double U2 = t_.U[0]*t_.U[0] + t_.U[1]*t_.U[1] + t_.U[2]*t_.U[2];
            const double s = std::sqrt(t_.theta);
            double Ud = 0, d2 = 0;
            for (int i = 0; i < 3; ++i)
            {
                x.momentum[i] = a*t_.U[i]/s + d[i];
                Ud += t_.U[i]*d[i];
                d2 += d[i]*d[i];
            }
            x.mass = a;
            x.energy = a + 2*(s*Ud + t_.theta*e)/(U2 + 3*t_.theta);
            x.temperature = 2*e/(3*m) - d2/(3*m*m);
            x.fourth = sum(n_, [&](const int k)
            {
                const double c2 = 2*e_[k] + 3;
                return next_[k]*c2*c2;
            })/(15*m) - 1;
            return x;
        }


        //- Measures the sample f and, if change is set, gives it the five
        //  moments of the target. f is not touched unless that has succeeded.
        template<class Real>
        record match(Real* f, const bool change)
        {
            record a;
            double mass = 0;
            for (int k = 0; k < n_; ++k)
            {
                if (!(f[k] >= 0) || !std::isfinite(double(f[k])))
                {
                    a.status = outcome::invalidInput;
                    return a;
                }
                q_[k] = weight_[k]*double(f[k])/t_.rho;
                mass += q_[k];
                if (!active(q_[k])) ++a.zeros;
            }
            if (!(mass > 0) || a.zeros == n_)
            {
                a.status = outcome::invalidInput;
                return a;
            }

            a.raw = a.stored = measure(f);
            a.least = smallest(q_);
            if (!change || a.raw.eta <= control_.tolerance) return a;

            a.status = support();
            if (!good(a.status)) return a;

            double lambda[5] = {0, 0, 0, 0, 0}, r[5], step[5], trial[5], next[5];
            p_ = q_;
            double eta = residual(p_, r);
            while (eta > control_.tolerance)
            {
                if (a.iterations == control_.maxIterations)
                {
                    a.status = outcome::iterationLimit;
                    return a;
                }
                double rcond;
                const bool full = newtonStep(r, step, rcond);
                a.rcond = std::min(a.rcond, rcond);
                if (!full)
                {
                    a.status = outcome::rankDeficient;
                    return a;
                }
                bool found = false;
                double part = 1;
                for (int m = 0; m <= control_.maxHalvings && !found; ++m, part /= 2)
                {
                    for (int i = 0; i < 5; ++i) trial[i] = lambda[i] + part*step[i];
                    double now = HUGE_VAL;
                    if (shares(trial, next_)) now = residual(next_, next);
                    if (now <= (1 - control_.decrease*part)*eta)
                    {
                        found = true;
                        eta = now;
                        std::copy(trial, trial + 5, lambda);
                        std::copy(next, next + 5, r);
                        p_.swap(next_);
                    }
                    else ++a.halvings;
                }
                if (!found)
                {
                    a.status = outcome::lineSearch;
                    return a;
                }
                ++a.iterations;
            }

            // As it will be stored
            std::vector<Real> g(n_);
            for (int k = 0; k < n_; ++k)
            {
                g[k] = active(q_[k]) ? Real(p_[k]*t_.rho/weight_[k]) : f[k];
                if (active(q_[k]) && !(g[k] > 0 && std::isfinite(double(g[k]))))
                {
                    a.status = outcome::storage;
                    return a;
                }
            }
            a.stored = measure(g.data());       // leaves the shares in next_
            if (!(a.stored.eta <= control_.storedTolerance))
            {
                a.status = outcome::storage;
                return a;
            }
            a.D1 = sum(n_, [&](const int k) { return std::fabs(next_[k] - q_[k]); });
            a.DE = a.stored.energy - a.raw.energy;
            a.least = smallest(next_);
            std::copy(g.begin(), g.end(), f);
            return a;
        }

        //- Shares of the last call of match() or measure()
        const std::vector<double>& last() const { return next_; }


private:

        double smallest(const std::vector<double>& p) const
        {
            double x = HUGE_VAL;
            for (int k = 0; k < n_; ++k) if (active(p[k])) x = std::min(x, p[k]);
            return x;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace initialMoments
} // End namespace Foam

#endif

// ************************************************************************* //
