/*---------------------------------------------------------------------------*\
  boltzmannFoam: deterministic Boltzmann solver for OpenFOAM

  Integrals over t from 0 to 1 of t^a exp(-b t^2) times cos(z t) or J0(z t), as
  functions of z, for the fast spectral method with other molecules than hard
  spheres. They are computed once by Gauss-Legendre quadrature in sqrt(t), on
  a table that is read with cubic interpolation; error below 1e-6.

  gaussianSum fits q^(-s) between two values of q by a sum of c exp(-b q).

  No OpenFOAM dependency.
\*---------------------------------------------------------------------------*/

#ifndef kinetic_radialIntegral_H
#define kinetic_radialIntegral_H

#include <algorithm>
#include <cmath>
#include <vector>

namespace kinetic
{

class radialIntegral
{
    const double dz_;
    std::vector<double> c_, j_;

    //- Nodes and weights on (0, 1)
    static void legendre(const int n, std::vector<double>& x, std::vector<double>& w)
    {
        const double pi = std::acos(-1.0);
        x.resize(n);
        w.resize(n);
        for (int i = 0; i < n; ++i)
        {
            double t = std::cos(pi*(i + 0.75)/(n + 0.5)), d = 1;
            for (int it = 0; it < 100; ++it)
            {
                double p0 = 1, p1 = t;
                for (int k = 2; k <= n; ++k)
                {
                    const double p2 = ((2*k - 1)*t*p1 - (k - 1)*p0)/k;
                    p0 = p1;
                    p1 = p2;
                }
                d = n*(t*p1 - p0)/(t*t - 1);
                const double step = p1/d;
                t -= step;
                if (std::abs(step) < 1e-15) break;
            }
            x[i] = 0.5*(1 + t);
            w[i] = 1/((1 - t*t)*d*d);
        }
    }

    double read(const std::vector<double>& f, const double z) const
    {
        const double u = z/dz_;
        const int i = std::min(int(u), int(f.size()) - 4);
        const double x = u - i;             // both integrals are even in z

        const double a = i > 0 ? f[i - 1] : f[1];
        return
            a*(-x*(x - 1)*(x - 2)/6) + f[i]*((x + 1)*(x - 1)*(x - 2)/2)
          + f[i + 1]*(-(x + 1)*x*(x - 2)/2) + f[i + 2]*((x + 1)*x*(x - 1)/6);
    }

public:

    radialIntegral(const double a, const double b, const double most)
    :
        dz_(0.04),
        c_(int(most/dz_) + 5),
        j_(c_.size())
    {
        std::vector<double> x, w, t, g;
        int n = 0;
        for (std::size_t i = 0; i < c_.size(); ++i)
        {
            const double z = i*dz_;
            const int want = 32*(int((56 + 0.7*z)/32) + 1);
            if (want != n)
            {
                n = want;
                legendre(n, x, w);
                t.resize(n);
                g.resize(n);
                for (int k = 0; k < n; ++k)
                {
                    t[k] = x[k]*x[k];
                    g[k] = 2*x[k]*w[k]*std::pow(t[k], a)*std::exp(-b*t[k]*t[k]);
                }
            }
            double c = 0, j = 0;
            for (int k = 0; k < n; ++k)
            {
                c += g[k]*std::cos(z*t[k]);
                j += g[k]*::j0(z*t[k]);
            }
            c_[i] = c;
            j_[i] = j;
        }
    }

    double cosine(const double z) const { return read(c_, z); }
    double bessel(const double z) const { return read(j_, z); }
};


//- Least squares in the relative error on points that are even in log q, with
//  exponents in geometric steps whose ends are searched for
inline void gaussianSum
(
    const double s,
    const int J,
    const double q0,
    const double q1,
    std::vector<double>& c,
    std::vector<double>& b
)
{
    const int n = 400;
    std::vector<double> q(n);
    for (int i = 0; i < n; ++i) q[i] = q0*std::pow(q1/q0, i/(n - 1.0));

    double best = 1e30;
    for (double lo = 0.02; lo < 1.5; lo *= 1.25)
    for (double hi = 0.3; hi < 12; hi *= 1.25)
    {
        std::vector<double> e(J), A(J*(J + 1), 0.0), x(J);
        for (int j = 0; j < J; ++j)
        {
            e[j] = lo/q1*std::pow(hi*q1/(q0*lo), J > 1 ? j/(J - 1.0) : 0);
        }
        for (int i = 0; i < n; ++i)
        {
            const double r = std::pow(q[i], s);
            for (int j = 0; j < J; ++j) x[j] = r*std::exp(-e[j]*q[i]);
            for (int j = 0; j < J; ++j)
            {
                for (int k = 0; k < J; ++k) A[j*(J + 1) + k] += x[j]*x[k];
                A[j*(J + 1) + J] += x[j];
            }
        }
        bool good = true;
        for (int j = 0; j < J && good; ++j)
        {
            good = A[j*(J + 1) + j] > 1e-14;
            for (int k = j + 1; k < J && good; ++k)
            {
                const double t = A[k*(J + 1) + j]/A[j*(J + 1) + j];
                for (int l = j; l <= J; ++l) A[k*(J + 1) + l] -= t*A[j*(J + 1) + l];
            }
        }
        if (!good) continue;
        for (int j = J - 1; j >= 0; --j)
        {
            double t = A[j*(J + 1) + J];
            for (int k = j + 1; k < J; ++k) t -= A[j*(J + 1) + k]*x[k];
            x[j] = t/A[j*(J + 1) + j];
            good = good && x[j] > 0;
        }
        if (!good) continue;
        double worst = 0;
        for (int i = 0; i < n; ++i)
        {
            double t = 0;
            for (int j = 0; j < J; ++j) t += x[j]*std::exp(-e[j]*q[i]);
            worst = std::max(worst, std::abs(t*std::pow(q[i], s) - 1));
        }
        if (worst < best) { best = worst; c = x; b = e; }
    }
}

} // End namespace kinetic

#endif
