/*---------------------------------------------------------------------------*\
  boltzmannFoam: deterministic Boltzmann solver for OpenFOAM meshes

  Direction rules on the half sphere for the fast spectral collision operator.

  Lebedev rules are the default. They are invariant under the full octahedral
  group, i.e. under every symmetry of the cubic velocity grid, so the rule
  cannot create a preferred direction. (A 12-point spherical design that is
  mirror-symmetric in one component only was seen to produce a spurious
  transverse momentum source in the DGFS shock runs.)

  This header has no OpenFOAM dependency.
\*---------------------------------------------------------------------------*/

#ifndef angularRule_H
#define angularRule_H

#include <array>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

namespace kinetic
{

struct angularRule
{
    std::vector<std::array<double,3>> e;   // unit vectors, one of each pair +-e
    std::vector<double> w;                 // weights, sum = 2 pi

    std::size_t size() const { return w.size(); }

    //- Lebedev rule with nPoints points on the full sphere (26, 50, 86, 110)
    static angularRule lebedev(const int nPoints)
    {
        double a1 = 0, a2 = 0, a3 = 0;
        std::vector<std::array<double,2>> c4, c5;   // {coordinate, weight}

        switch (nPoints)
        {
            case 26:
                a1 = 0.4761904761904762e-1;
                a2 = 0.3809523809523810e-1;
                a3 = 0.3214285714285714e-1;
                break;
            case 50:
                a1 = 0.1269841269841270e-1;
                a2 = 0.2257495590828924e-1;
                a3 = 0.2109375000000000e-1;
                c4 = {{{0.3015113445777636, 0.2017333553791887e-1}}};
                break;
            case 86:
                a1 = 0.1154401154401154e-1;
                a3 = 0.1194390908585628e-1;
                c4 = {{{0.3696028464541502, 0.1111055571060340e-1}},
                      {{0.6943540066026664, 0.1187650129453714e-1}}};
                c5 = {{{0.3742430390903412, 0.1181230374690448e-1}}};
                break;
            case 110:
                a1 = 0.3828270494937162e-2;
                a3 = 0.9793737512487512e-2;
                c4 = {{{0.1851156353447362, 0.8211737283191111e-2}},
                      {{0.6904210483822922, 0.9942814891178103e-2}},
                      {{0.3956894730559419, 0.9595471336070963e-2}}};
                c5 = {{{0.4783690288121502, 0.9694996361663028e-2}}};
                break;
            default:
                throw std::invalid_argument
                (
                    "angularRule: Lebedev order must be 26, 50, 86 or 110, got "
                  + std::to_string(nPoints)
                );
        }

        angularRule r;
        const double pi = std::acos(-1.0);

        // Keep one point of each antipodal pair, with twice the weight
        auto add = [&](double x, double y, double z, const double v)
        {
            const bool keep =
                z > 1e-12
             || (std::abs(z) <= 1e-12
                 && (y > 1e-12 || (std::abs(y) <= 1e-12 && x > 0)));

            if (keep)
            {
                r.e.push_back({{x, y, z}});
                r.w.push_back(2*v*4*pi/2);  // 4 pi * 2 (pair) / 2 (half sphere)
            }
        };

        const double s[2] = {1, -1};

        if (a1 > 0)
        {
            for (const double i : s) { add(i,0,0,a1); add(0,i,0,a1); add(0,0,i,a1); }
        }
        if (a2 > 0)
        {
            const double a = std::sqrt(0.5);
            for (const double i : s) for (const double j : s)
            {
                add(i*a,j*a,0,a2); add(i*a,0,j*a,a2); add(0,i*a,j*a,a2);
            }
        }
        if (a3 > 0)
        {
            const double a = std::sqrt(1.0/3.0);
            for (const double i : s) for (const double j : s) for (const double k : s)
            {
                add(i*a,j*a,k*a,a3);
            }
        }
        for (const auto& g : c4)
        {
            const double a = g[0], b = std::sqrt(1 - 2*a*a);
            for (const double i : s) for (const double j : s) for (const double k : s)
            {
                add(i*a,j*a,k*b,g[1]); add(i*a,j*b,k*a,g[1]); add(i*b,j*a,k*a,g[1]);
            }
        }
        for (const auto& g : c5)
        {
            const double a = g[0], b = std::sqrt(1 - a*a);
            for (const double i : s) for (const double j : s)
            {
                add(i*a,j*b,0,g[1]); add(i*b,j*a,0,g[1]);
                add(i*a,0,j*b,g[1]); add(i*b,0,j*a,g[1]);
                add(0,i*a,j*b,g[1]); add(0,i*b,j*a,g[1]);
            }
        }

        r.normalise();
        return r;
    }

    //- Gauss-Legendre in cos(theta) on (0,1) times uniform in phi
    static angularRule product(const int nTheta, const int nPhi)
    {
        angularRule r;
        const double pi = std::acos(-1.0);

        for (int i = 0; i < nTheta; ++i)
        {
            // Gauss-Legendre node on (-1,1) by Newton iteration
            double x = std::cos(pi*(i + 0.75)/(nTheta + 0.5)), dp = 1;
            for (int it = 0; it < 100; ++it)
            {
                double p0 = 1, p1 = x;
                for (int k = 2; k <= nTheta; ++k)
                {
                    const double p2 = ((2*k - 1)*x*p1 - (k - 1)*p0)/k;
                    p0 = p1; p1 = p2;
                }
                dp = nTheta*(x*p1 - p0)/(x*x - 1);
                const double dx = p1/dp;
                x -= dx;
                if (std::abs(dx) < 1e-15) break;
            }
            const double wg = 1/((1 - x*x)*dp*dp);    // half of 2/(...)
            const double ct = 0.5*(1 + x), st = std::sqrt(1 - ct*ct);

            for (int j = 0; j < nPhi; ++j)
            {
                const double ph = 2*pi*(j + 0.5)/nPhi;
                r.e.push_back({{st*std::cos(ph), st*std::sin(ph), ct}});
                r.w.push_back(wg*2*pi/nPhi);
            }
        }
        r.normalise();
        return r;
    }

private:

    void normalise()
    {
        const double pi = std::acos(-1.0);
        double sum = 0;
        for (const double v : w) sum += v;
        for (double& v : w) v *= 2*pi/sum;
    }
};

} // End namespace kinetic

#endif
