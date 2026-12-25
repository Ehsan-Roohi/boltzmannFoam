/*---------------------------------------------------------------------------*\
  boltzmannFoam: unit test of the fast spectral operator for variable hard
  spheres, whose cross-section goes with g^(-2 s), s = omega - 1/2

  Stand-alone, no OpenFOAM:

    H=../src/lagrangian/Boltzmann/submodels/BinaryCollisionModel/HardSphere
    g++ -std=c++14 -O3 -march=native -fopenmp-simd -I$H \
        testVariableHardSphere.C -lfftw3 -lfftw3f -o testVariableHardSphere
    ./testVariableHardSphere

  Unit cross-section constant, R T = 1. Checks for one and for five terms of the
  kernel, against exact results for even scattering in all directions:

    - collision frequency of a Maxwellian at rest and at |c| = 3
    - Q(M,M) = 0
    - relaxation rates of small stress and heat-flux perturbations
      (first-Sonine matrix elements); one term scatters less evenly, and the
      collision model corrects its stress and heat flux afterwards
    - production of the fourth moment in a gas with two temperatures against the
      sum over all pairs of nodes
    - s = 0.5, Maxwell molecules: Q of the solution of Bobylev, Krook and Wu

  Returns 1 if a limit is exceeded.
\*---------------------------------------------------------------------------*/

#include "fastSpectralHardSphere.H"
#include <chrono>
#include <cstdio>

using namespace kinetic;

int main()
{
    const double pi = std::acos(-1.0);
    const int n = 32;
    const double S = 4.5, L = 0.5*(3 + std::sqrt(2.0))*S, R = 2*S, h = 2*L/n;
    const std::size_t N = std::size_t(n)*n*n;
    std::vector<double> v(n);
    for (int i = 0; i < n; ++i) v[i] = -L + (i + 0.5)*h;
    bool ok = true;

    std::printf
    (
        "   s  terms |  nu(0) err  nu(3) err |Q(M)|/M(0) |  r_stress    r_heat |"
        " 4th moment | BKW error |   ms\n"
    );
    for (const double s : {0.0, 0.1, 0.234, 0.31, 0.5})
    for (const int terms : {1, 5})
    {
        if (s == 0 && terms > 1) continue;
        const fastSpectralHardSphere<double> Q
        (
            n, n, L, R, 1, angularRule::lebedev(50), {{false, false, false}},
            s, terms
        );
        fastSpectralHardSphere<double>::workspace w(n, n);
        std::vector<double> f(N), G(N), nu(N), Q0(N);

        auto forNodes = [&](auto action)
        {
            std::size_t m = 0;
            for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
            for (int k = 0; k < n; ++k, ++m) action(m, v[i], v[j], v[k]);
        };
        auto evaluate = [&](auto fun)
        {
            forNodes([&](std::size_t m, double x, double y, double z)
            { f[m] = fun(x, y, z); });
            std::copy(f.begin(), f.end(), w.cube());
            Q.evaluate(w, G.data(), nu.data());
        };
        auto M = [&](double x, double y, double z)
        { return std::exp(-0.5*(x*x + y*y + z*z))/std::pow(2*pi, 1.5); };

        // nu(c) = pi <g^(1 - 2 s)>, by quadrature over g
        auto exact = [&](const double c)
        {
            double sum = 0;
            const double dg = 1e-3;
            for (double g = dg/2; g < 14; g += dg)
            {
                sum += dg*std::pow(g, 2 - 2*s)/c/std::sqrt(2*pi)
                   *(std::exp(-0.5*(g-c)*(g-c)) - std::exp(-0.5*(g+c)*(g+c)));
            }
            return pi*sum;
        };

        evaluate(M);
        double q = 0;
        for (std::size_t m = 0; m < N; ++m)
        {
            Q0[m] = G[m] - nu[m]*f[m];
            q = std::max(q, std::abs(Q0[m]));
        }
        const int c0 = n/2, i3 = int((3 + L)/h);
        const double e0 =
            nu[(std::size_t(c0)*n + c0)*n + c0]/exact(std::sqrt(3.0)*h/2) - 1;
        const double e3 =
            nu[(std::size_t(i3)*n + c0)*n + c0]
           /exact(std::sqrt(v[i3]*v[i3] + h*h/2)) - 1;

        const double rate =
            8*std::sqrt(pi)/15*std::pow(4.0, -s)*std::tgamma(4 - s);
        auto relax = [&](auto p, const double ex)
        {
            const double eps = 1e-2;
            evaluate([&](double x, double y, double z)
            { return M(x,y,z)*(1 + eps*p(x,y,z)); });
            double a = 0, b = 0;
            forNodes([&](std::size_t m, double x, double y, double z)
            {
                a += p(x,y,z)*(G[m] - nu[m]*f[m] - Q0[m]);
                b += p(x,y,z)*(f[m] - M(x,y,z));
            });
            return -a/b/ex;
        };
        const double rs = relax([](double x, double y, double)
        { return x*y; }, rate);
        const double rq = relax([](double x, double y, double z)
        { return x*(0.5*(x*x + y*y + z*z) - 2.5); }, 2*rate/3);

        // Two temperatures: 1.6 along x and 0.7 across
        const auto t0 = std::chrono::steady_clock::now();
        evaluate([&](double x, double y, double z)
        { return M(x/std::sqrt(1.6), y/std::sqrt(0.7), z/std::sqrt(0.7)); });
        const auto t1 = std::chrono::steady_clock::now();
        double four = 0;
        forNodes([&](std::size_t m, double x, double y, double z)
        {
            // the corners of the cube hold nothing but noise
            const double c2 = x*x + y*y + z*z;
            if (c2 < 56) four += (G[m] - nu[m]*f[m])*c2*c2;
        });

        // The same from all pairs of nodes
        double pairs = 0;
        {
            std::vector<std::array<double,4>> z;
            forNodes([&](std::size_t m, double a, double b, double c)
            { if (f[m] > 1e-9) z.push_back({{a, b, c, f[m]}}); });
            for (std::size_t i = 0; i < z.size(); ++i)
            {
                double sum = 0;
                #pragma omp simd reduction(+:sum)
                for (std::size_t j = 0; j < i; ++j)
                {
                    const double gx = z[i][0] - z[j][0], gy = z[i][1] - z[j][1];
                    const double gz = z[i][2] - z[j][2];
                    const double Vx = 0.5*(z[i][0] + z[j][0]);
                    const double Vy = 0.5*(z[i][1] + z[j][1]);
                    const double Vz = 0.5*(z[i][2] + z[j][2]);
                    const double g2 = gx*gx + gy*gy + gz*gz;
                    const double V2 = Vx*Vx + Vy*Vy + Vz*Vz;
                    const double gV = gx*Vx + gy*Vy + gz*Vz;
                    sum += z[j][3]*std::pow(g2, 0.5 - s)*2*(g2*V2/3 - gV*gV);
                }
                pairs += pi*z[i][3]*sum*h*h*h;
            }
        }

        // Maxwell molecules: f = F(c^2, K), the relative error of Q = df/dt
        double bkw = 0;
        if (s == 0.5)
        {
            const double K = 0.75;
            auto F = [&](double c2, double k)
            {
                return 1/(2*std::pow(2*pi*k, 1.5))*std::exp(-c2/(2*k))
                   *((5*k - 3)/k + (1 - k)/(k*k)*c2);
            };
            evaluate([&](double x, double y, double z)
            { return F(x*x + y*y + z*z, K); });
            // the excess of the fourth moment goes with -(1 - K)^2 and decays
            // with 2/3 of the rate of the stress, so K with 1/3 of it
            const double Kt = rate/3*(1 - K), d = 1e-4;
            double e = 0, big = 0;
            forNodes([&](std::size_t m, double x, double y, double z)
            {
                const double c2 = x*x + y*y + z*z;
                const double ex = (F(c2, K + d) - F(c2, K - d))/(2*d)*Kt;
                e += std::abs(G[m] - nu[m]*f[m] - ex);
                big += std::abs(ex);
            });
            bkw = e/big;
        }

        const double limit = terms > 1 ? 2.5e-2 : 0.12;
        const bool pass =
            std::abs(e0) < (terms > 1 ? 1e-2 : 1e-3)
         && std::abs(rs - 1) < limit && std::abs(rq - 1) < limit
         && std::abs(four/pairs - 1) < limit;
        ok = ok && pass;
        std::printf
        (
            "%5.3f %4d  | %10.1e %10.1e %10.1e | %9.5f %9.5f | %9.5f  |"
            " %8.1e  | %5.1f %s\n",
            s, terms, e0, e3, q*std::pow(2*pi, 1.5), rs, rq, four/pairs, bkw,
            std::chrono::duration<double>(t1 - t0).count()*1e3,
            pass ? "ok" : "FAILED"
        );
    }
    return ok ? 0 : 1;
}
