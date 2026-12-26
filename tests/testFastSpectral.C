/*---------------------------------------------------------------------------*\
  boltzmannFoam: unit test of the fast spectral hard-sphere operator

  Stand-alone, no OpenFOAM:

    H=../src/lagrangian/Boltzmann/submodels/BinaryCollisionModel/HardSphere
    g++ -std=c++14 -O3 -march=native -fopenmp-simd -I$H \
        testFastSpectral.C -lfftw3 -lfftw3f -o testFastSpectral
    ./testFastSpectral

  Checks against exact hard-sphere results, on the whole velocity cube, in
  single and in double precision:

    - collision frequency of a Maxwellian at rest and at |c| = 3
    - Q(M,M) = 0
    - relaxation rates of small stress and heat-flux perturbations
      (first-Sonine matrix elements)
    - mass, momentum and energy of Q for two displaced Maxwellians
    - for f even in one or two components: the evaluation without the mirror
      images of directions against the full one
    - the loss frequency alone against that of the full evaluation

  Returns 1 if a limit is exceeded.
\*---------------------------------------------------------------------------*/

#include "fastSpectralHardSphere.H"
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <vector>

using namespace kinetic;

struct testCase { int nodes, modes; double S; int rule; double limit; };

template<class real>
bool test()
{
    const double pi = std::acos(-1.0);
    const std::vector<testCase> cases =
    {
        {24, 24, 4.5, 50, 5e-2},
        {32, 32, 4.5, 26, 5e-3},
        {32, 32, 4.5, 50, 2e-3},
        {32, 32, 4.5, 86, 2e-3},
        {48, 48, 4.5, 50, 2e-3},
        {48, 48, 5.5, 110, 1e-4}
    };

    std::printf
    (
        "nodes modes    S rule |  nu(0) err  nu(3) err |Q(M)|/M(0) |"
        "  r_stress    r_heat |   mass        px         py         pz          energy | ms\n"
    );
    bool ok = true;
    const bool dp = sizeof(real) == sizeof(double);
    const double round = dp ? 1e-12 : 1e-5, noise = dp ? 0 : 2e-3;

    for (const auto& t : cases)
    {
        const double S = t.S, L = 0.5*(3 + std::sqrt(2.0))*S, R = 2*S;
        const fastSpectralHardSphere<real> Q
        (
            t.nodes, t.modes, L, R, 1.0, angularRule::lebedev(t.rule)
        );
        typename fastSpectralHardSphere<real>::workspace w(t.nodes, t.modes);

        const int n = t.nodes;
        const double h = 2*L/n, W = h*h*h;
        const std::size_t N = std::size_t(n)*n*n;
        std::vector<double> v(n), Q0(N);
        std::vector<real> f(N), G(N), nu(N);
        for (int i = 0; i < n; ++i) v[i] = -L + (i + 0.5)*h;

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

        // Collision frequency nu(c) of hard spheres, kernel constant 1
        auto exact = [&](const double c)
        {
            return pi*std::sqrt(2/pi)
               *(std::exp(-0.5*c*c)
               + (c + 1/c)*std::sqrt(pi/2)*std::erf(c/std::sqrt(2.0)));
        };

        evaluate(M);
        double q = 0;
        for (std::size_t m = 0; m < N; ++m)
        {
            Q0[m] = double(G[m]) - double(nu[m])*f[m];
            q = std::max(q, std::abs(Q0[m]));
        }
        const int c0 = n/2, i3 = int((3 + L)/h);
        const double e0 =
            nu[(std::size_t(c0)*n + c0)*n + c0]/exact(std::sqrt(3.0)*h/2) - 1;
        const double e3 =
            nu[(std::size_t(i3)*n + c0)*n + c0]
           /exact(std::sqrt(v[i3]*v[i3] + h*h/2)) - 1;

        const double rate = 16.0/5.0*std::sqrt(pi);
        auto relax = [&](auto p, const double ex)
        {
            const double eps = 1e-2;
            evaluate([&](double x, double y, double z)
            { return M(x,y,z)*(1 + eps*p(x,y,z)); });
            double a = 0, b = 0;
            forNodes([&](std::size_t m, double x, double y, double z)
            {
                a += p(x,y,z)*(double(G[m]) - double(nu[m])*f[m] - Q0[m]);
                b += p(x,y,z)*(f[m] - M(x,y,z));
            });
            return -a/b/ex;
        };
        const double rs = relax([](double x, double y, double)
        { return x*y; }, rate);
        const double rq = relax([](double x, double y, double z)
        { return x*(0.5*(x*x + y*y + z*z) - 2.5); }, 2*rate/3);

        const auto t0 = std::chrono::steady_clock::now();
        evaluate([&](double x, double y, double z)
        { return 0.5*M(x - 1.1, y - 0.2, z + 0.3) + 0.5*M(x + 1, y + 0.4, z); });
        const auto t1 = std::chrono::steady_clock::now();

        double d[5] = {}, s[5] = {};
        forNodes([&](std::size_t m, double x, double y, double z)
        {
            const double l = double(nu[m])*f[m], qm = G[m] - l;
            const double psi[5] = {1, x, y, z, 0.5*(x*x + y*y + z*z)};
            for (int a = 0; a < 5; ++a)
            {
                d[a] += W*qm*psi[a];
                s[a] += W*l*std::abs(psi[a]);
            }
        });

        // Limits for the operator alone, in units of the loss of the same
        // moment. The solver does not use it like this: see conservation.py for
        // what is left after its correction, and docs/conservation.md
        const double limits[5] = {round, 3e-5, 3e-5, 4e-5, 8e-4};
        bool bounded = true;
        for (int a = 0; a < 5; ++a)
            bounded = bounded && s[a] > 0 && std::isfinite(s[a])
                    && std::abs(d[a]) < limits[a]*s[a];
        const bool pass =
            std::abs(rs - 1) < t.limit + noise
         && std::abs(rq - 1) < t.limit + noise
         && std::abs(e0) < 1e-5 && bounded;
        ok = ok && pass;

        std::printf
        (
            "%5d %5d %4.1f %4d | %10.1e %10.1e %10.1e | %9.5f %9.5f |"
            " %.5e %.5e %.5e %.5e %.5e | %5.1f %s\n",
            t.nodes, t.modes, S, t.rule, e0, e3, q*std::pow(2*pi, 1.5), rs, rq,
            d[0]/s[0], d[1]/s[1], d[2]/s[2], d[3]/s[3], d[4]/s[4],
            std::chrono::duration<double>(t1 - t0).count()*1e3,
            pass ? "ok" : "FAILED"
        );
    }
    return ok;
}


template<class real>
bool testMirror()
{
    // Two Maxwellians, the sum even in y and z, or in z only
    const int Nv = 40, N = 32;
    const double L = 0.5*(3 + std::sqrt(2.0))*4.5, R = 9, h = 2*L/Nv;
    const double limit = sizeof(real) == sizeof(double) ? 1e-12 : 1e-5;
    const std::size_t n = std::size_t(Nv)*Nv*Nv;
    bool ok = true;

    for (const int rule : {26, 50, 86})
    for (const bool evenY : {false, true})
    {
        const auto r = angularRule::lebedev(rule);
        const fastSpectralHardSphere<real> Q(Nv, N, L, R, 1, r);
        const fastSpectralHardSphere<real> P
        (
            Nv, N, L, R, 1, r, {{false, evenY, true}}
        );
        typename fastSpectralHardSphere<real>::workspace w(Nv, N);
        std::vector<real> G(n), nu(n), H(n), mu(n);

        auto fill = [&]()
        {
            const double u = evenY ? 0 : 0.7;
            for (int i = 0; i < Nv; ++i)
            for (int j = 0; j < Nv; ++j)
            for (int k = 0; k < Nv; ++k)
            {
                const double x = -L + (i + 0.5)*h, y = -L + (j + 0.5)*h;
                const double z = -L + (k + 0.5)*h;
                w.cube()[(i*Nv + j)*Nv + k] =
                    std::exp(-0.5*((x-1)*(x-1) + (y-u)*(y-u) + z*z))
                  + 0.4*std::exp(-0.8*((x+1.5)*(x+1.5) + (y+u)*(y+u) + z*z));
            }
        };
        auto time = [&](const fastSpectralHardSphere<real>& q, real* a, real* b)
        {
            double best = 1e9;
            for (int rep = 0; rep < 5; ++rep)
            {
                fill();
                const auto t0 = std::chrono::steady_clock::now();
                q.evaluate(w, a, b);
                best = std::min(best, std::chrono::duration<double>
                    (std::chrono::steady_clock::now() - t0).count()*1e3);
            }
            return best;
        };
        const double t = time(Q, G.data(), nu.data());
        const double s = time(P, H.data(), mu.data());

        double dG = 0, dn = 0, mG = 0, mn = 0;
        for (std::size_t m = 0; m < n; ++m)
        {
            dG = std::max(dG, std::abs(double(G[m]) - double(H[m])));
            dn = std::max(dn, std::abs(double(nu[m]) - double(mu[m])));
            mG = std::max(mG, std::abs(double(G[m])));
            mn = std::max(mn, std::abs(double(nu[m])));
        }
        const bool pass = dG < limit*mG && dn < limit*mn;
        ok = ok && pass;
        std::printf
        (
            "rule %2d, even in %s: %2d of %2d directions, difference of G %.1e,"
            " of nu %.1e, %.1f instead of %.1f ms %s\n",
            rule, evenY ? "y and z" : "z      ", int(P.nEvaluated()),
            int(P.nDirections()), dG/mG, dn/mn, s, t, pass ? "ok" : "FAILED"
        );
    }
    return ok;
}


template<class real>
bool testFrequency()
{
    const double S = 4.5, L = 0.5*(3 + std::sqrt(2.0))*S;
    const double limit = sizeof(real) == sizeof(double) ? 1e-12 : 1e-5;
    bool ok = true;

    for (const auto& c : std::vector<std::array<int,2>>{{{40, 32}}, {{32, 32}}})
    {
        const int Nv = c[0], N = c[1];
        const double h = 2*L/Nv;
        const std::size_t n = std::size_t(Nv)*Nv*Nv;
        const fastSpectralHardSphere<real> Q
        (
            Nv, N, L, 2*S, 1, angularRule::lebedev(26)
        );
        typename fastSpectralHardSphere<real>::workspace w(Nv, N);
        std::vector<real> G(n), nu(n), mu(n);

        auto fill = [&]()
        {
            for (int i = 0; i < Nv; ++i)
            for (int j = 0; j < Nv; ++j)
            for (int k = 0; k < Nv; ++k)
            {
                const double x = -L + (i + 0.5)*h, y = -L + (j + 0.5)*h;
                const double z = -L + (k + 0.5)*h;
                w.cube()[(i*Nv + j)*Nv + k] =
                    std::exp(-0.5*((x-1)*(x-1) + (y-0.4)*(y-0.4) + z*z))
                  + 0.4*std::exp(-0.8*((x+1.5)*(x+1.5) + y*y + (z-1)*(z-1)));
            }
        };
        fill();
        Q.evaluate(w, G.data(), nu.data());
        fill();
        Q.frequency(w, mu.data());

        double d = 0, m = 0;
        for (std::size_t i = 0; i < n; ++i)
        {
            d = std::max(d, std::abs(double(nu[i]) - double(mu[i])));
            m = std::max(m, std::abs(double(nu[i])));
        }
        const bool pass = d < limit*m;
        ok = ok && pass;
        std::printf
        (
            "loss frequency alone, %d nodes, %d modes: difference %.1e %s\n",
            Nv, N, d/m, pass ? "ok" : "FAILED"
        );
    }
    return ok;
}


int main()
{
    std::printf("double precision\n");
    const bool d =
        test<double>() & testMirror<double>() & testFrequency<double>();
    std::printf("single precision\n");
    const bool s = test<float>() & testMirror<float>() & testFrequency<float>();
    return d && s ? 0 : 1;
}
