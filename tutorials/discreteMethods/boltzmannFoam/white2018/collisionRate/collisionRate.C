// Collision rate of a gas in equilibrium, the test of section 5.1 of the dsmcFoam+ paper (case I, oxygen),
// for hard spheres: sum over the nodes of the loss of the collision integral against the exact rate
//     N = 2 d^2 n^2 sqrt(pi k T/m)        collisions per volume and time (Bird 1994, eq. 4.64)
// One velocity grid for all temperatures, as in a run in which the temperature varies.
#include "fastSpectralHardSphere.H"
#include <chrono>
#include <cstdio>
#include <vector>
using namespace kinetic;
int main(int argc, char** argv)
{
    const double pi = std::acos(-1.0), kB = 1.380649e-23, m = 53.12e-27, d = 4.07e-10, n0 = 1e19;
    const double Tmax = 30000, Tmin = 3000, R = kB/m;
    const double S = 4.6*std::sqrt(R*Tmax), L = 0.5*(3 + std::sqrt(2.0))*S;   // ball and box
    const int n = argc > 1 ? atoi(argv[1]) : 72, modes = argc > 2 ? atoi(argv[2]) : n;
    const double h = 2*L/n, W = h*h*h, scale = n0*std::pow(1/std::sqrt(R*Tmin), 3);
    std::printf("cube of %d^3 nodes, spacing %.0f m/s = %.2f sqrt(RT) at 3000 K, ball of %.0f m/s = %.2f sqrt(RT) at 30000 K\n",
        n, h, h/std::sqrt(R*Tmin), S, S/std::sqrt(R*Tmax));
    // unit kernel: diameter^2/mass times density gives the rate; here with number densities
    const fastSpectralHardSphere<float> Q(n, modes, L, 2*S, d*d*scale, angularRule::lebedev(50));
    fastSpectralHardSphere<float>::workspace w(n, modes);
    const std::size_t N = std::size_t(n)*n*n;
    std::vector<float> nu(N); std::vector<double> f(N);
    std::printf("    T [K]    exact [1/(m3 s)]        boltzmannFoam   ratio      error [%%]   temperature of the nodes [K]\n");
    for (double T : {3000., 5000., 10000., 15000., 20000., 25000., 30000.})
    {
        double s0 = 0, s2 = 0;
        for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) for (int k = 0; k < n; ++k)
        {
            const double x = -L + (i + .5)*h, y = -L + (j + .5)*h, z = -L + (k + .5)*h, c2 = x*x + y*y + z*z;
            const double M = c2 < S*S ? n0*std::pow(2*pi*R*T, -1.5)*std::exp(-c2/(2*R*T)) : 0;
            const std::size_t q = (std::size_t(i)*n + j)*n + k;
            f[q] = M; w.cube()[q] = float(M/scale); s0 += W*M; s2 += W*M*c2;
        }
        Q.frequency(w, nu.data());
        double r = 0;
        for (std::size_t q = 0; q < N; ++q) r += 0.5*W*f[q]*nu[q];
        const double ex = 2*d*d*n0*n0*std::sqrt(pi*kB*T/m);
        std::printf("%9.0f   %18.8e   %18.8e   %.5f   %+.4f      %.1f\n", T, ex, r, r/ex, 100*(r/ex - 1), s2/s0/(3*R));
    }
}
