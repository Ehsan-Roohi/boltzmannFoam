/*---------------------------------------------------------------------------*\
  boltzmannFoam: deterministic Boltzmann solver for OpenFOAM

  Fast spectral evaluation of the hard-sphere Boltzmann collision integral
  (C. Mouhot & L. Pareschi, Math. Comp. 75, 1833-1852, 2006).

  With x and y the two orthogonal parts of the velocity change,

    Q(v) = Bt int int delta(x.y) [f(v+x) f(v+y) - f(v) f(v+x+y)] dx dy ,

  Bt = d^2/m for a mass distribution f, |x|,|y| <= R. On the periodic box
  [-L,L]^3 and with directions e_p, weights w_p on the half sphere,

    G  = Bt sum_p w_p  A_p B_p ,     A_p = IFFT[ phi(l.e_p)  fh ] ,
                                     B_p = IFFT[ psi(l;e_p)  fh ] ,
    nu = IFFT[ beta(m,m) fh ] ,      beta(m,m) = Bt sum_p w_p phi psi ,

    phi(l.e)  = R^2 [2 sinc(z) - sinc^2(z/2)],  z = pi R (l.e)/L ,
    psi(l;e)  = 2 pi R^2 J1(z)/z,               z = pi R |l - (l.e)e|/L .

  Other molecules. Bt becomes a function of x and y. For variable hard spheres,
  whose cross-section goes with g^(-2 s) and which scatter evenly in all
  directions, it is Bt (x^2 + y^2)^(-s), since g^2 = x^2 + y^2. The method wants
  products of a function of x and one of y:

    one term        c (2 |x| |y|)^(-s), after L. Wu et al., J. Comput. Phys. 250,
                    27-52, 2013. The frequency of the collisions is exact for
                    every g, the scattering goes with (sin theta)^(-s).
    several terms   sum_j c_j exp(-b_j x^2) exp(-b_j y^2), a fit of the even
                    scattering; costs as many times more.

  phi and psi are then integrals with these functions, read off a table.

  Two velocity grids are allowed: f, G and nu live on Nv^3 nodes, the
  collision sums use N <= Nv Fourier modes per direction. G and nu are
  integrals over the collision partner and stay smooth where f jumps, so the
  transport grid can be refined without paying for a larger collision cube.

  In a component in which f is even, directions that are mirror images give
  mirror images of A_p B_p. One of them is evaluated, and G is averaged with its
  own image at the end: 15 instead of 25 directions for the default rule in a
  plane flow, 10 where f is even in two components.

  Nodes are v_j = -L + (j + 1/2) 2L/Nv: no node lies on v_i = 0.

  This class has no OpenFOAM dependency.
\*---------------------------------------------------------------------------*/

#ifndef kinetic_fastSpectralHardSphere_H
#define kinetic_fastSpectralHardSphere_H

#include "angularRule.H"
#include "fftwTraits.H"
#include "radialIntegral.H"
#include "pairPotential.H"
#include <array>
#include <complex>
#include <vector>

namespace kinetic
{

template<class Real>
class fastSpectralHardSphere
{
    typedef fftwTraits<Real> fft;

public:

    //- Scratch arrays and plans of one thread or process
    class workspace
    {
        friend class fastSpectralHardSphere;

        Real *rv_, *a_, *b_, *g_;                       // Nv^3, N^3, N^3, N^3
        typename fft::complex *cv_, *sf_, *sa_;         // Nv, N, N spectra
        typename fft::plan fwdV_, bwdV_, bwdA_, bwdB_, fwdG_;

    public:

        workspace(const int Nv, const int N);
        ~workspace();
        workspace(const workspace&) = delete;
        void operator=(const workspace&) = delete;

        //- Node values on the Nv^3 cube, z fastest; input of evaluate()
        Real* cube() { return rv_; }
    };


private:

    const int Nv_, N_, Nh_;                     // Nh = N/2 + 1
    const double L_, R_, Bt_;
    const angularRule rule_;
    bool mirrored_;                             // images were left out

    std::array<bool,3> even_;                   // f is even in this component
    std::vector<double> weight_;                // of the products evaluated
    std::vector<Real> phi_, psi_;               // [p][mode]
    std::vector<Real> beta_;                    // beta(m,m)
    std::vector<Real> beta3_;                   // the same with g^2 in it
    std::vector<std::complex<Real>> shift_;     // phase between the two grids

    static int wrap(const int i, const int n) { return i <= n/2 ? i : i - n; }

    void setShift();
    void setPotential(const pairPotential&,const std::vector<int>&);

    //- phi, psi and beta for a cross-section that goes with g^(-2 s); slot has
    //  the place of each direction of the rule among those evaluated, or -2
    void setKernel
    (
        const double s, const int terms, const std::vector<int>& slot,
        const double alpha
    );

public:

    fastSpectralHardSphere
    (
        const int Nv,               // nodes per direction of the f grid
        const int N,                // Fourier modes per direction (even, <= Nv)
        const double L,             // half width of the periodic box
        const double R,             // truncation of |x| and |y|
        const double Bt,            // kernel constant d^2/m
        const angularRule& rule,
        const std::array<bool,3>& even = {{false, false, false}},
        const double s = 0,         // cross-section ~ g^(-2 s), 0 to 1/2
        const int terms = 1,        // of the kernel, see above
        const double alpha = 1,     // VSS angular exponent, 1 recovers VHS
        const pairPotential* potential = nullptr
    );

    //- Gain and loss frequency on the Nv^3 cube.
    //  On entry f is in w.cube(); on return G and nu hold Q = G - nu f.
    void evaluate(workspace& w, Real* G, Real* nu) const;

    //- The loss frequency alone: two transforms instead of a sum over the
    //  directions. The result is that of evaluate().
    void frequency(workspace& w, Real* nu) const;

    //- Sums over all pairs of molecules, needed for what collisions do to the
    //  stress, the heat flux and the fourth moment. On entry f is in w.cube(); a[d][i] is the
    //  component d of the velocity at node i, in any frame, in units of unit.
    //  With nu the frequency of a pair and the asterisk for its second molecule
    //      S[ij] = sum f f* nu a_i a*_j     (xx yy zz xy xz yz)
    //      E[i]  = sum f f* nu a_i |a*|^2
    //      C[i]  = sum f f* nu a_i |a - a*|^2
    //      F     = sum f f* nu (|a|^2 |a*|^2 + |a - a*|^2 (|a|^2 + a.a*)/3)
    //  over the nodes of the cube.
    void pairSums
    (
        workspace& w,
        const std::vector<double> a[3],
        const double unit,
        double S[6],
        double E[3],
        double C[3],
        double& F
    ) const;

    //- Directions of the rule, and the products that are evaluated
    std::size_t nDirections() const { return rule_.size(); }
    std::size_t nEvaluated() const { return weight_.size(); }
};

} // End namespace kinetic

#include "fastSpectralHardSphere.C"

#endif
