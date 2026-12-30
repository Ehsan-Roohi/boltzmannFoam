/*---------------------------------------------------------------------------*\
  boltzmannFoam: deterministic Boltzmann solver for OpenFOAM
\*---------------------------------------------------------------------------*/

#include <algorithm>
#include <cmath>
#include <cstring>
#include <stdexcept>
#include <memory>

namespace kinetic
{

// * * * * * * * * * * * * * * * * Workspace * * * * * * * * * * * * * * * * //

template<class Real>
fastSpectralHardSphere<Real>::workspace::workspace(const int Nv, const int N)
{
    const std::size_t nr = std::size_t(N)*N*N, nc = std::size_t(N)*N*(N/2 + 1);
    const std::size_t nrv = std::size_t(Nv)*Nv*Nv;
    const std::size_t ncv = std::size_t(Nv)*Nv*(Nv/2 + 1);

    rv_ = fft::realArray(nrv);
    a_ = fft::realArray(nr);
    b_ = fft::realArray(nr);
    g_ = fft::realArray(nr);
    cv_ = fft::complexArray(ncv);
    sf_ = fft::complexArray(nc);
    sa_ = fft::complexArray(nc);

    fwdV_ = fft::forward(Nv, rv_, cv_);
    bwdV_ = fft::backward(Nv, cv_, rv_);
    bwdA_ = fft::backward(N, sa_, a_);
    bwdB_ = fft::backward(N, sa_, b_);
    fwdG_ = fft::forward(N, g_, sa_);
}


template<class Real>
fastSpectralHardSphere<Real>::workspace::~workspace()
{
    fft::destroy(fwdV_);
    fft::destroy(bwdV_);
    fft::destroy(bwdA_);
    fft::destroy(bwdB_);
    fft::destroy(fwdG_);
    fft::free(rv_); fft::free(a_); fft::free(b_); fft::free(g_);
    fft::free(cv_); fft::free(sf_); fft::free(sa_);
}


// * * * * * * * * * * * * * * * * Constructor * * * * * * * * * * * * * * * //

template<class Real>
fastSpectralHardSphere<Real>::fastSpectralHardSphere
(
    const int Nv,
    const int N,
    const double L,
    const double R,
    const double Bt,
    const angularRule& rule,
    const std::array<bool,3>& even,
    const double s,
    const int terms,
    const double alpha,
    const pairPotential* potential
)
:
    Nv_(Nv), N_(N), Nh_(N/2 + 1), L_(L), R_(R), Bt_(Bt), rule_(rule),
    mirrored_(false), even_(even)
{
    if (N < 4 || N % 2 || Nv % 2 || N > Nv)
    {
        throw std::invalid_argument
        (
            "fastSpectralHardSphere: modes and nodes must be even, modes <= nodes"
        );
    }

    const double pi = std::acos(-1.0);
    const std::size_t nc = std::size_t(N_)*N_*Nh_, M = rule_.size();

    // One direction of each set of images: under a change of sign, which gives
    // the same A_p and B_p, and under the mirrors of the even components
    std::vector<int> slot(M, -1);
    std::vector<std::array<double,3>> seen;
    for (std::size_t p = 0; p < M; ++p)
    {
        std::array<double,3> key = {{-2, -2, -2}};
        for (int g = 0; g < 8; ++g)
        for (const double sign : {1.0, -1.0})
        {
            std::array<double,3> e = rule_.e[p];
            bool allowed = true;
            for (int d = 0; d < 3; ++d)
            {
                if (g >> d & 1) { allowed = allowed && even_[d]; e[d] = -e[d]; }
                e[d] = std::round(1e9*sign*e[d])*1e-9 + 0.0;
            }
            if (allowed) key = std::max(key, e);
        }
        for (std::size_t q = 0; q < seen.size(); ++q)
        {
            double far = 0;
            for (int d = 0; d < 3; ++d)
            {
                far = std::max(far, std::abs(seen[q][d] - key[d]));
            }
            if (far < 1e-8) { weight_[q] += rule_.w[p]; slot[p] = -2; break; }
        }
        if (slot[p] == -1)
        {
            slot[p] = seen.size();
            seen.push_back(key);
            weight_.push_back(rule_.w[p]);
        }
    }

    mirrored_ = weight_.size() < M;
    if (potential) { setPotential(*potential,slot); return; }

    if (!(alpha >= 1 && alpha <= 2))
        throw std::invalid_argument("VSS requires 1 <= scatteringAlpha <= 2");

    if (s > 0 || alpha != 1)
    {
        setKernel(s, terms, slot, alpha);
        return;
    }

    phi_.assign(weight_.size()*nc, 0);
    psi_.assign(weight_.size()*nc, 0);
    beta_.assign(nc, 0);
    beta3_.assign(nc, 0);
    std::vector<double> beta(nc, 0.0), beta3(nc, 0.0);

    auto sinc = [](const double z)
    {
        return std::abs(z) < 1e-6 ? 1 - z*z/6 : std::sin(z)/z;
    };

    // Integrals of t^3 cos(z t) and t^3 J0(z t) from 0 to 1
    auto cos3 = [](const double z)
    {
        const double q = z*z;
        return std::abs(z) < 0.5
          ? 0.25 - q*(1.0/12 - q*(1.0/192 - q*(1.0/7200 - q/483840)))
          : (std::sin(z)*(1 - 6/q)/z + (3*std::cos(z) - 6*(std::cos(z) - 1)/q)/q);
    };
    auto bessel3 = [](const double z)
    {
        const double q = z*z;
        return z < 0.5
          ? 0.25 - q*(1.0/24 - q*(1.0/512 - q/23040))
          : (::j1(z) - 2*::jn(2, z)/z)/z;
    };

    for (std::size_t p = 0; p < M; ++p)
    {
        const auto& e = rule_.e[p];

        for (int i = 0; i < N_; ++i)
        for (int j = 0; j < N_; ++j)
        for (int k = 0; k < Nh_; ++k)
        {
            const int kx = wrap(i, N_), ky = wrap(j, N_), kz = k;

            // The unpaired Nyquist modes are left out
            if (kx == N_/2 || ky == N_/2 || kz == N_/2) continue;

            const double le = kx*e[0] + ky*e[1] + kz*e[2];
            const double l2 = double(kx*kx + ky*ky + kz*kz);
            const double lp = std::sqrt(std::max(0.0, l2 - le*le));

            const double z1 = pi*R_*le/L_, z2 = pi*R_*lp/L_;
            const double s1 = sinc(z1), s2 = sinc(0.5*z1);
            const double ph = R_*R_*(2*s1 - s2*s2);
            const double ps =
                2*pi*R_*R_*(z2 < 1e-6 ? 0.5*(1 - z2*z2/8) : ::j1(z2)/z2);

            const std::size_t m = (std::size_t(i)*N_ + j)*Nh_ + k;

            if (slot[p] >= 0)
            {
                phi_[slot[p]*nc + m] = ph;
                psi_[slot[p]*nc + m] = ps;
            }
            beta[m] += Bt_*rule_.w[p]*ph*ps;

            const double R4 = R_*R_*R_*R_;
            beta3[m] +=
                Bt_*rule_.w[p]*(2*R4*cos3(z1)*ps + ph*2*pi*R4*bessel3(z2));
        }
    }

    std::copy(beta.begin(), beta.end(), beta_.begin());
    std::copy(beta3.begin(), beta3.end(), beta3_.begin());
    setShift();
}


#include "potentialTransform.H"

template<class Real>
void fastSpectralHardSphere<Real>::setShift()
{
    // exp[i pi k (1/N - 1/Nv)]: the half-cell offsets of the two grids differ
    const double pi = std::acos(-1.0);
    shift_.resize(N_);
    for (int i = 0; i < N_; ++i)
    {
        const double a = pi*wrap(i, N_)*(1.0/N_ - 1.0/Nv_);
        shift_[i] = std::complex<Real>(std::cos(a), std::sin(a));
    }
}


template<class Real>
void fastSpectralHardSphere<Real>::setKernel
(
    const double s,
    const int terms,
    const std::vector<int>& slot,
    const double alpha
)
{
    const double pi = std::acos(-1.0);
    const std::size_t nc = std::size_t(N_)*N_*Nh_, M = rule_.size();
    const std::size_t nDir = weight_.size();

    // In a single-species integral the two outgoing velocities can
    // be interchanged. Choose x so |x|/g = cos(chi/2). With lengths
    // in units of R the VSS kernel is
    // alpha |x|^(2a) (x^2+y^2)^(-s-a), a = alpha - 1.
    // Expand the last factor into radial Gaussians. Only x gets the
    // extra power. The dimensional factor remains R^(-2s).
    const double angular = alpha - 1;
    if (angular && (terms < 2 || terms > 24))
        throw std::invalid_argument("VSS requires 2..24 kernelTerms (default 12)");
    std::vector<double> c, b;
    if (terms <= 1)
    {
        // Mean of (sin theta)^(-s) over all directions
        const double mean =
            0.5*std::sqrt(pi)*std::tgamma(1 - 0.5*s)/std::tgamma(1.5 - 0.5*s);
        c.assign(1, std::pow(2.0, -s)/mean);
        b.assign(1, 0.0);
    }
    else
    {
        const double h = 2*L_/N_/R_;
        gaussianSum(s + angular, terms, 0.1*h*h, 2.0, c, b);
        if (c.empty())
            throw std::runtime_error("Radial fit failed. Try kernelTerms 12.");
    }

    const int J = c.size();
    const std::vector<double> w0(weight_);
    weight_.resize(J*nDir);
    phi_.assign(J*nDir*nc, 0);
    psi_.assign(J*nDir*nc, 0);
    std::vector<double> beta(nc, 0.0), beta3(nc, 0.0);

    const double R2 = R_*R_, unit = std::pow(R_, -2*s);
    const double most = pi*R_/L_*std::sqrt(3.0)*0.5*N_ + 1;

    for (int j = 0; j < J; ++j)
    {
        const double a = J == 1 ? 1 - s : 1;
        const radialIntegral one(a, b[j], most), three(a + 2, b[j], most);
        // Avoid computing extra tables for the legacy, symmetric kernel.
        std::unique_ptr<radialIntegral> vss1, vss3;
        if (angular)
        {
            vss1.reset(new radialIntegral(a + 2*angular, b[j], most));
            vss3.reset(new radialIntegral(a + 2*angular + 2, b[j], most));
        }
        const radialIntegral& along = angular ? *vss1 : one;
        const radialIntegral& along3 = angular ? *vss3 : three;
        const double cj = alpha*c[j]*unit;
        for (std::size_t q = 0; q < nDir; ++q) weight_[j*nDir + q] = w0[q]*cj;

        for (std::size_t p = 0; p < M; ++p)
        {
            const auto& e = rule_.e[p];
            Real* ph = slot[p] >= 0 ? &phi_[(j*nDir + slot[p])*nc] : nullptr;
            Real* ps = slot[p] >= 0 ? &psi_[(j*nDir + slot[p])*nc] : nullptr;

            for (int i1 = 0; i1 < N_; ++i1)
            for (int i2 = 0; i2 < N_; ++i2)
            for (int i3 = 0; i3 < Nh_; ++i3)
            {
                const int kx = wrap(i1, N_), ky = wrap(i2, N_), kz = i3;
                if (kx == N_/2 || ky == N_/2 || kz == N_/2) continue;

                const double le = kx*e[0] + ky*e[1] + kz*e[2];
                const double l2 = double(kx*kx + ky*ky + kz*kz);
                const double lp = std::sqrt(std::max(0.0, l2 - le*le));
                const double z1 = pi*R_*std::abs(le)/L_, z2 = pi*R_*lp/L_;

                const double A = 2*R2*along.cosine(z1);
                const double B = 2*pi*R2*one.bessel(z2);
                const std::size_t m = (std::size_t(i1)*N_ + i2)*Nh_ + i3;
                if (ph) { ph[m] = A; ps[m] = B; }

                const double w = Bt_*rule_.w[p]*cj;
                beta[m] += w*A*B;
                beta3[m] +=
                    w*R2*2*R2*(along3.cosine(z1)*B + A*pi*three.bessel(z2));
            }
        }
    }

    beta_.assign(beta.begin(), beta.end());
    beta3_.assign(beta3.begin(), beta3.end());
    setShift();
}


// * * * * * * * * * * * * * * * * Evaluation  * * * * * * * * * * * * * * * //

template<class Real>
void fastSpectralHardSphere<Real>::evaluate
(
    workspace& w,
    Real* G,
    Real* nu
) const
{
    typedef std::complex<Real> cplx;

    const std::size_t nr = std::size_t(N_)*N_*N_;
    const std::size_t nc = std::size_t(N_)*N_*Nh_;
    const std::size_t nrv = std::size_t(Nv_)*Nv_*Nv_;
    const int Nvh = Nv_/2 + 1;
    const bool twoGrids = Nv_ != N_;

    cplx* cv = reinterpret_cast<cplx*>(w.cv_);
    cplx* sf = reinterpret_cast<cplx*>(w.sf_);
    Real* sa = reinterpret_cast<Real*>(w.sa_);
    const Real* sfd = reinterpret_cast<const Real*>(w.sf_);

    // Fourier coefficients of f, restricted to the N modes
    fft::execute(w.fwdV_);

    const Real scale = 1.0/double(nrv);

    for (int i = 0; i < N_; ++i)
    {
        const int kx = wrap(i, N_), iv = kx < 0 ? kx + Nv_ : kx;

        for (int j = 0; j < N_; ++j)
        {
            const int ky = wrap(j, N_), jv = ky < 0 ? ky + Nv_ : ky;
            const cplx sxy = shift_[i]*shift_[j]*scale;
            const cplx* src = cv + (std::size_t(iv)*Nv_ + jv)*Nvh;
            cplx* dst = sf + (std::size_t(i)*N_ + j)*Nh_;

            if (twoGrids)
            {
                for (int k = 0; k < Nh_; ++k) dst[k] = src[k]*sxy*shift_[k];
            }
            else
            {
                for (int k = 0; k < Nh_; ++k) dst[k] = src[k]*scale;
            }
        }
    }

    // Gain on the collision grid
    std::memset(w.g_, 0, nr*sizeof(Real));

    for (std::size_t p = 0; p < weight_.size(); ++p)
    {
        const Real* ph = &phi_[p*nc];
        const Real* ps = &psi_[p*nc];

        #pragma omp simd
        for (std::size_t m = 0; m < nc; ++m)
        {
            sa[2*m] = ph[m]*sfd[2*m];
            sa[2*m + 1] = ph[m]*sfd[2*m + 1];
        }
        fft::execute(w.bwdA_);

        #pragma omp simd
        for (std::size_t m = 0; m < nc; ++m)
        {
            sa[2*m] = ps[m]*sfd[2*m];
            sa[2*m + 1] = ps[m]*sfd[2*m + 1];
        }
        fft::execute(w.bwdB_);

        const Real c = Bt_*weight_[p];
        const Real* a = w.a_;
        const Real* b = w.b_;
        Real* g = w.g_;

        #pragma omp simd
        for (std::size_t m = 0; m < nr; ++m) g[m] += c*a[m]*b[m];
    }

    // Images of the directions that were left out
    const std::size_t step[3] = {std::size_t(N_)*N_, std::size_t(N_), 1};
    for (int d = 0; d < 3; ++d)
    {
        if (!even_[d] || !mirrored_) continue;
        const int e1 = (d + 1) % 3, e2 = (d + 2) % 3;
        for (int i = 0; i < N_; ++i)
        for (int j = 0; j < N_; ++j)
        {
            Real* g = w.g_ + i*step[e1] + j*step[e2];
            for (int k = 0; k < N_/2; ++k)
            {
                Real& u = g[k*step[d]];
                Real& v = g[(N_ - 1 - k)*step[d]];
                u = v = Real(0.5)*(u + v);
            }
        }
    }

    // Loss frequency: one convolution, evaluated directly on the f grid
    // (cv still holds the transform of f: phases cancel)
    {
        // Zero all modes, then set the N retained ones
        std::memset(w.cv_, 0, std::size_t(Nv_)*Nv_*Nvh*sizeof(typename fft::complex));

        for (int i = 0; i < N_; ++i)
        {
            const int kx = wrap(i, N_), iv = kx < 0 ? kx + Nv_ : kx;
            for (int j = 0; j < N_; ++j)
            {
                const int ky = wrap(j, N_), jv = ky < 0 ? ky + Nv_ : ky;
                const cplx sxy = std::conj(shift_[i]*shift_[j]);
                const std::size_t m0 = (std::size_t(i)*N_ + j)*Nh_;
                cplx* dst = cv + (std::size_t(iv)*Nv_ + jv)*Nvh;

                for (int k = 0; k < N_/2; ++k)
                {
                    const cplx s = twoGrids ? sxy*std::conj(shift_[k]) : cplx(1);
                    dst[k] = beta_[m0 + k]*sf[m0 + k]*s;
                }
            }
        }
        fft::execute(w.bwdV_);
        std::memcpy(nu, w.rv_, nrv*sizeof(Real));
    }

    // Gain on the f grid
    if (!twoGrids)
    {
        std::memcpy(G, w.g_, nr*sizeof(Real));
    }
    else
    {
        fft::execute(w.fwdG_);
        const cplx* sg = reinterpret_cast<const cplx*>(w.sa_);
        const Real sc = 1.0/double(nr);

        std::memset(w.cv_, 0, std::size_t(Nv_)*Nv_*Nvh*sizeof(typename fft::complex));

        for (int i = 0; i < N_; ++i)
        {
            const int kx = wrap(i, N_), iv = kx < 0 ? kx + Nv_ : kx;
            if (kx == N_/2) continue;
            for (int j = 0; j < N_; ++j)
            {
                const int ky = wrap(j, N_), jv = ky < 0 ? ky + Nv_ : ky;
                if (ky == N_/2) continue;
                const cplx sxy = std::conj(shift_[i]*shift_[j])*sc;
                const cplx* src = sg + (std::size_t(i)*N_ + j)*Nh_;
                cplx* dst = cv + (std::size_t(iv)*Nv_ + jv)*Nvh;

                for (int k = 0; k < N_/2; ++k) dst[k] = src[k]*sxy*std::conj(shift_[k]);
            }
        }
        fft::execute(w.bwdV_);
        std::memcpy(G, w.rv_, nrv*sizeof(Real));
    }
}


template<class Real>
void fastSpectralHardSphere<Real>::frequency(workspace& w, Real* nu) const
{
    typedef std::complex<Real> cplx;

    const std::size_t nrv = std::size_t(Nv_)*Nv_*Nv_;
    const int Nvh = Nv_/2 + 1;
    const Real scale = 1.0/double(nrv);

    fft::execute(w.fwdV_);

    cplx* row = reinterpret_cast<cplx*>(w.cv_);
    for (int i = 0; i < Nv_; ++i)
    {
        const int kx = wrap(i, Nv_), in = kx < 0 ? kx + N_ : kx;

        for (int j = 0; j < Nv_; ++j, row += Nvh)
        {
            const int ky = wrap(j, Nv_), jn = ky < 0 ? ky + N_ : ky;
            int k = 0;
            if (std::abs(kx) < N_/2 && std::abs(ky) < N_/2)
            {
                const Real* b = &beta_[(std::size_t(in)*N_ + jn)*Nh_];
                for (; k < N_/2; ++k) row[k] *= scale*b[k];
            }
            for (; k < Nvh; ++k) row[k] = 0;
        }
    }

    fft::execute(w.bwdV_);
    std::memcpy(nu, w.rv_, nrv*sizeof(Real));
}


template<class Real>
void fastSpectralHardSphere<Real>::pairSums
(
    workspace& w,
    const std::vector<double> a[3],
    const double unit,
    double S[6],
    double E[3],
    double C[3],
    double& F
) const
{
    if (beta3_.empty()) throw std::logic_error("pairSums requires a power-law kernel");
    const std::size_t nrv = std::size_t(Nv_)*Nv_*Nv_;
    const std::size_t nc = std::size_t(N_)*N_*Nh_;
    const int Nvh = Nv_/2 + 1;
    const std::vector<Real> f(w.rv_, w.rv_ + nrv);

    // Transforms of f, f a_x, f a_y, f a_z and f a^2 on the modes. The offset of
    // the nodes cancels in the products.
    std::vector<Real> T[5];
    for (int q = 0; q < 5; ++q)
    {
        for (int i = 0; i < Nv_; ++i)
        for (int j = 0; j < Nv_; ++j)
        {
            const std::size_t m0 = (std::size_t(i)*Nv_ + j)*Nv_;
            const Real* __restrict__ g = &f[m0];
            const double* __restrict__ z = a[2].data();
            Real* __restrict__ r = w.rv_ + m0;
            const double x = a[0][i], y = a[1][j];
            if (q < 3)
            {
                const Real c = q == 0 ? 1 : q == 1 ? x : y;
                #pragma omp simd
                for (int k = 0; k < Nv_; ++k) r[k] = c*g[k];
            }
            else if (q == 3)
            {
                #pragma omp simd
                for (int k = 0; k < Nv_; ++k) r[k] = Real(z[k])*g[k];
            }
            else
            {
                const double c = x*x + y*y;
                #pragma omp simd
                for (int k = 0; k < Nv_; ++k) r[k] = Real(c + z[k]*z[k])*g[k];
            }
        }
        fft::execute(w.fwdV_);

        T[q].assign(2*nc, 0);
        const Real* cv = reinterpret_cast<const Real*>(w.cv_);
        for (int i = 0; i < N_; ++i)
        {
            const int kx = wrap(i, N_), iv = kx < 0 ? kx + Nv_ : kx;
            for (int j = 0; j < N_; ++j)
            {
                const int ky = wrap(j, N_), jv = ky < 0 ? ky + Nv_ : ky;
                std::memcpy
                (
                    &T[q][2*(std::size_t(i)*N_ + j)*Nh_],
                    cv + 2*(std::size_t(iv)*Nv_ + jv)*Nvh,
                    2*Nh_*sizeof(Real)
                );
            }
        }
    }

    // Parseval: modes with kz > 0 stand for two
    auto sum = [&](const std::vector<Real>& b, const int p, const int q)
    {
        const Real* __restrict__ A = T[p].data();
        const Real* __restrict__ B = T[q].data();
        const Real* __restrict__ c = b.data();
        double once = 0, all = 0;
        #pragma omp simd reduction(+:all)
        for (std::size_t m = 0; m < nc; ++m)
        {
            all += double(c[m])*(double(A[2*m])*B[2*m] + double(A[2*m+1])*B[2*m+1]);
        }
        for (std::size_t m = 0; m < nc; m += Nh_)
        {
            once += double(c[m])*(double(A[2*m])*B[2*m] + double(A[2*m+1])*B[2*m+1]);
        }
        return (2*all - once)/double(nrv);
    };

    S[0] = sum(beta_, 1, 1); S[1] = sum(beta_, 2, 2); S[2] = sum(beta_, 3, 3);
    S[3] = sum(beta_, 1, 2); S[4] = sum(beta_, 1, 3); S[5] = sum(beta_, 2, 3);
    for (int d = 0; d < 3; ++d)
    {
        E[d] = sum(beta_, d + 1, 4);
        C[d] = sum(beta3_, d + 1, 0)/(unit*unit);
    }
    F =
        sum(beta_, 4, 4)
      + (
            sum(beta3_, 4, 0) + sum(beta3_, 1, 1) + sum(beta3_, 2, 2)
          + sum(beta3_, 3, 3)
        )/(3*unit*unit);
}

} // End namespace kinetic
