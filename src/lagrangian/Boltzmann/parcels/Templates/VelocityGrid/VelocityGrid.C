/*---------------------------------------------------------------------------*\
  boltzmannFoam: deterministic Boltzmann solver for OpenFOAM
-------------------------------------------------------------------------------
License
    This file is part of boltzmannFoam, which is free software: you can
    redistribute it and/or modify it under the terms of the GNU General Public
    License as published by the Free Software Foundation, either version 3 of
    the License, or (at your option) any later version. It comes without any
    warranty; see <http://www.gnu.org/licenses/>.
\*---------------------------------------------------------------------------*/

#include "VelocityGrid.H"
#include "mathematicalConstants.H"
#include "DynamicList.H"
#include "ListOps.H"
#include "error.H"
#include <algorithm>
#include <cmath>
#include <cstring>

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class Real>
Foam::VelocityGrid<Real>::VelocityGrid
(
    const velocityGridSize& size,
    const labelVector& geometricD,
    const FixedList<bool, 3>& even,
    const scalar thetaRef,
    const scalar rhoRef
)
:
    a_(Foam::sqrt(thetaRef)),
    f0_(rhoRef/pow3(a_)),
    lattice_(size.nodes > 0),
    Nv_(0),
    L_(max(size.halfWidth, 1.02*size.radius)),
    Rt_(size.radius),
    h_(size.spacing),
    centre_(size.centre),
    even_(even)
{
    for (direction d = 0; d < 3; ++d) solved_[d] = geometricD[d] > 0;

    if (lattice_)
    {
        Nv_ = size.nodes;
        L_ = 0.5*Nv_*h_;
        Rt_ = 0.5*(Nv_ - 1)*h_;
        if (!(h_ > 0) || Nv_ < 5 || Nv_ > 65)
        {
            FatalErrorInFunction
                << "velocityGrid of type lattice: " << Nv_ << " nodes, spacing "
                << h_ << " m/s; needs 5 to 65 nodes and a positive spacing"
                << exit(FatalError);
        }
        even_ = false;              // a node may lie at zero
    }
    else
    {
        // Even number of nodes with small prime factors; the cube grows to fit
        Nv_ = 2*label(std::ceil(L_/h_ - 1e-6));
        auto smooth = [](label n)
        {
            for (const label p : {2, 3, 5, 7}) while (n % p == 0) n /= p;
            return n == 1;
        };
        while (!smooth(Nv_)) Nv_ += 2;
        L_ = 0.5*Nv_*h_;
    }

    if (Nv_ < 4 || Nv_ > 512)
    {
        FatalErrorInFunction
            << "velocity grid of " << Nv_ << "^3 nodes: spacing " << h_
            << " m/s, half width " << L_ << " m/s" << exit(FatalError);
    }

    label multiplicity = 1;
    for (direction d = 0; d < 3; ++d)
    {
        if (even_[d])
        {
            multiplicity *= 2;
            centre_[d] = 0;
        }
        line_[d].setSize(Nv_);
        forAll(line_[d], j)
        {
            line_[d][j] = centre_[d] + (j - 0.5*(Nv_ - 1))*h_;
        }
    }
    w_ = multiplicity*pow3(h_)*f0_;

    // Candidate nodes and their direction bin
    DynamicList<label> node;
    DynamicList<label> bin;

    for (label i = 0; i < Nv_; ++i)
    for (label j = 0; j < Nv_; ++j)
    for (label k = 0; k < Nv_; ++k)
    {
        const vector v(line_[0][i], line_[1][j], line_[2][k]);
        if (!lattice_ && magSqr(v - centre_) > sqr(Rt_)) continue;
        if (even_[0] && v.x() < 0) continue;
        if (even_[1] && v.y() < 0) continue;
        if (even_[2] && v.z() < 0) continue;

        label b = 0;
        for (direction d = 0; d < 3; ++d)
        {
            b = 2*b + (geometricD[d] > 0 && v[d] < 0 ? 1 : 0);
        }
        if (size.refineBins)
        {
            label dom = -1;
            scalar vm = -1;
            // The first of equal components, whatever the rounding: the order
            // of the nodes is also that of the values in a file
            for (direction d = 0; d < 3; ++d)
            {
                if (geometricD[d] > 0 && mag(v[d]) > vm + 1e-9*h_)
                {
                    vm = mag(v[d]);
                    dom = d;
                }
            }
            b = 3*b + dom;
        }
        node.append((i*Nv_ + j)*Nv_ + k);
        bin.append(b);
    }

    // Order by bin, cube order inside a bin
    labelList order;
    sortedOrder(bin, order);

    const label n = node.size();
    cx_.setSize(n); cy_.setSize(n); cz_.setSize(n);
    rx_.setSize(n); ry_.setSize(n); rz_.setSize(n);
    ix_.setSize(n); iy_.setSize(n); iz_.setSize(n); cube_.setSize(n);

    DynamicList<label> starts;
    label last = -1;
    forAll(order, s)
    {
        const label m = node[order[s]];
        ix_[s] = m/(Nv_*Nv_);
        iy_[s] = (m/Nv_) % Nv_;
        iz_[s] = m % Nv_;
        rx_[s] = cx_[s] = line_[0][ix_[s]];
        ry_[s] = cy_[s] = line_[1][iy_[s]];
        rz_[s] = cz_[s] = line_[2][iz_[s]];
        cube_[s] = m;
        if (bin[order[s]] != last)
        {
            last = bin[order[s]];
            starts.append(s);
        }
    }
    starts.append(n);

    // Blocks of not too many nodes: what a sweep needs of a cell stays in the
    // fast memory, and the work arrays over all cells hold one block only
    const label most = max(size.blockNodes, label(16));
    DynamicList<label> cuts;
    for (label b = 0; b + 1 < starts.size(); ++b)
    {
        const label m = starts[b + 1] - starts[b], parts = (m + most - 1)/most;
        for (label p = 0; p < parts; ++p)
        {
            cuts.append(starts[b] + label(int64_t(m)*p/parts));
        }
    }
    cuts.append(n);
    binStart_ = cuts;

    binDir_.setSize(binStart_.size() - 1);
    forAll(binDir_, b)
    {
        vector d(Zero);
        for (label s = binStart_[b]; s < binStart_[b + 1]; ++s)
        {
            vector v(c(s));
            for (direction e = 0; e < 3; ++e) if (geometricD[e] < 0) v[e] = 0;
            d += v/max(mag(v), VSMALL);
        }
        binDir_[b] = d/max(mag(d), VSMALL);
    }

    // Scatter list with the images in the even directions
    DynamicList<label> to(multiplicity*n), from(multiplicity*n);
    forAll(cube_, s)
    {
        for (label a = 0; a < (even_[0] ? 2 : 1); ++a)
        for (label b = 0; b < (even_[1] ? 2 : 1); ++b)
        for (label g = 0; g < (even_[2] ? 2 : 1); ++g)
        {
            const label i = a ? Nv_ - 1 - ix_[s] : ix_[s];
            const label j = b ? Nv_ - 1 - iy_[s] : iy_[s];
            const label k = g ? Nv_ - 1 - iz_[s] : iz_[s];
            to.append((i*Nv_ + j)*Nv_ + k);
            from.append(s);
        }
    }
    scatterTo_ = to;
    scatterFrom_ = from;

    stored_ = labelList(cubeSize(), -1);
    forAll(cube_, s) stored_[cube_[s]] = s;

    // Mirror maps, where the centre has no component

    for (direction d = 0; d < 3; ++d)
    {
        if (mag(centre_[d]) > 1e-9*a_) continue;
        mirror_[d].setSize(n);
        forAll(cube_, s)
        {
            if (even_[d])
            {
                mirror_[d][s] = s;
                continue;
            }
            label idx[3] = {ix_[s], iy_[s], iz_[s]};
            idx[d] = Nv_ - 1 - idx[d];
            mirror_[d][s] = stored_[(idx[0]*Nv_ + idx[1])*Nv_ + idx[2]];
        }
    }
}


// * * * * * * * * * * * * * * Member Functions * * * * * * * * * * * * * * //

template<class Real>
void Foam::VelocityGrid<Real>::scatter(const Real* f, Real* cube) const
{
    std::memset(cube, 0, std::size_t(cubeSize())*sizeof(Real));
    const label* __restrict__ to = scatterTo_.cdata();
    const label* __restrict__ from = scatterFrom_.cdata();
    const label n = scatterTo_.size();
    for (label i = 0; i < n; ++i) cube[to[i]] = f[from[i]];
}


template<class Real>
void Foam::VelocityGrid<Real>::gather(const Real* cube, Real* f) const
{
    const label* __restrict__ id = cube_.cdata();
    const label n = size();
    for (label k = 0; k < n; ++k) f[k] = cube[id[k]];
}


template<class Real>
Foam::gasState Foam::VelocityGrid<Real>::state
(
    const Real* __restrict__ f
) const
{
    const label n = size();
    const scalar* __restrict__ x = cx_.cdata();
    const scalar* __restrict__ y = cy_.cdata();
    const scalar* __restrict__ z = cz_.cdata();

    scalar m0 = 0, mx = 0, my = 0, mz = 0, e = 0;

    #pragma omp simd reduction(+:m0,mx,my,mz,e)
    for (label k = 0; k < n; ++k)
    {
        const scalar g = f[k];
        m0 += g;
        mx += g*x[k];
        my += g*y[k];
        mz += g*z[k];
        e += g*(x[k]*x[k] + y[k]*y[k] + z[k]*z[k]);
    }

    gasState s;
    s.rho = w_*m0;
    s.U = vector
    (
        even_[0] ? 0 : mx/m0,
        even_[1] ? 0 : my/m0,
        even_[2] ? 0 : mz/m0
    );
    s.theta = (e/m0 - magSqr(s.U))/3;
    return s;
}


template<class Real>
Foam::vector Foam::VelocityGrid<Real>::heatFlux
(
    const Real* __restrict__ f,
    const gasState& s
) const
{
    const label n = size();
    const scalar* __restrict__ x = cx_.cdata();
    const scalar* __restrict__ y = cy_.cdata();
    const scalar* __restrict__ z = cz_.cdata();
    const scalar ux = s.U.x(), uy = s.U.y(), uz = s.U.z();

    scalar qx = 0, qy = 0, qz = 0;

    #pragma omp simd reduction(+:qx,qy,qz)
    for (label k = 0; k < n; ++k)
    {
        const scalar a = x[k] - ux, b = y[k] - uy, c = z[k] - uz;
        const scalar h = f[k]*(a*a + b*b + c*c);
        qx += h*a; qy += h*b; qz += h*c;
    }
    return 0.5*w_*vector
    (
        even_[0] ? 0 : qx, even_[1] ? 0 : qy, even_[2] ? 0 : qz
    );
}


template<class Real>
Foam::gasMoments Foam::VelocityGrid<Real>::moments
(
    const Real* __restrict__ f
) const
{
    gasMoments m;
    m.s = state(f);

    const label n = size();
    const scalar* __restrict__ x = cx_.cdata();
    const scalar* __restrict__ y = cy_.cdata();
    const scalar* __restrict__ z = cz_.cdata();
    const scalar ux = m.s.U.x(), uy = m.s.U.y(), uz = m.s.U.z();

    scalar xx = 0, xy = 0, xz = 0, yy = 0, yz = 0, zz = 0;
    scalar qx = 0, qy = 0, qz = 0;

    #pragma omp simd reduction(+:xx,xy,xz,yy,yz,zz,qx,qy,qz)
    for (label k = 0; k < n; ++k)
    {
        const scalar a = x[k] - ux, b = y[k] - uy, c = z[k] - uz;
        const scalar g = f[k], h = g*(a*a + b*b + c*c);
        xx += g*a*a; xy += g*a*b; xz += g*a*c;
        yy += g*b*b; yz += g*b*c; zz += g*c*c;
        qx += h*a; qy += h*b; qz += h*c;
    }

    if (even_[0]) { xy = xz = qx = 0; }
    if (even_[1]) { xy = yz = qy = 0; }
    if (even_[2]) { xz = yz = qz = 0; }

    m.P = w_*symmTensor(xx, xy, xz, yy, yz, zz);
    m.q = 0.5*w_*vector(qx, qy, qz);
    return m;
}


template<class Real>
Foam::gasMoments Foam::VelocityGrid<Real>::moments
(
    const Real* __restrict__ f,
    const vector& n
) const
{
    // Edges of a velocity cell along n; their sum is its extent. The formula for
    // the share of a cube beyond a plane divides by their product.
    scalar e[3], extent = 0, step = 0;
    for (direction d = 0; d < 3; ++d)
    {
        e[d] = h_*max(mag(n[d]), scalar(1e-3));
        extent += e[d];
        step = max(step, e[d]);
    }
    const scalar norm = 1/(6*e[0]*e[1]*e[2]);
    auto cube = [](const scalar x) { return x > 0 ? x*x*x : scalar(0); };

    // Share of a cell on the positive side if its centre is at distance d
    auto share = [&](const scalar d) -> scalar
    {
        const scalar a = d + 0.5*extent;
        if (a <= 0) return 0;
        if (a >= extent) return 1;
        return norm*
        (
            cube(a) - cube(a - e[0]) - cube(a - e[1]) - cube(a - e[2])
          + cube(a - e[0] - e[1]) + cube(a - e[0] - e[2])
          + cube(a - e[1] - e[2])
        );
    };

    List<Real> g(size());
    forAll(g, k)
    {
        const scalar d = mag(cx_[k]*n.x() + cy_[k]*n.y() + cz_[k]*n.z());
        scalar w = 1;
        if (d > 1e-9*h_ && (d < 0.5*extent || d < step))
        {
            w = share(d);
            if (d < step)       // the last node on this side
            {
                for (scalar b = d - step; b > -0.5*extent; b -= step)
                {
                    w += share(b);
                }
            }
        }
        g[k] = w*f[k];
    }
    return moments(g.cdata());
}


template<class Real>
void Foam::VelocityGrid<Real>::axisWeights
(
    const direction d,
    const scalar U,
    const scalar theta,
    Real* __restrict__ g
) const
{
    const scalarField& v = line_[d];
    const scalar s = 1/std::sqrt(theta);

    // Sums over nodes replace integrals over a Maxwellian to within
    // 80 exp(-20) as long as the spacing is below sqrt(theta) and the cube is
    // much wider than the gas
    if (!lattice_ && h_*s <= 1)
    {
        for (label j = 0; j < Nv_; ++j) g[j] = std::exp(-0.5*sqr(s*(v[j] - U)));
        return;
    }

    // In a colder gas and on a lattice exp(-a t^2 + b t), t = (v - U)/sqrt(theta), gets the
    // mean and the variance of the gas from a Newton iteration
    scalar a = 0.5, b = 0, sum = 0, top = 0;
    bool found = false;

    for (label it = 0; it < 40 && !found; ++it)
    {
        top = -GREAT;
        for (label j = 0; j < Nv_; ++j)
        {
            const scalar t = s*(v[j] - U);
            top = max(top, t*(b - a*t));
        }
        scalar m1 = 0, m2 = 0, m3 = 0, m4 = 0;
        sum = 0;
        for (label j = 0; j < Nv_; ++j)
        {
            const scalar t = s*(v[j] - U), w = std::exp(t*(b - a*t) - top);
            sum += w; m1 += w*t; m2 += w*t*t; m3 += w*t*t*t; m4 += w*sqr(t*t);
        }
        m1 /= sum; m2 /= sum; m3 /= sum; m4 /= sum;
        if (mag(m1) < 1e-10 && mag(m2 - 1) < 1e-10)
        {
            found = true;
            break;
        }

        const scalar c11 = m2 - m1*m1, c12 = m3 - m1*m2, c22 = m4 - m2*m2;
        const scalar det = c11*c22 - c12*c12;
        if (!(det > 1e-12)) break;
        const scalar r1 = -m1, r2 = 1 - m2;
        scalar db = (c22*r1 - c12*r2)/det, da = -(c11*r2 - c12*r1)/det;
        const scalar big = max(mag(db)/2, mag(da)/(0.5 + mag(a)));
        if (big > 1) { db /= big; da /= big; }
        a += da;
        b += db;
    }

    if (!found)
    {
        // Colder than any distribution on this line with such a mean
        a = 0.5; b = 0; sum = 0; top = -GREAT;
        for (label j = 0; j < Nv_; ++j) top = max(top, -0.5*sqr(s*(v[j] - U)));
        for (label j = 0; j < Nv_; ++j)
        {
            sum += std::exp(-0.5*sqr(s*(v[j] - U)) - top);
        }
    }

    const scalar norm =
        std::sqrt(constant::mathematical::twoPi*theta)/(h_*sum);
    for (label j = 0; j < Nv_; ++j)
    {
        const scalar t = s*(v[j] - U);
        g[j] = norm*std::exp(t*(b - a*t) - top);
    }
}


template<class Real>
void Foam::VelocityGrid<Real>::maxwellian
(
    const gasState& s,
    Real* __restrict__ M
) const
{
    // separable on the cube: 3 Nv exponentials for any number of nodes
    FixedList<Real, 1536> g;
    maxwellianFactors(s, g.data());
    maxwellian(s, g.cdata(), 0, size(), M);
}


template<class Real>
void Foam::VelocityGrid<Real>::maxwellianFactors
(
    const gasState& s,
    Real* __restrict__ g
) const
{
    axisWeights(0, s.U.x(), s.theta, g);
    axisWeights(1, s.U.y(), s.theta, g + Nv_);
    axisWeights(2, s.U.z(), s.theta, g + 2*Nv_);
}


template<class Real>
void Foam::VelocityGrid<Real>::maxwellian
(
    const gasState& s,
    const Real* __restrict__ g,
    const label k0,
    const label n,
    Real* __restrict__ M
) const
{
    const Real norm =
        s.rho/(pow(constant::mathematical::twoPi*s.theta, 1.5)*f0_);
    const Real* __restrict__ gx = g;
    const Real* __restrict__ gy = g + Nv_;
    const Real* __restrict__ gz = g + 2*Nv_;
    const label* __restrict__ ix = ix_.cdata() + k0;
    const label* __restrict__ iy = iy_.cdata() + k0;
    const label* __restrict__ iz = iz_.cdata() + k0;

    #pragma omp simd
    for (label k = 0; k < n; ++k) M[k] = norm*gx[ix[k]]*gy[iy[k]]*gz[iz[k]];
}


template<class Real>
void Foam::VelocityGrid<Real>::maxwellianBin
(
    const label b,
    const vector& U,
    const scalar theta,
    Real* __restrict__ M
) const
{
    FixedList<Real, 512> gx, gy, gz;
    axisWeights(0, U.x(), theta, gx.data());
    axisWeights(1, U.y(), theta, gy.data());
    axisWeights(2, U.z(), theta, gz.data());

    const label k0 = binStart_[b], n = binStart_[b + 1] - k0;
    const label* __restrict__ ix = ix_.cdata() + k0;
    const label* __restrict__ iy = iy_.cdata() + k0;
    const label* __restrict__ iz = iz_.cdata() + k0;

    #pragma omp simd
    for (label k = 0; k < n; ++k) M[k] = gx[ix[k]]*gy[iy[k]]*gz[iz[k]];
}


template<class Real>
void Foam::VelocityGrid<Real>::write(Ostream& os) const
{
    os  << "Velocity grid [m/s]" << nl;
    if (lattice_)
    {
        os  << "    lattice of " << Nv_ << "^3 nodes about " << centre_
            << ", spacing " << h_ << ", largest component " << Rt_ << nl
            << "    parcels per cell " << size() << nl;
    }
    else
    {
        os  << "    ball about " << centre_ << ", radius " << Rt_ << ", spacing "
            << h_ << nl
            << "    parcels per cell " << size() << " of a cube of " << Nv_
            << "^3 nodes with half width " << L_ << nl;
    }
    os  << "    direction bins " << nBins() << endl;
}


// ************************************************************************* //
