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

#include "VelocityJumps.H"
#include "quickMath.H"
#include "DynamicList.H"
#include <algorithm>
#include <vector>

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class Real>
Foam::VelocityJumps<Real>::VelocityJumps
(
    const VelocityGrid<Real>& grid,
    const vector& n
)
:
    most_(2)
{
    struct entry { label node, jump; Real side, W; };

    const label N = grid.nodes();
    const scalar h = grid.spacing();

    // Axes of the lines and normals of the planes
    label closest = -1;
    for (direction d = 0; d < 3; ++d)
    {
        if (!grid.solved(d)) continue;
        if (closest < 0 || mag(n[d]) > mag(n[closest])) closest = d;
    }
    if (closest < 0) return;
    const bool aligned = mag(n[closest]) > 1 - 1e-9 || magSqr(n) < 0.5;
    DynamicList<label> axes;
    for (direction d = 0; d < 3; ++d)
    {
        if (grid.solved(d) && (aligned || d == closest)) axes.append(d);
    }

    DynamicList<label> p1, p2, p3, m1, m2, m3;
    DynamicList<Real> hasP2, hasP3, hasM2, hasM3;
    DynamicList<Real> a, b, ca, cb, sa, sb, half, warm;
    DynamicList<Real> limP2, limP3, limM2, limM3;
    DynamicList<label> grazingLine, grazingNode, nextNode;
    DynamicList<Real> grazingCap, totalWeight, nextWeight, nextCap;
    families_.setSize(axes.size());

    forAll(axes, fam)
    {
        const label d = axes[fam], e = (d + 1) % 3, g = (d + 2) % 3;
        vector m(n);
        if (aligned)
        {
            m = Zero;
            m[d] = 1;
        }
        std::vector<entry> on;

        // One line for each pair of the other two components; of the images in
        // an even component only the stored ones
        for (label i = grid.even(e) ? N/2 : 0; i < N; ++i)
        for (label j = grid.even(g) ? N/2 : 0; j < N; ++j)
        {
            auto at = [&](const label k) -> label
            {
                if (k < 0 || k >= N) return -1;
                label idx[3];
                idx[d] = k; idx[e] = i; idx[g] = j;
                return grid.stored(idx[0], idx[1], idx[2]);
            };

            // Place of the plane on the line, first node above and below it
            const scalar cut =
                -(m[e]*grid.line(e, i) + m[g]*grid.line(g, j))/m[d];
            const scalar p = (cut - grid.line(d, 0))/h;
            if (!(p > 0 && p < N - 1)) continue;
            label up = label(std::ceil(p - 1e-6));
            scalar x = up - p;
            label down = up - 1;
            if (mag(x) < 2e-6)          // a node on the plane
            {
                down = up - 1;
                ++up;
                x = 1;
            }
            const scalar y = up - down == 2 ? 1 : 1 - x;
            if (at(up) < 0 || at(down) < 0) continue;

            const label l = p1.size();
            auto other = [&]
            (
                const label k, const label first,
                DynamicList<label>& node, DynamicList<Real>& has
            )
            {
                node.append(k < 0 ? first : k);
                has.append(k < 0 ? 0 : 1);
            };
            p1.append(at(up));
            m1.append(at(down));
            other(at(up + 1), at(up), p2, hasP2);
            other(at(up + 2), at(up), p3, hasP3);
            other(at(down - 1), at(down), m2, hasM2);
            other(at(down - 2), at(down), m3, hasM3);

            const scalar B2 = x*(x - 1) + 1.0/6;
            const scalar B3 = x*(x - 0.5)*(x - 1);
            const scalar B4 = sqr(x*(x - 1)) - 1.0/30;
            const scalar all = 2*x + 2*y + 2;
            a.append(x); b.append(y);
            ca.append(x*x/(2*x + 1)); cb.append(y*y/(2*y + 1));
            sa.append((2*y + 1)/all); sb.append((2*x + 1)/all);
            half.append(1/all);
            warm.append(mag(B2) > 0.02 ? B4/(2*B2) : 0);
            most_ = max
            (
                most_,
                Real(0.75*(2*max(x, y) + 1)*sqr(h/grid.thermalSpeed()))
            );

            // Shares of three nodes on either side: sum W = B2/2 h,
            // sum W z = B3/3 h, sum W z^2 = B4/4 h, z = (c - cut)/h
            for (const label side : {1, -1})
            {
                const scalar z = side > 0 ? x : -y;
                const scalar k0 = B2/2, k1 = side*(B3/3 - z*k0);
                const scalar k2 = B4/4 - 2*z*B3/3 + sqr(z)*k0;
                const scalar w2 = (k2 - k1)/2, w1 = k1 - 2*w2;
                const Real sign = side;

                // The first correction is h*(k0*J + W[0]*Jlim).
                // Since |Jlim| <= |J|, this upper bound also applies when
                // the second- and third-node limiter is active.
                const scalar bound = mag(k0) + mag(w1 + w2);
                if (bound > 0.5*mag(z))
                {
                    const label second = at(side > 0 ? up + 1 : down - 1);
                    if (second >= 0)
                    {
                        // Map the negative index after all lines are known.
                        on.push_back(entry{second, -1 - label(grazingLine.size()), sign, Real(h)});
                    }
                    grazingLine.append(l);
                    grazingNode.append(at(side > 0 ? up : down));
                    grazingCap.append(Real(0.5*z/bound));
                    nextNode.append(second);
                    totalWeight.append(Real(k0));
                    nextWeight.append(Real(w1));
                    nextCap.append(Real(0.5*(mag(z) + 1)));
                }

                // The part of lowest order, and the rest
                on.push_back
                (
                    entry{at(side > 0 ? up : down), 2*l, sign, Real(h*k0)}
                );
                const scalar W[3] = {-w1 - w2, w1, w2};
                for (label s = 0; s < 3; ++s)
                {
                    const label k = at(side > 0 ? up + s : down - s);
                    if (k < 0) continue;
                    on.push_back(entry{k, 2*l + 1, sign, Real(h*W[s])});
                }
                (side > 0 ? limP2 : limM2).append
                (
                    0.5*(mag(z) + 1)/max(mag(w1), 1e-6)
                );
                (side > 0 ? limP3 : limM3).append
                (
                    0.5*(mag(z) + 2)/max(mag(w2), 1e-6)
                );
            }
        }

        std::sort
        (
            on.begin(), on.end(),
            [](const entry& s, const entry& t) { return s.node < t.node; }
        );
        family& f = families_[fam];
        f.along = m[d]*m;
        const label nOn = on.size();
        f.node.setSize(nOn);
        f.jump.setSize(nOn);
        f.side.setSize(nOn);
        f.W.setSize(nOn);
        f.binStart.setSize(grid.nBins() + 1);
        label bin = 0;
        for (label s = 0; s < nOn; ++s)
        {
            while (bin <= grid.nBins() && on[s].node >= grid.binStart(bin))
            {
                f.binStart[bin++] = s;
            }
            f.node[s] = on[s].node;
            f.jump[s] = on[s].jump;
            f.side[s] = on[s].side;
            f.W[s] = on[s].W;
        }
        while (bin <= grid.nBins()) f.binStart[bin++] = nOn;
    }

    p1_ = p1; p2_ = p2; p3_ = p3; m1_ = m1; m2_ = m2; m3_ = m3;
    hasP2_ = hasP2; hasP3_ = hasP3; hasM2_ = hasM2; hasM3_ = hasM3;
    limP2_ = limP2; limP3_ = limP3; limM2_ = limM2; limM3_ = limM3;
    a_ = a; b_ = b; ca_ = ca; cb_ = cb; sa_ = sa; sb_ = sb;
    half_ = half; warm_ = warm;
    grazingLine_ = grazingLine;
    grazingNode_ = grazingNode;
    grazingCap_ = grazingCap;
    nextNode_ = nextNode;
    totalWeight_ = totalWeight;
    nextWeight_ = nextWeight;
    nextCap_ = nextCap;
    for (family& fam : families_)
    {
        for (label& index : fam.jump)
        {
            if (index < 0) index = 2*p1_.size() - 1 - index;
        }
    }
}


// * * * * * * * * * * * * * * Member Functions * * * * * * * * * * * * * * //

template<class Real>
void Foam::VelocityJumps<Real>::jumps
(
    const Real* __restrict__ f,
    Real* __restrict__ J
) const
{
    using quickMath::ln;
    using quickMath::exp;

    const label n = p1_.size();
    const label* __restrict__ p1 = p1_.cdata();
    const label* __restrict__ p2 = p2_.cdata();
    const label* __restrict__ p3 = p3_.cdata();
    const label* __restrict__ m1 = m1_.cdata();
    const label* __restrict__ m2 = m2_.cdata();
    const label* __restrict__ m3 = m3_.cdata();
    const Real* __restrict__ hasP2 = hasP2_.cdata();
    const Real* __restrict__ hasP3 = hasP3_.cdata();
    const Real* __restrict__ hasM2 = hasM2_.cdata();
    const Real* __restrict__ hasM3 = hasM3_.cdata();
    const Real* __restrict__ limP2 = limP2_.cdata();
    const Real* __restrict__ limP3 = limP3_.cdata();
    const Real* __restrict__ limM2 = limM2_.cdata();
    const Real* __restrict__ limM3 = limM3_.cdata();
    const Real* __restrict__ a = a_.cdata();
    const Real* __restrict__ b = b_.cdata();
    const Real* __restrict__ ca = ca_.cdata();
    const Real* __restrict__ cb = cb_.cdata();
    const Real* __restrict__ sa = sa_.cdata();
    const Real* __restrict__ sb = sb_.cdata();
    const Real* __restrict__ half = half_.cdata();
    const Real* __restrict__ warm = warm_.cdata();
    const Real most = most_, steep = most_ + 2;

    auto within = [](const Real v, const Real m) -> Real
    {
        const Real u = v < m ? v : m;
        return u > -m ? u : -m;
    };

    #pragma omp simd
    for (label l = 0; l < n; ++l)
    {
        Real P1 = f[p1[l]], P2 = hasP2[l]*f[p2[l]];
        Real M1 = f[m1[l]], M2 = hasM2[l]*f[m2[l]];
        const Real P3 = hasP3[l]*f[p3[l]], M3 = hasM3[l]*f[m3[l]];

        // Logarithms, of not less than 1e-6 of the larger value at the plane
        const Real top = P1 > M1 ? P1 : M1;
        const Real low = (top > 0 ? top : Real(0))*Real(1e-6) + Real(1e-30);
        P1 = P1 > low ? P1 : low; P2 = P2 > low ? P2 : low;
        M1 = M1 > low ? M1 : low; M2 = M2 > low ? M2 : low;
        const Real lP = ln(P1), lM = ln(M1);

        // Differences on each side, common slope and curvature. The slope means
        // nothing where one side is almost empty.
        const Real sP = within(ln(P2) - lP, steep);
        const Real sM = within(lM - ln(M2), steep);
        const Real r = (P1 - M1)/(P1 + M1), r2 = r*r;
        const Real slope = (1 - r2*r2)*(sa[l]*sP + sb[l]*sM);
        const Real curve = (sP - sM)*half[l];

        // f at the plane on both sides
        const Real e0 = lP - slope*a[l] + ca[l]*within(slope - sP, most);
        const Real e1 = lM + slope*b[l] + cb[l]*within(sM - slope, most);
        const Real s = within(warm[l]*curve, Real(0.25));
        const Real jump = (1 + s)*(exp(e0) - exp(e1));

        // Not more than half of the flux of the second and third node
        const Real u2 = limP2[l]*P2, u3 = limP3[l]*(P3 > 0 ? P3 : Real(0));
        const Real d2 = -limM2[l]*M2, d3 = -limM3[l]*(M3 > 0 ? M3 : Real(0));
        const Real u = u2 < u3 ? u2 : u3, d = d2 > d3 ? d2 : d3;
        const Real below = jump < u ? jump : u;
        J[2*l] = jump;
        J[2*l + 1] = below > d ? below : d;
    }

    // Preserve the direction and the bound on both parts of the same
    // jump. All transport, wall and audit paths use these values.
    forAll(grazingLine_, i)
    {
        Real& transfer = J[2*n + i];
        transfer = 0;
        const label j = 2*grazingLine_[i];
        const Real c = grazingCap_[i];
        const Real first = f[grazingNode_[i]];
        const Real limit = c*(first > 0 ? first : Real(0));
        if ((c > 0 && J[j] > limit) || (c < 0 && J[j] < limit))
        {
            const Real lost = totalWeight_[i]*(J[j] - limit);
            J[j] = limit;
            J[j + 1] = within(J[j + 1], std::abs(limit));
            // The higher-order weights sum to zero. Use the same contrast
            // r^4 as the common-slope reconstruction: transfer the missing
            // leading flux for a one-sided jump, suppress it for a smooth
            // profile, and respect the budget of the adjacent node.
            const label k = nextNode_[i];
            if (k >= 0 && c*lost > 0)
            {
                const label l = grazingLine_[i];
                const Real other = f[c > 0 ? m1[l] : p1[l]];
                const Real u = first > 0 ? first : Real(0);
                const Real v = other > 0 ? other : Real(0);
                const Real contrast = u > v ? (u - v)/(u + v) : Real(0);
                const Real r2 = contrast*contrast;
                const Real room = nextCap_[i]*f[k] - std::abs(nextWeight_[i]*J[j + 1]);
                if (room > 0) transfer = within(r2*r2*lost, room);
            }
        }
    }
}


template<class Real>
void Foam::VelocityJumps<Real>::addToBin
(
    const label b,
    const label k0,
    const Real* __restrict__ J,
    const vector& S,
    Real* __restrict__ r,
    Real* __restrict__ s
) const
{
    for (const family& f : families_)
    {
        const Real q = S & f.along;
        if (mag(q) < 1e-9*mag(S)) continue;

        const label begin = f.binStart[b], end = f.binStart[b + 1];
        const label* __restrict__ node = f.node.cdata();
        const label* __restrict__ jump = f.jump.cdata();
        const Real* __restrict__ side = f.side.cdata();
        const Real* __restrict__ W = f.W.cdata();

        for (label m = begin; m < end; ++m)
        {
            const Real v = J[jump[m]];
            const Real x = q*W[m]*(side[m]*v > 0 ? v : Real(0));
            r[node[m] - k0] += x;
            if (s) s[node[m] - k0] -= x;
        }
    }
}


template<class Real>
void Foam::VelocityJumps<Real>::add
(
    const Real* J,
    const vector& S,
    scalar* g
) const
{
    for (const family& f : families_)
    {
        const scalar q = S & f.along;
        forAll(f.node, m)
        {
            const Real v = J[f.jump[m]];
            if (f.side[m]*v > 0) g[f.node[m]] += q*f.W[m]*v;
        }
    }
}


template<class Real>
Foam::scalar Foam::VelocityJumps<Real>::sum
(
    const Real* J,
    const vector& S
) const
{
    scalar all = 0;
    for (const family& f : families_)
    {
        const scalar q = S & f.along;
        forAll(f.node, m)
        {
            const Real v = J[f.jump[m]];
            if (f.side[m]*v > 0) all += q*f.W[m]*v;
        }
    }
    return all;
}


// ************************************************************************* //
