// SPDX-License-Identifier: GPL-3.0-or-later
#ifndef boltzmannPositiveMoments_H
#define boltzmannPositiveMoments_H

#include <algorithm>
#include <cmath>
#include <limits>

namespace Foam
{
namespace positiveMoments
{
// Verify the *stored* candidate before changing the old distribution. Velocities
// are centred and scaled at the requested state. Odd components on a folded
// axis cancel by symmetry but the target must have zero velocity on that axis.
template<class Grid, class Real, class State>
bool valid(const Grid& grid, const Real* f, const State& target)
{
    const double rho = target.rho, theta = target.theta;
    if (!(rho > 0 && theta > 0 && std::isfinite(rho) && std::isfinite(theta)))
        return false;
    const double scale = 1/std::sqrt(theta);
    const double tol = std::max(1.1e-10, 100.*std::numeric_limits<Real>::epsilon());
    for (int i = 0; i < 3; ++i)
    {
        if (!std::isfinite(target.U[i])) return false;
        if (grid.even(i) && std::abs(target.U[i]*scale) > tol) return false;
    }
    double m = 0, px = 0, py = 0, pz = 0, energy = 0;
    const auto& x = grid.cx();
    const auto& y = grid.cy();
    const auto& z = grid.cz();
    for (int k = 0; k < grid.size(); ++k)
    {
        const double v = f[k];
        if (!(v >= 0 && std::isfinite(v))) return false;
        const double a = (x[k]-target.U[0])*scale;
        const double b = (y[k]-target.U[1])*scale;
        const double c = (z[k]-target.U[2])*scale;
        m += v;
        px += v*a; py += v*b; pz += v*c;
        energy += v*(0.5*(a*a+b*b+c*c)-1.5);
    }
    const double w = grid.w()/rho;
    return std::abs(w*m-1) <= tol && std::abs(w*energy) <= tol
        && (grid.even(0) || std::abs(w*px) <= tol)
        && (grid.even(1) || std::abs(w*py) <= tol)
        && (grid.even(2) || std::abs(w*pz) <= tol);
}

// A failed linear solve cannot be treated as a successful correction. The
// caller retries the step from its original state when both fits fail.
template<class Grid, class Real, class State, class Fit>
bool commit(const Grid& grid, Real* dst, const Real* trial, const State& target, Fit fit)
{
    if (!fit() || !valid(grid, trial, target)) return false;
    std::copy(trial, trial+grid.size(), dst);
    return true;
}
}
}
#endif
