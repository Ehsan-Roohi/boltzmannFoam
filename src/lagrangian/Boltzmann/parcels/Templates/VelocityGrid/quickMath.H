/*---------------------------------------------------------------------------*\
  boltzmannFoam: deterministic Boltzmann solver for OpenFOAM
-------------------------------------------------------------------------------
License
    This file is part of boltzmannFoam, which is free software: you can
    redistribute it and/or modify it under the terms of the GNU General Public
    License as published by the Free Software Foundation, either version 3 of
    the License, or (at your option) any later version. It comes without any
    warranty; see <http://www.gnu.org/licenses/>.

Description
    Logarithm and exponential in single precision that a compiler can turn into
    vector instructions without -ffast-math. Relative error of exp and error of
    ln about 2e-7. No care for zero, negative or infinite arguments.
\*---------------------------------------------------------------------------*/

#ifndef quickMath_H
#define quickMath_H

#include <cmath>
#include <cstdint>
#include <cstring>

namespace Foam
{
namespace quickMath
{
    //- x > 0 and normal
    inline float ln(const float x)
    {
        // x = m 2^e with m in [2/3, 4/3)
        std::int32_t i;
        std::memcpy(&i, &x, sizeof(i));
        const std::int32_t e =
            std::int32_t(std::uint32_t(i - 0x3f2aaaab) & 0xff800000u);
        const std::int32_t j = i - e;
        float m;
        std::memcpy(&m, &j, sizeof(m));

        // Series of the inverse hyperbolic tangent
        const float z = (m - 1)/(m + 1), s = z*z;
        const float t =
            2*z*(1 + s*(0.333333333f + s*(0.2f + s*(0.142857143f + s*0.111111111f))));
        return float(e)*(0.693147181f/8388608.0f) + t;
    }

    //- |x| < 80
    inline float exp(const float x)
    {
        const float n = std::floor(x*1.442695041f + 0.5f);
        const float r = (x - n*0.693145752f) - n*1.42860677e-6f;
        const float p =
            1 + r*(1 + r*(0.5f + r*(0.166666667f + r*(0.0416666667f
          + r*(0.00833333333f + r*(0.00138888889f + r*0.000198412698f))))));
        const std::int32_t b = (std::int32_t(n) + 127)*8388608;
        float two;
        std::memcpy(&two, &b, sizeof(two));
        return two*p;
    }

    inline double ln(const double x) { return std::log(x); }
    inline double exp(const double x) { return std::exp(x); }
}
}

#endif

// ************************************************************************* //
