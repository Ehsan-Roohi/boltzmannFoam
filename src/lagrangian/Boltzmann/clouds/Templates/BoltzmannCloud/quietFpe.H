/*---------------------------------------------------------------------------*\
  boltzmannFoam: deterministic Boltzmann solver for OpenFOAM
-------------------------------------------------------------------------------
License
    This file is part of boltzmannFoam, which is free software: you can
    redistribute it and/or modify it under the terms of the GNU General Public
    License as published by the Free Software Foundation, either version 3 of
    the License, or (at your option) any later version. It comes without any
    warranty; see <http://www.gnu.org/licenses/>.

Class
    Foam::quietFpe

Description
    Holds the floating point traps of OpenFOAM (FOAM_SIGFPE) for the life of
    the object.

    The kernels run over many velocities at once. Lanes that a condition
    switches off may hold any bit pattern, also a signalling NaN, and an
    operation on them raises an exception although their result is thrown away.
    A true error is not lost: it ends up in f, and the density and temperature
    of every cell are checked after each step.

\*---------------------------------------------------------------------------*/

#ifndef quietFpe_H
#define quietFpe_H

#include <cfenv>

namespace Foam
{

class quietFpe
{
    std::fenv_t env_;

public:

    quietFpe() { std::feholdexcept(&env_); }
    ~quietFpe() { std::fesetenv(&env_); }

    quietFpe(const quietFpe&) = delete;
    void operator=(const quietFpe&) = delete;
};

}

#endif
