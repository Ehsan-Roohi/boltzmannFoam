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
    Names of the weights that restore the collision invariants
\*---------------------------------------------------------------------------*/

#include "VelocityGrid.H"
#include "Enum.H"

namespace Foam
{
    enum class collisionProjection { none, uniform, maxwellian, weighted };
    extern const Enum<collisionProjection> collisionProjectionNames;
}

const Foam::Enum<Foam::collisionProjection> Foam::collisionProjectionNames
({
    { collisionProjection::none, "none" },
    { collisionProjection::uniform, "uniform" },
    { collisionProjection::maxwellian, "maxwellian" },
    { collisionProjection::weighted, "weighted" },
});


// ************************************************************************* //
