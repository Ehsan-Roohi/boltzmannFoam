/*---------------------------------------------------------------------------*\
  boltzmannFoam: deterministic Boltzmann solver for OpenFOAM
-------------------------------------------------------------------------------
    Class structure after the DSMC library of OpenFOAM,
    Copyright (C) 2011-2017 OpenFOAM Foundation
-------------------------------------------------------------------------------
License
    This file is part of boltzmannFoam, which is free software: you can
    redistribute it and/or modify it under the terms of the GNU General Public
    License as published by the Free Software Foundation, either version 3 of
    the License, or (at your option) any later version. It comes without any
    warranty; see <http://www.gnu.org/licenses/>.

Description
    Instantiation of the cloud for boltzmannParcel, and names of the solution
    options.
\*---------------------------------------------------------------------------*/

#include "boltzmannParcel.H"
#include "BoltzmannCloud.H"

const Foam::Enum<Foam::transportScheme> Foam::transportSchemeNames
({
    { transportScheme::upwind, "upwind" },
    { transportScheme::linearUpwind, "linearUpwind" },
    { transportScheme::vanLeer, "vanLeer" },
    { transportScheme::vanAlbada, "vanAlbada" },
    { transportScheme::limitedLinear, "limitedLinear" },
});


const Foam::Enum<Foam::steadyAcceleration> Foam::steadyAccelerationNames
({
    { steadyAcceleration::none, "none" },
    { steadyAcceleration::kinetic, "kinetic" },
    { steadyAcceleration::macroscopic, "macroscopic" },
});


namespace Foam
{
    template class BoltzmannCloud<boltzmannParcel>;
}


// ************************************************************************* //
