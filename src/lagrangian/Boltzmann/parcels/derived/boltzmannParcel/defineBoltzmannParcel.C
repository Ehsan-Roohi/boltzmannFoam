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
    { transportScheme::eno2, "eno2" },
    { transportScheme::minmod, "minmod" },
    { transportScheme::superbee, "superbee" },
    { transportScheme::MC, "MC" },
    { transportScheme::THINCBVD, "THINCBVD" },
    { transportScheme::CWENO3, "CWENO3" },
    { transportScheme::CWENO5, "CWENO5" },
    { transportScheme::WENO3JS, "WENO3JS" },
    { transportScheme::WENO3Z, "WENO3Z" },
    { transportScheme::WENO5JS, "WENO5JS" },
    { transportScheme::WENO5Z, "WENO5Z" },
    { transportScheme::WENO7JS, "WENO7JS" },
    { transportScheme::TENO3, "TENO3" },
    { transportScheme::TENO5, "TENO5" },
    { transportScheme::TENO6, "TENO6" },
    { transportScheme::TENO7, "TENO7" },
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
