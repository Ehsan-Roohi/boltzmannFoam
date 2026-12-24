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

Class
    Foam::boltzmannCloud

Description
    Cloud class of the deterministic Boltzmann solver. It is compiled once in
    the library, with the optimisation flags of its Make/options.

SourceFiles
    ../../../parcels/derived/boltzmannParcel/defineBoltzmannParcel.C

\*---------------------------------------------------------------------------*/

#ifndef boltzmannCloud_H
#define boltzmannCloud_H

#include "BoltzmannCloud.H"
#include "boltzmannParcel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    typedef BoltzmannCloud<boltzmannParcel> boltzmannCloud;

    extern template class BoltzmannCloud<boltzmannParcel>;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
