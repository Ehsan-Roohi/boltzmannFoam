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
    Run-time selection of the inflow boundary models for boltzmannParcel

\*---------------------------------------------------------------------------*/

#include "boltzmannParcel.H"
#include "BoltzmannCloud.H"
#include "FreeStream.H"
#include "NoInflow.H"
#include "SubsonicPressure.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    typedef BoltzmannCloud<boltzmannParcel> CloudType;

    makeInflowBoundaryModel(CloudType);

    // Add instances of inflow boundary model to the table
    makeInflowBoundaryModelType(FreeStream, CloudType);
    makeInflowBoundaryModelType(NoInflow, CloudType);
    makeInflowBoundaryModelType(SubsonicPressure, CloudType);
}


// ************************************************************************* //
