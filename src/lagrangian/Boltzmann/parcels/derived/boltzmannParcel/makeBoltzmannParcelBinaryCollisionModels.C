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
    Run-time selection of the collision models for boltzmannParcel

\*---------------------------------------------------------------------------*/

#include "boltzmannParcel.H"
#include "BoltzmannCloud.H"
#include "NoBinaryCollision.H"
#include "BGK.H"
#include "EllipsoidalBGK.H"
#include "Shakhov.H"
#include "HardSphere.H"
#include "VariableHardSphere.H"
#include "VariableSoftSphere.H"
#include "PotentialCollision.H"
#include "CarlemanHardSphere.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    typedef BoltzmannCloud<boltzmannParcel> CloudType;

    makeBinaryCollisionModel(CloudType);

    // Add instances of collision model to the table
    makeBinaryCollisionModelType(NoBinaryCollision, CloudType);
    makeBinaryCollisionModelType(BGK, CloudType);
    makeBinaryCollisionModelType(EllipsoidalBGK, CloudType);
    makeBinaryCollisionModelType(Shakhov, CloudType);
    makeBinaryCollisionModelType(HardSphere, CloudType);
    makeBinaryCollisionModelType(VariableHardSphere, CloudType);
    makeBinaryCollisionModelType(VariableSoftSphere, CloudType);
    makeBinaryCollisionModelType(GeneralizedSoftSphere, CloudType);
    makeBinaryCollisionModelType(LennardJones, CloudType);
    makeBinaryCollisionModelType(CarlemanHardSphere, CloudType);
}


// ************************************************************************* //
