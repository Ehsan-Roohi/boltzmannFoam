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
    Foam::BoltzmannBaseCloud

Description
    Virtual abstract base class for templated BoltzmannCloud

SourceFiles
    BoltzmannBaseCloud.C

\*---------------------------------------------------------------------------*/

#ifndef BoltzmannBaseCloud_H
#define BoltzmannBaseCloud_H

#include "volFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                     Class BoltzmannBaseCloud Declaration
\*---------------------------------------------------------------------------*/

class BoltzmannBaseCloud
{
public:

    //- Runtime type information
    TypeName("BoltzmannBaseCloud");


    // Constructors

        //- Null constructor
        BoltzmannBaseCloud() = default;

    //- Destructor
    virtual ~BoltzmannBaseCloud() = default;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
