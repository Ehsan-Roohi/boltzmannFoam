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
    Foam::FreeStream

Description
    Molecules of an equilibrium gas enter through all patches of type patch,
    independently of what leaves: inlet, outlet and open sides of an external
    flow. Number density from the dictionary; temperature and velocity
    face-by-face from the boundaryT and boundaryU fields of the cloud. A field
    boundaryRhoN in the start directory, if there is one, gives the number
    density face-by-face as well.

    \verbatim
    FreeStreamCoeffs
    {
        numberDensities
        {
            Ar      1e20;
        }
    }
    \endverbatim
\*---------------------------------------------------------------------------*/

#ifndef FreeStream_H
#define FreeStream_H

#include "InflowBoundaryModel.H"
#include "volFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
/*---------------------------------------------------------------------------*\
                         Class FreeStream Declaration
\*---------------------------------------------------------------------------*/

template<class CloudType>
class FreeStream
:
    public InflowBoundaryModel<CloudType>
{
    // Private data

        //- Number density where there is no field of it
        scalar numberDensity_;

        autoPtr<volScalarField> boundaryRhoN_;



public:

    //- Runtime type information
    TypeName("FreeStream");


    // Constructors

        //- Construct from dictionary
        FreeStream
        (
            const dictionary& dict,
            CloudType& cloud
        );


    //- Destructor
    virtual ~FreeStream() = default;


    // Member Functions

        //- Introduce molecules
        virtual void inflow();

        //- State of the inflow on a face
        virtual gasState state(const label patchi, const label facei) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "FreeStream.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
