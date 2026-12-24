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
    Foam::NoInflow

Description
    No molecules enter through patches of type patch: they are open to vacuum.
    A closed case, with walls and periodic boundaries only, uses it as well.
\*---------------------------------------------------------------------------*/

#ifndef NoInflow_H
#define NoInflow_H

#include "InflowBoundaryModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
/*---------------------------------------------------------------------------*\
                          Class NoInflow Declaration
\*---------------------------------------------------------------------------*/

template<class CloudType>
class NoInflow
:
    public InflowBoundaryModel<CloudType>
{

public:

    //- Runtime type information
    TypeName("NoInflow");


    // Constructors

        //- Construct from dictionary
        NoInflow
        (
            const dictionary& dict,
            CloudType& cloud
        );


    //- Destructor
    virtual ~NoInflow() = default;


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
    #include "NoInflow.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
