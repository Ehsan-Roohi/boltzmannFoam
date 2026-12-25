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
    Foam::BGK

Description
    Relaxation to the local Maxwellian M (Bhatnagar, Gross and Krook),

        G = nu M,   nu = p/mu(T).

    The Prandtl number is 1. The viscosity follows from mass, diameter and
    viscosity index omega of the molecule at Tref, as for a DSMC gas.

    \verbatim
    BGKCoeffs
    {
        Tref        273;
    }
    \endverbatim
\*---------------------------------------------------------------------------*/

#ifndef BGK_H
#define BGK_H

#include "BinaryCollisionModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
/*---------------------------------------------------------------------------*\
                            Class BGK Declaration
\*---------------------------------------------------------------------------*/

template<class CloudType>
class BGK
:
    public BinaryCollisionModel<CloudType>
{

public:

    //- Runtime type information
    TypeName("BGK");


    // Constructors

        //- Construct from dictionary
        BGK
        (
            const dictionary& dict,
            CloudType& cloud
        );


    //- Destructor
    virtual ~BGK() = default;


    // Member Functions

        //- Gain and loss frequency of one cell
        virtual void gainLoss
        (
            const typename CloudType::real* f,
            const gasState& s,
            typename CloudType::real* G,
            typename CloudType::real* nu
        ) const;

        virtual bool pointwise() const
        {
            return this->weighted();
        }

        virtual void describe
        (
            const typename CloudType::real* f,
            const gasState& s,
            cellTerm& t
        ) const;

        virtual void gainAt
        (
            const cellTerm& t,
            const typename CloudType::real* g,
            const label k0,
            const label n,
            typename CloudType::real* G
        ) const;

        //- Gain for given moments
        virtual void gain
        (
            const gasState& s,
            const vector& q,
            typename CloudType::real* G
        ) const;

        //- Flag to indicate whether model activates collision model
        virtual bool active() const
        {
            return true;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "BGK.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
