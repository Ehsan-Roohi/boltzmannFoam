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
    Foam::EllipsoidalBGK

Description
    Ellipsoidal statistical BGK model of Holway, a relaxation model with the
    Prandtl number of a monatomic gas and an H-theorem: relaxation to the
    Gaussian

        G = nu rho exp(-C.A^-1.C/2)/sqrt(det(2 pi A)),

        A = theta I/Pr + (1 - 1/Pr) P/rho,   nu = Pr p/mu(T),   Pr = 2/3,

    with the pressure tensor P of f.

    \verbatim
    EllipsoidalBGKCoeffs
    {
        Tref        273;
    }
    \endverbatim
\*---------------------------------------------------------------------------*/

#ifndef EllipsoidalBGK_H
#define EllipsoidalBGK_H

#include "BinaryCollisionModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
/*---------------------------------------------------------------------------*\
                       Class EllipsoidalBGK Declaration
\*---------------------------------------------------------------------------*/

template<class CloudType>
class EllipsoidalBGK
:
    public BinaryCollisionModel<CloudType>
{

public:

    //- Runtime type information
    TypeName("EllipsoidalBGK");


    // Constructors

        //- Construct from dictionary
        EllipsoidalBGK
        (
            const dictionary& dict,
            CloudType& cloud
        );


    //- Destructor
    virtual ~EllipsoidalBGK() = default;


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

        //- Flag to indicate whether model activates collision model
        virtual bool active() const
        {
            return true;
        }

        virtual scalar heatRate() const
        {
            return 2.0/3.0;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "EllipsoidalBGK.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
