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
    Foam::Shakhov

Description
    Shakhov model, a relaxation model with the Prandtl number of a monatomic
    gas,

        G = nu M [1 + (1 - Pr) (q.C)/(5 p theta) (|C|^2/theta - 5)],

        nu = p/mu(T),  Pr = 2/3.

    It is also the surrogate of the full collision integral in steady runs, see
    BoltzmannCloud.

    G is negative for some molecules where the heat flux is large, and set to
    zero there. What is left carries less heat than the model wants, 88 % of it
    at |q| = p sqrt(theta), 74 % at twice that, and has a stress. With

        keepFluxes  yes;

    other values of rho, U, theta and q are put into the formula, and a term
    b [(C.e)^2 - |C|^2/3]/theta into the bracket, e the direction of q, so that
    the gain without its negative part has the density, the momentum, the
    energy, the heat flux and the stress of the model. They come from a table.
    This is possible up to |q| = 3.4 p sqrt(theta).

    \verbatim
    ShakhovCoeffs
    {
        Tref        273;
        Pr          0.6666667;      // default 2/3
        keepFluxes  no;             // default no
    }
    \endverbatim
\*---------------------------------------------------------------------------*/

#ifndef Shakhov_H
#define Shakhov_H

#include "BinaryCollisionModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
/*---------------------------------------------------------------------------*\
                          Class Shakhov Declaration
\*---------------------------------------------------------------------------*/

template<class CloudType>
class Shakhov
:
    public BinaryCollisionModel<CloudType>
{
    // Private data

        const scalar Pr_;

        const bool keepFluxes_;


    // Private Member Functions

        //- Choose the parameters of the gain so that it has the moments of the
        //  model after its negative part has been cut off
        void keepFluxes(const gasState& s, cellTerm& t) const;



public:

    //- Runtime type information
    TypeName("Shakhov");


    // Constructors

        //- Construct from dictionary
        Shakhov
        (
            const dictionary& dict,
            CloudType& cloud
        );


    //- Destructor
    virtual ~Shakhov() = default;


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

        virtual scalar heatRate() const
        {
            return Pr_;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "Shakhov.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
