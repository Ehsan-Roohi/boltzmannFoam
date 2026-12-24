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
    Foam::BoltzmannParcel

Description
    Deterministic parcel: one discrete molecular velocity.

    A DSMC parcel carries a fixed number of molecules at a random velocity.
    Here the velocity is fixed and the number changes: every cell holds the
    same set of parcels (VelocityGrid), and the distribution function of the
    cell gives the number of molecules that each of them represents,

        molecules per unit volume = weight f / mass .

    The template argument is the precision of the phase-space arrays.

SourceFiles
    BoltzmannParcelI.H

\*---------------------------------------------------------------------------*/

#ifndef BoltzmannParcel_H
#define BoltzmannParcel_H

#include "vector.H"
#include "dictionary.H"
#include "direction.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                       Class BoltzmannParcel Declaration
\*---------------------------------------------------------------------------*/

template<class Real>
class BoltzmannParcel
{
public:

    //- Precision of the phase-space arrays
    typedef Real real;


    //- Class to hold the constant properties of a molecule
    class constantProperties
    {
        // Private data

            //- Mass [kg]
            scalar mass_;

            //- Hard sphere diameter [m]
            scalar d_;

            //- Internal degrees of freedom
            direction internalDegreesOfFreedom_;

            //- Viscosity index
            scalar omega_;


    public:

        // Constructors

            //- Null constructor, allows List of constantProperties to be
            //  created before the contents is initialised
            inline constantProperties();

            //- Constructor from dictionary
            inline constantProperties(const dictionary& dict);


        // Member functions

            //- Return const access to the mass [kg]
            inline scalar mass() const;

            //- Return const access to the hard sphere diameter [m]
            inline scalar d() const;

            //- Return the reference total collision cross section
            inline scalar sigmaT() const;

            //- Return the internalDegreesOfFreedom
            inline direction internalDegreesOfFreedom() const;

            //- Return the viscosity index
            inline scalar omega() const;

            //- Specific gas constant k/m [J/(kg K)]
            inline scalar R() const;

            //- Viscosity [Pa s] at the reference temperature: Bird (1994),
            //  eq. 4.62, times the correction to the full Chapman-Enskog
            //  value, 1.016034 for hard spheres and 1 for Maxwell molecules
            inline scalar muRef(const scalar Tref) const;
    };


protected:

    // Protected member data

        // Parcel properties

            //- Velocity of the parcel [m/s]
            vector U_;

            //- Volume in velocity space that the parcel stands for
            scalar weight_;

            //- Parcel type id
            label typeId_;


public:

    //- Construct from components
    inline BoltzmannParcel
    (
        const vector& U,
        const scalar weight,
        const label typeId
    );


    // Member Functions

        //- Return type id
        inline label typeId() const;

        //- Return const access to velocity
        inline const vector& U() const;

        //- Return the velocity-space volume
        inline scalar weight() const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "BoltzmannParcelI.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
