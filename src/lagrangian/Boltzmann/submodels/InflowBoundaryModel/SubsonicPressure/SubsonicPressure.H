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
    Foam::SubsonicPressure

Description
    Openings with a given pressure, for flows driven by a pressure difference:
    the subsonic boundary conditions of dsmcFoam+ (C. White et al., Comput.
    Phys. Commun. 224, 22-43, 2018).

    The molecules that enter come from a Maxwellian. Its state follows in every
    step from the given values and from the gas in the cell behind the face:

      - pressure and temperature given (gas that is let in): density p/(R T),
        velocity of the gas in the cell
      - pressure alone (gas that leaves), from the characteristics of the Euler
        equations, W. W. Liou and Y. C. Fang, CMES 1, 119-128, 2000:

            rho = rho_c + (p - p_c)/a^2,   U = U_c + n (p_c - p)/(rho_c a),
            R T = p/rho,                   a^2 = 5/3 R T_c

        with n the outward normal.

    Every patch of type patch needs an entry.

    \verbatim
    InflowBoundaryModel     SubsonicPressure;

    SubsonicPressureCoeffs
    {
        inlet
        {
            pressure        3e5;        // [Pa]
            temperature     300;        // [K]
        }
        outlet
        {
            pressure        1e5;
        }
    }
    \endverbatim
SourceFiles
    SubsonicPressure.C

\*---------------------------------------------------------------------------*/

#ifndef SubsonicPressure_H
#define SubsonicPressure_H

#include "InflowBoundaryModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
/*---------------------------------------------------------------------------*\
                      Class SubsonicPressure Declaration
\*---------------------------------------------------------------------------*/

template<class CloudType>
class SubsonicPressure
:
    public InflowBoundaryModel<CloudType>
{
    // Private data

        //- Pressure on each patch
        scalarField p_;

        //- R T on each patch; negative where it follows from the gas
        scalarField theta_;


public:

    //- Runtime type information
    TypeName("SubsonicPressure");


    // Constructors

        //- Construct from dictionary
        SubsonicPressure
        (
            const dictionary& dict,
            CloudType& cloud
        );


    //- Destructor
    virtual ~SubsonicPressure() = default;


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
    #include "SubsonicPressure.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
