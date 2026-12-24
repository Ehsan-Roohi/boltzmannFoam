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
    Foam::MaxwellianThermal

Description
    Diffuse reflection with full accommodation: molecules leave with the
    Maxwellian of the wall temperature and velocity, as the velocity grid of the
    case defines it. Its amplitude follows from zero net mass flux on the same
    nodes and weights, so the wall is tight to rounding error. Nodes that move
    along the wall carry no flux and keep their value.

    On a ball grid of spacing h the discrete one-sided flux of the wall
    Maxwellian exceeds the exact one by the factor 1 + h^2/(24 R Tw) for a wall
    normal to an axis, half a spacing away from the nodes. On a lattice with a
    node at zero it falls short by h^2/(12 R Tw). The same holds for the
    molecules that arrive, with their own temperature.
\*---------------------------------------------------------------------------*/

#ifndef MaxwellianThermal_H
#define MaxwellianThermal_H

#include "WallInteractionModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
/*---------------------------------------------------------------------------*\
                     Class MaxwellianThermal Declaration
\*---------------------------------------------------------------------------*/

template<class CloudType>
class MaxwellianThermal
:
    public WallInteractionModel<CloudType>
{
    // Private data

        //- Maxwellian of the wall
        mutable List<typename CloudType::real> M_;


public:

    //- Runtime type information
    TypeName("MaxwellianThermal");


    // Constructors

        //- Construct from dictionary
        MaxwellianThermal
        (
            const dictionary& dict,
            CloudType& cloud
        );


    //- Destructor
    virtual ~MaxwellianThermal() = default;


    // Member Functions

        //- Set the distribution of the molecules that leave a wall face
        virtual void correct
        (
            const label patchi,
            const label facei,
            typename CloudType::real* f
        ) const;

        //- Share of the molecules that is reflected diffusely
        virtual scalar diffuseFraction() const
        {
            return 1;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "MaxwellianThermal.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
