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
    Foam::SpecularReflection

Description
    Specular reflection, for walls and symmetry planes in any direction.

    For a face normal to x, y or z about which the velocity grid is symmetric the
    nodes map onto each other and the reflection is exact. In other directions
    the reflected velocities lie between the nodes. There the method of
    boltzmannFoam HS 0.7 is used, mirror.hpp: f over a Maxwellian of the free
    stream temperature is interpolated at the mirror image of every node that
    leaves the wall, and an exponential factor linear in energy and tangential
    velocity then restores the fluxes of mass, energy and tangential momentum.
    Fluxes and equilibrium are exact, the shape of f is approximate; look at the
    spacing and the extent of the velocity grid if the temperature of the gas is
    far from that of the free stream.

SourceFiles
    SpecularReflection.C
    mirror.hpp
\*---------------------------------------------------------------------------*/

#ifndef SpecularReflection_H
#define SpecularReflection_H

#include "WallInteractionModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
/*---------------------------------------------------------------------------*\
                     Class SpecularReflection Declaration
\*---------------------------------------------------------------------------*/

template<class CloudType>
class SpecularReflection
:
    public WallInteractionModel<CloudType>
{

public:

    //- Runtime type information
    TypeName("SpecularReflection");


    // Constructors

        //- Construct from dictionary
        SpecularReflection
        (
            const dictionary& dict,
            CloudType& cloud
        );


    //- Destructor
    virtual ~SpecularReflection() = default;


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
            return 0;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "SpecularReflection.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
