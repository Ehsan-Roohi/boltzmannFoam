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
    Foam::VariableHardSphere

Description
    Full Boltzmann collision integral for variable hard spheres, the molecules of
    most DSMC programs, evaluated with the fast spectral method like that for
    HardSphere, from which it takes everything else.

    The cross-section falls with the relative speed g,
        sigma_T = pi d^2 (4 R Tref/g^2)^(omega - 1/2)/Gamma(5/2 - omega),
    and the scattering is even in all directions. The viscosity then goes with
    T^omega. omega and the diameter d at the temperature Tref are those of
    moleculeProperties, as in dsmcFoam. omega = 0.5 is HardSphere.

    \verbatim
    VariableHardSphereCoeffs            // optional; and the entries of HardSphere
    {
        Tref        273;
        kernelTerms 1;
    }
    \endverbatim

    The spectral method needs a kernel that is a product of functions of the two
    parts of the velocity change. With one term the frequency of the collisions
    is exact for every g, and the scattering deviates a little from an even one,
    with (sin theta)^(1/2 - omega). Stress, heat flux and fourth moment of the
    scattered molecules are then set to those of even scattering (exactMoments),
    so that the difference is in other moments only. With kernelTerms 5 the kernel is
    that of even scattering within 1 to 2 % and a gain costs five times as much.

SourceFiles
    VariableHardSphere.H
\*---------------------------------------------------------------------------*/

#ifndef VariableHardSphere_H
#define VariableHardSphere_H

#include "HardSphere.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
/*---------------------------------------------------------------------------*\
                     Class VariableHardSphere Declaration
\*---------------------------------------------------------------------------*/

template<class CloudType>
class VariableHardSphere
:
    public HardSphere<CloudType>
{
public:

    //- Runtime type information
    TypeName("VariableHardSphere");


    // Constructors

        //- Construct from dictionary
        VariableHardSphere
        (
            const dictionary& dict,
            CloudType& cloud
        )
        :
            HardSphere<CloudType>(dict, cloud, typeName)
        {}


    //- Destructor
    virtual ~VariableHardSphere() = default;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
