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
    Foam::VariableSoftSphere

Description
    Single-species elastic VSS. The total cross section is the same as
    VariableHardSphere. Given a uniform variate u in [0,1], the cosine of
    the deflection angle is 2 u^(1/alpha) - 1. The angular density is
    therefore alpha ((1 + cos chi)/2)^(alpha-1) relative to uniform
    scattering. The gain uses the corresponding separable Carleman kernel.
    The second angular moment sets the exact stress and heat-flux targets.

    VariableSoftSphereCoeffs
    {
        Tref              273.15;
        scatteringAlpha   1.4;
        kernelTerms       12;
    }
    At alpha=1 the default is the original one-term VHS implementation.
SourceFiles
    VariableSoftSphere.H
\*---------------------------------------------------------------------------*/

#ifndef VariableSoftSphere_H
#define VariableSoftSphere_H

#include "HardSphere.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
/*---------------------------------------------------------------------------*\
                     Class VariableSoftSphere Declaration
\*---------------------------------------------------------------------------*/

template<class CloudType>
class VariableSoftSphere
:
    public HardSphere<CloudType>
{
public:

    //- Runtime type information
    TypeName("VariableSoftSphere");


    // Constructors

        //- Construct from dictionary
        VariableSoftSphere
        (
            const dictionary& dict,
            CloudType& cloud
        )
        :
            HardSphere<CloudType>(dict, cloud, typeName)
        {}


    //- Destructor
    virtual ~VariableSoftSphere() = default;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
