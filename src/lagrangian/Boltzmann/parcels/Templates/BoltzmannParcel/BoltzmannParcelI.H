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

Description
    Inline functions of BoltzmannParcel

\*---------------------------------------------------------------------------*/

#include "constants.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class Real>
inline Foam::BoltzmannParcel<Real>::constantProperties::constantProperties()
:
    mass_(0),
    d_(0),
    internalDegreesOfFreedom_(0),
    omega_(0.5)
{}


template<class Real>
inline Foam::BoltzmannParcel<Real>::constantProperties::constantProperties
(
    const dictionary& dict
)
:
    mass_(dict.get<scalar>("mass")),
    d_(dict.get<scalar>("diameter")),
    internalDegreesOfFreedom_
    (
        dict.getOrDefault<label>("internalDegreesOfFreedom", 0)
    ),
    omega_(dict.get<scalar>("omega"))
{
    if (internalDegreesOfFreedom_ != 0)
    {
        FatalIOErrorInFunction(dict)
            << "internal energy is not modelled: set internalDegreesOfFreedom 0"
            << exit(FatalIOError);
    }
}


template<class Real>
inline Foam::BoltzmannParcel<Real>::BoltzmannParcel
(
    const vector& U,
    const scalar weight,
    const label typeId
)
:
    U_(U),
    weight_(weight),
    typeId_(typeId)
{}


// * * * * * * * * * * constantProperties Member Functions * * * * * * * * * //

template<class Real>
inline Foam::scalar
Foam::BoltzmannParcel<Real>::constantProperties::mass() const
{
    return mass_;
}


template<class Real>
inline Foam::scalar
Foam::BoltzmannParcel<Real>::constantProperties::d() const
{
    return d_;
}


template<class Real>
inline Foam::scalar
Foam::BoltzmannParcel<Real>::constantProperties::sigmaT() const
{
    return constant::mathematical::pi*d_*d_;
}


template<class Real>
inline Foam::direction
Foam::BoltzmannParcel<Real>::constantProperties::internalDegreesOfFreedom() const
{
    return internalDegreesOfFreedom_;
}


template<class Real>
inline Foam::scalar
Foam::BoltzmannParcel<Real>::constantProperties::omega() const
{
    return omega_;
}


template<class Real>
inline Foam::scalar
Foam::BoltzmannParcel<Real>::constantProperties::R() const
{
    return constant::physicoChemical::k.value()/mass_;
}


template<class Real>
inline Foam::scalar
Foam::BoltzmannParcel<Real>::constantProperties::muRef(const scalar Tref) const
{
    const scalar pi = constant::mathematical::pi;
    const scalar k = constant::physicoChemical::k.value();

    return
        15*Foam::sqrt(pi*mass_*k*Tref)
       /(2*pi*d_*d_*(5 - 2*omega_)*(7 - 2*omega_))
       *(1 + 0.016034*sqr((omega_ - 1)/0.5));
}


// * * * * * * * * * * BoltzmannParcel Member Functions  * * * * * * * * * * //

template<class Real>
inline Foam::label Foam::BoltzmannParcel<Real>::typeId() const
{
    return typeId_;
}


template<class Real>
inline const Foam::vector& Foam::BoltzmannParcel<Real>::U() const
{
    return U_;
}


template<class Real>
inline Foam::scalar Foam::BoltzmannParcel<Real>::weight() const
{
    return weight_;
}


// ************************************************************************* //
