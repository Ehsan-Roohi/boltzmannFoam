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
    Foam::boltzmannParcel

Description
    Declaration of the Boltzmann parcel type.

    Phase-space arrays and Fourier transforms are in single precision, which
    halves the memory and more than doubles the speed; moments, conservation
    and geometry are always double. Rounding errors of the nodes of a cell are
    independent and average out in the moments. Compile with -DBOLTZMANN_DP to
    check this for a case.

\*---------------------------------------------------------------------------*/

#ifndef boltzmannParcel_H
#define boltzmannParcel_H

#include "BoltzmannParcel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
#ifdef BOLTZMANN_DP
    typedef BoltzmannParcel<double> boltzmannParcel;
#else
    typedef BoltzmannParcel<float> boltzmannParcel;
#endif
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
