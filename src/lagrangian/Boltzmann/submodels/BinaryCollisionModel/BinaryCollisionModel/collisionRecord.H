/*---------------------------------------------------------------------------*\
  boltzmannFoam: deterministic Boltzmann solver for OpenFOAM
-------------------------------------------------------------------------------
License
    This file is part of boltzmannFoam, which is free software: you can
    redistribute it and/or modify it under the terms of the GNU General Public
    License as published by the Free Software Foundation, either version 3 of
    the License, or (at your option) any later version. It comes without any
    warranty; see <http://www.gnu.org/licenses/>.

Class
    Foam::collisionRecord

Description
    What a collision model keeps of the last evaluation of a cell, so that the
    collision term can follow f until the next one.
\*---------------------------------------------------------------------------*/

#ifndef collisionRecord_H
#define collisionRecord_H

#include "VelocityGrid.H"
#include "List.H"

namespace Foam
{

struct collisionRecord
{
    //- False before the first evaluation
    bool made;

    //- cellModes() of the evaluation, and how far its result was from the
    //  properties of the exact operator
    label modes;
    scalar noise;

    //- Number of times that the way of the evaluation has changed
    label switches;

    //- Change of nu that restored the collision invariants:
    //  L.psi M/(f + M), M the Maxwellian of the state S
    scalar L[5];
    gasState S;

    //- Moments of nu f, the molecules that the loss removes, without the
    //  collisions inside a beam
    gasMoments lost;

    //- Gas of the beam and its heat flux
    gasState beam;
    vector qBeam;

    //- Difference between the full collision term and a relaxation model at all
    //  nodes, if the model needs it
    #ifdef BOLTZMANN_DP
    List<double> defect;
    #else
    List<float> defect;
    #endif

    collisionRecord()
    :
        made(false), modes(0), noise(0), switches(0), L{0, 0, 0, 0, 0},
        qBeam(Zero)
    {
        S.rho = S.theta = 0;
        S.U = Zero;
        lost.s = beam = S;
        lost.P = Zero;
        lost.q = Zero;
    }
};

} // End namespace Foam

#endif

// ************************************************************************* //
