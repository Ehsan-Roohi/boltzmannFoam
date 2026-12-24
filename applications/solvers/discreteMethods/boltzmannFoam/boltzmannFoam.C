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

Application
    boltzmannFoam

Description
    Deterministic Boltzmann solver for steady and time-accurate flows of a
    monatomic gas in three-dimensional geometries.

    The deterministic counterpart of dsmcFoam: the same patch types, boundary
    fields and properties dictionary, a finite-volume solution of the Boltzmann
    equation instead of simulated molecules. The collision model is selected in
    constant/boltzmannProperties: the full integral for hard spheres by the fast
    spectral method (HardSphere) or as a discrete-velocity model in Carleman form
    (CarlemanHardSphere), Shakhov, EllipsoidalBGK, BGK or NoBinaryCollision.

    In a steady run the time index counts iterations; the run stops when the
    largest change in an iteration falls below solution/tolerance. That change
    is not an error estimate: check it with a tighter tolerance.
\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "boltzmannCloud.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Deterministic Boltzmann solver"
        " for steady and time-accurate flows of a monatomic gas."
    );

    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createMesh.H"

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    Info<< nl << "Constructing boltzmannCloud " << endl;

    boltzmannCloud boltzmann("boltzmann", mesh);

    Info<< "\nStarting time loop\n" << endl;

    while (runTime.loop())
    {
        Info<< "Time = " << runTime.timeName() << nl << endl;

        boltzmann.evolve();

        boltzmann.info();

        if (boltzmann.converged())
        {
            Info<< nl << "Converged" << endl;
            runTime.writeAndEnd();
            boltzmann.writeResults();
        }
        else
        {
            runTime.write();
            if (runTime.writeTime()) boltzmann.writeResults();
        }

        Info<< nl;
        runTime.printExecutionTime(Info);
    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
