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
    boltzmannInitialise

Description
    Initialise a case for boltzmannFoam by reading the initialisation dictionary
    system/boltzmannInitialiseDict, which has the entries of
    dsmcInitialiseDict:

    \verbatim
    numberDensities { Ar 1e20; }
    temperature     300;
    velocity        (1000 0 0);

    // optional: sum of Maxwellians about the velocity instead of one,
    // ( share (velocity) temperature )
    beams ( (0.5 ((400 0 0) 20)) (0.5 ((-400 0 0) 20)) );
    \endverbatim

    Writes the fields rhoN, momentum and linearKE, from which boltzmannFoam
    builds the start distribution. They can be changed with setFields or
    mapFields, or come from a dsmcFoam run.
\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "boltzmannCloud.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Initialise a case for boltzmannFoam from the"
        " system/boltzmannInitialiseDict dictionary"
    );

    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    IOdictionary boltzmannInitialiseDict
    (
        IOobject
        (
            "boltzmannInitialiseDict",
            mesh.time().system(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    Info<< "Initialising boltzmann for Time = " << runTime.timeName() << nl
        << endl;

    boltzmannCloud boltzmann("boltzmann", mesh, boltzmannInitialiseDict);

    boltzmann.info();

    if
    (
        !boltzmann.rhoN().write()
     || !boltzmann.rhoM().write()
     || !boltzmann.momentum().write()
     || !boltzmann.linearKE().write()
    )
    {
        FatalErrorInFunction
            << "Failed writing boltzmannCloud."
            << nl << exit(FatalError);
    }

    Info<< nl;
    runTime.printExecutionTime(Info);

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
