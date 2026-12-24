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
    boltzmannFieldsCalc

Description
    Calculate intensive fields (velocity, temperature, pressure, Mach number)
    from the extensive fields of a boltzmannFoam case (number, mass, momentum and
    energy density), for the selected times.

    The boundary values on walls are those of the gas next to the wall, so UMean
    is the velocity slip on a wall at rest and translationalT minus the wall
    temperature the temperature jump. The names are those of dsmcFoam; there is
    nothing to average here.
\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "timeSelector.H"
#include "constants.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Calculate intensive fields U and T from the extensive fields of a"
        " boltzmannFoam case"
    );

    timeSelector::addOptions();

    #include "setRootCase.H"
    #include "createTime.H"
    const instantList timeDirs = timeSelector::select0(runTime, args);
    #include "createMesh.H"

    const dimensionedScalar k(constant::physicoChemical::k);

    forAll(timeDirs, timeI)
    {
        runTime.setTime(timeDirs[timeI], timeI);

        const IOobject io
        (
            "rhoN", runTime.timeName(), mesh, IOobject::MUST_READ
        );
        if (!IOobject(io).typeHeaderOk<volScalarField>(true)) continue;

        Info<< "Time = " << runTime.timeName() << endl;

        const volScalarField rhoN(io, mesh);
        const volScalarField rhoM(IOobject(io, "rhoM"), mesh);
        const volVectorField momentum(IOobject(io, "momentum"), mesh);
        const volScalarField linearKE(IOobject(io, "linearKE"), mesh);

        auto out = [&](const word& name)
        {
            return IOobject(name, runTime.timeName(), mesh);
        };

        Info<< "    Calculating UMean field." << endl;
        volVectorField UMean(out("UMean"), momentum/rhoM);

        Info<< "    Calculating translationalT field." << endl;
        volScalarField translationalT
        (
            out("translationalT"),
            2.0/(3.0*k*rhoN)*(linearKE - 0.5*rhoM*(UMean & UMean))
        );

        Info<< "    Calculating pressure field." << endl;
        volScalarField p(out("p"), k*rhoN*translationalT);

        Info<< "    Calculating Mach number field." << endl;
        volScalarField Ma
        (
            out("Ma"),
            mag(UMean)/sqrt(5.0/3.0*k*rhoN*translationalT/rhoM)
        );

        UMean.write();
        translationalT.write();
        p.write();
        Ma.write();
    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
