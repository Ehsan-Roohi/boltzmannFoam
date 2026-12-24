/*---------------------------------------------------------------------------*\
  boltzmannFoam: deterministic Boltzmann solver for OpenFOAM
-------------------------------------------------------------------------------
License
    This file is part of boltzmannFoam, which is free software: you can
    redistribute it and/or modify it under the terms of the GNU General Public
    License as published by the Free Software Foundation, either version 3 of
    the License, or (at your option) any later version. It comes without any
    warranty; see <http://www.gnu.org/licenses/>.

Description
    Files of the cloud, in <time>/lagrangian/<cloud name>:

        f           distribution function, binary: five numbers that identify it
                    and nCells x nParcels values. Written if solution/writeParcels
                    is on; a run that finds it at its start time continues from it.
        postProcessing/boltzmannFoam/<time>
                    fluxes through the boundary faces, see
                    BoltzmannCloudAudit.C
        f_<i>       velocities and f of all parcels in the cell that holds point
                    i of solution/parcelProbes, as text [m/s, kg s^3/m^6]
\*---------------------------------------------------------------------------*/

#include "OFstream.H"
#include "OSspecific.H"
#include "pointList.H"
#include <fstream>

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

template<class ParcelType>
Foam::fileName Foam::BoltzmannCloud<ParcelType>::parcelFile
(
    const word& timeName
) const
{
    return mesh_.time().path()/timeName/cloud::prefix/this->name()/"f";
}


template<class ParcelType>
bool Foam::BoltzmannCloud<ParcelType>::readParcels()
{
    const fileName name(parcelFile(mesh_.time().timeName()));
    if (!returnReduce(isFile(name), andOp<bool>())) return false;

    std::ifstream in(name, std::ios::binary);
    label n[3] = {0, 0, 0};
    scalar h[2] = {0, 0};
    in.read(reinterpret_cast<char*>(n), sizeof(n));
    in.read(reinterpret_cast<char*>(h), sizeof(h));

    if
    (
        n[0] != label(sizeof(real)) || n[1] != mesh_.nCells()
     || n[2] != grid_->size() || mag(h[0]/grid_->spacing() - 1) > 1e-9
    )
    {
        FatalErrorInFunction
            << name << " was written on another mesh or velocity grid, or in "
            << "another precision" << exit(FatalError);
    }
    in.read
    (
        reinterpret_cast<char*>(f_.data()),
        std::streamsize(f_.size())*sizeof(real)
    );
    if (!in)
    {
        FatalErrorInFunction << name << " is incomplete" << exit(FatalError);
    }

    // The unit of f follows the start density and may differ
    const real a = h[1]/grid_->f0();
    if (a != 1) for (real& v : f_) v *= a;
    return true;
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::writeResults() const
{
    const label nk = grid_->size();
    const fileName name(parcelFile(mesh_.time().timeName()));

    // The start of boltzmannInitialise is written in any case
    if (writeParcels_ || !binaryCollisionModel_.valid())
    {
        mkDir(name.path());
        std::ofstream out(name, std::ios::binary);
        const label n[3] = {label(sizeof(real)), mesh_.nCells(), nk};
        const scalar h[2] = {grid_->spacing(), grid_->f0()};
        out.write(reinterpret_cast<const char*>(n), sizeof(n));
        out.write(reinterpret_cast<const char*>(h), sizeof(h));
        out.write
        (
            reinterpret_cast<const char*>(f_.cdata()),
            std::streamsize(f_.size())*sizeof(real)
        );
    }

    // Loads of a run, not of a start state
    if (binaryCollisionModel_.valid()) writeSurfaceData();

    if (solution_.found("parcelProbes"))
    {
        const pointList pts(solution_.lookup("parcelProbes"));
        mkDir(name.path());
        forAll(pts, i)
        {
            const label c = mesh_.findCell(pts[i]);
            if (c < 0) continue;

            OFstream os(name + "_" + Foam::name(i));
            os.precision(8);
            os  << "# cell centre " << mesh_.C()[c] << nl << "# cx cy cz f" << nl;
            const real* f = f_.cdata() + std::size_t(c)*nk;
            for (label k = 0; k < nk; ++k)
            {
                os  << grid_->cx()[k] << ' ' << grid_->cy()[k] << ' '
                    << grid_->cz()[k] << ' ' << f[k]*grid_->f0() << nl;
            }
        }
    }
}


// ************************************************************************* //
