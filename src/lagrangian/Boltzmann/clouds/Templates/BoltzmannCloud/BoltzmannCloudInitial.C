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
    Mass, momentum and energy of the start distribution against those of the
    fields rhoN, momentum and linearKE that it is sampled from.

    \verbatim
    solution                            // in constant/boltzmannProperties
    {
        initialMoments
        {
            mode        off;            // default; audit: measure and report;
                                        // match: also give every cell the five
                                        // moments of its fields, or stop
            cellTable   no;             // all numbers of every cell
        }
    }
    \endverbatim

    Three stages are reported: the sample ("sampled"), what match has stored
    ("stored", the same as before in mode audit) and what the first step finds
    after the mass of a closed domain has been set ("realized").

        postProcessing/boltzmannFoam/initialMoments.csv
        postProcessing/boltzmannFoam/initialMomentsCells.csv

    A run that continues from a written distribution is left alone.
    The fit itself is in InitialMoments.H.
\*---------------------------------------------------------------------------*/

#include "OStringStream.H"
#include <fstream>

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

template<class ParcelType>
Foam::word Foam::BoltzmannCloud<ParcelType>::initialMomentsMode() const
{
    if (!solution_.found("initialMoments")) return "off";

    const dictionary& dict = solution_.subDict("initialMoments");
    for (const entry& e : dict)
    {
        if (e.keyword() != "mode" && e.keyword() != "cellTable")
        {
            FatalIOErrorInFunction(dict)
                << "unknown entry " << e.keyword()
                << ": choose mode and cellTable" << exit(FatalIOError);
        }
    }
    const word mode(dict.get<word>("mode"));
    if (mode != "off" && mode != "audit" && mode != "match")
    {
        FatalIOErrorInFunction(dict)
            << "mode " << mode << ": choose off, audit or match"
            << exit(FatalIOError);
    }
    return mode;
}


template<class ParcelType>
Foam::initialMoments::target
Foam::BoltzmannCloud<ParcelType>::initialTarget(const label celli) const
{
    const gasState s(state(celli));
    return {s.rho, {s.U.x(), s.U.y(), s.U.z()}, s.theta};
}


template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::matchInitialMoments
(
    const word& mode,
    std::vector<initialMoments::record>& cells
)
{
    const bool change = mode == "match";
    if (change && sizeof(real) < sizeof(double))
    {
        FatalErrorInFunction
            << "initialMoments: mode match needs the phase-space arrays in"
            << " double precision, BOLTZMANN_PRECISION=DP; mode audit works in"
            << " single precision, too" << exit(FatalError);
    }

    const label nk = grid_->size();
    const bool even[3] = {grid_->even(0), grid_->even(1), grid_->even(2)};
    const scalarField* v[3] = {&grid_->cx(), &grid_->cy(), &grid_->cz()};
    const scalar w = grid_->w();
    initialMoments::cellFit fit;

    cells.resize(rho_.size());
    label failed = -1;
    forAll(rho_, c)
    {
        const initialMoments::outcome o = fit.setTarget
        (
            initialTarget(c), nk,
            [&](const int k, const int d) { return (*v[d])[k]; },
            [&](const int) { return w; },
            even
        );
        if (initialMoments::good(o))
        {
            cells[c] = fit.match(f_.data() + std::size_t(c)*nk, change);
        }
        else cells[c].status = o;

        if (failed < 0 && !initialMoments::good(cells[c].status)) failed = c;
    }

    // All ranks stop together, before anything is written
    stringList why(Pstream::nProcs());
    if (failed >= 0 && change)
    {
        const gasState s(state(failed));
        const initialMoments::record& a = cells[failed];
        OStringStream os;
        os  << "    first at " << mesh_.C()[failed] << " (cell " << failed
            << " of rank " << Pstream::myProcNo() << "): "
            << initialMoments::name(a.status) << nl
            << "    wanted: density " << s.rho << ", velocity " << s.U
            << ", R T " << s.theta << nl
            << "    spacing of the nodes " << grid_->spacing()/std::sqrt(s.theta)
            << " sqrt(R T), radius " << grid_->radius()/std::sqrt(s.theta)
            << " sqrt(R T); " << a.iterations << " iterations, largest residual"
            << " of the sample " << a.raw.eta << nl;
        why[Pstream::myProcNo()] = os.str();
    }
    Pstream::gatherList(why);
    Pstream::scatterList(why);
    for (const string& s : why)
    {
        if (s.empty()) continue;
        FatalErrorInFunction
            << "initialMoments: the nodes cannot be given the density, velocity"
            << " and temperature of the start fields" << nl << s.c_str()
            << "    outside_support and boundary_support: this gas does not"
            << " exist on the grid; a smaller spacing or a larger radius of the"
            << " velocityGrid helps. No time step has been written."
            << exit(FatalError);
    }
}


template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::reportInitialMoments
(
    const word& mode,
    std::vector<initialMoments::record>& cells,
    const scalar seconds
) const
{
    const label nk = grid_->size();
    const bool even[3] = {grid_->even(0), grid_->even(1), grid_->even(2)};
    const scalarField* v[3] = {&grid_->cx(), &grid_->cy(), &grid_->cz()};
    const scalar w = grid_->w();
    const scalarField& V = mesh_.V();
    initialMoments::cellFit fit;

    // Units of the sums over the domain
    scalar mass = 0, energy = 0, heat = 0;
    forAll(rho_, c)
    {
        mass += V[c]*rho_[c];
        heat += V[c]*rho_[c]*theta_[c];
        energy += 0.5*V[c]*rho_[c]*(magSqr(U_[c]) + 3*theta_[c]);
        const initialMoments::outcome o = fit.setTarget
        (
            initialTarget(c), nk,
            [&](const int k, const int d) { return (*v[d])[k]; },
            [&](const int) { return w; },
            even
        );
        if (initialMoments::good(o))
        {
            cells[c].realized = fit.measure(f_.cdata() + std::size_t(c)*nk);
        }
    }
    reduce(mass, sumOp<scalar>());
    reduce(heat, sumOp<scalar>());
    reduce(energy, sumOp<scalar>());
    const scalar speed = std::sqrt(heat/mass);

    label nFitted = 0, nBad = 0, nIterations = 0;
    scalar D1 = 0, fourth = 0, rcond = 1;
    for (const initialMoments::record& a : cells)
    {
        if (a.status == initialMoments::outcome::fitted) ++nFitted;
        if (!initialMoments::good(a.status)) ++nBad;
        nIterations = max(nIterations, label(a.iterations));
        D1 = max(D1, scalar(a.D1));
        fourth = max(fourth, scalar(std::fabs(a.stored.fourth)));
        rcond = min(rcond, scalar(a.rcond));
    }
    reduce(nFitted, sumOp<label>());
    reduce(nBad, sumOp<label>());
    reduce(nIterations, maxOp<label>());
    reduce(D1, maxOp<scalar>());
    reduce(fourth, maxOp<scalar>());
    reduce(rcond, minOp<scalar>());
    const label nCells = returnReduce(label(cells.size()), sumOp<label>());
    const scalar time = returnReduce(seconds, maxOp<scalar>());

    const fileName dir
    (
        mesh_.time().globalPath()/"postProcessing"/"boltzmannFoam"
    );
    std::ofstream out;
    if (Pstream::master())
    {
        mkDir(dir);
        out.open(dir/"initialMoments.csv");
        out.precision(17);
        out << "stage,mode,cells,fitted,failed,boxMass,boxMomentumX,"
            << "boxMomentumY,boxMomentumZ,boxEnergy,largestEta,largestMass,"
            << "largestMomentum,largestEnergy,largestTemperature,largestD1,"
            << "largestFourth,rcond,iterations,seconds\n";
    }

    Info<< "Initial moments: mode " << mode << ", " << nCells << " cells, "
        << nFitted << " fitted, " << nBad << " without a fit" << nl;

    const char* stage[3] = {"sampled", "stored", "realized"};
    for (label i = 0; i < 3; ++i)
    {
        scalar dMass = 0, dEnergy = 0, big[6] = {0, 0, 0, 0, 0, 0};
        vector dMomentum(Zero);
        forAll(rho_, c)
        {
            const initialMoments::record& a = cells[c];
            const initialMoments::deviation& x =
                i == 0 ? a.raw : i == 1 ? a.stored : a.realized;
            const scalar m = V[c]*rho_[c], s = std::sqrt(theta_[c]);
            dMass += m*x.mass;
            dEnergy += 0.5*m*(magSqr(U_[c]) + 3*theta_[c])*x.energy;
            for (direction d = 0; d < 3; ++d)
            {
                dMomentum[d] += m*s*x.momentum[d];
                big[2] = max(big[2], scalar(std::fabs(x.momentum[d])));
            }
            big[0] = max(big[0], scalar(x.eta));
            big[1] = max(big[1], scalar(std::fabs(x.mass)));
            big[3] = max(big[3], scalar(std::fabs(x.energy)));
            big[4] = max(big[4], scalar(std::fabs(x.temperature)));
            big[5] = max(big[5], scalar(std::fabs(x.fourth)));
        }
        reduce(dMass, sumOp<scalar>());
        reduce(dEnergy, sumOp<scalar>());
        reduce(dMomentum, sumOp<vector>());
        for (scalar& x : big) reduce(x, maxOp<scalar>());
        dMass /= mass;
        dEnergy /= energy;
        dMomentum /= mass*speed;

        Info<< "    " << stage[i] << ": domain: mass " << dMass
            << ", momentum " << dMomentum << ", energy " << dEnergy
            << "; worst cell: energy " << big[3] << ", temperature " << big[4]
            << nl;
        if (Pstream::master())
        {
            out << stage[i] << ',' << mode << ',' << nCells << ',' << nFitted
                << ',' << nBad << ',' << dMass << ',' << dMomentum.x() << ','
                << dMomentum.y() << ',' << dMomentum.z() << ',' << dEnergy
                << ',' << big[0] << ',' << big[1] << ',' << big[2] << ','
                << big[3] << ',' << big[4] << ',' << (i ? D1 : 0) << ','
                << big[5] << ',' << rcond << ',' << nIterations << ',' << time
                << '\n';
        }
    }
    Info<< "    relative to the start fields; momentum in units of the mass"
        << " times sqrt(R T)" << nl;

    // Five right moments say nothing about the next ones
    if (D1 > 0.01 || fourth > 0.01)
    {
        Info<< "    --> look at the velocity grid: the fourth moment of a cell is "
            << 100*fourth << " % off a Maxwellian, and the fit has moved "
            << 100*D1 << " % of its mass" << nl;
    }
    if (nBad)
    {
        Info<< "    --> " << nBad << " cells with something that is not a gas"
            << nl;
    }
    Info<< endl;

    if
    (
       !solution_.subDict("initialMoments").getOrDefault<Switch>
        (
            "cellTable", false
        )
    )
    {
        return;
    }

    OStringStream os;
    os.precision(17);
    forAll(rho_, c)
    {
        const initialMoments::record& a = cells[c];
        const point& p = mesh_.C()[c];
        os  << Pstream::myProcNo() << ',' << c << ',' << p.x() << ',' << p.y()
            << ',' << p.z() << ',' << V[c] << ','
            << initialMoments::name(a.status) << ',' << nk << ','
            << rho_[c] << ',' << U_[c].x() << ',' << U_[c].y() << ','
            << U_[c].z() << ',' << theta_[c];
        for (const auto* x : {&a.raw, &a.stored, &a.realized})
        {
            for (const double r : x->r) os << ',' << r;
            os  << ',' << x->eta << ',' << x->mass << ',' << x->momentum[0]
                << ',' << x->momentum[1] << ',' << x->momentum[2] << ','
                << x->energy << ',' << x->temperature << ',' << x->fourth;
        }
        os  << ',' << a.D1 << ',' << a.DE << ',' << a.least << ',' << a.zeros
            << ',' << a.rcond << ',' << a.iterations << ',' << a.halvings
            << '\n';
    }
    stringList all(Pstream::nProcs());
    all[Pstream::myProcNo()] = os.str();
    Pstream::gatherList(all);
    if (Pstream::master())
    {
        std::ofstream table(dir/"initialMomentsCells.csv");
        table << "rank,cell,x,y,z,volume,status,nodes,rho,Ux,Uy,Uz,theta";
        for (const char* s : stage)
        {
            for (const char* q : {"r0", "r1", "r2", "r3", "r4", "eta", "mass",
                "momentumX", "momentumY", "momentumZ", "energy", "temperature",
                "fourth"})
            {
                table << ',' << s << '_' << q;
            }
        }
        table << ",D1,DE,leastShare,zeros,rcond,iterations,halvings\n";
        for (const string& s : all) table << s;
    }
}


// ************************************************************************* //
