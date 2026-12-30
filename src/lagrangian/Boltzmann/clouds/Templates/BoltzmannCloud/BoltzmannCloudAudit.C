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
    Checks that are the same for every collision model: the residual of the
    discrete Boltzmann equation and the balance of mass, and the tables of the
    loads on all boundary faces.

    Audit of a steady solution, after boltzmannFoam HS 0.7. For an f that is not
    changed, the collision term is evaluated in every cell with the selected
    model, the face values are rebuilt with the final scheme, and

        R = V (G - nu f) - sum_faces phi f_face

    is summed over the nodes in two norms,

        diagonal    max_cells  sum_k |R|/(V nu + sum phi+) / sum_k f
        density     max_cells  sum_k |R|/V / sum_k f   x  L/sqrt(R T0)

    with L = solution/referenceLength and T0 the free stream temperature. The
    first is the relative change of f in a step without acceleration, the second
    does not hide a small Knudsen number behind a large collision frequency.

    Tables, in postProcessing/boltzmannFoam/<time>, SI units:

        surfaceFlux.csv     every face of the uncoupled patches: fluxes out of
                            the gas of mass, momentum and energy; heatIntoWall is
                            without the work of a moving wall
        patchFlux.csv       their sums; on a wall the force of the gas on it

    and postProcessing/boltzmannFoam/iterations.csv, the history of the run.
\*---------------------------------------------------------------------------*/

#include "OFstream.H"
#include "OSspecific.H"
#include "OStringStream.H"

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::auditResidual()
{
    const label nK = grid_->size();
    const bool final = scheme_ != transportScheme::upwind;

    // Collisions of the present f in all cells
    if (binaryCollision().active())
    {
        const bool two = record_.size();
        forAll(rho_, c)
        {
            const std::size_t p = std::size_t(c)*nK;
            const real* f = f_.cdata() + p;
            const gasState s(state(c));
            if (binwise_)
            {
                prepareCollisions(c);
                continue;
            }
            if (two) binaryCollision().expect(record_[c]);
            binaryCollision().collide(f, s, gain_.data() + p, nu_.data() + p);
            if (two)
            {
                binaryCollision().remember(f, s, nu_.cdata() + p, record_[c]);
                drift_[c] = 0;
            }
        }
        binaryCollision().clearDefects();
        binaryCollision().evaluations();
    }

    // Molecules that leave the gas, those that come back, and with both of them
    // the residual
    updateJumps();
    setImages();
    for (label b = 0; b < grid_->nBins(); ++b)
    {
        collideBin(b);
        residualBin(b, final);
    }
    wallInteractions();
    updateJumps();

    scalarField scaled(rho_.size(), 0.0), raw(rho_.size(), 0.0);
    for (label b = 0; b < grid_->nBins(); ++b)
    {
        collideBin(b);
        residualBin(b, final);

        const label k0 = grid_->binStart(b), nk = grid_->binStart(b + 1) - k0;
        const scalar* __restrict__ cx = grid_->cx().cdata() + k0;
        const scalar* __restrict__ cy = grid_->cy().cdata() + k0;
        const scalar* __restrict__ cz = grid_->cz().cdata() + k0;
        scalarField diag(nk);
        scalar* __restrict__ D = diag.data();

        forAll(rho_, c)
        {
            const real* __restrict__ nu = ofBin(nu_, c, k0, nk);
            const real* __restrict__ r = res_.cdata() + std::size_t(c)*nk;
            const scalar v = mesh_.V()[c];
            for (label k = 0; k < nk; ++k) D[k] = v*nu[k];
            for (label p = csrStart_[c]; p < csrStart_[c + 1]; ++p)
            {
                const vector& S = csrArea_[p];
                #pragma omp simd
                for (label k = 0; k < nk; ++k)
                {
                    const scalar phi = S.x()*cx[k] + S.y()*cy[k] + S.z()*cz[k];
                    D[k] += phi > 0 ? phi : 0;
                }
            }
            scalar a = 0, e = 0;
            #pragma omp simd reduction(+:a,e)
            for (label k = 0; k < nk; ++k)
            {
                const scalar x = std::abs(scalar(r[k]));
                a += x/(D[k] + 1e-300);
                e += x;
            }
            scaled[c] += grid_->w()*a/rho_[c];
            raw[c] += grid_->w()*e/(v*rho_[c]);
        }
    }

    Tuple2<scalar, point> most(0, point::zero);
    label retries = 0;
    forAll(scaled, c)
    {
        if (!std::isfinite(scaled[c]) || !std::isfinite(raw[c]))
        {
            FatalErrorInFunction << "Nonfinite residual in cell " << c
                << exit(FatalError);
        }
        // The change in a step is scaled by the free stream. A locally
        // significant residual can remain even when this change is small.
        if (auditRefresh_.size() && surrogateModel_.valid() && record_.size())
        {
            const bool bad = scaled[c] >= auditTol_ ||
                (residualTol_ > 0 && raw[c]*referenceLength_ >=
                    residualTol_*Foam::sqrt(scales_.freeStream.theta));
            auditRefresh_[c] = bad;
            if (bad)
            {
                ++retries;
                // A discrete switch between beam and bulk representations
                // or between levels can persist despite small changes of f.
                // Keep the finest direct evaluation for subsequent audits.
                record_[c].finest = true;
                refreshCap_[c] = max(0.25,0.5*refreshCap_[c]);
                damp_[c] = min(damp_[c],refreshCap_[c]);
            }
        }
        if (scaled[c] > most.first())
        {
            most = Tuple2<scalar, point>(scaled[c], mesh_.C()[c]);
        }
    }
    reduce(retries, sumOp<label>());
    if (retries) Info<< "    Cells requiring fresh collisions = " << retries << nl;
    combineReduce(most, maxFirstEqOp<scalar>());
    auditDiagonal_ = most.first();
    auditDensity_ =
        gMax(raw)*referenceLength_/Foam::sqrt(scales_.freeStream.theta);

    Info<< "    Audit of the full equation      = " << auditDiagonal_
        << " (diagonal) " << auditDensity_ << " (per density, L = "
        << referenceLength_ << " m), largest at " << most.second() << endl;
    if (limited_)
    {
        Info<< "    One-sided fluxes limited        = at "
            << returnReduce(nLimitedJumps_, sumOp<label>())
            << " nodes of all cells; f held above zero at "
            << returnReduce(nHeld_, sumOp<label>()) << endl;
    }
}


template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::balanceMass()
{
    // Closed domain: what fixMass() had to repair. Open domain: net flux over
    // the mean of what enters and leaves.
    if (closed_)
    {
        massBalance_ = massDrift_;
        return;
    }
    scalar net = 0, through = 0;
    scalarField g;
    for (const label patchi : inflowPatches_)
    {
        const scalarField& S = mesh_.magSf().boundaryField()[patchi];
        forAll(S, i)
        {
            normalFlux(patchi, i, g);
            const scalar j = S[i]*sum(g);
            net += j;
            through += mag(j);
        }
    }
    reduce(net, sumOp<scalar>());
    reduce(through, sumOp<scalar>());
    massBalance_ = through > 0 ? 2*mag(net)/through : 0;
}


template<class ParcelType>
bool Foam::BoltzmannCloud<ParcelType>::fluxesBalanced() const
{
    // In a steady flow what comes in goes out, over all faces of the domain:
    // openings, walls and planes of symmetry. In units of half the sum of the
    // magnitudes that the faces have, so that the number does not depend on the
    // size of the domain or of the body.
    scalar net[2] = {0, 0}, all[3] = {0, 0, 0};
    vector netP(Zero);
    scalarField g;
    forAll(mesh_.boundary(), patchi)
    {
        if (bStart_[patchi] < 0) continue;
        const scalarField& S = mesh_.magSf().boundaryField()[patchi];
        forAll(S, i)
        {
            normalFlux(patchi, i, g);
            scalar m = 0, e = 0;
            vector p(Zero);
            forAll(g, k)
            {
                const vector c(grid_->c(k));
                m += g[k];
                p += g[k]*c;
                e += 0.5*g[k]*magSqr(c);
            }
            for (direction d = 0; d < 3; ++d) if (grid_->even(d)) p[d] = 0;
            const scalar a = grid_->w()*S[i];
            net[0] += a*m; net[1] += a*e; netP += a*p;
            all[0] += a*mag(m); all[1] += a*mag(e); all[2] += a*mag(p);
        }
    }
    for (scalar& x : net) reduce(x, sumOp<scalar>());
    for (scalar& x : all) reduce(x, sumOp<scalar>());
    reduce(netP, sumOp<vector>());

    // No mass crosses the walls of a closed domain, but for rounding
    const scalar m = !closed_ && all[0] > 0 ? 2*mag(net[0])/all[0] : 0;
    const scalar e = all[1] > 0 ? 2*mag(net[1])/all[1] : 0;
    const scalar p = all[2] > 0 ? 2*mag(netP)/all[2] : 0;
    const bool good = max(m, max(p, e)) <= fluxTol_;
    Info<< "    Balance over all boundaries     = " << m << " (mass) " << p
        << " (momentum) " << e << " (energy), "
        << (good ? "within " : "not within ") << fluxTol_ << endl;
    return good;
}


template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::writeHistory
(
    const scalar dRho,
    const scalar dMom,
    const scalar dP,
    const label nCells
)
{
    if (!Pstream::master()) return;
    const fileName dir
    (
        mesh_.time().globalPath()/"postProcessing"/"boltzmannFoam"
    );
    const fileName name(dir/"iterations.csv");
    const bool fresh = nIter_ == 1;
    if (fresh) mkDir(dir);
    std::ofstream os(name, fresh ? std::ios::trunc : std::ios::app);
    if (fresh)
    {
        os  << "step,time,evaluatedCells,changeRhoN,changeMomentum,changeP,"
            << "massBalance,auditDiagonal,auditPerDensity,macroCFL\n";
    }
    os.precision(8);
    os  << nIter_ << ',' << mesh_.time().value() << ',' << nCells << ',' << dRho
        << ',' << dMom << ',' << dP << ',' << massBalance_ << ',';
    if (audited_) os << auditDiagonal_ << ',' << auditDensity_;
    else os << ',';
    os  << ',';
    if (acceleration_ == steadyAcceleration::macroscopic) os << innerCFL_;
    os  << '\n';
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class ParcelType>
void Foam::BoltzmannCloud<ParcelType>::writeSurfaceData() const
{
    const label nk = grid_->size();
    OStringStream faces;
    faces.precision(10);

    const fileName dir
    (
        mesh_.time().globalPath()/"postProcessing"/"boltzmannFoam"
       /mesh_.time().timeName()
    );
    autoPtr<std::ofstream> all, sums;
    if (Pstream::master())
    {
        mkDir(dir);
        all.reset(new std::ofstream(dir/"surfaceFlux.csv"));
        sums.reset(new std::ofstream(dir/"patchFlux.csv"));
        all()   << "patch,model,x,y,z,nx,ny,nz,area,massFlux,tractionX,"
                << "tractionY,tractionZ,normalStress,tangentStress,"
                << "labEnergyFlux,heatIntoWall,arrivingMassFlux\n";
        sums()  << "patch,model,faces,area_m2,mass_kg_s,Fx_N,Fy_N,Fz_N,"
                << "labPower_W,heatIntoWall_W\n";
        sums().precision(10);
    }

    // Over all boundaries: mass, momentum, energy, and the heat into the walls
    scalar netMass = 0, netPower = 0, netHeat = 0;
    vector netForce(Zero);

    forAll(mesh_.boundary(), patchi)
    {
        if (bStart_[patchi] < 0) continue;
        const fvPatch& patch = mesh_.boundary()[patchi];
        const bool wall = wallPatches_.found(patchi);
        const bool open = inflowPatches_.found(patchi);
        const word model
        (
            open ? word("open")
          : wall && wallInteraction(patchi).diffuseFraction() > 0
          ? word("diffuse") : word("specular")
        );

        OStringStream os;
        os.precision(10);
        scalar area = 0, mass = 0, power = 0, heat = 0;
        vector force(Zero);
        scalarField g;
        const vectorField n(patch.nf());

        forAll(patch, i)
        {
            normalFlux(patchi, i, g);
            scalar j = 0, e = 0, in = 0;
            vector m(Zero);
            for (label k = 0; k < nk; ++k)
            {
                const vector c(grid_->c(k));
                if ((c & n[i]) > 0) in += g[k];
                j += g[k];
                m += g[k]*c;
                e += g[k]*magSqr(c);
            }
            for (direction d = 0; d < 3; ++d) if (grid_->even(d)) m[d] = 0;
            j *= grid_->w();
            in *= grid_->w();
            m *= grid_->w();
            e *= 0.5*grid_->w();
            const scalar p = m & n[i];
            const scalar q =
                e - (wall ? (m & boundaryU_.boundaryField()[patchi][i]) : 0);
            const vector& x = patch.Cf()[i];
            const scalar S = patch.magSf()[i];

            os  << patch.name().c_str() << ',' << model.c_str() << ',' << x.x()
                << ',' << x.y() << ',' << x.z() << ',' << n[i].x() << ','
                << n[i].y() << ',' << n[i].z() << ',' << S << ',' << j << ','
                << m.x() << ',' << m.y() << ',' << m.z() << ',' << p << ','
                << mag(m - p*n[i]) << ',' << e << ',';
            if (!open) os << q;
            os  << ',' << in << '\n';

            area += S; mass += S*j; force += S*m; power += S*e; heat += S*q;
        }

        List<string> text(Pstream::nProcs());
        text[Pstream::myProcNo()] = os.str();
        Pstream::gatherList(text);
        const label nFaces = returnReduce(patch.size(), sumOp<label>());
        reduce(area, sumOp<scalar>());
        reduce(mass, sumOp<scalar>());
        reduce(force, sumOp<vector>());
        reduce(power, sumOp<scalar>());
        reduce(heat, sumOp<scalar>());
        netMass += mass;
        netForce += force;
        netPower += power;
        if (wall) netHeat += heat;

        if (Pstream::master())
        {
            for (const string& t : text) all() << t;
            sums()  << patch.name().c_str() << ',' << model.c_str() << ','
                    << nFaces << ',' << area << ',' << mass << ',' << force.x()
                    << ',' << force.y() << ',' << force.z() << ',' << power
                    << ',';
            if (!open) sums() << heat;
            sums()  << '\n';
        }
    }

    // What the gas gains or loses in all. Zero in a steady flow, except for the
    // changes that the last iteration has still made.
    if (steady_)
    {
        Info<< "Sum over all boundaries: mass " << netMass << " kg/s, force "
            << netForce << " N, energy " << netPower << " W (heat into walls "
            << netHeat << " W)" << endl;
    }
}


// ************************************************************************* //
