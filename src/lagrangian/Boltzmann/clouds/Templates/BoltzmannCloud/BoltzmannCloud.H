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
    Foam::BoltzmannCloud

Description
    Templated base class for the Boltzmann cloud: the deterministic counterpart
    of DSMCCloud.

    All cells hold the same parcels, the nodes of a VelocityGrid. The unknown is
    the number of molecules in each of them, the distribution function f, from

        df/dt + c.grad f = G - nu f .

    evolve() has the steps of a DSMC time step:

      - molecules enter through the inflow boundary       InflowBoundaryModel
      - collision term of every cell                      BinaryCollisionModel
      - all parcels move with their velocities (finite volumes, second-order
        upwind) and are reflected from the walls          WallInteractionModel
      - volume and surface fields: rhoN, rhoM, momentum, linearKE, q, fD as in
        dsmcFoam, and the stress and heat-flux fields

    There is nothing random and nothing to average.

    The type of a patch in the mesh selects its treatment, as in dsmcFoam:

        wall                        wall interaction model
        patch                       inflow boundary model
        symmetryPlane, symmetry     specular reflection
        cyclic, processor           coupled
        empty                       two-dimensional case

    One step in detail:

      1. residual  Res = V (G - nu f) - sum_faces phi f_face,
         f_face second-order upwind with least-squares gradients, where layers of
         stretched cells bend at a corner with differences along the layers
      2. implicit first-order upwind correction
           [V (nu + 1/dt) + sum phi+] df + sum phi- df_nb = Res,
         swept cell by cell in upwind order for each bin of directions
      3. f += df, optional acceleration

    A steady solution satisfies Res = 0: the implicit operator, the acceleration
    and the surrogate shape the path, not the result.

    Surrogate. The full collision integral costs far more than the transport. In
    a steady run a relaxation model starts the solution, until the change in a
    step has dropped to surrogateTolerance or to a thousandth of the largest one,
    until it has not fallen for 12 steps after it was below 0.1, or for
    surrogateStart steps; in the last two cases not while more than one per cent
    of the gas that enters does not leave, for five times surrogateStart steps at
    most. After that the full integral is evaluated only in cells in which f has changed since their last evaluation, and only when
    the steps in between have reduced the change of the flow (fullReduction) or
    after fullInterval steps. Those steps bring the last collision term up to
    date, see BinaryCollisionModel::follow(). They shape the path, not the
    result: a run can only stop right after an evaluation, when the change in
    that step and the change of f since the last evaluation of every cell are
    both below the tolerance.

    A standing shock wave has no fixed place in an open domain. The accelerated
    iteration can move it by a small amount in every step and does not end. The
    same happens at the edge of the shock layer of a body in a very cold stream.
    So the acceleration is switched off when the change in a step has not fallen
    by a fifth for accelerationPatience steps; "acceleration none" does without
    it from the start. It stays on while more than one per cent of the gas that
    enters does not leave: then the flow is still on its way to the steady state,
    a channel that fills up for instance, and without the acceleration it would
    take for ever. If the flow swings meanwhile, the steps are made shorter, down
    to macroCFLStart; if it still swings then, the acceleration ends.

    Far from the solution long steps of the acceleration lead astray. It starts
    with short ones (macroCFLStart) and finds their length by itself, up to
    macroCFL, see BoltzmannCloudMacroscopic.C. A run cannot end before they have
    reached their full length, because short steps make small changes as well.

    Single cells can swing between two states, next to an outflow or where layers
    of thin cells run out. A cell whose change of density, momentum and pressure
    has turned round three times in a row without shrinking takes a smaller part
    of its changes, and more again once they shrink ("cellDamping no" leaves that
    out).

    The full integral can do the same to a cell: each evaluation throws it to the
    other side, and the cheap steps in between take it to where the next one
    throws it back. Such a cell takes a mean of the new gain and the last one,
    brought up to date for its f ("gainDamping no" leaves that out). At rest the
    two are equal, so the solution does not depend on it.

    A run with a full collision integral ends only if an independent check
    agrees: for an f that is not changed, the collision integral is evaluated in
    every cell and the residual of the whole equation must be below the tolerance
    as well, see BoltzmannCloudAudit.C. So must the balance of mass.

    \verbatim
    solution                            // in constant/boltzmannProperties
    {
        steady          yes;            // no: time steps of deltaT
        timeScheme      Euler;          // or CrankNicolson, second order, for
                                        // time steps below the collision time
        tolerance       1e-5;           // on the largest change in a step
        scheme          vanAlbada;      // upwind | linearUpwind | vanLeer |
                                        // limitedLinear, see muscl.hpp
        cornerLayers    yes;            // at corners in layers of stretched
                                        // cells: differences along the layer,
                                        // see setLines(). vanAlbada, vanLeer
        imageCells      yes;            // behind a symmetry plane normal to an
                                        // axis: the mirror image of the cell,
                                        // see setImages()
        acceleration    macroscopic;    // none | kinetic
        accelerationPatience 25;        // 0: keep it in any case
        macroCFL        1000;           // longest step of "macroscopic", in
                                        // cell crossings
        macroCFLStart   10;             // first one; as large as macroCFL:
                                        // constant steps, as in 0.14
        cellDamping     yes;            // for cells that swing to and fro
        gainDamping     yes;            // the same between full evaluations
        startUpwind     10;             // steps of first order at the start
        surrogate       Shakhov;        // or none
        audit           yes;            // residual check before the end
        auditTolerance  1e-5;           // default: tolerance; not below 5e-6
                                        // in single precision, its rounding
        hsResidualTolerance 0;          // on the residual per density; 0: only
        referenceLength 1;              // reported. In units of sqrt(R T0)/L
        linearFraction  1;              // of the increments of limitedLinear

        steadyFluxTolerance 0;          // on the sums of mass, momentum and
                                        // energy over all boundaries before a
                                        // steady run ends; 0: not looked at
        positiveDistribution no;        // f >= 0 at every node, with the same
                                        // mass, momentum and energy
        positiveTimeStep no;            // time steps of any length with f >= 0
        maxTimeStepPasses 200;          // of each, see BoltzmannCloudTimeStep.C
        refreshStalledCells no;         // the full integral in every step, and
                                        // shorter steps, for cells that do not
                                        // come to rest
        initialMoments { mode off; }    // audit | match: density, velocity and
                                        // temperature of the sampled start, see
                                        // BoltzmannCloudInitial.C
    }
    \endverbatim

    Further entries, with their defaults, are listed in BoltzmannCloud.C.

SourceFiles
    BoltzmannCloudI.H
    BoltzmannCloud.C
    BoltzmannCloudMove.C
    BoltzmannCloudKinetic.C
    BoltzmannCloudMacroscopic.C
    BoltzmannCloudAudit.C
    BoltzmannCloudIO.C
    BoltzmannCloudInitial.C
    BoltzmannCloudTimeStep.C

\*---------------------------------------------------------------------------*/

#ifndef BoltzmannCloud_H
#define BoltzmannCloud_H

#include "cloud.H"
#include "BoltzmannBaseCloud.H"
#include "VelocityGrid.H"
#include "VelocityJumps.H"
#include "collisionRecord.H"
#include "IOdictionary.H"
#include "autoPtr.H"
#include "Enum.H"
#include "fvMesh.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "PstreamCombineReduceOps.H"
#include "InitialMoments.H"
#include "muscl.hpp"
#include "mirror.hpp"
#include "KineticFaces.H"
#include <map>
#include <memory>
#include <vector>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// Forward declaration of classes

template<class CloudType>
class BinaryCollisionModel;

template<class CloudType>
class WallInteractionModel;

template<class CloudType>
class InflowBoundaryModel;


//- Reconstruction of the face values
extern const Enum<transportScheme> transportSchemeNames;

//- Acceleration of the steady iteration
enum class steadyAcceleration { none, kinetic, macroscopic };
extern const Enum<steadyAcceleration> steadyAccelerationNames;


/*---------------------------------------------------------------------------*\
                        Class BoltzmannCloud Declaration
\*---------------------------------------------------------------------------*/

template<class ParcelType>
class BoltzmannCloud
:
    public cloud,
    public BoltzmannBaseCloud
{
public:

    //- Type of parcel the cloud was instantiated for
    typedef ParcelType parcelType;

    //- Precision of the phase-space arrays
    typedef typename ParcelType::real real;
    typedef List<real> realList;


private:

    // Private data

        //- Cloud type - used to set the name of the parcel properties
        //  dictionary by appending "Properties"
        const word cloudName_;

        //- Reference to the mesh
        const fvMesh& mesh_;

        //- Dictionary of particle properties
        IOdictionary particleProperties_;

        //- Names of the molecules; one species for now
        List<word> typeIdList_;

        //- Parcel constant properties - one for each type
        List<typename ParcelType::constantProperties> constProps_;


        // Fields, with the names and units of dsmcFoam

            //- Heat flux at surface field [W/m^2], into the wall
            volScalarField q_;

            //- Force density at surface field [Pa], on the wall
            volVectorField fD_;

            //- Number density field
            volScalarField rhoN_;

            //- Mass density field
            volScalarField rhoM_;

            //- Linear kinetic energy density field
            volScalarField linearKE_;

            //- Momentum density field
            volVectorField momentum_;

            //- Stress deviator of the gas [Pa]
            volSymmTensorField stress_;

            //- Heat-flux vector of the gas [W/m^2]
            volVectorField heatFlux_;

            //- Quality of the last evaluation of the full collision term:
            //  relative defect of the invariants before their correction, and
            //  modes per direction, negative where a beam was treated apart
            volScalarField collisionDefect_;
            volScalarField collisionModes_;


        // Boundary value fields

            //- Boundary temperature
            volScalarField boundaryT_;

            //- Boundary velocity
            volVectorField boundaryU_;


        // Patches by treatment

            labelList wallPatches_, inflowPatches_, symmetryPatches_;

            //- Direction normal to a plane patch, -1 if not aligned with an
            //  axis; specular reflection needs it
            labelList patchAxis_;


        // Parcels

            caseScales scales_;
            autoPtr<VelocityGrid<real>> grid_;

            //- Distribution function, [cell*nParcels + parcel]
            realList f_;

            //- Gain and loss frequency. The full collision integral gives them
            //  for all parcels of a cell at once: [cell*nParcels + parcel]. Of a
            //  relaxation model only those of the direction bin that is being
            //  moved are there, [cell*nBin + k], made from terms_.
            realList gain_, nu_;
            bool binwise_;
            List<cellTerm> terms_;
            realList factors_;

            //- Collision term of the last time step (centred time steps)
            realList gainOld_, nuOld_;

            //- The same on wall, inflow and symmetry faces, [face*nParcels + k]
            realList fb_;

            //- What lies behind the symmetry planes with images, setImages()
            realList image_;

            //- State of the gas in the cells
            scalarField rho_, theta_;
            vectorField U_;


        // References to the cloud sub-models

            //- Binary collision model
            autoPtr<BinaryCollisionModel<BoltzmannCloud<ParcelType>>>
                binaryCollisionModel_;

            //- Relaxation model that stands in for it in steady runs
            autoPtr<BinaryCollisionModel<BoltzmannCloud<ParcelType>>>
                surrogateModel_;

            //- Wall interaction model, and other ones on single patches
            autoPtr<WallInteractionModel<BoltzmannCloud<ParcelType>>>
                wallInteractionModel_;
            PtrList<dictionary> patchWallDict_;
            PtrList<WallInteractionModel<BoltzmannCloud<ParcelType>>>
                patchWallModel_;

            //- Inflow boundary model
            autoPtr<InflowBoundaryModel<BoltzmannCloud<ParcelType>>>
                inflowBoundaryModel_;


        // Specular reflection from faces that are not normal to an axis

            //- The nodes as mirror.hpp needs them, in units of thermalSpeed()
            struct mirrorNodes
            {
                int N, n;
                double h;
                eb::Vec first;
                std::vector<eb::Vec> v, t;
                const VelocityGrid<real>* grid;
                int id(const int i, const int j, const int k) const
                {
                    return grid->stored(i, j, k);
                }
                friend eb::Vec originOf(const mirrorNodes& m)
                {
                    return m.first;
                }
                friend eb::Vec motionOf(const mirrorNodes& m, const int j)
                {
                    return m.t[j];
                }
            };
            mutable mirrorNodes mirrorNodes_;
            mutable scalar mirrorBeta_;
            mutable std::map<eb::Vec, std::shared_ptr<eb::Mirror>> mirrors_;


        // Solution control

            const dictionary solution_;
            const bool steady_;

            //- Second-order time steps: transport and loss centred, collision
            //  term extrapolated from the last two steps
            const bool centred_;

            const transportScheme scheme_;
            const scalar limiterEps_, linearFraction_, tolerance_;
            const label nSweeps_;
            scalar relax_;
            const label startUpwind_;
            const bool writeParcels_;

            // Surrogate
            const label surrogateStart_, fullInterval_;
            const scalar surrogateTol_, fullReduction_, fullShare_;

            // Check of the residual
            const Switch auditOn_;
            const scalar auditTol_, residualTol_, massTol_, referenceLength_;
            const scalar fluxTol_;

            //- Keep f from falling below zero
            const Switch positive_;

            //- Repeat a time step until f is positive with all given back, and
            //  how often at most
            const Switch positiveStep_;
            const label maxStepPasses_;

            // Acceleration
            steadyAcceleration acceleration_;
            const label patience_;          // steps without progress before
            scalar changeBest_;             // the acceleration is given up
            label bestAt_;
            label unbalancedAt_;            // last step with an open balance
            scalar turning_;                // of the change from step to step
            const label nInner_;
            const scalar innerTol_, macroCFL_, macroStart_;

            //- CFL number of the next implicit step, and its bound
            scalar cfl_, cflTop_;


        // State of the iteration

            label nIter_;
            bool restarted_, closed_;
            scalar mass0_;

            //- Step and change of the last full collision evaluation
            label lastFull_;

            //- Cells with a full evaluation in this step
            label nEvaluated_;
            scalar changeFull_;

            //- Largest change in any step so far
            scalar changeMax_;

            //- Smallest change so far and its step: the start with the
            //  surrogate ends when it gets no further
            scalar startBest_;
            label startBestAt_;

            bool full_, fullSeen_;

            //- Change of f in each cell since its last full evaluation, summed
            //  over the steps, and the largest one that was left without
            scalarField drift_;
            scalar driftLeft_;

            //- Last evaluation of each cell
            List<collisionRecord> record_;

            scalar change_, negative_;

            //- Last audit; whether this step had one; next step that may
            scalar auditDiagonal_, auditDensity_;
            bool audited_, converged_;
            label nextAudit_;

            //- Relative error of the mass balance, and what fixMass() repaired
            scalar massBalance_, massDrift_;
            label innerCount_;
            scalar innerSize_, innerCFL_;


        // Connectivity of the sweeps

            //- First face of a patch in fb_ or in the halo arrays, -1 if none
            labelList bStart_, hStart_, facePatch_;
            label nBnd_, nHalo_;

            //- First face of a symmetry plane in image_, -1 if it has no images
            labelList iStart_;

            //- Coupled faces with another cell behind them
            label nLag_;

            labelList csrStart_, csrNbr_;   // cell, -1 boundary, -2-h halo
            labelList csrBnd_;              // index in fb_ of boundary faces
            vectorField csrArea_;           // face area vectors out of the cell
            scalarField csrDist_;           // normal distance of the centres
            std::vector<eb::Slope> slopes_; // face values of limitedLinear
            List<labelList> order_;


        // Work arrays

            label nkMax_;
            realList grad_, res_, df_, halo_, haloFace_, sendFace_;

            //- Least-squares vectors of the gradient, owner and neighbour
            autoPtr<surfaceVectorField> lsP_, lsN_;

            //- Upwind difference at a face along a line of cells: the cell
            //  behind the upwind one (-1 none, -2-h halo), the ratio of the
            //  distances, and the share of this difference; the rest comes
            //  from the gradient. See setLines()
            struct lineOfCells
            {
                label behind = -1;
                scalar ratio = 0, share = 0;
            };
            //- For the owner and the neighbour of internal faces, and for the
            //  cell at a coupled face
            List<lineOfCells> lineP_, lineN_, lineH_;
            std::vector<std::array<label,8>> kineticLines_;

            //- Share of its changes that a cell takes in a steady run, less
            //  than 1 where they have been going back and forth, the last
            //  change of density, momentum and pressure, and how many times in
            //  a row it has turned round
            scalarField damp_;
            scalarField lastChange_;
            labelList swings_;

            //- Share of a new gain that a cell takes, less than 1 where the
            //  evaluations throw it to and fro, its change after the last one,
            //  and room for the gain and loss frequency before it
            scalarField gainShare_, fullChange_;
            realList lastGain_;

            //- Cells that change as much at one full evaluation as at the one
            //  before: that change, how often, and the largest part of a step
            //  that such a cell may take (1: all of it)
            scalarField lastRefresh_, refreshCap_;
            labelList stalls_;
            // Cells that failed the last independent full-equation check
            labelList auditRefresh_;

        // Corrected one-sided fluxes, see VelocityJumps.H

            bool corrected_;

            //- Whether they are limited so that no node of a cell loses more
            //  than it has. For the log: pairs of a cell and a node where this
            //  acts, and pairs that the update of f has held above zero
            bool limited_;
            label nLimitedJumps_, nHeld_;

            //- For each direction of a wall that occurs, and the one that counts
            //  in a cell, behind a coupled face and on another boundary face
            PtrList<VelocityJumps<real>> planes_;
            labelList cellPlane_, haloPlane_, facePlane_;

            //- The jumps there, nJumps_ values for each
            label nJumps_;
            realList jump_, jumpHalo_, jumpFace_;


        // Moments of changes

            static const label nMom_ = 14;
            scalarField dfMom_;             // moments of the last change of f
            scalarField lag_;               // conserved moments of nu df


        // Positive time steps, see BoltzmannCloudTimeStep.C

            label stepPass_;                // of this step, from 1
            label nCutFluxes_;              // nodes with limited increments
            realList fStart_, fbStart_;     // f and fb_ before the step
            realList increments_, stepWork_;


    // Private Member Functions

        //- Common part of the constructors
        BoltzmannCloud
        (
            const word& cloudName,
            const fvMesh& mesh,
            const dictionary* initialiseDict
        );

        //- Build the constant properties for all of the species
        void buildConstProps();

        //- Sort the patches by treatment
        void sortPatches();

        //- Temperatures and velocities that occur in the case
        void setScales();

        //- Velocity grid from the dictionary and the scales
        void setVelocityGrid();

        //- Empty mesh directions without any velocity
        FixedList<bool, 3> evenDirections() const;

        void setGeometry();
        void setSweepOrder();

        //- Uniform start state from the initialisation dictionary
        void initialise(const dictionary& boltzmannInitialiseDict);

        //- Distribution function of the start: from file, or the local
        //  Maxwellian of rhoN, momentum and linearKE
        void setDistribution();

        gasState state(const label celli) const;

        //- Five moments of the sampled start against the fields it comes
        //  from: off, audit or match, see BoltzmannCloudInitial.C
        word initialMomentsMode() const;
        initialMoments::target initialTarget(const label celli) const;
        void matchInitialMoments
        (
            const word& mode,
            std::vector<initialMoments::record>& cells
        );
        void reportInitialMoments
        (
            const word& mode,
            std::vector<initialMoments::record>& cells,
            const scalar seconds
        ) const;

        //- Collision term of all cells
        void collisions();

        //- The part of a relaxation model that needs the whole f of a cell, and
        //  its gain and loss frequency in all cells for one bin of directions
        void prepareCollisions(const label celli);
        void collideBin(const label b);

        //- Gain or loss frequency of a cell in the bin of nk parcels from k0 on
        const real* ofBin
        (
            const realList& a,
            const label celli,
            const label k0,
            const label nk
        ) const
        {
            return
                a.cdata()
              + (
                    binwise_
                  ? std::size_t(celli)*nk
                  : std::size_t(celli)*grid_->size() + k0
                );
        }

        //- Move the molecules and let them interact with the walls
        void move();

        //- Residual and implicit sweeps for one bin of directions
        void moveBin(const label b, const scalar rDeltaT);

        //- Collisions minus transport for one bin, with faces of the chosen
        //  scheme or upwind ones, into res_; sets the outgoing face values
        void residualBin(const label b, const bool second);
        void setGradientVectors();

        //- Symmetry planes as if the other half of the gas were there: behind
        //  a face lies the mirror image of the cell in front of it
        void setImages();

        //- Where the upwind difference is taken along a line of cells and not
        //  from the gradient: at corners in layers of stretched cells
        void setLines();
        void setKineticLines();

        //- What the jumps of f at walls add to it, for corrected one-sided
        //  fluxes, these jumps of the present f, and the planes they lie on
        void jumpFluxes(const label b);
        void limitedJumpFluxes(const label b);
        void updateJumps();
        void setJumpPlanes();

        //- Jumps of f on a boundary face, and their plane; none if they do not
        //  count there
        const VelocityJumps<real>* faceJumps
        (
            const label patchi,
            const label facei,
            const real* f,
            realList& J
        ) const;

        //- Flux of each node through a face of the boundary, per area
        void normalFlux
        (
            const label patchi,
            const label facei,
            scalarField& g
        ) const;

        //- Sweeps with the implicit upwind operator, and the new f
        void sweepBin(const label b, const scalar rDeltaT);

        //- Residual of the discrete equation with the full collision integral
        //  in every cell, for an f that is not changed meanwhile
        void auditResidual();

        //- Error of the mass balance of the whole domain
        void balanceMass();

        //- Whether the sums of mass, momentum and energy over all boundaries
        //  are zero to steadyFluxTolerance
        bool fluxesBalanced() const;

        //- One line of iterations.csv
        void writeHistory
        (
            const scalar dRho,
            const scalar dMom,
            const scalar dP,
            const label nCells
        );

        //- Reflect the molecules that arrived at walls and symmetry planes
        void wallInteractions();

        //- A time step of any length with f >= 0, see BoltzmannCloudTimeStep.C
        void checkPositiveTimeStep();
        void nextGain(const label c, const scalar dt);
        void positiveTimeStep(const scalar rDeltaT);
        void limitIncrements
        (
            const label b,
            const bool second,
            const scalar rDeltaT
        );

        //- Give back what the implicit loss of a time step took
        void conserveTimeStep();

        //- Set f to zero where it is negative, without a change of mass,
        //  momentum and energy
        void keepPositive();

        //- Keep the total mass of a closed domain
        void fixMass();

        //- Density, velocity and temperature of the cells
        void updateState();

        //- Calculate the volume and surface field data
        void calculateFields();

        //- Count a change d of nk values of f in cell c as a change since its
        //  last full evaluation, relative to the larger of the density there
        //  and that of the free stream
        inline void addDrift(const label c, const real* d, const label nk);

        //- Add the 13-moment correction of a linear Shakhov error equation
        void accelerateKinetic();
        void addMoments
        (
            const label c, const label k0, const label nk,
            const real* e, scalar* m
        ) const;
        void cleanMoments(scalar* m) const;

        //- Add the correction of an implicit step of the conservation laws
        void accelerateMacroscopic();

        //- Neighbour values across coupled patches
        template<class Type>
        void exchangeCells
        (
            const Type* cellData,
            const label stride,
            const label offset,
            const label nk,
            Type* halo
        ) const;
        void exchangeFaces(const label nk, const real* send, real* recv) const;

        //- File of the distribution function at a time
        fileName parcelFile(const word& timeName) const;
        bool readParcels();

        //- No copy construct
        BoltzmannCloud(const BoltzmannCloud&) = delete;

        //- No copy assignment
        void operator=(const BoltzmannCloud&) = delete;


public:

    // Constructors

        //- Construct given name and mesh, will read the start from file
        BoltzmannCloud
        (
            const word& cloudName,
            const fvMesh& mesh
        );

        //- Construct given name, mesh and initialisation dictionary.
        BoltzmannCloud
        (
            const word& cloudName,
            const fvMesh& mesh,
            const IOdictionary& boltzmannInitialiseDict
        );


    //- Destructor
    virtual ~BoltzmannCloud();


    // Member Functions

        // Access

            // References to the mesh and databases

                //- Return the cloud type
                inline const word& cloudName() const;

                //- Return reference to the mesh
                inline const fvMesh& mesh() const;


            // References to the cloud specific data

                //- Return particle properties dictionary
                inline const IOdictionary& particleProperties() const;

                //- Return the idList
                inline const List<word>& typeIdList() const;

                //- Return the constant properties of the given typeId
                inline const typename ParcelType::constantProperties&
                    constProps(label typeId) const;

                //- Return the velocities of the parcels
                inline const VelocityGrid<real>& velocityGrid() const;

                //- Return the scales that occur in the case
                inline const caseScales& scales() const;

                //- Return parcel k; it is the same in all cells
                inline ParcelType parcel(const label k) const;

                //- Number of parcels in the cells of this process
                virtual label nParcels() const;


            // Boundary data

                //- Patches with inflow
                inline const labelList& inflowPatches() const;

                //- Density, velocity and R T of the gas in a cell after the
                //  last step
                gasState gas(const label celli) const { return state(celli); }

                //- Distribution function on a boundary face
                inline real* boundaryF(const label patchi, const label facei);

                //- What the corrected one-sided fluxes add to the sum of c.n f
                //  over the nodes, for f on a boundary face with the normal n
                scalar jumpFlux
                (
                    const label patchi,
                    const label facei,
                    const real* f
                ) const;

                //- Specular reflection of the molecules on a face
                void reflect
                (
                    const label patchi,
                    const label facei,
                    real* f
                ) const;

                //- The same for a unit normal in any direction
                void reflectOblique(const vector& n, real* f) const;


            // References to the macroscopic fields

                //- Return boundary temperature
                inline const volScalarField& boundaryT() const;

                //- Return boundary velocity
                inline const volVectorField& boundaryU() const;

                //- Return heat flux at surface field
                inline const volScalarField& q() const;

                //- Return force density at surface field
                inline const volVectorField& fD() const;

                //- Return the number density field
                inline const volScalarField& rhoN() const;

                //- Return the mass density field
                inline const volScalarField& rhoM() const;

                //- Return the total linear kinetic energy density field
                inline const volScalarField& linearKE() const;

                //- Return the momentum density field
                inline const volVectorField& momentum() const;


            // Sub-models

                //- Return reference to binary collision model
                inline const BinaryCollisionModel<BoltzmannCloud<ParcelType>>&
                    binaryCollision() const;

                //- Return reference to the wall interaction model of a patch
                inline const WallInteractionModel<BoltzmannCloud<ParcelType>>&
                    wallInteraction(const label patchi) const;

                //- Return reference to wall interaction model
                inline const WallInteractionModel<BoltzmannCloud<ParcelType>>&
                    wallInteraction() const;

                //- Return non-const reference to inflow boundary model
                inline InflowBoundaryModel<BoltzmannCloud<ParcelType>>&
                    inflowBoundary();


        // Check

            //- Steady run?
            inline bool steady() const;

            //- The largest change in the last step was below the tolerance,
            //  with the full collision term
            bool converged() const;

            //- Print cloud information
            void info() const;

            //- Fluxes through all uncoupled boundary faces as tables
            void writeSurfaceData() const;


        // Cloud evolution functions

            //- Evolve the cloud (collide, move)
            void evolve();


        // I-O

            //- What is not a field: the distribution function if it is asked
            //  for, the loads of a run as tables. For the end of a step at
            //  which fields are written.
            void writeResults() const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "BoltzmannCloudI.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "BoltzmannCloud.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
