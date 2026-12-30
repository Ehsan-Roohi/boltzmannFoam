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
    Foam::BinaryCollisionModel

Description
    Templated collision model class.

    A DSMC collision model changes the velocities of pairs of parcels. Here the
    parcels of a cell keep their velocities and exchange molecules: a model
    fills the gain G and the loss frequency nu of every parcel,

        (df/dt)_coll = G - nu f .

    collide() then restores the five collision invariants on the same nodes,

        sum_k w (1, c, |c|^2/2)_k (G - nu f)_k = 0,

    by the smallest change of the collision term in the norm given by a weight W:

        G - nu f  ->  G - nu f - W (lambda.psi),   psi = (1, C, |C|^2/2 - 3/2).

        projection
          none        no correction (diagnostics only)
          uniform     W = 1, the usual correction; acts in the empty tails too
          maxwellian  W = local Maxwellian; added to G
          weighted    W = f M/(f + M), as a change of nu by lambda.psi M/(f + M).
                      It vanishes where f does, needs no change of G, and keeps
                      the implicit update f = (inflow + G)/(outflow + nu)
                      positive as long as G and the corrected nu are. The
                      factor M/(f + M) spares molecules far outside the local
                      Maxwellian M: with W = f a few hot molecules in a cold
                      beam would carry the whole correction of the energy.

    The 5 x 5 system is built in peculiar, scaled velocities, which keeps it
    well conditioned.

    The five sums vanish for every G and nu, whatever the model and the number
    of nodes or modes: this is algebra, not a matter of resolution. The loss
    frequency does not fall below a tenth of its value; what the correction
    still asks for at such a node is added to the gain. The log has the largest
    defect of all cells before and after the correction. After it rounding is
    left, 1e-7 or less in single precision. docs/conservation.md has the proof
    and the measurements.

SourceFiles
    BinaryCollisionModel.C
    BinaryCollisionModelNew.C
\*---------------------------------------------------------------------------*/

#ifndef BinaryCollisionModel_H
#define BinaryCollisionModel_H

#include "IOdictionary.H"
#include "autoPtr.H"
#include "runTimeSelectionTables.H"
#include "Enum.H"
#include "labelPair.H"
#include "List.H"
#include "VelocityGrid.H"
#include "collisionRecord.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

//- Weight of the correction that restores the collision invariants
enum class collisionProjection { none, uniform, maxwellian, weighted };
extern const Enum<collisionProjection> collisionProjectionNames;


/*---------------------------------------------------------------------------*\
                     Class BinaryCollisionModel Declaration
\*---------------------------------------------------------------------------*/

template<class CloudType>
class BinaryCollisionModel
{
public:

    //- Types of the phase-space arrays
    typedef typename CloudType::real real;
    typedef List<real> realList;


private:

    // Private data

        //- The cloud dictionary
        const dictionary& dict_;

        // reference to the owner cloud class
        CloudType& owner_;

        //- The coefficients dictionary
        const dictionary coeffDict_;

        //- Reference temperature of the molecular diameter
        const scalar Tref_;
        const scalar scatteringAlpha_;
        const scalar angularTransport_;  // 1 - E[P2(cos chi)]


        collisionProjection projection_;

        //- Largest relative invariant defect before the correction, of all cells
        //  and of the last one, and the largest after the correction
        mutable scalar rawDefect_, cellDefect_, leftDefect_;

        //- Cells in which a node has reached the lower limit of the loss
        //  frequency, and those in which the correction has failed
        mutable label limited_, failed_;

        //- Take note of the defect that a cell keeps
        void keepsDefect(const scalar d) const
        {
            leftDefect_ = max(leftDefect_, d);
            if (d > 1e-5) ++failed_;
        }

        mutable realList work_, workG_, workNu_;


protected:

        //- Whether the correction is one of the loss frequency
        bool weighted() const
        {
            return
                projection_ == collisionProjection::weighted
             || projection_ == collisionProjection::none;
        }

        //- collide() of a pointwise() model
        void gainLossOf
        (
            const real* f,
            const gasState& s,
            real* G,
            real* nu
        ) const
        {
            const VelocityGrid<real>& grid = owner_.velocityGrid();
            FixedList<real, 1536> g;
            cellTerm t;
            describe(f, s, t);
            grid.maxwellianFactors(t.S, g.data());
            gainAt(t, g.cdata(), 0, grid.size(), G);
            std::fill(nu, nu + grid.size(), real(t.v));
        }

        //- What the last call of conserve() has done
        mutable collisionRecord last_;

        //- Fill G and nu; s is the state of f
        virtual void gainLoss
        (
            const real* f,
            const gasState& s,
            real* G,
            real* nu
        ) const = 0;

        //- Sums d of (G - nu f) psi over the parcels, psi as below. Returns
        //  the largest of them over the sum of nu f, zero if the collision
        //  term keeps mass, momentum and energy.
        scalar invariantDefect
        (
            const real* f,
            const gasState& s,
            const real* G,
            const real* nu,
            scalar* d
        ) const;

        //- State for the weight of corrections of the invariants. In a gas
        //  much colder than the grid only two nodes in each direction carry a
        //  Maxwellian; energy is then no invariant of its own beside mass and
        //  the correction could grow without limit
        gasState wide(const gasState& s) const
        {
            gasState w(s);
            w.theta = max(s.theta, sqr(0.9*owner_.velocityGrid().spacing()));
            return w;
        }

        //- Coefficients L of psi = (1, C, |C|^2/2 - 3/2), scaled with the
        //  thermal speed, with sum w W psi (L.psi) = d
        bool solveWeights
        (
            const real* W,
            const gasState& s,
            const scalar* d,
            scalar* L
        ) const;


public:

    //- Runtime type information
    TypeName("BinaryCollisionModel");

    //- Declare runtime constructor selection table
    declareRunTimeSelectionTable
    (
        autoPtr,
        BinaryCollisionModel,
        dictionary,
        (
            const dictionary& dict,
            CloudType& owner
        ),
        (dict, owner)
    );


    // Constructors

        //- Construct null from owner
        BinaryCollisionModel(CloudType& owner);

        //- Construct from components
        BinaryCollisionModel
        (
            const dictionary& dict,
            CloudType& owner,
            const word& type,
            const word& projection = "weighted"
        );


    //- Destructor
    virtual ~BinaryCollisionModel() = default;


    //- Selector
    static autoPtr<BinaryCollisionModel<CloudType>> New
    (
        const dictionary& dict,
        CloudType& owner,
        const word& entry = "BinaryCollisionModel"
    );


    // Access

        //- Return the owner cloud object
        const CloudType& owner() const;

        //- Return non-const access to the owner cloud object
        CloudType& owner();

        //- Return the dictionary
        const dictionary& dict() const;

        //- Return the coefficients dictionary
        const dictionary& coeffDict() const;

        //- Viscosity at theta = R T
        virtual scalar mu(const scalar theta) const;

        //- Temperature that the diameter of the molecules belongs to
        scalar Tref() const { return Tref_; }
        scalar scatteringAlpha() const { return scatteringAlpha_; }
        scalar angularTransport() const { return angularTransport_; }


    // Member Functions

        //- Flag to indicate whether model activates collision model
        virtual bool active() const = 0;

        //- Whether this is the full collision integral, not a relaxation model
        virtual bool full() const { return false; }

        //- Tell the model about the last evaluation of the cell that comes next
        virtual void expect(const collisionRecord& r) const {}

        //- Collision term of the parcels of one cell, G - nu f
        void collide
        (
            const real* f,
            const gasState& s,
            real* G,
            real* nu
        ) const;

        //- Keep what follow() needs of the evaluation just made
        virtual void remember
        (
            const real* f,
            const gasState& s,
            const real* nu,
            collisionRecord& r
        ) const
        {
            r = last_;
            r.made = true;
            r.modes = cellModes();
        }

        //- Between two evaluations: bring G and nu of a cell up to date with an
        //  f that has changed since, at little cost. Returns true if the cell
        //  was evaluated anew instead.
        virtual bool follow
        (
            const real* f,
            const gasState& s,
            collisionRecord& r,
            real* G,
            real* nu
        ) const
        {
            collide(f, s, G, nu);
            remember(f, s, nu, r);
            return true;
        }

        //- Restore the five collision invariants of G - nu f
        void conserve
        (
            const real* f,
            const gasState& s,
            real* G,
            real* nu
        ) const;

        //- Whether describe() and gainAt() say all about the collision term.
        //  Its two arrays over all cells and nodes need not be kept then.
        virtual bool pointwise() const { return false; }

        //- Moments of f that gain and loss depend on; pointwise() models
        virtual void describe
        (
            const real* f,
            const gasState& s,
            cellTerm& t
        ) const
        {
            NotImplemented;
        }

        //- Gain at the n nodes from k0 on, before the correction; g holds the
        //  factors of the Maxwellian of the gas; pointwise() models
        virtual void gainAt
        (
            const cellTerm& t,
            const real* g,
            const label k0,
            const label n,
            real* G
        ) const
        {
            NotImplemented;
        }

        //- collide() in two steps: all that depends on the whole of f first,
        //  with g the factors of the Maxwellians of t.S and t.W (6 x nodes()
        //  numbers), then gain and loss of any group of nodes. The numbers are
        //  those of collide().
        void prepare
        (
            const real* f,
            const gasState& s,
            cellTerm& t,
            real* g
        ) const;
        void collideAt
        (
            const real* f,
            const cellTerm& t,
            const real* g,
            const label k0,
            const label n,
            real* G,
            real* nu
        ) const;

        //- Change density, momentum and energy of f by given amounts, with a
        //  relative change of f that is linear in (1, c, c^2)
        void addConserved
        (
            real* f,
            const gasState& s,
            const scalar dRho,
            const vector& dMom,
            const scalar dE
        ) const;

        //- The same for f >= 0, which stays so: where the change of
        //  addConserved would take f below zero, f exp(L.psi) with the same
        //  moments takes its place. False, and no change, if there is none or
        //  if less than a tenth of density or temperature would be left
        bool addPositive
        (
            real* f,
            const gasState& s,
            const scalar dRho,
            const vector& dMom,
            const scalar dE
        ) const;

        //- Multiply g >= 0 by exp(L.psi), psi = 1, c, c^2, so that its
        //  density, velocity and temperature are those of s. A Maxwellian
        //  stays one. False, and no change, if the grid has no such function
        bool rescale(real* g, const gasState& s) const;

        //- Gain for given moments; only for relaxation models, which can stand
        //  in for the full collision integral between two evaluations of it
        virtual void gain
        (
            const gasState& s,
            const vector& q,
            real* G
        ) const
        {
            NotImplemented;
        }

        //- Exact relaxation rates of small stress and heat-flux perturbations,
        //  in units of p/mu
        virtual scalar stressRate() const { return 1; }
        virtual scalar heatRate() const { return 1; }

        //- Evaluations of the collision integral since the last call: pairs
        //  of the number of Fourier modes and the number of evaluations
        virtual List<labelPair> evaluations() const { return List<labelPair>(); }

        //- Largest relative defect of an invariant before the correction, since
        //  the last call
        scalar defect() const
        {
            const scalar d = rawDefect_;
            rawDefect_ = 0;
            return d;
        }

        //- The same of the last cell
        scalar cellDefect() const { return cellDefect_; }

        //- Largest relative defect that the correction has left, since the last
        //  call: rounding
        scalar defectLeft() const
        {
            const scalar d = leftDefect_;
            leftDefect_ = 0;
            return d;
        }

        //- Cells since the last call in which the loss frequency was kept at its
        //  lower limit, the rest of the correction being given to the gain
        label limited() const
        {
            const label n = limited_;
            limited_ = 0;
            return n;
        }

        //- Cells since the last call in which more than 1e-5 of the collisions is
        //  left of an invariant: no solution for the correction
        label failed() const
        {
            const label n = failed_;
            failed_ = 0;
            return n;
        }

        //- Start all these numbers anew
        void clearDefects() const
        {
            rawDefect_ = leftDefect_ = 0;
            limited_ = failed_ = 0;
        }

        //- f is old with the negative values set to zero and multiplied by a
        //  sum of the five invariants, so that it has the mass, momentum and
        //  energy of old. False if that is not possible.
        bool makePositive
        (
            const real* old,
            const gasState& s,
            real* f
        ) const;

        //- Number of modes per direction used for the last cell; 0 if none
        virtual label cellModes() const { return 0; }

        //- Measure the discrete operator on this velocity grid: relaxation of
        //  a stress and a heat-flux perturbation of a given equilibrium
        void audit(const gasState& s, Ostream& os) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#define makeBinaryCollisionModel(CloudType)                                    \
                                                                               \
    defineNamedTemplateTypeNameAndDebug                                        \
    (                                                                          \
        BinaryCollisionModel<CloudType>,                                       \
        0                                                                      \
    );                                                                         \
                                                                               \
    defineTemplateRunTimeSelectionTable                                        \
    (                                                                          \
        BinaryCollisionModel<CloudType>,                                       \
        dictionary                                                             \
    );


#define makeBinaryCollisionModelType(SS, CloudType)                            \
                                                                               \
    defineNamedTemplateTypeNameAndDebug(SS<CloudType>, 0);                     \
                                                                               \
    BinaryCollisionModel<CloudType>::                                          \
        adddictionaryConstructorToTable<SS<CloudType>>                         \
            add##SS##CloudType##ConstructorToTable_;


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "BinaryCollisionModel.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
