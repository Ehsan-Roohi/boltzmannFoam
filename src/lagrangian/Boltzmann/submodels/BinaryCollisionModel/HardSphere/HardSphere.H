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
    Foam::HardSphere

Description
    Full Boltzmann collision integral for hard spheres, evaluated with the fast
    spectral method (fastSpectralHardSphere.H). The kernel constant d^2/m comes
    from the diameter and mass of the molecule; omega must be 0.5. For molecules
    whose viscosity goes with another power of the temperature there is
    VariableHardSphere, which uses this class with a cross-section
    pi d^2 kernel_ g^(-2 soft_).

    \verbatim
    HardSphereCoeffs                    // all optional
    {
        modeSpacing     0.65;           // of the Fourier modes, in units of the
                                        // thermal speed sqrt(R T) of the cell
        modes           32;             // or a fixed number per direction
        angularRule     50;             // Lebedev points: 26, 50, 86, 110, or
                                        // (4 8) for Gauss x uniform on the half
                                        // sphere
        cutoff          1500;           // relative speed [m/s]; default 1.5
                                        // times the radius of the velocityGrid
        defectTolerance 2e-3;           // of the discrete operator, see below
        projection      weighted;       // none | uniform | maxwellian
        beamLimit       1.05;           // spacing of the nodes, in units of the
                                        // width of a peak in f, above which the
                                        // peak is treated apart; 0: never
        exactMoments    yes;            // stress, heat flux and fourth moment
                                        // of the gain, see below
        equilibriumTolerance 1e-5;      // cells closer to equilibrium than this
                                        // use the Shakhov form
    }
    \endverbatim

    Number of modes. The box of the Fourier modes is the same for all cells, set
    by the hottest gas and the largest velocity. The spacing 2L/N that a cell
    needs follows from its own thermal speed: with 0.65 sqrt(R T) the viscosity
    and the thermal conductivity of the discrete operator are within 0.2 % of
    the exact ones, with 0.83 sqrt(R T) the conductivity is 4 % off. Every cell
    starts with the smallest N that is fine enough: few modes in a hot shock
    layer, more in the cold gas next to a wall. The exact operator keeps mass,
    momentum and energy and has a positive gain. If the discrete one misses this
    by more than defectTolerance times the loss, ripples of the gain counted
    with their energy, the evaluation is repeated with more modes.

    Gas that needs more modes than there are nodes: what the operator makes of
    the collisions of the gas with itself in equilibrium, which have no effect
    in reality, is subtracted. This is a^2 Q(M0) in a uniform free stream, with M0
    its unit Maxwellian and a its share in f, and Q(M) of the local Maxwellian
    otherwise.

    Ripples. Where the gain is nearly zero the spectral one is positive and
    negative in turn. Without its negative half it would be a source of fast
    molecules, and these carry heat. What is cut off is therefore taken from the
    neighbours, block by block (fillNegative).

    Stress, heat flux and fourth moment. Hard spheres scatter evenly in all
    directions. A pair with the relative velocity g and the mean velocity V
    thereby loses the stress (g g - g^2/3)/2 per unit mass, the sum of c |c|^2
    changes by - (g g - g^2/3).V and that of |c|^4 by 2 (g^2 V^2/3 - (g.V)^2).
    The sums over all pairs are convolutions with |g| and |g|^3 and take five
    transforms, against the thirty of a gain. The gain is multiplied by a
    polynomial that gives it exactly these moments, besides mass, momentum and
    energy. Viscosity and heat conduction do then not depend on the number of
    modes, and what is left of its error is in moments beyond these fourteen.

    Cold beams. A hypersonic free stream is colder than the shock layer by a
    factor M^2/3 and may be narrower than the spacing of the nodes. A spectral
    operator turns such a peak into noise. The peak is taken out of f, f = B + r:
      - collisions of r with itself come from the spectral method;
      - collisions of r with B: molecules of one velocity U scatter those of r
        such that the gain at c is, for hard spheres,
            2 sigma rho_B/(pi m |c - U|) int r dS
        over the plane through c normal to c - U (Carleman's form of the
        integral). 1/|c - U| is averaged over the thermal motion in the beam.
        The loss of r uses the exact collision frequency of a Maxwellian;
      - collisions of B with itself are those of a gas close to equilibrium and
        follow the Shakhov model with the hard-sphere viscosity.
    This is done where the nodes are too coarse for the width of the peak
    (beamLimit), and where the full operator still misses the invariants by more
    than ten times defectTolerance. The free stream itself is preserved. As the
    beam is scattered its share goes to zero and the full operator is left.

    In a flow that is symmetric in vy or vz, directions of the angular rule that
    are mirror images of each other are evaluated once.

SourceFiles
    HardSphere.C
    fastSpectralHardSphere.H
    fastSpectralHardSphere.C
\*---------------------------------------------------------------------------*/

#ifndef HardSphere_H
#define HardSphere_H

#include "BinaryCollisionModel.H"
#include "DynamicList.H"
#include "fastSpectralHardSphere.H"
#include <memory>
#include <vector>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
/*---------------------------------------------------------------------------*\
                          Class HardSphere Declaration
\*---------------------------------------------------------------------------*/

template<class CloudType>
class HardSphere
:
    public BinaryCollisionModel<CloudType>
{
    typedef typename CloudType::real real;
    typedef List<real> realList;
    typedef ::kinetic::fastSpectralHardSphere<real> fsm;


    //- Operator with a given number of Fourier modes
    struct level
    {
        label N;
        std::unique_ptr<fsm> op;
        std::unique_ptr<typename fsm::workspace> ws;
        realList D0;                    // residue of the free stream
        label n;                        // evaluations since the last report
    };

    //- Part of f in a narrow peak
    struct beam
    {
        scalar rho, theta;
        vector U;
        DynamicList<label> k;           // nodes
        DynamicList<scalar> f;          // and the share of f on them
    };


    // Private data

        //- Numbers of modes that can be used, and the operators made so far
        labelList modes_;
        mutable std::vector<level> levels_;

        const scalar modeSpacing_, cutoff_, eqTol_, defectTol_, beamLimit_;
        const bool exact_;

        //- The total cross-section is pi d^2 kernel_ g^(-2 soft_), soft_ =
        //  omega - 1/2. Zero and 1 for hard spheres.
        const scalar soft_, kernel_;
        const label terms_;

        //- <|v - u|^(1 - 2 soft_)> over a Maxwellian of the molecules u at rest
        //  with unit 2 theta, for speeds v in steps of speedStep
        scalarList meanPower_;
        static constexpr scalar speedStep = 0.02;

        //- Scratch arrays: cube, and stored nodes
        mutable realList Gc_, nuc_, GM_, nuM_, M_, r_, out_;
        //- Blocks of nodes for the ripples of the gain
        mutable label blockWidth_;
        mutable labelList block_;
        mutable scalarList up_, down_;
        mutable beam peak_;
        mutable label lastModes_;
        mutable scalar lastNoise_;

        //- Modes with which to begin in the next cell; 0 for those that its
        //  temperature asks for
        mutable label begin_;

        //- Modes of the last evaluation of the next cell, 0 if unknown
        mutable label previous_;

        //- Modes with which the beam of this cell was evaluated last, or 0
        mutable label beamModes_;

        //- Way in which the next cell was evaluated last: it changes only when
        //  the state has moved clearly beyond the limit, or cells close to one
        //  would go back and forth
        enum class way { unknown, relaxation, beam, full, finest };
        mutable way before_;
        static way wayOf(const collisionRecord& r)
        {
            return
                !r.made ? way::unknown
              : r.modes < 0 ? way::beam
              : r.modes == 0 ? way::relaxation : way::full;
        }

        //- True for a cell that has gone back and forth between two ways: it
        //  splits off a beam as long as there is one
        mutable bool split_;
        mutable DynamicList<label> near_;

        //- Uniform free stream: state, unit Maxwellian and its core
        bool beam_;
        gasState b_;
        realList M0_;
        labelList core_;
        scalar coreNorm_;


    // Private Member Functions

        static ::kinetic::angularRule rule(const dictionary& dict);

        //- Operator with N modes; made when it is needed first
        level& operatorFor(const label N) const;

        //- Discrete operator on the stored nodes
        void apply(level& l, const real* f, real* G, real* nu) const;

        //- Remove the negative values of a gain from N modes
        void fillNegative(const label N, real* G) const;

        //- Amplitude of the free stream in f
        scalar amplitude(const real* f) const;

        //- Defect of the invariants or negative part of the gain, whichever is
        //  larger, over the loss: zero for the exact operator
        scalar noise
        (
            const real* f,
            const gasState& s,
            const real* G,
            const real* nu
        ) const;

        //- G = keep G + share nu M (1 + heat flux term), nu = p/mu, for a gas
        //  close to s
        void shakhovForm
        (
            const gasState& s,
            const real* M,
            const vector& q,
            real* G,
            const scalar keep = 0,
            const scalar share = 1
        ) const;

        //- Find a peak narrower than the spacing of the nodes over limit; with
        //  weaker conditions if the cell had one before
        bool findBeam
        (
            const real* f,
            const gasState& s,
            const scalar limit,
            beam& b,
            const bool had = false
        ) const;

        //- Gain and loss frequency where the nodes do not resolve the gas; the
        //  Shakhov form is kept a little longer in a cell that had it
        void coldGainLoss
        (
            const real* f,
            const gasState& s,
            const beam& b,
            real* G,
            real* nu,
            const bool relaxed
        ) const;

        //- Table meanPower_
        void setMeanPower();

        //- Collision frequency of a molecule in the gas of the beam alone
        void frequencyWith(const beam& b, real* nu) const;

        //- Add the frequency nuB with the beam to that with the rest
        void totalFrequency
        (
            const real* f,
            const beam& b,
            const real* nuB,
            real* nu
        ) const;

        //- Loss frequency alone, a single convolution, found the way the last
        //  evaluation of this cell with these modes has done it. With negative
        //  modes the beam is left in peak_; false if there is none any more.
        bool frequency
        (
            const real* f,
            const gasState& s,
            const label modes,
            real* nu
        ) const;

        //- Heat flux inside a beam whose Maxwellian is MB
        vector beamHeatFlux(const beam& b, const real* MB) const;

        //- Moments of nu f, for modes < 0 without the beam peak_ colliding with
        //  itself
        gasMoments lost
        (
            const real* f,
            const real* nu,
            const label modes
        ) const;

        //- Give a gain the mass, momentum and energy of the molecules out that
        //  the loss removes. False if that cannot be done
        bool matchGain(const gasState& s, const real* out, real* G) const;

        //- Add the share of a model of the gain in terms of these moments
        void addModelGain
        (
            const gasMoments& lost,
            const scalar share,
            real* G
        ) const;

        //- Give the scattered molecules G the mass, momentum and energy of the
        //  colliding ones and the stress, heat flux and fourth moment that
        //  isotropic scattering of all pairs leaves. r are the molecules without those of
        //  the beam b, if there is one, and nu their frequency with each other;
        //  out are the molecules that collide.
        bool exactMoments
        (
            level& l,
            const real* r,
            const real* nu,
            const beam* b,
            const real* out,
            real* G
        ) const;

        //- Add the gain from collisions of the molecules r (on the cube) with
        //  a narrow beam
        void addBeamGain(const real* r, const beam& b, real* G) const;

        //- Gain and loss frequency of f = beam + rest
        void beamGainLoss
        (
            const real* f,
            const gasState& s,
            const beam& b,
            real* G,
            real* nu
        ) const;


protected:

        //- Gain and loss frequency of one cell
        virtual void gainLoss
        (
            const real* f,
            const gasState& s,
            real* G,
            real* nu
        ) const;



public:

    //- Runtime type information
    TypeName("HardSphere");


    // Constructors

        //- Construct from dictionary; type is that of a derived model
        HardSphere
        (
            const dictionary& dict,
            CloudType& cloud,
            const word& type = typeName
        );


    //- Destructor
    virtual ~HardSphere() = default;


    // Member Functions

        //- Flag to indicate whether model activates collision model
        virtual bool active() const
        {
            return true;
        }

        //- The full collision integral
        virtual bool full() const
        {
            return true;
        }

        // First-Sonine matrix elements; mu is the full viscosity, 1.016034 times
        // its first approximation for hard spheres, see constantProperties::muRef

        virtual scalar stressRate() const
        {
            return 1 + 0.016034*sqr(1 - 2*soft_);
        }

        virtual scalar heatRate() const
        {
            return 2.0/3.0*stressRate();
        }

        //- Modes per direction in the last cell; negative with a beam
        virtual label cellModes() const { return lastModes_; }

        //- Evaluate the next cell the way it was done last, unless its state is
        //  clearly beyond the limit for that, and begin with the number of modes
        //  that was sufficient, or one less if they were plenty
        virtual void expect(const collisionRecord& r) const;

        //- Keep the moments of the loss, and the beam if there is one
        virtual void remember
        (
            const real* f,
            const gasState& s,
            const real* nu,
            collisionRecord& r
        ) const;

        //- Between two evaluations the loss frequency is evaluated anew, which
        //  takes a single convolution. The last gain gets the change of a
        //  model of the gain: a Maxwellian with the mass, momentum and energy
        //  of the molecules that the loss removes, with the share of their
        //  stress and heat flux that collisions between hard spheres leave,
        //  and the Shakhov form for collisions inside a beam. Once f does not
        //  change any more this adds nothing, so that the solution is that of
        //  the full integral.
        virtual bool follow
        (
            const real* f,
            const gasState& s,
            collisionRecord& r,
            real* G,
            real* nu
        ) const;

        //- Evaluations since the last call, by number of modes
        virtual List<labelPair> evaluations() const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "HardSphere.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
