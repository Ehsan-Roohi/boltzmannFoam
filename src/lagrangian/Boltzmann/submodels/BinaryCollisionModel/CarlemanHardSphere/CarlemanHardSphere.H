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
    Foam::CarlemanHardSphere

Description
    Full Boltzmann collision integral for hard spheres as a discrete-velocity
    model in Carleman form, eb::Lattice of elasticHS.hpp (boltzmannFoam HS 0.7).

    Two molecules at nodes i and l of the lattice leave their collision at nodes
    j and k with i + l = j + k and (j - i).(k - i) = 0. The direction of j - i
    takes the 13 lines of the 26-point rule on the sphere, its length every
    multiple that fits into the cube. A sum over the plane through i normal to
    j - i gives the partners. Every such event keeps mass, momentum and energy,
    and both signs of an event have the same rate: the collision term conserves
    to round-off without any correction, its gain is never negative, and
    discrete Maxwellians are its equilibria.

    Grid, weights, normalisation. Needs a velocityGrid of type lattice. The
    kernel works with populations p_i = f_i h^3 [1/m^3], which contain the volume
    of the velocity cell. The rates follow from the diameter alone,

        nu = sqrt(2) pi d^2 loss(p),   gain likewise,

    with the spacing h in m/s in the weights of the planes. This is the same as
    the scaling with a mean free path 1/(sqrt(2) pi d^2 n) and a thermal speed in
    HS 0.7, for any reference density and temperature.

    The number of directions is fixed. With few nodes or a spacing near sqrt(R T)
    the relaxation rates are far from those of hard spheres; the log prints them
    for the grid of the case ("stress relaxation ... of the exact rate").

    \verbatim
    BinaryCollisionModel        CarlemanHardSphere;

    CarlemanHardSphereCoeffs
    {
        velocityGrid            // see VelocityGrid.H; no defaults
        {
            type        lattice;
            nodes       9;
            spacing     470.8;
        }
        shakhovBeta     2;      // of the predictor, see below
    }
    \endverbatim

    Predictor (shakhov.hpp). All cells are evaluated in every step unless
    solution/surrogate is Shakhov. Then, between two evaluations, fullInterval
    steps apart, the collision term is

        Q(f0) + P(f) - P(f0),   P(f) = beta nu_S (M_S[f] - f),

    with the Shakhov target M_S on the lattice. The first difference is stored
    for all nodes. It is frozen only until the next evaluation and does not
    change the solution.

SourceFiles
    CarlemanHardSphere.C
    elasticHS.hpp
    shakhov.hpp
\*---------------------------------------------------------------------------*/

#ifndef CarlemanHardSphere_H
#define CarlemanHardSphere_H

#include "BinaryCollisionModel.H"
#include "elasticHS.hpp"
#include "shakhov.hpp"
#include <memory>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
/*---------------------------------------------------------------------------*\
                      Class CarlemanHardSphere Declaration
\*---------------------------------------------------------------------------*/

template<class CloudType>
class CarlemanHardSphere
:
    public BinaryCollisionModel<CloudType>
{
    typedef typename CloudType::real real;
    typedef List<real> realList;


    // Private data

        //- The kernel, with the spacing of its nodes in m/s
        std::unique_ptr<eb::Lattice> lattice_;

        //- The predictor, on the same nodes in units of a thermal speed
        std::unique_ptr<eb::Lattice> scaled_;
        std::unique_ptr<eb::Shakhov> predictor_;

        //- Rates of the kernel to those of the stored f: sqrt(2) pi d^2 w/m
        const scalar rate_;

        //- nu_S of the predictor in 1/s for populations in units of the stored
        //  f and the thermal speed of scaled_
        scalar predictorRate_;

        //- Populations, gain and loss on the cube
        mutable eb::Arr p_, gain_, loss_, target_;

        //- Q(f0) - P(f0) of the last evaluation, in units of f per second
        mutable realList defect_;

        mutable label n_;


    // Private Member Functions

        void toCube(const real* f) const;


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
    TypeName("CarlemanHardSphere");


    // Constructors

        //- Construct from dictionary
        CarlemanHardSphere
        (
            const dictionary& dict,
            CloudType& cloud
        );


    //- Destructor
    virtual ~CarlemanHardSphere() = default;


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

        virtual scalar stressRate() const
        {
            return 1.016034;
        }

        virtual scalar heatRate() const
        {
            return 0.677356;        // 2/3 of the above
        }

        virtual List<labelPair> evaluations() const;

        virtual label cellModes() const
        {
            return lattice_->n;
        }

        //- Keep the defect of the predictor
        virtual void remember
        (
            const real* f,
            const gasState& s,
            const real* nu,
            collisionRecord& r
        ) const;

        virtual bool follow
        (
            const real* f,
            const gasState& s,
            collisionRecord& r,
            real* G,
            real* nu
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "CarlemanHardSphere.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
