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
    Foam::VelocityGrid

Description
    The parcels of a cell: a uniform grid of molecular velocities. Each full
    collision integral has its own type of grid, with its own nodes, weights and
    Maxwellians. A case runs on one grid; nothing is transferred between two.

    type ball, for HardSphere (fast spectral method) and the relaxation models.
    The nodes belong to a periodic cube of nodes^3 points and half width L
    around a centre velocity, offset by half a cell so that no node has a zero
    component when the centre is zero. Only the nodes inside a ball are stored
    and moved. The cube of the collision integral has to be larger than the
    support of f to avoid aliasing, but f is negligible in most of it.

    In an empty mesh direction without any velocity in the case, f is even in
    that velocity component: only one half of the nodes is stored, with twice
    the weight. (Plane Couette flow with the walls moving along an empty
    direction is not of this kind; the cloud checks the velocity fields.)
    Maxwellians are sampled where the spacing is below sqrt(R T).

    type lattice, for CarlemanHardSphere and the relaxation models. All nodes of
    a cube of nodes^3 points are stored and used, at (i - (nodes - 1)/2) spacing
    plus a shift in x; with an odd number a node lies at zero. Pairs of nodes
    collide into pairs of nodes, so there is no padding and no symmetry. A
    Maxwellian is the distribution of largest entropy on each axis that has the
    density, mean velocity and temperature asked for in the sums over the nodes.

    The sums over the nodes on one side of zero, at a wall, are less exact than
    those over all nodes. See VelocityJumps.H for "oneSidedFluxes corrected".

    f is stored in units of f0 = rhoRef/a^3, a^2 = R Tref, and the weights
    carry the factor f0, so that sums over the nodes are in SI units while the
    stored numbers stay in the range of single precision.

    Nodes are grouped in bins of similar direction. Every bin has its own
    upwind cell order in the transport sweeps.

    All entries are optional. The defaults follow from the free stream, the
    walls and the start state. With T0 the highest temperature, total or wall,
    Tw the lowest wall temperature, and U, T the free stream:

    \verbatim
    velocityGrid                    // all in m/s
    {
        type        ball;           // default for all but CarlemanHardSphere
        centre      (0 0 0);        // default: U/8
        radius      1000;           // default: 4.5 sqrt(R T0) in hypersonic to
                                    // 6 sqrt(R T0) in isothermal flow, about
                                    // the centre, and all of the free stream
        spacing     100;            // default: 0.65 sqrt(R Tw), and 0.65
                                    // (isothermal) to 1.2 (hypersonic) times
                                    // sqrt(R T)
        halfWidth   1650;           // of the cube, at least; default: 1.65
                                    // times the radius
        refineBins  yes;            // split octants by the dominant component;
                                    // default: yes in three dimensions, no in
                                    // a plane
        blockNodes  512;            // nodes of a bin at most
        oneSidedFluxes corrected;   // default; or plain; or limited: corrected
                                    // as far as f stays positive (steady runs)
    }

    velocityGrid                    // no defaults
    {
        type        lattice;
        nodes       9;              // per direction, 5 to 65
        spacing     470;
        shift       0;              // of the centre, in x
        oneSidedFluxes corrected;   // needs an even number of nodes
    }
    \endverbatim

SourceFiles
    VelocityGrid.C
\*---------------------------------------------------------------------------*/

#ifndef VelocityGrid_H
#define VelocityGrid_H

#include "vector.H"
#include "symmTensor.H"
#include "labelList.H"
#include "scalarField.H"
#include "vectorList.H"
#include "labelVector.H"
#include "FixedList.H"
#include "Ostream.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

//- Density, velocity and theta = R T of the gas in one cell
struct gasState
{
    scalar rho;
    vector U;
    scalar theta;
};


//- Moments up to the heat flux
struct gasMoments
{
    gasState s;
    symmTensor P;       // int C C f
    vector q;           // int C |C|^2/2 f
};


//- Temperatures (as theta = R T) and velocities that occur in a case
struct caseScales
{
    bool walls, inflow;
    scalar thetaMax;            // total temperature of the gas, walls
    scalar thetaWall;           // coldest wall
    gasState freeStream;        // mean over the inflow, or the start state
    bool uniform;               // the same on all faces of the inflow
    vector U;                   // largest velocity, for the centre of the grid
};


//- What a velocity grid is built from [m/s]
struct velocityGridSize
{
    vector centre;
    scalar radius, spacing, halfWidth;
    bool refineBins;
    label blockNodes;           // nodes of a bin at most
    label nodes;                // per direction of a lattice, 0 for a ball
};


/*---------------------------------------------------------------------------*\
                        Class VelocityGrid Declaration
\*---------------------------------------------------------------------------*/

template<class Real>
class VelocityGrid
{
public:

    typedef Real real;
    typedef List<Real> realList;


private:

    // Private data

        //- Reference thermal speed and unit of the stored f
        scalar a_, f0_;

        //- All nodes of the cube, Maxwellians with matched moments
        const bool lattice_;

        label Nv_;
        scalar L_, Rt_, h_;
        vector centre_;

        //- Components in which f is even and only one half is stored
        FixedList<bool, 3> even_;

        //- Components in which the gas moves
        FixedList<bool, 3> solved_;

        //- Node coordinates of the cube in each direction
        FixedList<scalarField, 3> line_;

        //- Stored nodes, in double and in Real
        scalarField cx_, cy_, cz_;
        realList rx_, ry_, rz_;

        scalar w_;
        labelList ix_, iy_, iz_, cube_, stored_;

        //- Scatter list: cube[scatterTo_[i]] = f[scatterFrom_[i]]
        labelList scatterTo_, scatterFrom_;

        //- Direction bins: nodes [binStart[b], binStart[b+1])
        labelList binStart_;
        vectorList binDir_;

        //- Index of the node with component d reversed (specular reflection)
        FixedList<labelList, 3> mirror_;


    // Private Member Functions

        //- exp(-(v - U)^2/(2 theta)) on the nodes of one axis, with a linear
        //  and a quadratic correction of the exponent if the gas is so cold
        //  that sums over the nodes would miss its density, mean or variance
        void axisWeights
        (
            const direction d,
            const scalar U,
            const scalar theta,
            Real* g
        ) const;


public:

    // Constructors

        VelocityGrid
        (
            const velocityGridSize& size,
            const labelVector& geometricD,      // -1 for empty directions
            const FixedList<bool, 3>& even,     // f is even in this component
            const scalar thetaRef,
            const scalar rhoRef
        );


    // Member Functions

        // Sizes and access

            //- Number of stored nodes: parcels per cell
            label size() const { return cx_.size(); }

            bool lattice() const { return lattice_; }
            label nodes() const { return Nv_; }
            label cubeSize() const { return Nv_*Nv_*Nv_; }
            scalar halfWidth() const { return L_; }
            scalar radius() const { return Rt_; }
            scalar spacing() const { return h_; }
            scalar thermalSpeed() const { return a_; }
            scalar f0() const { return f0_; }
            const vector& centre() const { return centre_; }
            bool even(const label d) const { return even_[d]; }
            bool solved(const label d) const { return solved_[d]; }

            const scalarField& cx() const { return cx_; }
            const scalarField& cy() const { return cy_; }
            const scalarField& cz() const { return cz_; }
            const realList& rx() const { return rx_; }
            const realList& ry() const { return ry_; }
            const realList& rz() const { return rz_; }
            vector c(const label k) const
            {
                return vector(cx_[k], cy_[k], cz_[k]);
            }

            //- Weight of a node, the same for all, with the factor f0
            scalar w() const { return w_; }

            //- Place of a stored node in the cube, (ix nodes + iy) nodes + iz
            const labelList& cube() const { return cube_; }

            //- Coordinate of node j of the cube in direction d
            scalar line(const label d, const label j) const
            {
                return line_[d][j];
            }

            //- Stored node at a place in the cube, or its image in an even
            //  direction; -1 where f is not stored
            label stored(label i, label j, label k) const
            {
                if (even_[0] && 2*i < Nv_) i = Nv_ - 1 - i;
                if (even_[1] && 2*j < Nv_) j = Nv_ - 1 - j;
                if (even_[2] && 2*k < Nv_) k = Nv_ - 1 - k;
                return stored_[(i*Nv_ + j)*Nv_ + k];
            }

            label nBins() const { return binDir_.size(); }
            label binStart(const label b) const { return binStart_[b]; }
            const vector& binDirection(const label b) const
            {
                return binDir_[b];
            }

            //- Mirror map of component d; empty if the grid is not symmetric
            const labelList& mirror(const label d) const { return mirror_[d]; }


        // Transfer to the cube

            //- Stored values to the full cube (zero outside the ball)
            void scatter(const Real* f, Real* cube) const;

            //- Full cube to stored nodes
            void gather(const Real* cube, Real* f) const;


        // Moments

            gasState state(const Real* f) const;
            vector heatFlux(const Real* f, const gasState& s) const;
            gasMoments moments(const Real* f) const;

            //- Moments of the gas on a wall with the unit normal n, where f
            //  jumps at c.n = 0. A node close to that plane counts with the part
            //  of the velocity space on its own side: its cell and what the cells
            //  of its neighbours across the plane leave there. Whole cells would
            //  give values that go up and down with the direction of n.
            gasMoments moments(const Real* f, const vector& n) const;


        // Equilibrium

            //- Maxwellian on the stored nodes. Its discrete density, mean
            //  velocity and temperature are those of s: sampled where the
            //  spacing of a ball resolves the thermal speed, corrected in a
            //  colder gas and on a lattice.
            void maxwellian(const gasState& s, Real* M) const;

            //- Its factors on the three axes, 3 nodes() numbers
            void maxwellianFactors(const gasState& s, Real* g) const;

            //- The same Maxwellian from them on the n stored nodes from k0 on
            void maxwellian
            (
                const gasState& s,
                const Real* g,
                const label k0,
                const label n,
                Real* M
            ) const;

            //- The same on the nodes of one direction bin, without the factor
            //  rho/(2 pi theta)^1.5/f0: exp(-|c - U|^2/(2 theta))
            void maxwellianBin
            (
                const label b,
                const vector& U,
                const scalar theta,
                Real* M
            ) const;


        void write(Ostream& os) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "VelocityGrid.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
