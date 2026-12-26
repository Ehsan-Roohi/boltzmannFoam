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
    Foam::VelocityJumps

Description
    Fluxes of a distribution function that jumps on a plane in velocity space.

    At a wall with the normal n the molecules that arrive and those that leave
    have different distributions: f jumps where c.n = 0, and in a rarefied gas it
    still does so at a distance from the wall. The sums over the nodes, almost
    exact for a smooth f, then have an error of second order in the spacing h. For
    a wall normal to an axis, with the first node at the distance a h from zero,
    the flux int c.n f dc is wrong by

        -h^2/2 B2(a) J,      B2(a) = a^2 - a + 1/6

    (Euler and Maclaurin), J = f(0+) - f(0-): by + h^2/24 J for nodes half a
    spacing off zero and by - h^2/12 J with a node at zero. For one half of a gas
    at rest that is a share of h^2/(24 R T) or h^2/(12 R T). For an oblique wall
    the error changes its sign with the angle.

    This class adds the missing part. The nodes are taken as lines along the axis
    d that is closest to n. The plane cuts each line at a known place, and there
    the three nodes next to it on the fuller side get the fluxes

        n_d (n.S) W_i J,     i = 1, 2, 3

    through a face with the area vector S. The shares W follow from the terms B2,
    B3 and B4 with the distance of the first node from the plane, so that the sums
    for mass, normal momentum and energy are right to the order h^4. Where f falls
    so fast that this would take more than half of the flux of the second or third
    node, the first one gets a larger part, in the limit all of it. The jump
    comes from the logarithms of f at the two nodes next to the plane on both
    sides: a common slope and, on each side, a parabola. So it is zero for any
    Maxwellian, small of the order h^3 for a smooth f, whose fluxes stay those of
    the plain sums, and nearly right for two different halves.

    If n is an axis, the jumps on the planes normal to the other axes count as
    well: in a corner, or at an open boundary, f can jump there too.

    If the first coefficient can consume more than half the normal speed,
    bound the jump by the available first-node population. Pass a fraction
    of the missing leading flux to the next node on that side, weighted by
    the fourth power of the positive contrast and bounded by its budget.
    The local quadrature order quoted above assumes no active limiter.

    A node that lies on the plane belongs to neither side and is left out. The
    remaining nodes are then a full spacing away, and the correction is less
    exact: use grids without nodes at zero.

SourceFiles
    VelocityJumps.C
\*---------------------------------------------------------------------------*/

#ifndef VelocityJumps_H
#define VelocityJumps_H

#include "VelocityGrid.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

template<class Real>
class VelocityJumps
{
    typedef List<Real> realList;

    // Private data

        //- Lines along one axis
        struct family
        {
            //- Flux of a unit jump and share, n_d n
            vector along;

            //- What each node carries, ordered by the nodes: the number of one of
            //  the values of jumps(), the sign with which it counts here, and
            //  the share of the node
            labelList node, jump;
            realList side, W;

            //- First entry of each bin of directions, and the end
            labelList binStart;
        };
        List<family> families_;

        //- Three nodes on each side for each line; the first one again where the
        //  second or third is missing, which has_ marks with a 0
        labelList p1_, p2_, p3_, m1_, m2_, m3_;
        realList hasP2_, hasP3_, hasM2_, hasM3_;

        //- Coefficients of each line: distances of the first nodes, weights of
        //  the extrapolations and slopes, next term of the series
        realList a_, b_, ca_, cb_, sa_, sb_, half_, warm_;

        //- Own velocity of the second and third node over twice their share, for
        //  both sides
        realList limP2_, limP3_, limM2_, limM3_;

        // Lines with a grazing node and the budget of the next node
        labelList grazingLine_, grazingNode_, nextNode_;
        realList grazingCap_, totalWeight_, nextWeight_, nextCap_;

        //- Largest ln f(0) - ln f(first node), before the weight, to allow for
        Real most_;


public:

    // Constructors

        //- For a plane with the unit normal n
        VelocityJumps(const VelocityGrid<Real>& grid, const vector& n);


    // Member Functions

        label nFamilies() const { return families_.size(); }

        //- Number of values that jumps() fills
        label size() const { return 2*p1_.size() + grazingLine_.size(); }

        //- The jumps of f: value 2 l is the one on line l, 2 l + 1 the same times
        //  the limiter of the terms of higher order. The nodes on the positive
        //  side carry it if it is positive, and those on the other if it is not.
        //  The tail contains one signed flux transfer per grazing node.
        void jumps(const Real* f, Real* J) const;

        //- Add what the nodes of bin b carry through a face with the area vector
        //  S in a gas with the jumps J to r, and subtract it from s if there is
        //  one; both count the nodes from the start of the bin at k0
        void addToBin
        (
            const label b,
            const label k0,
            const Real* J,
            const vector& S,
            Real* r,
            Real* s
        ) const;

        //- The same for all nodes and the sum over them
        void add(const Real* J, const vector& S, scalar* g) const;
        scalar sum(const Real* J, const vector& S) const;
};

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "VelocityJumps.C"
#endif

#endif

// ************************************************************************* //
