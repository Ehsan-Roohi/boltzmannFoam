// SPDX-License-Identifier: GPL-3.0-or-later
#include "../src/lagrangian/Boltzmann/submodels/BinaryCollisionModel/BinaryCollisionModel/PositiveMoments.H"
#include <array>
#include <cassert>
#include <iostream>

struct Grid
{
    std::array<double, 6> x{{1,-1,0,0,0,0}}, y{{0,0,1,-1,0,0}}, z{{0,0,0,0,1,-1}};
    int size() const { return 6; }
    bool even(int) const { return false; }
    double w() const { return 1; }
    const auto& cx() const { return x; }
    const auto& cy() const { return y; }
    const auto& cz() const { return z; }
};
struct State { double rho; double U[3]; double theta; };
template<class T> void test()
{
    using Foam::positiveMoments::commit;
    Grid grid;
    State goal{6,{0,0,0},1./3};
    std::array<T,6> old{{2,2,2,2,2,2}}, x{{1,1,1,1,1,1}};
    const auto saved = old;
    auto apply = [&](bool solved)
    {
        return commit(grid,old.data(),x.data(),goal,[=]{ return solved; });
    };
    // All nodes on a sphere: the energy row is dependent on the mass
    // row. Simulate a failed weight solve with a nonzero requested change.
    assert(!apply(false) && old == saved);
    for (int i=0;i<3;++i)
    {
        x.fill(1); x[2*i] += T(.25); x[2*i+1] -= T(.25);
        assert(!apply(true) && old == saved);
    }
    x.fill(1); goal.theta = 0.4;
    assert(!apply(true) && old == saved);
    goal.theta = 1./3;
    x.fill(2);
    assert(!apply(true) && old == saved);
    x.fill(1);
    for (T v : {T(-1),std::numeric_limits<T>::quiet_NaN(),std::numeric_limits<T>::infinity()})
    {
        x[0] = v;
        assert(!apply(true) && old == saved);
    }
    x.fill(1);
    assert(apply(true) && old == x);
}
int main()
{
    test<float>(); test<double>();
    std::cout << "Stored moments and failed-solve handling passed\n";
}
