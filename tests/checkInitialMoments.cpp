// The fit of InitialMoments.H alone, without OpenFOAM: gases whose answer is known, and
// everything that has to fail with its name.
//
// checkInitialMoments            exit code 1 if a check has failed
// checkInitialMoments sweep      33 Maxwellians on balls of velocities, one line for each
#include "InitialMoments.H"
#include <cstdio>
#include <cstring>
#include <functional>
#include <limits>
#include <random>
using namespace Foam::initialMoments;

typedef std::vector<double> List;
struct Nodes { List v[3]; int size() const { return int(v[0].size()); } void add(double x, double y, double z) { v[0].push_back(x); v[1].push_back(y); v[2].push_back(z); } };

static int bad = 0;
static void check(const char* what, const bool ok, const double number = 0)
{
    std::printf("  %-66s %9.1e  %s\n", what, number, ok ? "ok" : "FAILED");
    if (!ok) ++bad;
}

// f on nodes with their own weights; the answer is in f
template<class Real>
static record run(const Nodes& x, const List& w, std::vector<Real>& f, const target& t, const bool even[3],
                  const controls& c = controls(), cellFit* keep = nullptr)
{
    cellFit own(c), &fit = keep ? *keep : own;
    record a;
    a.status = fit.setTarget(t, x.size(), [&](int k, int d) { return x.v[d][k]; }, [&](int k) { return w[k]; }, even);
    if (good(a.status)) a = fit.match(f.data(), true);
    return a;
}

// Largest of the five residuals, formed here and in extended precision
static double independent(const Nodes& x, const List& w, const List& f, const target& t)
{
    long double r[5] = {-1, 0, 0, 0, 0};
    for (int k = 0; k < x.size(); ++k)
    {
        const long double q = (long double)(w[k])*f[k]/t.rho, s = std::sqrt((long double)(t.theta));
        long double c2 = 0;
        r[0] += q;
        for (int d = 0; d < 3; ++d) { const long double C = (x.v[d][k] - t.U[d])/s; r[1 + d] += q*C; c2 += C*C; }
        r[4] += q*(c2 - 3)/2;
    }
    double most = 0;
    for (const long double a : r) most = std::max(most, double(std::fabs(a)));
    return most;
}

static const bool none[3] = {false, false, false};

static Nodes shells(const std::vector<double>& radii)
{
    Nodes x;
    for (const double r : radii) for (int d = 0; d < 3; ++d) for (int s = 1; s > -2; s -= 2)
        x.add(d == 0 ? s*r : 0, d == 1 ? s*r : 0, d == 2 ? s*r : 0);
    return x;
}

static Nodes ball(const double R, const double h)
{
    Nodes x;
    const int n = 2*int(std::ceil(R/h) + 1);
    for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) for (int k = 0; k < n; ++k)
    {
        const double a = (i - .5*(n - 1))*h, b = (j - .5*(n - 1))*h, c = (k - .5*(n - 1))*h;
        if (a*a + b*b + c*c <= R*R) x.add(a, b, c);
    }
    return x;
}

static void manufactured()
{
    std::printf("U1, U2: a positive solution that is known\n");
    // Inner nodes 1/18, outer 1/9: mass 1, no momentum, mean square 3
    const Nodes x = shells({1, 2});
    const target t = {1, {0, 0, 0}, 1};
    const double l[5] = {.03, -.05, .07, .02, -.04};
    List p(12), q(12), one(12, 1);
    auto seed = [&](const double* a)
    {
        for (int k = 0; k < 12; ++k)
        {
            p[k] = k < 6 ? 1./18 : 1./9;
            const double c2 = x.v[0][k]*x.v[0][k] + x.v[1][k]*x.v[1][k] + x.v[2][k]*x.v[2][k];
            q[k] = p[k]*std::exp(-(a[0] + a[1]*x.v[0][k] + a[2]*x.v[1][k] + a[3]*x.v[2][k] + a[4]*(c2 - 3)/2));
        }
    };
    auto distance = [&](const List& f, const List& w)
    {
        double m = 0;
        for (int k = 0; k < 12; ++k) m = std::max(m, std::fabs(f[k]*w[k] - p[k]));
        return m;
    };
    seed(l);
    List f = q;
    record a = run(x, one, f, t, none);
    check("shares found", a.status == outcome::fitted && distance(f, one) <= 1e-12, distance(f, one));
    check("their residuals, formed independently", independent(x, one, f, t) <= 1e-12, independent(x, one, f, t));
    const List before = f;
    a = run(x, one, f, t, none);
    check("a second fit changes nothing", a.status == outcome::unchanged && f == before);

    // Other order, weights of their own, another density
    std::mt19937 random(7);
    std::vector<int> order(12);
    for (int k = 0; k < 12; ++k) order[k] = k;
    std::shuffle(order.begin(), order.end(), random);
    Nodes y; List w(12), g(12), wanted(12);
    const target u = {2.5, {0, 0, 0}, 1};
    for (int k = 0; k < 12; ++k)
    {
        const int o = order[k];
        y.add(x.v[0][o], x.v[1][o], x.v[2][o]);
        w[k] = .3 + .1*k;
        g[k] = 2.5*q[o]/w[k];
        wanted[k] = 2.5*p[o]/w[k];
    }
    a = run(y, w, g, u, none);
    double m = 0;
    for (int k = 0; k < 12; ++k) m = std::max(m, std::fabs(g[k] - wanted[k])*w[k]/2.5);
    check("permuted nodes, unequal weights, density 2.5", a.status == outcome::fitted && m <= 1e-12, m);

    // Moved and heated: the same shares
    Nodes z; const target v = {1, {300, -200, 50}, 4e4};
    for (int k = 0; k < 12; ++k) z.add(300 + 200*x.v[0][k], -200 + 200*x.v[1][k], 50 + 200*x.v[2][k]);
    f = q;
    a = run(z, one, f, v, none);
    check("the same gas in motion, in m/s", a.status == outcome::fitted && distance(f, one) <= 1e-12, distance(f, one));

    // Half of the nodes in y and z
    const double s[5] = {.03, -.05, 0, 0, -.04};
    seed(s);
    const bool even[3] = {false, true, true};
    Nodes half; List hw, hf, full = q;
    for (int k = 0; k < 12; ++k)
    {
        if (x.v[1][k] < 0 || x.v[2][k] < 0) continue;
        half.add(x.v[0][k], x.v[1][k], x.v[2][k]);
        hw.push_back(x.v[1][k] > 0 || x.v[2][k] > 0 ? 2 : 1);
        hf.push_back(q[k]);
    }
    run(x, one, full, t, none);
    a = run(half, hw, hf, t, even);
    m = 0;
    for (int k = 0, i = 0; k < 12; ++k)
    {
        if (x.v[1][k] < 0 || x.v[2][k] < 0) continue;
        m = std::max(m, std::fabs(full[k] - hf[i++]));
    }
    check("one half of the nodes against all", a.status == outcome::fitted && m <= 1e-12, m);
    const target side = {1, {0, .1, 0}, 1};
    a = run(half, hw, hf, side, even);
    check("velocity in a direction of symmetry: symmetry_mismatch", a.status == outcome::symmetryMismatch);
}

static void failures()
{
    std::printf("U3 to U8: what cannot be fitted\n");
    const target unit = {1, {0, 0, 0}, 1};
    auto expect = [&](const char* what, const Nodes& x, List f, const target& t, const outcome wanted, const controls& c = controls())
    {
        const List w(x.size(), 1.), before = f;
        const record a = run(x, w, f, t, none, c);
        // Bit by bit, a NaN is not equal to itself
        const bool same = !std::memcmp(f.data(), before.data(), f.size()*sizeof(double));
        check(what, a.status == wanted && same);
        if (a.status != wanted) std::printf("      got %s\n", name(a.status));
    };
    expect("U3 six nodes that are too slow: outside_support", shells({1}), List(6, 1./6), unit, outcome::outsideSupport);
    expect("   nodes that are too fast: outside_support", shells({2, 3}), List(12, 1./12), unit, outcome::outsideSupport);
    const target fast = {1, {2.5, 0, 0}, 1};
    expect("   a velocity beyond the last node: outside_support", shells({1, 2}), List(12, 1./12), fast, outcome::outsideSupport);
    List f = {.2, .15, .17, .16, .14, .18};
    expect("U4 one shell with the right speed: rank_deficient", shells({std::sqrt(3.)}), f, unit, outcome::rankDeficient);
    Nodes plane;
    for (int i = -2; i <= 2; ++i) for (int j = -2; j <= 2; ++j) plane.add(0, 1.1*i, 1.1*j);
    expect("   nodes in one plane: rank_deficient", plane, List(25, .04), unit, outcome::rankDeficient);
    const target cold = {1, {0, 0, 0}, 1./3};
    expect("U5 only the inner shell can carry it: boundary_support", shells({1, 2}), List(12, 1./12), cold, outcome::boundarySupport);

    const Nodes x = shells({1, 2});
    f = List(12, 1./12); f[3] = -1e-9;
    expect("U6 a negative sample: invalid_input", x, f, unit, outcome::invalidInput);
    f[3] = std::numeric_limits<double>::quiet_NaN();
    expect("   NaN: invalid_input", x, f, unit, outcome::invalidInput);
    expect("   nothing at all: invalid_input", x, List(12, 0.), unit, outcome::invalidInput);
    f = List(12, 1./12);
    const target empty = {0, {0, 0, 0}, 1}, frozen = {1, {0, 0, 0}, 0};
    expect("   no density: invalid_input", x, f, empty, outcome::invalidInput);
    expect("   no temperature: invalid_input", x, f, frozen, outcome::invalidInput);
    Nodes more = x; more.add(1, 1, 1);
    List g(13, 1./12); g[12] = 0;
    const List w(13, 1.);
    const record a = run(more, w, g, unit, none);
    check("   an empty node stays empty, the others are fitted", a.status == outcome::fitted && g[12] == 0 && a.zeros == 1, a.stored.eta);

    controls c; c.maxIterations = 0;
    expect("U7 no iteration allowed: iteration_limit", x, f, unit, outcome::iterationLimit, c);
    c = controls(); c.decrease = 1e9;
    expect("   no step good enough: line_search", x, f, unit, outcome::lineSearch, c);

    // A share that a float cannot hold
    Nodes far = x; far.add(3, 0, 0);
    std::vector<float> s(13, 1.f/12); s[12] = 1e-44f;
    const std::vector<float> before = s;
    controls loose; loose.storedTolerance = 1e-5;
    List tiny(13, 1.);
    const target slow = {1, {-.4, 0, 0}, .5};
    const record b = run(far, tiny, s, slow, none, loose);
    check("U8 lost when stored in single precision: storage", b.status == outcome::storage && s == before);
    if (b.status != outcome::storage) std::printf("      got %s\n", name(b.status));
}

static double thermal(const int i) { return i == 2 ? 1 + .3*std::cos(std::acos(-1.)/8) : 1; }

static void sweep()
{
    const double h = 4.5*(3 + std::sqrt(2.))/24, pi = std::acos(-1.);
    const char* names[3] = {"rest", "moving", "hot"};
    const double U[3][3] = {{0, 0, 0}, {.7, -.4, .25}, {0, 0, 0}};
    std::printf("gas,radius,nodes,rawFourth,fourth,D1,eta,iterations\n");
    for (int g = 0; g < 3; ++g) for (int i = 0; i < 11; ++i)
    {
        const double R = 2.5 + .5*i, T = thermal(g);
        const Nodes x = ball(R, h);
        const List w(x.size(), h*h*h);
        List f(x.size());
        for (int k = 0; k < x.size(); ++k)
        {
            double c2 = 0;
            for (int d = 0; d < 3; ++d) c2 += std::pow(x.v[d][k] - U[g][d], 2);
            f[k] = std::pow(2*pi*T, -1.5)*std::exp(-c2/(2*T));
        }
        const target t = {1, {U[g][0], U[g][1], U[g][2]}, T};
        const record a = run(x, w, f, t, none);
        std::printf("%s,%g,%d,%.12g,%.12g,%.12g,%.3e,%d\n", names[g], R, x.size(), a.raw.fourth, a.stored.fourth, a.D1, a.stored.eta, a.iterations);
        if (!good(a.status) || a.stored.eta > 1e-12) ++bad;
    }
}

int main(int argc, char** argv)
{
    if (argc > 1 && !std::strcmp(argv[1], "sweep")) sweep();
    else { manufactured(); failures(); std::printf(bad ? "%d checks have FAILED\n" : "all checks passed\n", bad); }
    return bad ? 1 : 0;
}
