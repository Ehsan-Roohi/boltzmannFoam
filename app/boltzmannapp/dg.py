"""Independent 1D-in-space, 3D-in-velocity modal DG experiment for a monatomic gas."""
import argparse
import json
from pathlib import Path
import time

import numpy as np
from numpy.polynomial.legendre import leggauss, legvander, Legendre


class Lattice:
    """Populations include quadrature weights. Elastic scattering is uniform on lattice shells."""

    def __init__(self, nodes, rate):
        if nodes not in (3, 5, 7) or not np.isfinite(rate) or rate < 0:
            raise ValueError("Use 3, 5 or 7 velocity nodes per axis and a nonnegative rate")
        m = nodes // 2
        points = np.indices((nodes,)*3).reshape(3, -1).T - m
        self.v = points*(3.0/m)
        self.speed = self.v[:, 0]
        self.e = .5*np.sum(self.v**2, axis=1)
        self.phi = np.column_stack((np.ones(len(points)), self.v, self.e))
        self.rate = rate
        if not rate:
            return

        # Store each unordered pair exactly once. Equal total momentum and
        # squared relative speed imply equal total kinetic energy.
        i, j = np.triu_indices(len(points), k=1)
        diff = points[i]-points[j]
        shells = np.column_stack((points[i]+points[j], np.sum(diff**2, axis=1)))
        _, group, sizes = np.unique(shells, axis=0, return_inverse=True, return_counts=True)
        group = group.ravel()
        order = np.argsort(group, kind="stable")
        order = order[sizes[group[order]] > 1]  # omit null collisions
        self.i, self.j = i[order], j[order]
        _, self.first, self.sizes = np.unique(group[order], return_index=True, return_counts=True)
        self.kernel = rate*np.linalg.norm(self.v[self.i]-self.v[self.j], axis=1)

    def equilibrium(self, rho, T):
        # Fit a discrete Maxwellian with zero mean and the requested energy.
        low, high = 0., 50.
        if T <= 0 or 1.5*T >= self.e.mean():
            raise ValueError("Temperature outside the lattice equilibrium range")
        for _ in range(70):
            beta = .5*(low+high)
            p = np.exp(-beta*self.e)
            if p@self.e > 1.5*T*p.sum():
                low = beta
            else:
                high = beta
        return rho*p/p.sum()

    def collision(self, f):
        if not self.rate:
            return np.zeros_like(f)
        flat = f.reshape(-1, len(self.v))
        out = np.empty_like(flat)
        # Bound temporary storage even on the 7^3 grid.
        block = max(1, 250000//len(self.i))
        for start in range(0, len(flat), block):
            x = flat[start:start+block]
            pair = x[:, self.i]*x[:, self.j]
            avg = np.add.reduceat(pair, self.first, axis=1)/self.sizes
            change = (np.repeat(avg, self.sizes, axis=1)-pair)*self.kernel
            for row, dq in enumerate(change, start):
                out[row] = (np.bincount(self.i, dq, minlength=len(self.v))
                            + np.bincount(self.j, dq, minlength=len(self.v)))
        return out.reshape(f.shape)


class DG:
    """Legendre coefficients indexed by physical element, degree and velocity."""

    def __init__(self, cells, degree, lattice, problem):
        if degree not in (0, 1, 2, 3) or not 4 <= cells <= 2048:
            raise ValueError("Degree must be 0 to 3 and cells must be 4 to 2048")
        if problem not in ("shock-tube", "wave") or (problem == "shock-tube" and cells % 2):
            raise ValueError("Choose a periodic wave or a shock tube with an even cell count")
        self.gas, self.problem = lattice, problem
        self.p, self.dx = degree, 1./cells
        self.centres = (np.arange(cells)+.5)*self.dx
        z, w = leggauss(max(4, (3*degree+2)//2))
        self.x = self.centres[:, None] + .5*self.dx*z
        self.V = legvander(z, degree)
        derivatives = np.array([Legendre.basis(j).deriv()(z) for j in range(degree+1)])
        norm = 2*np.arange(degree+1)+1
        self.project = .5*norm[:, None]*self.V.T*w
        self.volume = norm[:, None]*derivatives*w/self.dx
        ends = legvander(np.array([-1., 1.]), degree)
        self.traces = ends
        self.boundary = norm[:, None]*ends.T/self.dx
        self.sample = np.vstack((ends, self.V))
        self.left = lattice.equilibrium(1., 1.)
        self.right = lattice.equilibrium(.125, .8)
        self.limited = 0
        self.min_mean = np.inf
        self.weights = .5*w

    def wave(self, t):
        return self.left*(1.+.15*np.sin(2*np.pi*(self.x[..., None]-t*self.gas.speed)))

    def initial(self):
        if self.problem == "wave":
            return self.project @ self.wave(0.)
        c = np.zeros((len(self.centres), self.p+1, len(self.left)))
        c[:, 0] = np.where(self.centres[:, None] < .5, self.left, self.right)
        return c

    def rhs(self, c):
        v = self.gas.speed
        sides = self.traces @ c
        f = self.V @ c
        # At x_{j+1/2}, positive velocities come from j and negative from j+1.
        inside = np.where(v >= 0, sides[:-1, 1], sides[1:, 0])
        if self.problem == "wave":
            lo = hi = np.where(v >= 0, sides[-1, 1], sides[0, 0])
        else:
            lo = np.where(v >= 0, self.left, sides[0, 0])
            hi = np.where(v >= 0, sides[-1, 1], self.right)
        flux = np.vstack((lo, inside, hi))*v
        surface = (self.boundary[:, 0, None]*flux[:-1, None, :]
                   - self.boundary[:, 1, None]*flux[1:, None, :])
        dc = self.volume @ (f*v) + surface
        if self.gas.rate:
            dc += self.project @ self.gas.collision(f)
        return dc, (flux[0]-flux[-1])@self.gas.phi

    def limit(self, c):
        # Scale only nonconstant coefficients, separately for each velocity.
        mean = c[:, 0]
        if not np.isfinite(c).all() or mean.min() < 0:
            raise FloatingPointError("Invalid cell mean. Reduce --cfl or the collision rate.")
        self.min_mean = min(self.min_mean, float(mean.min()))
        smallest = (self.sample @ c).min(axis=1)
        bad = smallest < 0.
        if np.any(bad):
            factor = np.ones_like(mean)
            factor[bad] = (1.-2.e-14)*mean[bad]/(mean[bad]-smallest[bad])
            c[:, 1:] *= factor[:, None, :]
            self.limited += int(bad.sum())
        return c

    def advance(self, c, dt):
        k1, b1 = self.rhs(c)
        if self.problem == "wave" and not self.gas.rate:
            # RK4 retains the 4th order smooth-wave test for degree 3.
            k2, b2 = self.rhs(c + .5*dt*k1)
            k3, b3 = self.rhs(c + .5*dt*k2)
            k4, b4 = self.rhs(c + dt*k3)
            return self.limit(c + dt/6*(k1+2*k2+2*k3+k4)), dt/6*(b1+2*b2+2*b3+b4)
        # SSPRK(3,3). Use identical RK weights on the boundary balance.
        a = self.limit(c + dt*k1)
        k2, b2 = self.rhs(a)
        b = self.limit(.75*c + .25*(a + dt*k2))
        k3, b3 = self.rhs(b)
        return self.limit((c + 2*(b + dt*k3))/3), dt/6*(b1+b2+4*b3)

    def solve(self, final_time, cfl=.6):
        if not (0 < final_time <= 2 and 0 < cfl <= .9):
            raise ValueError("Use 0 < time <= 2 and 0 < CFL <= 0.9")
        c = self.limit(self.initial())
        gas = self.gas
        budget = self.dx*np.sum(c[:, 0], axis=0)@gas.phi
        start = time.perf_counter()
        t, steps = 0., 0
        while t < final_time:
            freq = 6*np.sqrt(3)*gas.rate*np.max((self.V@c).sum(axis=2))
            dt = min(final_time-t, cfl/(3*(self.p+1)**2/self.dx+freq))
            if t+dt <= t or steps >= 100000:
                raise ValueError("Too many time steps. Reduce time, cells, degree or collision rate.")
            c, exchange = self.advance(c, dt)
            budget += exchange
            steps += 1
            t += dt
        moments = c[:, 0]@gas.phi
        rho = moments[:, 0]
        u = moments[:, 1:4]/rho[:, None]
        T = (2*moments[:, 4]/rho-np.sum(u*u, axis=1))/3
        defect = self.dx*moments.sum(axis=0)-budget
        result = dict(problem=self.problem, degree=self.p, cells=len(rho), velocities=len(gas.v),
                      rate=gas.rate, time=t, cfl=cfl, steps=steps, seconds=time.perf_counter()-start,
                      balance=defect.tolist(), min_population_mean=self.min_mean,
                      limited=self.limited, min_temperature=float(min(T)))
        if self.problem == "wave" and not gas.rate:
            err = np.abs(self.V@c-self.wave(t)).sum(axis=2)
            result["wave_L1"] = float(self.dx*np.sum(err@self.weights))
        return result, np.column_stack((self.centres, rho, u, T)), c


def main(argv=None):
    p = argparse.ArgumentParser(prog="boltzmannRun dg",
        description="Experimental 1D spatial DG with a 3D discrete velocity lattice. All inputs are dimensionless.")
    p.add_argument("problem", choices=("shock-tube","wave"))
    p.add_argument("--degree", type=int, choices=range(4), default=2)
    p.add_argument("--cells", type=int, default=32)
    p.add_argument("--nodes", type=int, choices=(3,5,7), default=5, help="molecular velocities per axis")
    p.add_argument("--rate", type=float, help="elastic scattering factor, 0 for free flight (default 1 for shock, 0 for wave)")
    p.add_argument("--time", type=float, default=.04)
    p.add_argument("--cfl", type=float, default=.6)
    p.add_argument("--case", type=Path, required=True, help="new output folder")
    a = p.parse_args(argv)
    if a.case.exists():
        p.error("Choose a new --case directory")
    rate = a.rate if a.rate is not None else float(a.problem == "shock-tube")
    try:
        op = DG(a.cells, a.degree, Lattice(a.nodes, rate), a.problem)
        summary, profile, c = op.solve(a.time, a.cfl)
        a.case.mkdir(parents=True)
        np.savetxt(a.case/"profile.csv", profile, delimiter=",", header="x,rho,Ux,Uy,Uz,T", comments="")
        np.savez(a.case/"modes.npz", coefficients=c, velocities=op.gas.v, centres=op.centres)
        (a.case/"summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False)+"\n")
        print(json.dumps(summary, allow_nan=False))
    except (OSError, FloatingPointError, ValueError) as err:
        p.error(str(err))
    return 0
