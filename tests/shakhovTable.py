#!/usr/bin/env python3
"""The table of keepFluxes in Shakhov.C (needs numpy and scipy, half a minute).

The gain of the Shakhov model, in units of the gas (density, thermal speed sqrt(R T)) and with the heat flux Q along x, is

    G = M [1 + (1 - Pr)/5 Q c_x (c^2 - 5)],   Pr = 2/3.

It is negative for some molecules. Sought are a density, a velocity, a temperature, a heat flux and a factor b of
c_x^2 - c^2/3 in the bracket with which max(G, 0) has density 1, no momentum, energy 3/2, no stress and the heat flux
Q/3. This solves the five equations on a fine grid and compares the numbers with those in the source.
"""
import math
import os
import re
import sys

import numpy as np
from scipy.optimize import fsolve

SOURCE = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      '../src/lagrangian/Boltzmann/submodels/BinaryCollisionModel/Shakhov/Shakhov.C')
N, M, L = 1201, 500, 12.                    # nodes along x and away from it, extent in thermal speeds
x, r = np.meshgrid((np.arange(N) + .5)/N*2*L - L, (np.arange(M) + .5)/M*L, indexing='ij')
w = 2*np.pi*r*(2*L/N)*(L/M)
c2 = x**2 + r**2


def moments(p, q=None):
    """density, momentum, energy/1.5, heat flux and stress of the positive part"""
    rho, u, t, q, b = p
    s = math.sqrt(t)
    a, e = (x - u)/s, ((x - u)**2 + r**2)/t
    G = rho*np.exp(-e/2)/(2*np.pi*t)**1.5*(1 + q/(15*rho*t*s)*a*(e - 5) + b*(a*a - e/3))
    G = w*np.maximum(G, 0)
    return np.array([G.sum(), (G*x).sum(), (G*c2).sum()/3, (G*c2*x).sum()/2, (G*(x**2 - c2/3)).sum()])


def main():
    rows = [np.array([1, 0, 1, 0, 0.])]
    print('   Q     density  velocity  temperature  heat flux     b       heat flux that the cut alone leaves')
    for k in range(1, 14):
        Q = k/4
        p = 2*rows[-1] - rows[-2] if k > 1 else np.array([1, 0, 1, Q, 0])
        p, _, ok, text = fsolve(lambda v: moments(v) - [1, 0, 1, Q/3, 0], p, full_output=True, xtol=1e-11)
        if ok != 1:
            sys.exit('no solution at Q = %g: %s' % (Q, text))
        rows.append(p)
        print('%5.2f  %9.5f %9.5f %9.5f %12.5f %9.5f    %5.1f %%' % (Q, *p, 100*moments((1, 0, 1, Q, 0))[3]/(Q/3)))
    t = open(SOURCE).read()
    t = t[t.index('scalar table['):]
    there = np.array([[float(v) for v in m.split(',')] for m in re.findall(r'\{(-?[\d.]+(?:, -?[\d.]+){4})\}', t[:t.index('};')])])
    miss = np.abs(there - rows).max()
    print('largest difference from the table in Shakhov.C: %.1e' % miss)
    if miss > 1.01e-5:
        sys.exit('the table in the source is another one')


if __name__ == '__main__':
    main()
