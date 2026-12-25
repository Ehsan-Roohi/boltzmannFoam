"""Drag coefficients of the runs against the free-molecular limit, equation 20 of the paper."""
import math


def bessel(n, x):
    """modified Bessel function of the first kind"""
    m = 2000
    return sum(math.exp(x*math.cos(t))*math.cos(n*t) for t in ((i + .5)*math.pi/m for i in range(m)))/m


def limit(S):
    """cylinder with diffuse reflection, wall at the stagnation temperature of a monatomic gas"""
    e, Sw = S*S/2, S/math.sqrt(1 + .4*S*S)
    return (math.sqrt(math.pi)/S*math.exp(-e)*((S*S + 1.5)*bessel(0, e) + (S*S + .5)*bessel(1, e))
            + math.pi**1.5/(4*Sw))


print('  S    limit   no collisions      full integral, Kn 50')
for S in (.4, .6, .8, 1., 1.4, 1.8, 2.2, 2.6, 3.):
    out = '%4.1f  %7.4f' % (S, limit(S))
    for method in ('NoBinaryCollision', 'HardSphere'):
        try:
            row = [l for l in open('log.S%.1f_%s' % (S, method)) if l.startswith('all')][0].split()
            out += '   %7.4f (%+.2f %%)' % (float(row[4]), 100*(float(row[4])/limit(S) - 1))
        except (OSError, IndexError):
            out += '   no result        '
    print(out)
