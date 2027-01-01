#!/usr/bin/env python3
"""walls.surf for the corner: the two walls (type 2) in squares of 5 mm, 1e-5 m above y = 0 and z = 0, and what closes them (type 1)"""
import numpy as np

E = 1e-5
X = .05 + .005*np.arange(51)
S = .005*np.arange(37)
X[-1], S[0], S[-1] = .3, E, .18 - E
points, number, triangles = [], {}, []


def p(x, y, z):
    key = (round(x, 9), round(y, 9), round(z, 9))
    if key not in number:
        points.append((x, y, z))
        number[key] = len(points)
    return number[key]


def quad(kind, a, b, c, d):
    triangles.extend([(kind, a, b, c), (kind, a, c, d)])


for i in range(50):
    for j in range(36):
        quad(2, p(X[i], E, S[j]), p(X[i], E, S[j + 1]), p(X[i + 1], E, S[j + 1]), p(X[i + 1], E, S[j]))      # normal +y
        a, b, c, d = p(X[i], S[j], E), p(X[i], S[j + 1], E), p(X[i + 1], S[j + 1], E), p(X[i + 1], S[j], E)     # normal +z
        triangles.extend([(2, a, c, b), (2, a, d, c)])
# the front at x = 0.05 m, 1e-5 m high
quad(1, p(.05, 0, 0), p(.05, 0, E), p(.05, E, E), p(.05, E, 0))
for j in range(36):
    quad(1, p(.05, 0, S[j]), p(.05, 0, S[j + 1]), p(.05, E, S[j + 1]), p(.05, E, S[j]))
for j in range(36):
    quad(1, p(.05, S[j], 0), p(.05, S[j], E), p(.05, S[j + 1], E), p(.05, S[j + 1], 0))
# the ends, 1e-5 m before the open sides, so that molecules enter through the whole side up to the wall
for i in range(50):
    quad(1, p(X[i], 0, S[-1]), p(X[i + 1], 0, S[-1]), p(X[i + 1], E, S[-1]), p(X[i], E, S[-1]))
    quad(1, p(X[i], S[-1], 0), p(X[i], S[-1], E), p(X[i + 1], S[-1], E), p(X[i + 1], S[-1], 0))

with open('walls.surf', 'w') as f:
    f.write('corner\n\n%d points\n%d triangles\n\nPoints\n\n' % (len(points), len(triangles)))
    f.writelines('%d %.10g %.10g %.10g\n' % (i, *q) for i, q in enumerate(points, 1))
    f.write('\nTriangles\n\n')
    f.writelines('%d %d %d %d %d\n' % (i, *t) for i, t in enumerate(triangles, 1))
print('walls.surf: %d points, %d triangles' % (len(points), len(triangles)))
