#!/usr/bin/env python3
"""The body of ../../x38Vehicle/makeCase.py in the frame of this mesh: nose at x = 0, middle of the height at z = 0, 0.3012 m long.

    body.py            writes constant/triSurface/body.stl
    body.py --sparta   writes body.surf, the same triangles for read_surf of SPARTA
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '../../x38Vehicle'))
import makeCase  # noqa: E402

sparta = '--sparta' in sys.argv[1:]
t = makeCase.surface()[0][1]
if not sparta:
    t = np.char.mod('%.9g', t).astype(float)    # nine digits, as in the STL file of makeCase.py
lo, hi = t.min((0, 1)), t.max((0, 1))
t = (t - np.array([lo[0], 0, (lo[2] + hi[2])/2]))*(.3012/(hi[0] - lo[0]))

if sparta:
    number, points, triangles = {}, [], []
    for q in t:
        r = []
        for p in q:
            p = np.where(abs(p) < 1e-10, 0., p)
            key = tuple(np.round(p, 8))
            if key not in number:
                points.append(p)
                number[key] = len(points)
            r.append(number[key])
        if len(set(r)) == 3:
            triangles.append(r)
    with open('body.surf', 'w') as f:
        f.write('X-38 like body, half\n\n%d points\n%d triangles\n\nPoints\n\n' % (len(points), len(triangles)))
        f.writelines('%d %.10g %.10g %.10g\n' % (i, *p) for i, p in enumerate(points, 1))
        f.write('\nTriangles\n\n')
        f.writelines('%d %d %d %d\n' % (i, *r) for i, r in enumerate(triangles, 1))
    print('body.surf: %d points, %d triangles' % (len(points), len(triangles)))
else:
    folder = os.path.join(HERE, 'constant/triSurface')
    os.makedirs(folder, exist_ok=True)
    makeCase.shapes.write_stl(os.path.join(folder, 'body.stl'), [('body', t)])
    print('constant/triSurface/body.stl: %d triangles' % len(t))
