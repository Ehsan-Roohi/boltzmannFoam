#!/usr/bin/env python3
"""Loads of a run against a table of loads. usage: compareLoads.py CASE TABLE.csv LIMIT

Largest difference of force, heat and mass flow of any patch, over the largest value
of that quantity on any patch. Returns 1 if one of them is above LIMIT."""
import csv, glob, sys

case, table, limit = sys.argv[1], sys.argv[2], float(sys.argv[3])
last = max(glob.glob(case + '/postProcessing/boltzmannFoam/*/patchFlux.csv'), key=lambda p: float(p.split('/')[-2]))
a, b = ({r['patch']: r for r in csv.DictReader(open(f))} for f in (last, table))
num = lambda r, k: float(r.get(k) or 0)
force = lambda r: [num(r, k) for k in ('Fx_N', 'Fy_N', 'Fz_N')]
top = max(abs(v) for r in b.values() for v in force(r)) or 1
out = {'force': max(abs(x - y) for p in b for x, y in zip(force(a[p]), force(b[p])))/top}
# With a single open patch its net mass flow is zero, up to the convergence
flow = sum(r['model'] == 'open' for r in b.values()) > 1
for name, key in (('heat', 'heatIntoWall_W'),) + flow*(('mass flow', 'mass_kg_s'),):
    top = max(abs(num(r, key)) for r in b.values())
    if top > 1e-20:
        out[name] = max(abs(num(a[p], key) - num(b[p], key)) for p in b)/top
bad = max(out.values()) > limit
print('  %s: ' % ('FAILED' if bad else 'ok') + ', '.join('%s %.1e' % e for e in out.items()) + '  (limit %g)' % limit)
sys.exit(bad)
