#!/usr/bin/env python3
"""Loads along a flat plate from several runs and a reference, face by face.

usage: compareProfiles.py OUT.csv REFERENCE.csv NAME=CASE [NAME=CASE ...]

REFERENCE.csv has the columns x_m, tau_*_Pa and q_*_W_m2 (the first of each kind is
used). CASE is a case of boltzmannFoam or a folder with surfaceFlux.csv; the faces of
the patch "plate" are read from the last time in postProcessing/boltzmannFoam. The
relative L1 difference is sum |a - b| dA / sum |b| dA over the faces.
"""
import csv, glob, os, sys
import numpy as np


def surface(case, patch='plate'):
    """x, area, shear stress, heat flux of a patch, ordered in x"""
    f = os.path.join(case, 'surfaceFlux.csv')
    if not os.path.exists(f):
        t = glob.glob(os.path.join(case, 'postProcessing/boltzmannFoam/*/surfaceFlux.csv'))
        f = max(t, key=lambda p: float(p.split('/')[-2]))
    r = [a for a in csv.DictReader(open(f)) if a['patch'] == patch]
    a = np.array([[float(b[k]) for k in ('x', 'area', 'tractionX', 'heatIntoWall')] for b in r])
    return a[np.argsort(a[:, 0])].T


def reference(f):
    r = list(csv.DictReader(open(f)))
    pick = lambda s, e: next(k for k in r[0] if k.startswith(s) and k.endswith(e))
    a = np.array([[float(b[k]) for k in ('x_m', pick('tau', '_Pa'), pick('q', '_W_m2'))] for b in r])
    return a[np.argsort(a[:, 0])].T


def compare(a, b, area):
    """integral, its difference, L1 difference, first and last face [%]"""
    s = (a*area).sum()
    return (s, 100*(s/(b*area).sum() - 1), 100*(abs(a - b)*area).sum()/(abs(b)*area).sum(),
            100*(a[0]/b[0] - 1), 100*(a[-1]/b[-1] - 1))


if __name__ == '__main__':
    out, ref = sys.argv[1:3]
    runs = [a.split('=', 1) for a in sys.argv[3:]]
    x, tau, q = reference(ref)
    cols, names = [x], ['x_m']
    data = []
    for name, case in runs:
        X, A, t, h = surface(case)
        if len(X) != len(x) or abs(X - x).max() > 1e-6:       # finer mesh: mean over the faces of the reference
            e = np.r_[x - .5*np.diff(x, prepend=2*x[0] - x[1]), x[-1] + .5*(x[-1] - x[-2])]
            i = np.digitize(X, e) - 1
            m = lambda v: np.bincount(i, v*A)/np.bincount(i, A)
            t, h, A = m(t), m(h), np.bincount(i, A)
        data.append((name, A, t, h))
    A = data[0][1]
    cols += [A, tau, q]; names += ['area_m2', 'tau_reference_Pa', 'q_reference_W_m2']
    print('%-28s %10s %8s %8s %8s %8s | %9s %8s %8s %8s %8s' % ('', 'drag [N]', 'diff %', 'L1 %', 'first %', 'last %', 'heat [W]', 'diff %', 'L1 %', 'first %', 'last %'))
    print('%-28s %10.7f %35s | %9.6f' % ('reference', (tau*A).sum(), '', (q*A).sum()))
    for name, a, t, h in data:
        print('%-28s %10.7f %8.2f %8.2f %8.2f %8.2f | %9.6f %8.2f %8.2f %8.2f %8.2f' % ((name,) + compare(t, tau, A) + compare(h, q, A)))
        cols += [t, h]; names += ['tau_%s_Pa' % name, 'q_%s_W_m2' % name]
    np.savetxt(out, np.column_stack(cols), delimiter=',', fmt='%.8g', header=','.join(names), comments='')
