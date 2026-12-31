"""Convergence, moments, collision, positivity and boundary checks for the DG experiment."""
from pathlib import Path
import sys
import tempfile
import json

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"app"))
from boltzmannapp.dg import Lattice, DG, main

rng = np.random.default_rng(304)
for n in [3, 5, 7]:
    gas = Lattice(n, 1.)
    f = rng.random((4,len(gas.v)))
    f /= f.sum(axis=1,keepdims=True)
    q = gas.collision(f)
    assert np.max(np.abs(q)) > 1.e-6
    assert np.max(np.abs(q@gas.phi)) < 1.e-12
    assert np.all((np.log(f)*q).sum(axis=1)<0)
    assert np.max(np.abs(gas.collision(gas.equilibrium(1,1)))) < 1.e-12

for degree in range(4):
    errors = []
    for n in [8,16,32]:
        op = DG(n, degree, Lattice(3,0.), 'wave')
        s, profile, c = op.solve(.08)
        assert max(map(abs,s['balance'])) < 1.e-12
        assert s['limited']==0
        errors.append(s['wave_L1'])
    order = np.log2(errors[-2]/errors[-1])
    print(f'::notice title=DG order::P{degree} errors {errors} order={order:.5f}',flush=True)
    assert order > degree+.70, (degree, order)

    op = DG(16, degree, Lattice(3,1.), 'shock-tube')
    s, profile, c = op.solve(.06)
    err = max(map(abs,s['balance']))
    print(f"::notice title=DG balance::P{degree} steps={s['steps']} error={err:.4g} "
          f"Tmin={s['min_temperature']:.5g} limited={s['limited']}")
    assert err < 1.e-11 and s['min_temperature']>0 and np.min(op.sample@c)>-1.e-14
    assert np.ptp(profile[:,1]) > .5 and max(profile[:,2]) > 0
    if degree:
        assert np.max(np.abs(c[:,1:])) > 1.e-8

with tempfile.TemporaryDirectory() as tmp:
    d = Path(tmp)/'test'
    main(['shock-tube','--cells','12','--nodes','5','--time','.012','--case',str(d)])
    assert np.load(d/'modes.npz')['coefficients'].shape==(12,3,125)
    assert len((d/'profile.csv').read_text().splitlines())==13
    assert json.loads((d/'summary.json').read_text())['degree']==2
