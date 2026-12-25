"""Mass flow of finished runs, normalised as in equation 25 of the paper:
Q = m L sqrt(2 R T)/(h^2 w (p_in - p_out))."""
import csv
import glob
import math
import sys

R = 1.380649e-23/4.65e-26
for case in sys.argv[1:]:
    delta, kn, pin, pout, h, L, w = map(float, open(case + '/case.txt').read().split())
    last = max(glob.glob(case + '/postProcessing/boltzmannFoam/*/patchFlux.csv'), key=lambda f: float(f.split('/')[-2]))
    flow = {r['patch'].strip(): abs(float(r['mass_kg_s'])) for r in csv.DictReader(open(last))}
    unit = h*h*w*(pin - pout)/(L*math.sqrt(2*R*300))
    print('%s: delta_m %.4g, Q %.4f at the inlet, %.4f at the outlet' % (case, delta, flow['inlet']/unit, flow['outlet']/unit))
