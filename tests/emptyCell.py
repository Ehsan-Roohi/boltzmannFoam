"""The start of a flow in which cells behind a body lose nearly all their gas in one step.

A stream at Mach 20 leaves the back of a square. In the first steps some of the thin cells there hold less gas
than the small values below zero that one update lets through. Their temperature was negative then, and the
solver stopped. A steady run drops these values and goes on.

usage: python3 tests/emptyCell.py [--work empty folder]; boltzmannFoam and OpenFOAM in the path
"""
import argparse
import os
import re
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'app'))
from boltzmannapp import run, setup

STEPS = 14
parser = argparse.ArgumentParser()
parser.add_argument('--work')
work = parser.parse_args().work or tempfile.mkdtemp()
case = os.path.join(work, 'square')
p = setup.Problem(shape='square', mach=20, kn=.003, wall=300, quality='fast', method='Shakhov', velocities=.5, steps=STEPS)
p.write(case)
cells = run.mesh(p, case, lambda text: None)
run.tool(case, 'boltzmannInitialise')
try:
    run.tool(case, 'boltzmannFoam')
except run.Failed:
    pass
log = open(os.path.join(case, 'log.boltzmannFoam')).read()
steps = len(re.findall(r'Mass balance', log))
emptied = [int(n) for n in re.findall(r'Emptied in this step\s+= (\d+)', log)]
stop = re.search(r'density \S+, temperature \S+', log)
bad = steps < STEPS or not emptied
print('square at Mach 20, %d cells: %d of %d steps%s; cells emptied in one step: %s  %s' % (
    cells, steps, STEPS, ', stopped with ' + stop.group(0) if stop else '', ' '.join(map(str, emptied)) or 'none', 'FAILED' if bad else 'ok'))
sys.exit(bad)
