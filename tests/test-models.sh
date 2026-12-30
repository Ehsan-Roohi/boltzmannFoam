#!/usr/bin/env bash
# Run inside a CPU allocation after building this tree and loading OpenFOAM.
set -euo pipefail
export V14="$(cd "$(dirname "$0")"/.. && pwd)"
export PYTHONPATH="$V14/app${PYTHONPATH:+:$PYTHONPATH}"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
H="$V14/src/lagrangian/Boltzmann/submodels/BinaryCollisionModel/HardSphere"
out=${1:-"$PWD/model-tests-$(date +%Y%m%d-%H%M%S)"}
mkdir "$out"
cd "$out"
echo "Output directory $PWD"
for t in testPairKernel testVariableSoftSphere testPairPotential; do
    g++ -std=c++14 -O3 -fopenmp-simd -I"$H" "$V14/tests/$t.C" -lfftw3 -lfftw3f -o "$t"
    "./$t" 2>&1 | tee "$t.log"
done
mkdir inputs models
(cd inputs && python3 -u "$V14/tests/checkModelInputs.py" 2>&1 | tee inputs.log)
(cd models && python3 -u "$V14/tests/checkModels.py" 2>&1 | tee smoke.log)
VSS_ALPHA=1 python3 -u "$V14/tests/relaxation/check.py" limit 6 .625 .1 .16 80 2>&1 | tee limit.log
VSS_ALPHA=1.4 python3 -u "$V14/tests/relaxation/check.py" argon 6 .50 .05 .04 320 2>&1 | tee argon.log
python3 - <<'PY'
from pathlib import Path
import json
r=json.loads(Path('argon/result.json').read_text())
assert abs(r['delta_vs_guide_percent'])<.5
assert max(r[k] for k in ['mass_drift','energy_drift','max_momentum_over_rho_sigma','max_negative_mass_fraction'])<1.e-10
print("VSS argon relaxation and conservation OK")
PY
