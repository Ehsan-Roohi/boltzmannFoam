#!/bin/bash -l
# The Orion-like capsule on four meshes, the last one with as many cells as the paper has: 1.64 million for half of
# the space, 3.3 million for all of it. Each run gives the start state of the next one. Submit from this folder, with
# your Slurm account:
#   sbatch -A <account> job_orion.slurm
# With the number of velocities of the paper as well (it changes the loads by less than 0.01 % on the first mesh):
#   sbatch -A <account> --mem=330G --export=ALL,VEL=19563 job_orion.slurm
# Without the large mesh: --mem=30G --export=ALL,SIZE=fine
#SBATCH -J orion
#SBATCH -p cpu
#SBATCH -N 1
#SBATCH -n 64
#SBATCH --mem=130G
#SBATCH -t 8:00:00
#SBATCH -o %x-%j.out
# Memory: 8 bytes for each cell and velocity on the third mesh; the last one has 1.1e10 of them, 3.2e10 with VEL=19563.
# Time: not tried at this size. Two cores of a cloud machine took 29 s for a step on the third mesh, 7.5e8 unknowns. If
# 64 cores work half as well as that, a step of the last run takes 26 s and 50 steps 22 min, or 65 min with VEL=19563.
cd "$SLURM_SUBMIT_DIR" || exit 2
module load openmpi/4.1.6 openfoam/2512 > /dev/null 2>&1
command -v decomposePar > /dev/null || { echo "OpenFOAM is not in the path: change the line with module load"; exit 2; }
ROOT=$(cd ../../../.. && pwd)
N=${SLURM_NTASKS:-64}
OUT=${OUT:-run-$SLURM_JOB_ID}
export OMP_NUM_THREADS=1

# the solver, in a place of its own
export FOAM_USER_LIBBIN=$ROOT/unity/lib FOAM_USER_APPBIN=$ROOT/unity/bin BOLTZMANN_HOME=$ROOT/unity
mkdir -p "$FOAM_USER_LIBBIN" "$FOAM_USER_APPBIN" "$OUT"
export PATH=$FOAM_USER_APPBIN:$PATH LD_LIBRARY_PATH=$FOAM_USER_LIBBIN:$LD_LIBRARY_PATH
"$ROOT/Allwmake" > "$OUT/log.build" 2>&1
[ -x "$FOAM_USER_APPBIN/boltzmannFoam" ] && [ -x "$FOAM_USER_APPBIN/boltzmannInitialise" ] || { tail -n 20 "$OUT/log.build"; exit 3; }

go() # size, cores, start, more
{
    local size=$1 n=$2 start=$3; shift 3
    echo "== $size on $n cores, $(date)"
    python3 makeCase.py "$OUT/$size" --size "$size" --run "$n" ${start:+--start "$OUT/$start"} "$@" || exit 4
}
go coarse 16 ""
go medium 32 coarse
go fine $N medium
python3 compare.py "$OUT/coarse" "$OUT/medium" "$OUT/fine"
[ "$SIZE" = fine ] && exit 0
go paper $N fine ${VEL:+--velocities $VEL}
python3 compare.py "$OUT/coarse" "$OUT/medium" "$OUT/fine" "$OUT/paper"
echo "== end, $(date)"
