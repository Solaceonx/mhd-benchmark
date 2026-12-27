#!/bin/bash -l
#SBATCH --job-name=ale-restart-test
#SBATCH --partition=kipac,normal
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=02:00:00
#SBATCH --output=trial-%j.out
set -eo pipefail
module load python/3.12.1 gcc/12.4.0 openmpi/4.1.6
unset SLURM_TRES_PER_TASK
export OMP_NUM_THREADS=1
here="$SLURM_SUBMIT_DIR"
root="$SCRATCH/mhd-fadeev/sherlock_mhdale"
source "$root/options.sh"
work="$SCRATCH/mhd-ale-checkpoint-$SLURM_JOB_ID"
mkdir "$work"
cd "$work"
python3 "$here/checkpoint_trial.py" "$SCRATCH/mhd-codes-fadeev/mhdale-build" "$work/build"
(cd build && make -j4 MFEM_INSTALL_DIR="$SCRATCH/mhd-codes-sweep/mhdale-yipihey/mfem-install" MHD > build.log 2>&1) || { tail -40 build/build.log; exit 1; }
export ABEL_N=64 ABEL_IC=l2 ABEL_SUB=8 ABEL_BOX=periodic
export ABEL_SPEC="$SCRATCH/mhd-results-fadeev/fadeev-mhdale-ale_l2-run-N64-s42/data/ic.spec"
test -s "$ABEL_SPEC"
python3 "$root/make_mesh.py" 32 mesh.mesh
python3 -c 'for i in range(1,17): print(i/4)' > times.dat
run_segment() (
    mkdir -p "$1/output"
    cd "$1"
    echo "Starting $1 at $(date -u)"
    srun -n 4 "$work/build/MHD" -p 100 -dim 2 -m "$work/mesh.mesh" -rs 0 $MHDALE_ORDERS $MHDALE_PERIODIC_ALE \
       -tf 4.0 -ptf "$work/times.dat" -od output > solver.log 2>&1 || { tail -30 solver.log; exit 1; }
    tail -1 output/time_step.dat
)
unset ABEL_SAVE ABEL_RESTORE ABEL_STOP_AFTER ABEL_FINAL_STATE
mkdir save1 save2 final_resumed final_direct
ABEL_SAVE="$work/save1" ABEL_STOP_AFTER=301 run_segment first
test -s save1/complete
ABEL_RESTORE="$work/save1" ABEL_SAVE="$work/save2" ABEL_STOP_AFTER=1401 run_segment middle
test -s save2/complete
ABEL_RESTORE="$work/save2" ABEL_FINAL_STATE="$work/final_resumed" run_segment last
ABEL_FINAL_STATE="$work/final_direct" run_segment continuous
python3 "$here/checkpoint_compare.py" "$work"
