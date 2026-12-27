#!/bin/bash -l
#SBATCH --job-name=ale-gem-degree
#SBATCH --partition=kipac,normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=02:15:00
#SBATCH --output=degree-%j.log
set -eo pipefail
here="$SLURM_SUBMIT_DIR"
export SWEEP_BUNDLE="$SCRATCH/mhd-study/sherlock_sweep"
export MHD_CODES="$SCRATCH/mhd-codes-sweep" OMP_NUM_THREADS=1 ABEL_SUB=8 ABEL_VISC=1
export MHD_RESULTS="$here/results"
cd "$SWEEP_BUNDLE"
source jobs/common.sh
prepare_environment
prepare_codes
load_modules "gcc/12.4.0 openmpi/4.1.6"
unset SLURM_TRES_PER_TASK ABEL_RESTORE ABEL_SAVE ABEL_STOP_AFTER ABEL_FINAL_STATE ABEL_CONSERVE
cd "$here"
sha256sum -c inputs.sha256
prior="$SCRATCH/mhd-ale-gem"
(cd "$prior" && sha256sum -c inputs.sha256 && sha256sum -c built.sha256)
unset ABEL_IC_ORDER ABEL_ELEM_CELLS ABEL_POINT_VALUES ABEL_SHOCK_PROJECTION ABEL_POSITIVE_FIT
for p in 4 6;do
  python3 degree.py prepare "$p"
  work="$here/A$p"
  python3 "$work/mhdale_run.py" mhdale ale_l2 "$SWEEP_BUNDLE/configs/gem.toml" 128 "$work/data" \
    --exe "$prior/build/MHD" --mpi "srun -n 8" --geometry plane --seed 42 --repeats 1 --device "$(hostname)" --device-kind cpu
  python3 degree.py verify "$p"
done
