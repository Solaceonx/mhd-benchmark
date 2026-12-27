#!/bin/bash -l
#SBATCH --job-name=ale-cons-kh
#SBATCH --partition=kipac,normal
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --nodes=1
#SBATCH --mem=24G
#SBATCH --time=01:15:00
#SBATCH --array=0-2%1
#SBATCH --output=kh-%A-%a.log
set -eo pipefail
here="$SLURM_SUBMIT_DIR"
cd "$here"
sha256sum -c built.sha256
grep -Fx PASSED "build-$(cat build.id).log"
export SWEEP_BUNDLE="$SCRATCH/mhd-study/sherlock_sweep"
export MHD_CODES="$SCRATCH/mhd-codes-sweep" OMP_NUM_THREADS=1 ABEL_VISC=1 ABEL_SUB=8
export ABEL_CONSERVE="$SLURM_ARRAY_TASK_ID" MHD_RESULTS="$here/mode-$SLURM_ARRAY_TASK_ID"
cd "$SWEEP_BUNDLE"
source jobs/common.sh
prepare_environment
prepare_codes
load_modules "gcc/12.4.0 openmpi/4.1.6"
unset SLURM_TRES_PER_TASK ABEL_RESTORE ABEL_SAVE ABEL_STOP_AFTER ABEL_FINAL_STATE
out="$MHD_RESULTS/kh_uniform-mhdale-ale_l2-run-N64-s42/data"
mkdir -p "$(dirname "$out")"
echo "ABEL_CONSERVE=$ABEL_CONSERVE"
python3 "$SCRATCH/mhd-study/sherlock_mhdale/mhdale_run.py" mhdale ale_l2 configs/kh_uniform.toml 64 "$out" \
  --exe "$here/build/MHD" --mpi "srun -n 8" --geometry plane --seed 42 --repeats 1 --resume --device "$(hostname)" --device-kind cpu
cd "$here"
python3 compare.py "$ABEL_CONSERVE"
