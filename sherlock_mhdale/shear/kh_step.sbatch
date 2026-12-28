#!/bin/bash -l
#SBATCH --job-name=ale-kh-step
#SBATCH --partition=kipac,normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=05:00:00
#SBATCH --output=kh-step-%j.log
set -eo pipefail
here="$SLURM_SUBMIT_DIR"
cd "$here"
sha256sum -c inputs.sha256
export SWEEP_BUNDLE="$SCRATCH/mhd-instability/sherlock_sweep"
export MHD_CODES="$SCRATCH/mhd-codes-sweep" OMP_NUM_THREADS=1 ABEL_SUB=8
export MHD_RESULTS="$here"
exe="$SCRATCH/mhd-codes-instability/mhdale-build/MHD"
echo "1f70f055507b186d5cf0fa9c647e885fc32a6f17bde8c52ca61d140fc3f539c1  $exe" | sha256sum -c -
cd "$SWEEP_BUNDLE"
source jobs/common.sh
prepare_codes
prepare_environment
load_modules "gcc/12.4.0 openmpi/4.1.6"
unset SLURM_TRES_PER_TASK ABEL_RESTORE ABEL_SAVE ABEL_STOP_AFTER ABEL_FINAL_STATE ABEL_POINT_VALUES ABEL_IC_ORDER ABEL_ELEM_CELLS ABEL_VISC
failed=0
for trial in 25-20 25-10 50-20;do
  python3 "$here/kh_step.py" prepare "$trial"
  work="$here/$trial"
  if python3 "$work/mhdale_run.py" mhdale ale_l2 configs/kh_uniform.toml 128 "$work/data" \
    --exe "$exe" --mpi "srun -n 8" --geometry plane --seed 42 --repeats 1 --device "$(hostname)" --device-kind cpu \
    && python3 "$here/kh_step.py" check "$trial";then
    echo "CHECKED $trial"
  else
    failed=1
  fi
done
exit "$failed"
