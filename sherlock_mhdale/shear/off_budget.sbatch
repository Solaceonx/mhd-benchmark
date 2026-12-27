#!/bin/bash -l
#SBATCH --job-name=ale-off-budget
#SBATCH --partition=kipac,normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=off-%j.log
set -eo pipefail
here="$SLURM_SUBMIT_DIR"
export SWEEP_BUNDLE="$SCRATCH/mhd-instability/sherlock_sweep"
export MHD_CODES="$SCRATCH/mhd-codes-sweep" OMP_NUM_THREADS=1 ABEL_SUB=8 ABEL_VISC=0
export MHD_RESULTS="$here"
cd "$SWEEP_BUNDLE"
source jobs/common.sh
prepare_environment
prepare_codes
load_modules "gcc/12.4.0 openmpi/4.1.6"
unset SLURM_TRES_PER_TASK ABEL_RESTORE ABEL_SAVE ABEL_STOP_AFTER ABEL_FINAL_STATE ABEL_POINT_VALUES ABEL_IC_ORDER ABEL_ELEM_CELLS
cd "$here"
sha256sum -c inputs.sha256
exe="$SCRATCH/mhd-ale-combined/build/MHD"
echo "f6bc59b5a299d4778482149ed65bf5dd5ce0a161f2223e0050d1f3ef3767930c  $exe" | sha256sum -c -
failed=0
for schedule in control distortion; do
  mkdir "$schedule"
  for mode in 0 1 2; do
    export ABEL_CONSERVE="$mode"
    python3 off_budget.py prepare "$schedule" "$mode"
    work="$here/$schedule/mode-$mode"
    echo "BEGIN $schedule $mode"
    if python3 "$work/mhdale_run.py" mhdale ale_l2 "$SWEEP_BUNDLE/configs/kh_uniform.toml" 64 "$work/data" \
      --exe "$exe" --mpi "srun -n 8" --geometry plane --seed 42 --repeats 1 --device "$(hostname)" --device-kind cpu \
      && python3 off_budget.py verify "$schedule" "$mode";then
        echo "CHECKED $schedule $mode"
    else
        failed=1
        if [[ $mode == 0 ]];then break;fi
    fi
  done
done
exit "$failed"
