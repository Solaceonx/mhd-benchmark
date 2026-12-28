#!/bin/bash -l
#SBATCH --job-name=ale-islands
#SBATCH --partition=kipac,normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=islands-%j.log
set -eo pipefail
here="$SLURM_SUBMIT_DIR"
cd "$here"
sha256sum -c inputs.sha256
export SWEEP_BUNDLE="$SCRATCH/mhd-fadeev/sherlock_sweep"
export MHD_CODES="$SCRATCH/mhd-codes-fadeev" OMP_NUM_THREADS=1 ABEL_SUB=8
export MHD_RESULTS="$here"
exe="$SCRATCH/mhd-codes-fadeev/mhdale-build/MHD"
echo "0df47f8d85ac8820ff3bb9d2b8cfba814fbfff4f4f3a5af6e1f19464544d31db  $exe" | sha256sum -c -
cd "$SWEEP_BUNDLE"
source jobs/common.sh
prepare_codes
prepare_environment
load_modules "gcc/12.4.0 openmpi/4.1.6"
unset SLURM_TRES_PER_TASK ABEL_RESTORE ABEL_SAVE ABEL_STOP_AFTER ABEL_FINAL_STATE ABEL_POINT_VALUES ABEL_IC_ORDER ABEL_ELEM_CELLS ABEL_VISC
failed=0
for mode in control distortion;do
for visc in 1 0;do
  work="$here/$mode-v$visc"
  python3 "$here/islands.py" prepare "$mode" "$visc"
  if python3 "$work/mhdale_run.py" mhdale ale_l2 "$work/fadeev.toml" 64 "$work/data" \
    --exe "$exe" --mpi "srun -n 8" --geometry plane --seed 42 --repeats 1 --device "$(hostname)" --device-kind cpu \
    && python3 "$here/islands.py" check "$mode" "$visc";then
      echo "CHECKED $mode $visc"
  else
      failed=1
  fi
done
done
if [[ $failed == 0 ]];then python3 "$here/islands.py" compare;fi
exit "$failed"
