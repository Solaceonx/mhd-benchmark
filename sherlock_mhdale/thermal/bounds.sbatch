#!/bin/bash -l
#SBATCH --job-name=ale-rotor-bounds
#SBATCH --partition=kipac,normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --output=bounds-%j.log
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
root="$MHD_CODES/mhdale-yipihey"
src="$root/build-abel-l2"
echo "4cccaf92fe71751cf0d770ebca73d58979724c05d566d795321b2256dbe4b39c  $src/MHD" | sha256sum -c -
sha256sum -c inputs.sha256
unset ABEL_IC_ORDER ABEL_ELEM_CELLS ABEL_POINT_VALUES ABEL_SHOCK_PROJECTION ABEL_POSITIVE_FIT
export ABEL_LIMIT_HEAT=0
prior="$SCRATCH/mhd-ale-rotor-degree"
(cd "$prior" && sha256sum -c inputs.sha256 && sha256sum -c built.sha256)
failed=0
for n in 64 128; do
  for b in 1 2 3; do
    exe="$prior/build/MHD"
    if [[ $b == 1 ]];then exe="$src/MHD";fi
    python3 bounds.py prepare "$n" "$b"
    work="$here/N$n/b$b"
    echo "BEGIN $n $b"
    if python3 "$work/mhdale_run.py" mhdale ale_l2 "$SWEEP_BUNDLE/configs/rotor.toml" "$n" "$work/data" \
      --exe "$exe" --mpi "srun -n 8" --geometry plane --seed 42 --repeats 1 --device "$(hostname)" --device-kind cpu \
      && python3 bounds.py check "$n" "$b";then
      echo "Checked $n $b"
    else
      if [[ $b == 1 ]];then exit 1;fi
      failed=1
    fi
  done
done
exit "$failed"
