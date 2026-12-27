#!/bin/bash -l
#SBATCH --job-name=ale-higher
#SBATCH --partition=kipac,normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=02:30:00
#SBATCH --output=higher-%j.log
set -eo pipefail
base="$SLURM_SUBMIT_DIR"
cd "$base"
sha256sum -c inputs.sha256
export SWEEP_BUNDLE="$SCRATCH/mhd-instability/sherlock_sweep"
export MHD_CODES="$SCRATCH/mhd-codes-sweep" OMP_NUM_THREADS=1 ABEL_SUB=8 ABEL_VISC=1
exe="$SCRATCH/mhd-codes-instability/mhdale-build/MHD"
echo "1f70f055507b186d5cf0fa9c647e885fc32a6f17bde8c52ca61d140fc3f539c1  $exe" | sha256sum -c -
cd "$SWEEP_BUNDLE"
source jobs/common.sh
prepare_codes
load_modules "gcc/12.4.0 openmpi/4.1.6"
unset SLURM_TRES_PER_TASK ABEL_RESTORE ABEL_SAVE ABEL_STOP_AFTER ABEL_FINAL_STATE ABEL_IC_ORDER ABEL_ELEM_CELLS ABEL_POINT_VALUES
export MHD_RESULTS="$base/results"
prepare_environment
failed=0
for pair in 6-13 5-12 7-17 8-19 8-23 10-23; do
  p="${pair%-*}"
  q="${pair#*-}"
  spec=$(python3 "$base/higher.py" prepare "$p" "$q")
  echo "$spec"
  read -r test n label work out <<< "$spec"
  mkdir -p "$(dirname "$out")"
  if python3 "$work/mhdale_run.py" mhdale ale_l2 "configs/$test.toml" "$n" "$out" \
    --exe "$exe" --mpi "srun -n 8" --geometry plane --seed 42 --repeats 1 --device "$(hostname)" --device-kind cpu \
    && python3 "$base/higher.py" verify "$p" "$q";then
    echo "Checked $pair"
  else
    if [[ "$p" == 6 ]]; then exit 1;fi
    failed=1
  fi
done
exit "$failed"
