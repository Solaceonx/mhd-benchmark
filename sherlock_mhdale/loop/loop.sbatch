#!/bin/bash -l
#SBATCH --job-name=ale-loop
#SBATCH --partition=kipac,normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=02:30:00
#SBATCH --array=0-1%1
#SBATCH --output=loop-%A-%a.log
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
size=$((64*(1+SLURM_ARRAY_TASK_ID)))
for p in 3 2 4 6; do
    spec=$(python3 "$base/loop.py" prepare "$size" "$p")
    echo "$spec"
    read -r test n label work out <<< "$spec"
    mkdir -p "$(dirname "$out")"
    python3 "$work/mhdale_run.py" mhdale ale_l2 "configs/$test.toml" "$n" "$out" \
      --exe "$exe" --mpi "srun -n 8" --geometry plane --seed 42 --repeats 1 --device "$(hostname)" --device-kind cpu
    python3 "$base/loop.py" verify "$size" "$p"
done
