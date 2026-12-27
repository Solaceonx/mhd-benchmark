#!/bin/bash -l
#SBATCH --job-name=ale-factors
#SBATCH --partition=kipac,normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=05:00:00
#SBATCH --array=0-19%2
#SBATCH --output=check-%A-%a.log
set -eo pipefail
base="$SLURM_SUBMIT_DIR"
export SWEEP_BUNDLE="$SCRATCH/mhd-instability/sherlock_sweep"
export MHD_CODES="$SCRATCH/mhd-codes-sweep" OMP_NUM_THREADS=1
exe="$SCRATCH/mhd-codes-instability/mhdale-build/MHD"
echo "1f70f055507b186d5cf0fa9c647e885fc32a6f17bde8c52ca61d140fc3f539c1  $exe" | sha256sum -c -
cd "$SWEEP_BUNDLE"
source jobs/common.sh
prepare_codes
load_modules "gcc/12.4.0 openmpi/4.1.6"
unset SLURM_TRES_PER_TASK ABEL_RESTORE ABEL_SAVE ABEL_STOP_AFTER ABEL_FINAL_STATE
spec=$(python3 "$base/ale_factorial.py" prepare "$SLURM_ARRAY_TASK_ID")
echo "$spec"
read -r test n label work out <<< "$spec"
export MHD_RESULTS="$base/results/$label" ABEL_SUB=8
prepare_environment
mkdir -p "$(dirname "$out")"
python3 "$work/mhdale_run.py" mhdale ale_l2 "configs/$test.toml" "$n" "$out" \
  --exe "$exe" --mpi "srun -n 8" --geometry plane --seed 42 --repeats 1 --resume --device "$(hostname)" --device-kind cpu
python3 "$base/ale_factorial.py" verify "$SLURM_ARRAY_TASK_ID"
