#!/bin/bash -l
#SBATCH --job-name=ale-kh-r20
#SBATCH --partition=kipac,normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=02:30:00
#SBATCH --output=kh20-%j.log
set -eo pipefail
work="$SCRATCH/mhd-ale-tune-kh20"
export SWEEP_BUNDLE="$SCRATCH/mhd-study/sherlock_sweep"
export MHD_CODES="$SCRATCH/mhd-codes-sweep" MHD_RESULTS="$work/results"
exe="$MHD_CODES/mhdale-yipihey/build-abel-l2/MHD"
cd "$SWEEP_BUNDLE"
source jobs/common.sh
prepare_environment
prepare_codes
load_modules "gcc/12.4.0 openmpi/4.1.6"
unset SLURM_TRES_PER_TASK
out="$MHD_RESULTS/kh_uniform-mhdale-ale_l2-run-N128-s42/data"
mkdir -p "$(dirname "$out")"
python3 "$work/mhdale_run.py" mhdale ale_l2 configs/kh_uniform.toml 128 "$out" --exe "$exe" \
  --mpi "srun -n 8" --geometry plane --seed 42 --repeats 1 --resume --device "$(hostname)" --device-kind cpu
grep -q -- '-fsri 20 ' "$out/mhdale_ale_l2_r1/command.txt"
grep -q 'status = "complete"' "$out/mhdale_ale_l2_r1/run.toml"
grep -q 'd203e45b710b9f4011d8af0f1272c5f3e360e67ea4ace1efaa60d8b55f4706b9' "$out/environment.toml"
