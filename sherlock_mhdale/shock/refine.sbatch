#!/bin/bash -l
#SBATCH --job-name=ale-diagonal
#SBATCH --partition=kipac,normal
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --nodes=1
#SBATCH --time=01:30:00
#SBATCH --mem=24G
#SBATCH --output=refine-%j.log
set -eo pipefail
here="$SLURM_SUBMIT_DIR"
parent="$SCRATCH/mhd-ale-shock-projection"
export SWEEP_BUNDLE="$SCRATCH/mhd-study/sherlock_sweep"
export MHD_CODES="$SCRATCH/mhd-codes-sweep" OMP_NUM_THREADS=1 ABEL_VISC=1 ABEL_SUB=8
export MHD_RESULTS="$here"
cd "$SWEEP_BUNDLE"
source jobs/common.sh
prepare_environment
prepare_codes
load_modules "gcc/12.4.0 openmpi/4.1.6"
unset SLURM_TRES_PER_TASK ABEL_RESTORE ABEL_SAVE ABEL_STOP_AFTER ABEL_FINAL_STATE ABEL_POINT_VALUES ABEL_IC_ORDER ABEL_ELEM_CELLS ABEL_SHOCK_PROJECTION ABEL_CONSERVE ABEL_POSITIVE_FIT
cd "$here"
sha256sum -c inputs.sha256
cd "$parent"
sha256sum -c inputs.sha256
sha256sum -c built.sha256
cp built.sha256 "$here/"
cp compare.py projection.py validation.py kh_remap_compare.py ale_admissibility.py mhdale_remap_budget.py "$here/"
cd "$SWEEP_BUNDLE"
for label in stock projected;do
  exe="$parent/build/MHD"
  work="$parent/$label"
  if [[ $label == stock ]];then
    work="$parent/control"
    exe="$MHD_CODES/mhdale-yipihey/build-abel-l2/MHD"
  fi
  out="$here/N256/$label/brio_wu_rotated-mhdale-ale_l2-run-N256-s42/data"
  mkdir -p "$(dirname "$out")"
  python3 "$work/mhdale_run.py" mhdale ale_l2 configs/brio_wu_rotated.toml 256 "$out" \
    --exe "$exe" --mpi "srun -n 8" --geometry plane --seed 42 --repeats 1 --device "$(hostname)" --device-kind cpu
  python3 "$here/compare.py" brio_wu_rotated 256 "$label"
done
