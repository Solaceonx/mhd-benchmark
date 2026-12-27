#!/bin/bash -l
#SBATCH --job-name=ale-shear128
#SBATCH --partition=kipac,normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=05:30:00
#SBATCH --array=0-1%1
#SBATCH --output=refine-%A-%a.log
set -eo pipefail
here="$SLURM_SUBMIT_DIR"
cd "$here"
sha256sum -c inputs.sha256
exe="$SCRATCH/mhd-ale-sensor/build/MHD"
echo "9ca62ba36ed06adf3e8d8a4cf2060d205a8095d2300e9fd29051b4fb481bffe8  $exe" | sha256sum -c -
test=orszag_tang
if [[ $SLURM_ARRAY_TASK_ID == 1 ]];then test=kh_uniform;fi
mkdir "$test"
export SWEEP_BUNDLE="$SCRATCH/mhd-study/sherlock_sweep"
export MHD_CODES="$SCRATCH/mhd-codes-sweep" OMP_NUM_THREADS=1 ABEL_SUB=8 ABEL_VISC=1
export MHD_RESULTS="$here/$test"
cd "$SWEEP_BUNDLE"
source jobs/common.sh
prepare_environment
prepare_codes
load_modules "gcc/12.4.0 openmpi/4.1.6"
unset SLURM_TRES_PER_TASK ABEL_RESTORE ABEL_SAVE ABEL_STOP_AFTER ABEL_FINAL_STATE ABEL_POINT_VALUES ABEL_IC_ORDER ABEL_ELEM_CELLS
failed=0
for floor in 1 0.1 0;do
  export ABEL_SHEAR_FLOOR="$floor"
  out="$here/$test/floor-$floor/$test-mhdale-ale_l2-run-N128-s42/data"
  mkdir -p "$(dirname "$out")"
  echo "BEGIN $test $floor"
  if python3 "$SCRATCH/mhd-study/sherlock_mhdale/mhdale_run.py" mhdale ale_l2 "$SWEEP_BUNDLE/configs/$test.toml" 128 "$out" \
    --exe "$exe" --mpi "srun -n 8" --geometry plane --seed 42 --repeats 1 --device "$(hostname)" --device-kind cpu \
    && python3 "$here/refine.py" "$test" "$floor";then
      echo "CHECKED $test $floor"
  else
      if [[ $floor == 1 ]];then exit 1;fi
      failed=1
  fi
done
exit "$failed"
