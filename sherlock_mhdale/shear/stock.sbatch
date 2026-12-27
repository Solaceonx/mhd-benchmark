#!/bin/bash -l
#SBATCH --job-name=ale-kh-stock
#SBATCH --partition=kipac,normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=03:00:00
#SBATCH --output=stock-%j.log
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
for test in kh_boosted kh_localized kh_uniform;do
  variant=ale_l2
  list=0
  if [[ $test == kh_uniform ]];then variant=ale_l2_q4; list="1 0";fi
  for mode in control distortion;do
    for visc in $list;do
      work="$here/$test-$mode-v$visc"
      python3 "$here/stock.py" prepare "$SCRATCH/mhd-instability/sherlock_mhdale" "$work" "$mode" "$visc"
      echo "BEGIN $test $mode $visc $variant"
      if python3 "$work/mhdale_run.py" mhdale "$variant" "configs/$test.toml" 64 "$work/data" \
        --exe "$exe" --mpi "srun -n 8" --geometry plane --seed 42 --repeats 1 --device "$(hostname)" --device-kind cpu \
        && python3 "$here/stock.py" "$test" "$mode" "$visc";then
         echo "CHECKED $test $mode $visc"
      else
         failed=1
      fi
    done
  done
done
exit "$failed"
