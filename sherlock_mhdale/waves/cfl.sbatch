#!/bin/bash -l
#SBATCH --job-name=ale-wave-cfl
#SBATCH --partition=kipac,normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=03:30:00
#SBATCH --output=wave-%j.log
set -eo pipefail
here="$SLURM_SUBMIT_DIR"
cd "$here"
sha256sum -c inputs.sha256
base="$here"
export SWEEP_BUNDLE="$SCRATCH/mhd-moretests/sherlock_sweep" MHD_CODES="$SCRATCH/mhd-codes-moretests"
export MHD_RESULTS="$base" OMP_NUM_THREADS=1 ABEL_SUB=8
exe="$MHD_CODES/mhdale-build/MHD"
echo "b188cc570bc82b3adb2a9d1b4a1a8ab163bfbabb4cc957bac3c71619d7163232  $exe" | sha256sum -c -
cd "$SWEEP_BUNDLE"
source jobs/common.sh
prepare_environment
prepare_codes
load_modules "gcc/12.4.0 openmpi/4.1.6"
unset SLURM_TRES_PER_TASK ABEL_RESTORE ABEL_SAVE ABEL_STOP_AFTER ABEL_FINAL_STATE ABEL_IC_ORDER ABEL_ELEM_CELLS ABEL_POINT_VALUES ABEL_VISC
failed=0
for block in slow_wave-128 fast_wave-128 fast_wave-64 slow_wave-64;do
  test=${block%-*}
  n=${block#*-}
  export ABEL_WAVE_PRIOR="$SCRATCH/mhd-results-moretests/$test-mhdale-ale_l2-run-N$n-s42/data"
  cases="2-25 4-25"
  if [[ $n == 128 ]];then cases="$cases 2-20 2-30 2-35 2-40";fi
  for trial in $cases;do
    degree=${trial%-*}
    step=${trial#*-}
    variant=ale_l2
    if [[ $degree == 4 ]];then variant=ale_l2_q4;fi
    work="$here/$block/p$trial"
    echo "BEGIN $block $trial"
    python3 "$here/cfl.py" prepare "$test" "$n" "$degree" "$step"
    if python3 "$work/mhdale_run.py" mhdale "$variant" "configs/$test.toml" "$n" "$work/data" \
       --exe "$exe" --mpi "srun -n 8" --geometry plane --seed 42 --repeats 1 --device "$(hostname)" --device-kind cpu \
       && python3 "$here/cfl.py" check "$test" "$n" "$degree" "$step";then
       echo "CHECKED $block $trial"
    else
       if [[ $trial == 2-25 ]];then exit 1;fi
       failed=1
    fi
  done
done
exit "$failed"
