#!/bin/bash -l
#SBATCH --job-name=ale-waves
#SBATCH --partition=kipac,normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=02:30:00
#SBATCH --array=0-1%1
#SBATCH --output=wave-%A-%a.log
set -eo pipefail
here="$SLURM_SUBMIT_DIR"
cd "$here"
sha256sum -c inputs.sha256
blocks="fast_wave-64 slow_wave-64 fast_wave-128"
if [[ $SLURM_ARRAY_TASK_ID == 1 ]];then blocks="slow_wave-128";fi
base="$here/block-$SLURM_ARRAY_TASK_ID"
mkdir "$base"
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
for block in $blocks;do
test=${block%-*}
n=${block#*-}
base="$here/$block"
mkdir "$base"
prior="$SCRATCH/mhd-results-moretests/$test-mhdale-ale_l2-run-N$n-s42/data"
export ABEL_WAVE_PRIOR="$prior"
python3 "$here/pilot.py" prepare "$SCRATCH/mhd-moretests/sherlock_mhdale" "$base"
for label in fixed2_on fixed2_off adaptive2_on adaptive2_off adaptive4_on adaptive4_off; do
    variant=ale_l2
    if [[ $label == adaptive4_* ]];then variant=ale_l2_q4;fi
    echo "BEGIN $test $n $label"
    if python3 "$base/$label/mhdale_run.py" mhdale "$variant" "configs/$test.toml" "$n" "$base/$label/data" \
      --exe "$exe" --mpi "srun -n 8" --geometry plane --seed 42 --repeats 1 --device "$(hostname)" --device-kind cpu \
      && python3 "$here/pilot.py" "$base" "$test" "$n" "$label" "$prior";then
        echo "CHECKED $label"
    else
        if [[ $label == fixed2_on ]];then exit 1;fi
        failed=1
    fi
done
done
exit "$failed"
