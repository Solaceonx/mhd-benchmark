#!/bin/bash -l
#SBATCH --job-name=ale-shear-ot
#SBATCH --partition=kipac,normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=04:30:00
#SBATCH --array=0-2%1
#SBATCH --output=ot-%A-%a.log
set -eo pipefail
here="$SLURM_SUBMIT_DIR"
cd "$here"
sha256sum -c inputs.sha256
exe="$SCRATCH/mhd-ale-sensor/build/MHD"
echo "9ca62ba36ed06adf3e8d8a4cf2060d205a8095d2300e9fd29051b4fb481bffe8  $exe" | sha256sum -c -
export SWEEP_BUNDLE="$SCRATCH/mhd-instability/sherlock_sweep"
export MHD_CODES="$SCRATCH/mhd-codes-sweep" OMP_NUM_THREADS=1 ABEL_SUB=8 ABEL_VISC=1 ABEL_SHEAR_FLOOR=0
export MHD_RESULTS="$here/results"
cd "$SWEEP_BUNDLE"
source jobs/common.sh
prepare_environment
prepare_codes
load_modules "gcc/12.4.0 openmpi/4.1.6"
unset SLURM_TRES_PER_TASK ABEL_RESTORE ABEL_SAVE ABEL_STOP_AFTER ABEL_FINAL_STATE ABEL_POINT_VALUES ABEL_IC_ORDER ABEL_ELEM_CELLS
case "$SLURM_ARRAY_TASK_ID" in
  0) n=128; schedules="distortion interval20";;
  1) n=256; schedules="control";;
  2) n=256; schedules="distortion";;
esac
for label in $schedules;do
    spec=$(python3 "$here/ot.py" prepare "$n" "$label")
    read -r test grid mode work out <<< "$spec"
    [[ $test == orszag_tang && $grid == "$n" && $mode == "$label" ]]
    mkdir -p "$(dirname "$out")"
    echo "BEGIN $n $label"
    python3 "$work/mhdale_run.py" mhdale ale_l2 "configs/$test.toml" "$n" "$out" \
      --exe "$exe" --mpi "srun -n 8" --geometry plane --seed 42 --repeats 1 --device "$(hostname)" --device-kind cpu
    python3 "$here/ot.py" check "$n" "$label"
done
