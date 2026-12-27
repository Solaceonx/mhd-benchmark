#!/bin/bash -l
#SBATCH --job-name=ale-advection
#SBATCH --partition=kipac,normal
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --nodes=1
#SBATCH --time=02:15:00
#SBATCH --mem=32G
#SBATCH --array=0-1%1
#SBATCH --output=entropy-%A-%a.log
set -eo pipefail
here="$SLURM_SUBMIT_DIR"
n=$((64*(1+SLURM_ARRAY_TASK_ID)))
base="$here/N$n"
mkdir "$base"
export SWEEP_BUNDLE="$SCRATCH/mhd-study/sherlock_sweep"
export MHD_CODES="$SCRATCH/mhd-codes-sweep" OMP_NUM_THREADS=1 ABEL_SUB=8 ABEL_VISC=1
export MHD_RESULTS="$base"
exe="$MHD_CODES/mhdale-yipihey/build-abel-l2/MHD"
echo "4cccaf92fe71751cf0d770ebca73d58979724c05d566d795321b2256dbe4b39c  $exe" | sha256sum -c -
cd "$SWEEP_BUNDLE"
source jobs/common.sh
prepare_environment
prepare_codes
load_modules "gcc/12.4.0 openmpi/4.1.6"
unset SLURM_TRES_PER_TASK ABEL_RESTORE ABEL_SAVE ABEL_STOP_AFTER ABEL_FINAL_STATE ABEL_POINT_VALUES ABEL_IC_ORDER ABEL_ELEM_CELLS
src="$SCRATCH/mhd-study/sherlock_mhdale"
for cadence in fixed adaptive; do
  work="$base/$cadence"
  mkdir "$work"
  cp "$src"/{make_mesh.py,mhdale_run.py,options.sh} "$work/"
  if [[ $cadence == adaptive ]];then
    sed -i 's/-fsr -fsri 10 /-no-fsr -mr 1.25 /' "$work/options.sh"
    sed -i 's/every 10 steps/on distortion (ratio 1.25)/' "$work/mhdale_run.py"
  fi
done
# Reverse order in the second block. Every trial writes all frames.
for index in 0 1 2 3 4 5 6 7;do
  case "$index" in
    0|7) cadence=fixed; variant=ale_l2 ;;
    1|6) cadence=adaptive; variant=ale_l2_q4 ;;
    2|5) cadence=adaptive; variant=ale_l2 ;;
    3|4) cadence=fixed; variant=ale_l2_q4 ;;
  esac
  out="$base/$index/data"
  mkdir "$base/$index"
  echo "$index $n $cadence $variant"
  python3 "$base/$cadence/mhdale_run.py" mhdale "$variant" configs/entropy.toml "$n" "$out" \
    --exe "$exe" --mpi "srun -n 8" --geometry plane --seed 42 --repeats 1 --device "$(hostname)" --device-kind cpu
done
python3 "$here/entropy.py" "$base" "$n"
