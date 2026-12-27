#!/bin/bash -l
#SBATCH --job-name=ale-time
#SBATCH --partition=kipac,normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --time=01:30:00
#SBATCH --mem=32G
#SBATCH --output=integrators-%j.log
set -eo pipefail
here="$SLURM_SUBMIT_DIR"
export SWEEP_BUNDLE="$SCRATCH/mhd-instability/sherlock_sweep"
export MHD_CODES="$SCRATCH/mhd-codes-sweep" OMP_NUM_THREADS=1 ABEL_SUB=8 ABEL_VISC=1
exe="$SCRATCH/mhd-codes-instability/mhdale-build/MHD"
echo "1f70f055507b186d5cf0fa9c647e885fc32a6f17bde8c52ca61d140fc3f539c1  $exe" | sha256sum -c -
cd "$here"
sha256sum -c inputs.sha256
cd "$SWEEP_BUNDLE"
source jobs/common.sh
prepare_codes
load_modules "gcc/12.4.0 openmpi/4.1.6"
unset SLURM_TRES_PER_TASK ABEL_RESTORE ABEL_SAVE ABEL_STOP_AFTER ABEL_FINAL_STATE ABEL_ELEM_CELLS ABEL_IC_ORDER ALE_VALIDATION
export MHD_RESULTS="$here"
prepare_environment
python3 "$here/integrators.py" prepare "$SCRATCH/mhd-instability/sherlock_mhdale"
failed=0
for block in 0 1; do
  order="baseline rk2 rk4 cg8 cfl7 rk2cg8"
  if [[ $block == 1 ]];then order="rk2cg8 cfl7 cg8 rk4 rk2 baseline";fi
  for key in $order;do
    for test in rotor orszag_tang;do
      if [[ -f "$here/$key-$test.failed" ]];then continue;fi
      export MHD_RESULTS="$here/block-$block/$key"
      out="$MHD_RESULTS/$test-mhdale-ale_l2-run-N64-s42/data"
      mkdir -p "$(dirname "$out")"
      echo "$block $test $key"
      if python3 "$here/drivers/$key/mhdale_run.py" mhdale ale_l2 "configs/$test.toml" 64 "$out" \
        --exe "$exe" --mpi "srun -n 8" --geometry plane --seed 42 --repeats 1 --device "$(hostname)" --device-kind cpu \
        && python3 "$here/integrators.py" "$block" "$key" "$test";then
        echo "verified $test $key"
      else
        if [[ $key == baseline ]]; then exit 1;fi
        touch "$here/$key-$test.failed"
        failed=1
      fi
    done
  done
done
exit "$failed"
