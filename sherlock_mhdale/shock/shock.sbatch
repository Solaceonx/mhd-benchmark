#!/bin/bash -l
#SBATCH --job-name=ale-shock
#SBATCH --partition=kipac,normal
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --nodes=1
#SBATCH --time=02:15:00
#SBATCH --mem=24G
#SBATCH --output=shock-%j.log
set -eo pipefail
here="$SLURM_SUBMIT_DIR"
export SWEEP_BUNDLE="$SCRATCH/mhd-study/sherlock_sweep"
export MHD_CODES="$SCRATCH/mhd-codes-sweep" OMP_NUM_THREADS=1 ABEL_VISC=1
export MHD_RESULTS="$here"
cd "$SWEEP_BUNDLE"
source jobs/common.sh
prepare_environment
prepare_codes
load_modules "gcc/12.4.0 openmpi/4.1.6"
unset SLURM_TRES_PER_TASK ABEL_RESTORE ABEL_SAVE ABEL_STOP_AFTER ABEL_FINAL_STATE ABEL_POINT_VALUES ABEL_IC_ORDER ABEL_ELEM_CELLS ABEL_POSITIVE_FIT
cd "$here"
sha256sum -c inputs.sha256
root="$MHD_CODES/mhdale-yipihey"
src="$root/build-abel-l2"
echo "4cccaf92fe71751cf0d770ebca73d58979724c05d566d795321b2256dbe4b39c  $src/MHD" | sha256sum -c -
mkdir build
cp -p "$src"/*.{cpp,hpp,o} "$src/makefile" build/
unset ABEL_SHOCK_PROJECTION ABEL_CONSERVE
export ABEL_SUB=8
python3 patch.py "$SCRATCH/mhd-study/sherlock_mhdale"
make -C build -j 8 MFEM_INSTALL_DIR="$root/mfem-install" MHD
sha256sum build/MHD > built.sha256
cd "$SWEEP_BUNDLE"
failed=0
for n in 64 128; do
  for test in brio_wu_rotated brio_wu; do
    modes="stock adaptive"
    if [[ $test == brio_wu_rotated ]]; then
      modes="stock control projected adaptive projected_adaptive degree4"
    fi
    for label in $modes; do
      exe="$here/build/MHD"
      work="$here/$label"
      if [[ $label == stock ]];then work="$here/control";exe="$src/MHD";fi
      out="$here/N$n/$label/$test-mhdale-ale_l2-run-N$n-s42/data"
      mkdir -p "$(dirname "$out")"
      echo "START $test $n $label"
      if python3 "$work/mhdale_run.py" mhdale ale_l2 "configs/$test.toml" "$n" "$out" \
         --exe "$exe" --mpi "srun -n 8" --geometry plane --seed 42 --repeats 1 --device "$(hostname)" --device-kind cpu \
         && python3 "$here/compare.py" "$test" "$n" "$label";then
        echo "CHECKED $test $n $label"
      else
        if [[ $label == stock || $label == control ]];then exit 1;fi
        failed=1
      fi
    done
  done
done
exit "$failed"
