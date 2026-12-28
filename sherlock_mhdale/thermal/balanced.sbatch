#!/bin/bash -l
#SBATCH --job-name=ale-balance
#SBATCH --partition=kipac,normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=01:30:00
#SBATCH --output=balance-%j.log
set -eo pipefail
here="$SLURM_SUBMIT_DIR"
export SWEEP_BUNDLE="$SCRATCH/mhd-study/sherlock_sweep"
export MHD_CODES="$SCRATCH/mhd-codes-sweep" OMP_NUM_THREADS=1 ABEL_SUB=8 ABEL_VISC=1
export MHD_RESULTS="$here/results"
cd "$SWEEP_BUNDLE"
source jobs/common.sh
prepare_environment
prepare_codes
load_modules "gcc/12.4.0 openmpi/4.1.6"
unset SLURM_TRES_PER_TASK ABEL_RESTORE ABEL_SAVE ABEL_STOP_AFTER ABEL_FINAL_STATE ABEL_CONSERVE
cd "$here"
root="$MHD_CODES/mhdale-yipihey"
src="$root/build-abel-l2"
echo "4cccaf92fe71751cf0d770ebca73d58979724c05d566d795321b2256dbe4b39c  $src/MHD" | sha256sum -c -
sha256sum -c inputs.sha256
if [[ ${1:-fresh} == resume ]];then
  prior="$SCRATCH/mhd-ale-balanced"
  (cd "$prior" && sha256sum -c inputs.sha256 && sha256sum -c built.sha256)
  ln -s "$prior/build" build
  cp "$prior/built.sha256" .
  sha256sum -c built.sha256
  mkdir N64
  ln -s "$prior/N64/mode-0" N64/mode-0
  python3 balanced.py 64 0
else
  mkdir build
  cp -p "$src"/*.{cpp,hpp,o} "$src/makefile" build/
  python3 patch.py build
  python3 edges.py build
  python3 conserve.py build
  python3 balanced.py pair
  make -C build -j 8 MFEM_INSTALL_DIR="$root/mfem-install" MHD
  sha256sum build/MHD > built.sha256
fi
export ABEL_LIMIT_HEAT=1
unset ABEL_IC_ORDER ABEL_ELEM_CELLS ABEL_POINT_VALUES ABEL_POSITIVE_FIT
failed=0
for n in 64 128; do
  for mode in 0 1 2; do
    if [[ ${1:-fresh} == resume && $n == 64 && $mode == 0 ]];then continue;fi
    export ABEL_CONSERVE="$mode"
    out="$here/N$n/mode-$mode/data"
    mkdir -p "$(dirname "$out")"
    echo "BEGIN $n $mode"
    if python3 "$SCRATCH/mhd-study/sherlock_mhdale/mhdale_run.py" mhdale ale_l2 "$SWEEP_BUNDLE/configs/blast_2d_b50.toml" "$n" "$out" \
      --exe "$here/build/MHD" --mpi "srun -n 8" --geometry plane --seed 42 --repeats 1 --device "$(hostname)" --device-kind cpu \
      && python3 balanced.py "$n" "$mode"; then
      echo "CHECKED $n $mode"
    else
      if [[ $mode == 0 ]];then exit 1;fi
      failed=1
    fi
  done
done
exit "$failed"
