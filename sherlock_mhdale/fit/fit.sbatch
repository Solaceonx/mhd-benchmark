#!/bin/bash -l
#SBATCH --job-name=ale-fit
#SBATCH --partition=kipac,normal
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --nodes=1
#SBATCH --time=02:15:00
#SBATCH --mem=24G
#SBATCH --output=fit-%j.log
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
python3 positive.py "$SCRATCH/mhd-study/sherlock_mhdale"
make -C build -j 8 MFEM_INSTALL_DIR="$root/mfem-install" MHD
sha256sum build/MHD > built.sha256
cd "$SWEEP_BUNDLE"
for n in 64 128;do
  for spec in stock-4-8 positive-4-8 positive-2-8 positive-4-16; do
    IFS=- read -r mode degree samples <<< "$spec"
    variant=ale_l2
    if [[ $degree == 4 ]];then variant=ale_l2_q4;fi
    export ABEL_SUB="$samples"
    out="$here/N$n/$spec/data"
    mkdir -p "$(dirname "$out")"
    echo "$n $spec"
    python3 "$here/$mode/mhdale_run.py" mhdale "$variant" configs/entropy.toml "$n" "$out" \
      --exe "$here/build/MHD" --mpi "srun -n 8" --geometry plane --seed 42 --repeats 1 --device "$(hostname)" --device-kind cpu --keep-native
    python3 "$here/verify.py" "$n" "$spec"
  done
done
