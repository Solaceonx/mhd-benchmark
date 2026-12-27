#!/bin/bash -l
#SBATCH --job-name=ale-sample
#SBATCH --partition=kipac,normal
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --nodes=1
#SBATCH --time=01:15:00
#SBATCH --mem=24G
#SBATCH --output=sample-%j.log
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
python3 sample.py patch
make -C build -j 8 MFEM_INSTALL_DIR="$root/mfem-install" MHD
sha256sum build/MHD > built.sha256
cd "$SWEEP_BUNDLE"
export ABEL_SUB=8
for n in 64 128; do
  for rule in midpoint gauss;do
    export ABEL_GAUSS=0
    if [[ $rule == gauss ]];then export ABEL_GAUSS=1;fi
    out="$here/N$n/$rule/data"
    mkdir -p "$(dirname "$out")"
    echo "$n $rule"
    python3 "$here/positive/mhdale_run.py" mhdale ale_l2_q4 configs/entropy.toml "$n" "$out" \
      --exe "$here/build/MHD" --mpi "srun -n 8" --geometry plane --seed 42 --repeats 1 --device "$(hostname)" --device-kind cpu --keep-native
    python3 "$here/sample.py" "$n" "$rule"
  done
done
