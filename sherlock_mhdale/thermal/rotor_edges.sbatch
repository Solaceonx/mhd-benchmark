#!/bin/bash -l
#SBATCH --job-name=ale-rotor-edge
#SBATCH --partition=kipac,normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=02:15:00
#SBATCH --output=rotor-%j.log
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
  prior="$SCRATCH/mhd-ale-rotor-edges"
  (cd "$prior" && sha256sum -c inputs.sha256 && sha256sum -c built.sha256)
  ln -s "$prior/build" build
  cp "$prior/built.sha256" .
  sha256sum -c built.sha256
  mkdir N64
  ln -s "$prior/N64/mode-2" N64/mode-2
  python3 rotor_edges.py 64 2
else
  mkdir build
  cp -p "$src"/*.{cpp,hpp,o} "$src/makefile" build/
  python3 patch.py build
  python3 edges.py build
  make -C build -j 8 MFEM_INSTALL_DIR="$root/mfem-install" MHD
  sha256sum build/MHD > built.sha256
fi
bundle="$SCRATCH/mhd-study/sherlock_mhdale"
unset ABEL_POINT_VALUES ABEL_IC_ORDER ABEL_ELEM_CELLS ABEL_POSITIVE_FIT
for n in 64 128 256;do
  for mode in 2 1;do
    if [[ $mode == 1 && ! -f $here/N$n/need_full ]];then continue;fi
    if [[ ${1:-fresh} == resume && $n == 64 && $mode == 2 ]];then continue;fi
    export ABEL_LIMIT_HEAT="$mode"
    out="$here/N$n/mode-$mode/data"
    mkdir -p "$(dirname "$out")"
    echo "BEGIN $n $mode"
    python3 "$bundle/mhdale_run.py" mhdale ale_l2 "$SWEEP_BUNDLE/configs/rotor.toml" "$n" "$out" \
      --exe "$here/build/MHD" --mpi "srun -n 8" --geometry plane --seed 42 --repeats 1 --device "$(hostname)" --device-kind cpu
    python3 rotor_edges.py "$n" "$mode"
  done
done
