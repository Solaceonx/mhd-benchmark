#!/bin/bash -l
#SBATCH --job-name=ale-replay
#SBATCH --partition=kipac,normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --output=replay-%j.log
set -eo pipefail
module load python/3.12.1 py-numpy/2.2.6_py312 gcc/12.4.0 openmpi/4.1.6
unset SLURM_TRES_PER_TASK ABEL_ONLY_INITIAL ABEL_SAVE ABEL_RESTORE ABEL_STOP_AFTER ABEL_POINT_VALUES ABEL_IC_ORDER ABEL_ELEM_CELLS
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 ABEL_SUB=8 ABEL_IC=l2 ABEL_BOX=periodic ABEL_N=64
here="$SLURM_SUBMIT_DIR"
cd "$here"
sha256sum -c inputs.sha256
root="$SCRATCH/mhd-codes-sweep/mhdale-yipihey"
src="$root/build-abel-l2"
stock="$SCRATCH/mhd-ale-cons-kh/mode-0/kh_uniform-mhdale-ale_l2-run-N64-s42/data/mhdale_ale_l2_r1"
export ABEL_SPEC="$SCRATCH/mhd-results-mhdale-l2full/kh_uniform-mhdale-ale_l2-run-N64-s42/data/ic.spec"
echo "0da179f15b83c972c3f13870171e62588a8912d84d86e7f79476b0e6532e0e2f  $ABEL_SPEC" | sha256sum -c -
echo "4cccaf92fe71751cf0d770ebca73d58979724c05d566d795321b2256dbe4b39c  $src/MHD" | sha256sum -c -
mkdir build
cp -p "$src"/*.{cpp,hpp,o} "$src/makefile" build/
python3 replay.py setup "$stock"
make -C build -j 8 MFEM_INSTALL_DIR="$root/mfem-install" MHD
sha256sum build/MHD schedule.dat > built.sha256
source options.sh
python3 make_mesh.py 32 mesh.mesh
for run in 1 off 0.1 0; do
  export ABEL_VISC=1 ABEL_SHEAR_FLOOR="$run"
  if [[ $run == off ]];then export ABEL_VISC=0 ABEL_SHEAR_FLOOR=1;fi
  mkdir "$run"
  mkdir "$run/output"
  echo "case $run"
  (cd "$run"; srun -n 8 "$here/build/MHD" -p 100 -dim 2 -m ../mesh.mesh -rs 0 \
    $MHDALE_ORDERS ${MHDALE_PERIODIC_ALE/-fsri 10/-fsri 20} -tf 1.0 -ptf ../times.dat -od output > solver.log 2>&1)
  python3 replay.py "$run" "$stock"
done
