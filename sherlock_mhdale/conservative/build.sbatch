#!/bin/bash -l
#SBATCH --job-name=ale-cons-build
#SBATCH --partition=kipac,normal
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --nodes=1
#SBATCH --mem=24G
#SBATCH --time=00:20:00
#SBATCH --output=build-%j.log
set -eo pipefail
module load python/3.12.1 gcc/12.4.0 openmpi/4.1.6
unset SLURM_TRES_PER_TASK
export OMP_NUM_THREADS=1 ABEL_N=64 ABEL_SUB=8 ABEL_IC=l2 ABEL_BOX=periodic ABEL_VISC=1
here="$SLURM_SUBMIT_DIR"
cd "$here"
root="$SCRATCH/mhd-codes-sweep/mhdale-yipihey"
src="$root/build-abel-l2"
echo "4cccaf92fe71751cf0d770ebca73d58979724c05d566d795321b2256dbe4b39c  $src/MHD" | sha256sum -c -
export ABEL_SPEC="$SCRATCH/mhd-results-mhdale-l2full/kh_uniform-mhdale-ale_l2-run-N64-s42/data/ic.spec"
test -s "$ABEL_SPEC"
bundle="$SCRATCH/mhd-study/sherlock_mhdale"
source "$bundle/options.sh"
mkdir build
cp -p "$src"/*.{cpp,hpp,o} "$src/makefile" build/
python3 patch.py build
make -C build -j 8 MFEM_INSTALL_DIR="$root/mfem-install" MHD
sha256sum build/MHD > built.sha256
python3 "$bundle/make_mesh.py" 32 mesh.mesh
echo 0.1 > times.dat
for mode in stock 0 1 2;do
  exe="$here/build/MHD"
  if [[ $mode == stock ]];then exe="$src/MHD";unset ABEL_CONSERVE;else export ABEL_CONSERVE="$mode";fi
  mkdir -p "trial-$mode/output"
  (cd "trial-$mode"; srun -n 8 "$exe" -p 100 -dim 2 -m "$here/mesh.mesh" -rs 0 $MHDALE_ORDERS $MHDALE_PERIODIC_ALE -tf 0.1 -ptf "$here/times.dat" -od output > solver.log 2>&1) || { tail -30 "trial-$mode/solver.log";exit 1; }
  tail -1 "trial-$mode/output/magnetic_audit.csv"
  grep -q ',post_remap,' "trial-$mode/output/magnetic_audit.csv"
  if [[ $mode == 1 || $mode == 2 ]];then grep -m1 "^BUDGET $mode " "trial-$mode/solver.log";fi
done
cmp trial-stock/output/abel_frame_001.bin trial-0/output/abel_frame_001.bin
echo PASSED
