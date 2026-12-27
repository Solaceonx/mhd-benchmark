#!/bin/bash -l
#SBATCH --job-name=ale-shear
#SBATCH --partition=kipac,normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=01:30:00
#SBATCH --output=shear-%j.log
set -eo pipefail
module load python/3.12.1 py-numpy/2.2.6_py312 gcc/12.4.0 openmpi/4.1.6
unset SLURM_TRES_PER_TASK ABEL_ONLY_INITIAL ABEL_SAVE ABEL_RESTORE ABEL_STOP_AFTER ABEL_POINT_VALUES ABEL_IC_ORDER ABEL_ELEM_CELLS
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 ABEL_SUB=8 ABEL_IC=l2 ABEL_BOX=periodic
here="$SLURM_SUBMIT_DIR"
cd "$here"
root="$SCRATCH/mhd-codes-sweep/mhdale-yipihey"
src="$root/build-abel-l2"
bundle="$SCRATCH/mhd-study/sherlock_mhdale"
source "$bundle/options.sh"
echo "4cccaf92fe71751cf0d770ebca73d58979724c05d566d795321b2256dbe4b39c  $src/MHD" | sha256sum -c -
echo "7f27cdc19538691eff268a18a1b3e1e0c9db6139235825ac0798444350304381  $src/testcase_Abel.cpp" | sha256sum -c -
mkdir build
cp -p "$src"/*.{cpp,hpp,o} "$src/makefile" build/
# Change only the initial transverse velocity in this private KH executable.
sed -i 's/v(0) = q.vx; v(1) = q.vy;/v(0) = q.vx; v(1) = 0.;/' build/testcase_Abel.cpp
grep -F 'v(0) = q.vx; v(1) = 0.;' build/testcase_Abel.cpp
make -C build -j 8 MFEM_INSTALL_DIR="$root/mfem-install" MHD
sha256sum build/MHD > built.sha256
for n in 64 128;do
  export ABEL_N="$n"
  export ABEL_SPEC="$SCRATCH/mhd-results-mhdale-l2full/kh_uniform-mhdale-ale_l2-run-N$n-s42/data/ic.spec"
  expect=0da179f15b83c972c3f13870171e62588a8912d84d86e7f79476b0e6532e0e2f
  if [[ "$n" == 128 ]]; then expect=d203e45b710b9f4011d8af0f1272c5f3e360e67ea4ace1efaa60d8b55f4706b9;fi
  echo "$expect  $ABEL_SPEC" | sha256sum -c -
  python3 "$bundle/make_mesh.py" "$((n/2))" "mesh$n.mesh"
  for cadence in free fixed;do
    end=0.5
    opts=$MHDALE_PERIODIC_ALE
    if [[ $cadence == free ]];then
      end=0.05
      opts=${opts/-fsr -fsri 10/-no-fsr -mr 4}
    fi
    for visc in 0 1;do
      work="$here/N$n-$cadence-v$visc"
      mkdir -p "$work/output"
      export ABEL_VISC="$visc"
      printf '0.01\n0.05\n' > "$work/times.dat"
      if [[ $cadence == fixed ]];then printf '0.1\n0.25\n0.5\n' >> "$work/times.dat";fi
      echo "$n $cadence viscosity=$visc $MHDALE_ORDERS $opts"
      (cd "$work"; srun -n 8 "$here/build/MHD" -p 100 -dim 2 -m "$here/mesh$n.mesh" -rs 0 \
          $MHDALE_ORDERS $opts -tf "$end" -ptf times.dat -od output > solver.log 2>&1)
      grep -m1 "viscosity $visc, initial state limited L2" "$work/solver.log"
    done
  done
done
python3 steady.py
