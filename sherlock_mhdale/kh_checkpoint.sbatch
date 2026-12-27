#!/bin/bash -l
#SBATCH --job-name=ale-kh256-ck
#SBATCH --partition=kipac,normal
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=4G
#SBATCH --time=1-00:00:00
#SBATCH --output=%x-%j.out
set -eo pipefail
cd "$SLURM_SUBMIT_DIR"
here=$PWD
src="$SCRATCH/mhd-codes-instability/mhdale-build"
root="$SCRATCH/mhd-instability/sherlock_mhdale"
data="$SCRATCH/mhd-results-instability/kh_boosted-mhdale-ale_l2-run-N256-s42/data"
grep -Fx 'problem kh_boosted' "$data/ic.spec"
grep -Fx 'boost_x 10' "$data/ic.spec"
grep -Fx 'n 256' "$data/ic.spec"
grep -q '"kh_boosted"' "$src/abel_problems.hpp"
if [[ ! -s verified.sha256 ]]; then
(
    module load python/3.12.1 gcc/12.4.0 openmpi/4.1.6
    unset SLURM_TRES_PER_TASK ABEL_SAVE ABEL_RESTORE ABEL_FINAL_STATE ABEL_STOP_AFTER
    export ABEL_N=256 ABEL_SPEC="$data/ic.spec" ABEL_SUB=8 ABEL_BOX=periodic ABEL_IC=l2 OMP_NUM_THREADS=1
    source "$root/options.sh"
    mkdir "test-$SLURM_JOB_ID"
    cd "test-$SLURM_JOB_ID"
    work=$PWD
    python3 "$here/checkpoint_trial.py" "$src" build
    cmp build/abel_problems.hpp "$src/abel_problems.hpp"
    (cd build && make -j8 MFEM_INSTALL_DIR="$SCRATCH/mhd-codes-sweep/mhdale-yipihey/mfem-install" MHD > build.log 2>&1) || { tail -30 build/build.log; exit 1; }
    mkdir checkpoint final_direct final_resumed
    echo 0.004 > times.dat
    trial() (
        echo "Starting $1 $(date -u)"
        mkdir -p "$1/output"
        cd "$1"
        srun -n 16 "$work/build/MHD" -p 100 -dim 2 -m "$data/mhdale_ale_l2_r1/mesh.mesh" -rs 0 \
            $MHDALE_ORDERS $MHDALE_PERIODIC_ALE -tf 0.004 -ptf "$work/times.dat" -od output > solver.log 2>&1 || { tail -30 solver.log; exit 1; }
        tail -1 output/time_step.dat
    )
    ABEL_SAVE="$work/checkpoint" ABEL_STOP_AFTER=10 trial first
    test -s checkpoint/complete
    ABEL_RESTORE="$work/checkpoint" ABEL_FINAL_STATE="$work/final_resumed" trial resumed
    ABEL_FINAL_STATE="$work/final_direct" trial direct
    for f in complete rank.{0..15}; do
        test -s "final_direct/$f"
        cmp "final_direct/$f" "final_resumed/$f"
    done
    cmp direct/output/abel_frame_001.bin resumed/output/abel_frame_001.bin
    cmp direct/output/abel_frame_001.txt resumed/output/abel_frame_001.txt
    grep -m1 ',restored,' resumed/output/magnetic_audit.csv
    echo "PASS boosted KH 256^2 restart, 16 rank states and final frame identical"
    cp build/MHD "$here/MHD"
    cd "$here"
    sha256sum MHD "$src/abel_problems.hpp" "$data/ic.spec" > verified.tmp
    mv verified.tmp verified.sha256
)
fi
sha256sum -c verified.sha256
echo "Starting production boosted KH through t=3"
exec bash checkpoint_retry.sbatch kh_boosted
