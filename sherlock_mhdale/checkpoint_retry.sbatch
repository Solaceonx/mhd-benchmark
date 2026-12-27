#!/bin/bash -l
#SBATCH --partition=normal,kipac
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=4G
#SBATCH --output=%x-%j.out
set -eo pipefail
case "$1" in
 fadeev) campaign=fadeev; n=512; ranks=32 ;;
 kh_boosted) (cd "$SLURM_SUBMIT_DIR" && sha256sum -c verified.sha256) || exit 2; campaign=instability; n=256; ranks=16 ;;
 *) exit 2 ;;
esac
test "$SLURM_NTASKS" = "$ranks"
unset SLURM_TRES_PER_TASK ABEL_SAVE ABEL_RESTORE ABEL_STOP_AFTER ABEL_FINAL_STATE
here="$SLURM_SUBMIT_DIR"
root="$SCRATCH/mhd-$campaign"
export SWEEP_BUNDLE="$root/sherlock_sweep" MHD_CODES="$SCRATCH/mhd-codes-$campaign" OMP_NUM_THREADS=1 ABEL_SUB=8
base="$1-mhdale-ale_l2-run-N$n-s42"
export ORIGINAL="$SCRATCH/mhd-results-$campaign/$base/data"
out="$here/$base/data"
mkdir -p "$here/$base"
cd "$SWEEP_BUNDLE"
source jobs/common.sh
prepare_environment
prepare_codes
load_modules "gcc/12.4.0 openmpi/4.1.6"
cmp "$ORIGINAL/input.toml" "configs/$1.toml"
if [[ ! -d "$out" ]]; then
    mkdir "$out"
    cp "$ORIGINAL/ic.spec" "$ORIGINAL/input.toml" "$out/"
fi
python3 "$root/sherlock_mhdale/mhdale_run.py" mhdale ale_l2 "configs/$1.toml" "$n" "$out" \
 --exe "$here/MHD" --mpi "python3 $here/segments.py srun -n $ranks" --geometry plane \
 --repeats 1 --resume --keep-native --device "$(hostname)" --device-kind cpu
grep -Fx 'status = "complete"' "$out/mhdale_ale_l2_r1/run.toml"
grep -Fx 'postprocessed = true' "$out/mhdale_ale_l2_r1/run.toml"
