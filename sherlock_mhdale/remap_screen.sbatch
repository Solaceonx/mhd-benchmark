#!/bin/bash -l
# Submit once from $SCRATCH/mhd-ale-remap-screen. Each task changes one aspect of KH remapping.
#SBATCH --job-name=ale-remap
#SBATCH --partition=kipac,normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=02:30:00
#SBATCH --array=1-3%2
#SBATCH --output=remap-%A-%a.log
set -eo pipefail
base="$SCRATCH/mhd-ale-remap-screen"
src="$SCRATCH/mhd-study/sherlock_mhdale"
export SWEEP_BUNDLE="$SCRATCH/mhd-study/sherlock_sweep"
export MHD_CODES="$SCRATCH/mhd-codes-sweep" OMP_NUM_THREADS=1
exe="$MHD_CODES/mhdale-yipihey/build-abel-l2/MHD"
echo "4cccaf92fe71751cf0d770ebca73d58979724c05d566d795321b2256dbe4b39c  $exe" | sha256sum -c -
case "$SLURM_ARRAY_TASK_ID" in
  1) label=local_density; before="-bpt 1"; after="-bpt 2"; schedule="every 10 steps" ;;
  2) label=distortion; before="-fsr -fsri 10"; after="-no-fsr -mr 1.25"; schedule="on mesh quality (maximum Jacobian singular value ratio 1.25)" ;;
  3) label=transfer_cfl; before="-rma 1"; after="-rma 1 -rcfl 0.2"; schedule="every 10 steps" ;;
  *) exit 2 ;;
esac
work="$base/$label"
export MHD_RESULTS="$work/results"
mkdir -p "$work"
cd "$SWEEP_BUNDLE"
source jobs/common.sh
prepare_environment
prepare_codes
load_modules "gcc/12.4.0 openmpi/4.1.6"
unset SLURM_TRES_PER_TASK
# Make private driver copies. The shared study, control and other runs remain unmodified.
cp "$src/make_mesh.py" "$work/"
sed "s/every 10 steps/$schedule/g" "$src/mhdale_run.py" > "$work/mhdale_run.py"
grep -qF -- "$before" "$src/options.sh"
sed "s/$before /$after /g" "$src/options.sh" > "$work/options.sh"
source "$work/options.sh"
[[ " $MHDALE_PERIODIC_ALE " == *" $after "* ]]
echo "$label $MHDALE_PERIODIC_ALE"
out="$MHD_RESULTS/kh_uniform-mhdale-ale_l2-run-N128-s42/data"
mkdir -p "$(dirname "$out")"
python3 "$work/mhdale_run.py" mhdale ale_l2 "$SWEEP_BUNDLE/configs/kh_uniform.toml" 128 "$out" \
    --exe "$exe" --mpi "srun -n 8" --geometry plane --seed 42 --repeats 1 --resume --device "$(hostname)" --device-kind cpu
d="$out/mhdale_ale_l2_r1"
grep -qF -- " $after " "$d/command.txt"
grep -q 'd203e45b710b9f4011d8af0f1272c5f3e360e67ea4ace1efaa60d8b55f4706b9' "$out/environment.toml"
grep -q 'status = "complete"' "$d/run.toml"
grep -q 'postprocessed = true' "$d/run.toml"
test -s "$d/output/magnetic_audit.csv"
