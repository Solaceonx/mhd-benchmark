#!/bin/bash -l
# First controlled saturated-start comparison, on one shared 128³ state.
#SBATCH --job-name=mhd-saturated-pilot
#SBATCH --partition=gpu,owners
#SBATCH --requeue
#SBATCH -G 1
#SBATCH --constraint=GPU_SKU:H100_SXM5
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x-%j.out
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export SWEEP_BUNDLE="$PWD"
export MHD_RESULTS="$SCRATCH/mhd-results-saturated-decay/$SLURM_JOB_ID"
source jobs/common.sh
prepare_environment
prepare_codes
load_modules "devel gcc/12.4.0 cuda/12.4.0 openmpi/4.1.6"
unset SLURM_TRES_PER_TASK
exe="${ATHENAK_MPI_EXE:?}"
work="${L_SCRATCH_JOB:?}"
launch="srun --mpi=pmix --cpu-bind=cores --gpu-bind=single:1"
device="$(nvidia-smi --query-gpu=name --format=csv,noheader | head -n1)"

power=24
for duration in 1.2 1.6 2.0; do
    drive="$work/drive-$duration"
    archive="$MHD_RESULTS/drive-$duration"
    mkdir -p "$archive"
    rc=0
    python3 tools/prepare_saturated.py "$exe" "$drive" --launch "$launch" \
        --duration "$duration" --injection "$power" || rc=$?
    for file in drive.athinput drive.spec drive.log driven.csv drive-summary.json; do
        if [[ -f "$drive/$file" ]]; then cp "$drive/$file" "$archive/"; fi
    done
    if (( rc == 0 )); then break; fi
    if [[ ! -s "$drive/drive-summary.json" ]]; then exit "$rc"; fi
    # Use the measured late Mach number to tune the power, with a bounded adjustment.
    power="$(python3 - "$drive/drive-summary.json" <<'PY'
import json
import sys

with open(sys.argv[1]) as stream:
    summary = json.load(stream)
mach = 0.5*(summary['recent_rms_mach'] + summary['selected_rms_mach'])
print(summary['forcing_rate'] * min(2.0, max(0.5, (9/mach)**3)))
PY
    )"
done
if (( rc != 0 )); then
    echo "Driving did not pass the saturation check. See $MHD_RESULTS"
    exit "$rc"
fi
restart="$(python3 -c 'import json, sys; print(json.load(open(sys.argv[1]))["restart"])' "$drive/drive-summary.json")"
cp "$drive/rst/$restart" "$MHD_RESULTS/driven-selected.rst"
cp "$drive/drive-summary.json" "$MHD_RESULTS/"
cp "$drive"/common.{state,face1,face2,face3} "$MHD_RESULTS/"

config="configs/decay_supersonic.toml"
for variant in best best_fofc; do
    case_dir="$work/athenak-$variant"
    mkdir -p "$case_dir"
    if ! python3 codes/external.py athenak "$variant" "$config" 128 "$case_dir/data" \
        --state-prefix "$MHD_RESULTS/common" --exe "$exe" --mpi "$launch" \
        --seed 42 --repeats 1 --device "$device" --device-kind gpu; then
        test -s "$case_dir/data/athenak_${variant}_r1/run.toml"
    fi
    cp -a "$case_dir" "$MHD_RESULTS/"
done

base="$MHD_CODES/ramses2-04abdd9-build"
source ../sherlock_miniramses/compiler.sh
use_nvhpc "$(cat "$base/nvhpc_module.txt")"
case_dir="$work/ramses2-uct"
mkdir -p "$case_dir"
if ! python3 ../sherlock_miniramses/miniramses_run.py ramses2 uct "$config" 128 "$case_dir/data" \
    --state-prefix "$MHD_RESULTS/common" --exe "$base/nd3_p8/bin/ramses3d" \
    --seed 42 --repeats 1 --device "$device" --device-kind gpu; then
    test -s "$case_dir/data/ramses2_uct_r1/run.toml"
fi
cp -a "$case_dir" "$MHD_RESULTS/"
