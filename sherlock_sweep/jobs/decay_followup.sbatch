#!/bin/bash -l
# One complete start-state × flux-correction comparison per seed.
#SBATCH --job-name=mhd-decay-followup
#SBATCH --partition=gpu,owners
#SBATCH --requeue
#SBATCH -G 1
#SBATCH --constraint=GPU_SKU:H100_SXM5
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=01:30:00
#SBATCH --array=42-43%1
#SBATCH --output=logs/%x-%A_%a.out
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export MHD_RESULTS="$SCRATCH/mhd-results-decay-followup/$SLURM_ARRAY_JOB_ID/seed-$SLURM_ARRAY_TASK_ID"
source jobs/common.sh
prepare_environment
prepare_codes
load_modules 'devel gcc/12.4.0 cuda/12.4.0 openmpi/4.1.6'
unset SLURM_TRES_PER_TASK
exe="$PWD/build/athenak-mpi"
seed="$SLURM_ARRAY_TASK_ID"
work="${L_SCRATCH_JOB:?}"
launch='srun --mpi=pmix --cpu-bind=cores --gpu-bind=single:1'
device="$(nvidia-smi --query-gpu=name --format=csv,noheader | head -n1)"
config="$work/decay_supersonic.toml"
{ printf '%s\n' 'trace_decay_events = true'; cat configs/decay_supersonic.toml; } > "$config"

for variant in best best_fofc; do
    work_case="$work/smooth-$variant"
    rc=0
    python3 codes/external.py athenak "$variant" "$config" 128 "$work_case/data" \
        --exe "$exe" --mpi "$launch" --seed "$seed" --repeats 1 --device "$device" --device-kind gpu || rc=$?
    mkdir -p "$MHD_RESULTS/$(basename "$work_case")"
    rsync -a --exclude bin --exclude rst --exclude '*.bin' "$work_case/" "$MHD_RESULTS/$(basename "$work_case")/"
    if (( rc != 0 )); then test -s "$work_case/data/athenak_${variant}_r1/run.toml"; fi
done

if (( seed == 42 )); then
    shared="$SCRATCH/mhd-results-saturated-decay/53913807"
    cp "$shared/drive-summary.json" "$MHD_RESULTS/drive-summary.json"
    prefix="$shared/common"
else
    power=6.543548249121217
    for duration in 2.0 2.4 2.8; do
        drive="$work/drive-$duration"
        archive="$MHD_RESULTS/drive-$duration"
        mkdir -p "$archive"
        rc=0
        python3 tools/prepare_saturated.py "$exe" "$drive" --launch "$launch" --seed "$seed" \
            --forcing-seed 2 --duration "$duration" --injection "$power" || rc=$?
        for file in drive.athinput drive.spec drive.log driven.csv drive-summary.json; do
            if [[ -f "$drive/$file" ]]; then cp "$drive/$file" "$archive/"; fi
        done
        if (( rc == 0 )); then break; fi
        if [[ ! -s "$drive/drive-summary.json" ]]; then exit "$rc"; fi
        power="$(python3 -c 'import json,sys; s=json.load(open(sys.argv[1])); m=(s["recent_rms_mach"]+s["selected_rms_mach"])/2; print(s["forcing_rate"]*min(2.,max(.5,(9/m)**3)))' "$drive/drive-summary.json")"
    done
    if (( rc != 0 )); then exit "$rc"; fi
    cp "$drive"/common.{state,face1,face2,face3} "$MHD_RESULTS/"
    cp "$drive/drive-summary.json" "$MHD_RESULTS/"
    prefix="$MHD_RESULTS/common"
fi

for variant in best best_fofc; do
    work_case="$work/saturated-$variant"
    rc=0
    python3 codes/external.py athenak "$variant" "$config" 128 "$work_case/data" \
        --state-prefix "$prefix" --exe "$exe" --mpi "$launch" --seed "$seed" --repeats 1 \
        --device "$device" --device-kind gpu || rc=$?
    mkdir -p "$MHD_RESULTS/$(basename "$work_case")"
    rsync -a --exclude bin --exclude rst --exclude '*.bin' "$work_case/" "$MHD_RESULTS/$(basename "$work_case")/"
    if (( rc != 0 )); then test -s "$work_case/data/athenak_${variant}_r1/run.toml"; fi
done
python3 tools/decay_events.py "$MHD_RESULTS" > "$MHD_RESULTS/summary.json"
