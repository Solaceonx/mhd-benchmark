#!/bin/bash -l
# Prove distributed driving, CT restart export and shared-state restriction before 1024³.
#SBATCH --job-name=mhd-decay-reference-pilot
#SBATCH --partition=gpu,owners
#SBATCH --requeue
#SBATCH --nodes=1
#SBATCH -G 2
#SBATCH --constraint=GPU_SKU:H100_SXM5
#SBATCH --ntasks=2
#SBATCH --cpus-per-task=4
#SBATCH --mem=100G
#SBATCH --time=03:30:00
#SBATCH --output=logs/%x-%j.out
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export MHD_RESULTS="$SCRATCH/mhd-results-decay-reference-pilot/$SLURM_JOB_ID"
source jobs/common.sh
prepare_environment
prepare_codes
load_modules 'devel gcc/12.4.0 cuda/12.4.0 openmpi/4.1.6'
unset SLURM_TRES_PER_TASK
exe="${ATHENAK_MPI_EXE:?}"
work="${L_SCRATCH_JOB:?}"
launch='srun --mpi=pmix --cpu-bind=cores --gpu-bind=single:1'
device="$(nvidia-smi --query-gpu=name --format=csv,noheader | head -n1)"
power=6.543548249121217

for duration in 2.0 2.4; do
    drive="$work/drive-$duration"
    archive="$MHD_RESULTS/drive-$duration"
    mkdir -p "$archive"
    rc=0
    python3 tools/prepare_saturated.py "$exe" "$drive" --n 256 --meshblock 128 --restrict 128 256 \
        --launch "$launch" --seed 42 --forcing-seed 1 --duration "$duration" --injection "$power" || rc=$?
    for file in drive.athinput drive.spec drive.log driven.csv drive-summary.json; do
        if [[ -f "$drive/$file" ]]; then cp "$drive/$file" "$archive/"; fi
    done
    if (( rc == 0 )); then break; fi
    if [[ ! -s "$drive/drive-summary.json" ]]; then exit "$rc"; fi
    power="$(python3 -c 'import json,sys; s=json.load(open(sys.argv[1])); m=(s["recent_rms_mach"]+s["selected_rms_mach"])/2; print(s["forcing_rate"]*min(2.,max(.5,(9/m)**3)))' "$drive/drive-summary.json")"
done
if (( rc != 0 )); then exit "$rc"; fi
cp "$drive/drive-summary.json" "$MHD_RESULTS/"
rsync -a "$drive/states/" "$MHD_RESULTS/states/"

for n in 128 256; do
    output="$work/decay-N$n"
    mkdir -p "$MHD_RESULTS/decay-N$n"
    rc=0
    python3 codes/external.py athenak best_fofc configs/decay_supersonic.toml "$n" "$output/data" \
        --state-prefix "$MHD_RESULTS/states/N$n/common" --exe "$exe" --mpi "$launch" \
        --seed 42 --repeats 1 --meshblock "$((n/2))" --device "$device" --device-kind gpu || rc=$?
    rsync -a --exclude bin --exclude rst --exclude '*.bin' "$output/" "$MHD_RESULTS/decay-N$n/"
    if (( rc != 0 )); then exit "$rc"; fi
done
