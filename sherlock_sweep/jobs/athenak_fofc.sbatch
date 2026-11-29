#!/bin/bash -l
# Submit from a sweep bundle with a pinned AthenaK H100 build already available.
# Usage: sbatch jobs/athenak_fofc.sbatch [N ...]. Defaults to the 64³ and 128³ pilot.
# For 512³, supply two ranks/GPUs, the MPI executable, one seed per array task,
# and at least 75 minutes of backfill time for evolution and diagnostics.
#SBATCH --job-name=athenak-fofc
#SBATCH --partition=gpu,owners
#SBATCH --requeue
#SBATCH -G 1
#SBATCH --constraint=GPU_SKU:H100_SXM5
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=00:45:00
#SBATCH --time-min=00:25:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.out
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export MHD_RESULTS="$SCRATCH/mhd-results-athenak-fofc/$SLURM_JOB_ID"
source jobs/common.sh
prepare_environment
prepare_codes
load_modules "${MHD_GPU_RUN_MODULES:-devel cuda/12.4.0 gcc/12.4.0}"
exe="$ATHENAK_DIR/build-$(gpu_arch)-fp64/src/athena"
if (( SLURM_NTASKS > 1 )); then
    load_modules "openmpi/4.1.6"
    exe="${ATHENAK_MPI_EXE:?A multi-rank AthenaK build is required}"
    unset SLURM_TRES_PER_TASK
    launch="srun --mpi=pmix --cpu-bind=cores --gpu-bind=single:1"
fi
test -x "$exe"
device="$(nvidia-smi --query-gpu=name --format=csv,noheader | head -n1)"
work="${L_SCRATCH_JOB:?Node-local scratch is required}"
df -h "$work"

(( $# )) || set -- 64 128
seeds=(42 43)
if [[ -n "${SLURM_ARRAY_TASK_ID:-}" ]]; then
    seeds=("$SLURM_ARRAY_TASK_ID")
fi

failed=0
for n in "$@"; do
    for seed in "${seeds[@]}"; do
        name="decay_supersonic-athenak-best_fofc-run-N$n-s$seed"
        mkdir -p "$work/$name"
        echo "=== $name ($(date -u))"
        args=(--exe "$exe" --geometry cube --seed "$seed" --repeats 1 --device "$device" --device-kind gpu)
        if (( SLURM_NTASKS > 1 )); then
            args+=(--mpi "$launch" --meshblock "$((n/2))")
        fi
        if ! python3 codes/external.py athenak best_fofc configs/decay_supersonic.toml "$n" "$work/$name/data" \
            "${args[@]}" < /dev/null; then
            failed=1
        fi
        cp -a "$work/$name" "$MHD_RESULTS/"
        if (( failed && n == 32 )); then exit 1; fi
    done
done
exit "$failed"
