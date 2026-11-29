#!/bin/bash -l
# Paired viscosity/resistivity calibration and first turbulent comparison.
#SBATCH --job-name=mhd-explicit-diffusion
#SBATCH --partition=gpu,owners
#SBATCH --requeue
#SBATCH -G 1
#SBATCH --constraint=GPU_SKU:H100_SXM5
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=01:00:00
#SBATCH --output=logs/%x-%j.out
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export MHD_RESULTS="$SCRATCH/mhd-results-dissipation-followup/$SLURM_JOB_ID"
source jobs/common.sh
prepare_environment
prepare_codes
load_modules 'devel gcc/12.4.0 cuda/12.4.0 openmpi/4.1.6'
unset SLURM_TRES_PER_TASK
work="${L_SCRATCH_JOB:?}"
exe="${ATHENAK_MPI_EXE:?}"
device="$(nvidia-smi --query-gpu=name --format=csv,noheader | head -n1)"
launch='srun --mpi=pmix --cpu-bind=cores --gpu-bind=single:1'
shared="$SCRATCH/mhd-results-saturated-decay/53913807/common"
coefficient=0.005

for problem in alfven decay_supersonic; do
    { printf 'nu_iso = %s\neta_ohm = %s\n' "$coefficient" "$coefficient"; cat "configs/$problem.toml"; } > "$work/$problem.toml"
done

run() {
    local label="$1" variant="$2" config="$3" n="$4" geometry="$5" rc=0
    shift 5
    python3 codes/external.py athenak "$variant" "$config" "$n" "$work/$label/data" \
        --geometry "$geometry" --exe "$exe" --mpi "$launch" --seed 42 --repeats 1 \
        --device "$device" --device-kind gpu "$@" || rc=$?
    if [[ -d "$work/$label" ]]; then
        mkdir -p "$MHD_RESULTS/$label"
        rsync -a --exclude /data/*/bin --exclude /data/*/rst --exclude 'state_*.bin' "$work/$label/" "$MHD_RESULTS/$label/"
    fi
    return "$rc"
}

if [[ -n "${1:-}" ]]; then
    grids=(128 256)
    family="$1"
else
    grids=(128)
    for n in 64 128; do
        for variant in matched plm_hlld; do
            run "wave-$n-$variant" "$variant" "$work/alfven.toml" "$n" plane
        done
    done
    python3 tools/dissipation_followup.py calibrate "$work" "$coefficient" > "$MHD_RESULTS/wave-calibration.json"
fi

for n in "${grids[@]}"; do
    if [[ -n "${family:-}" ]]; then shared="$family/N$n/common"; fi
    for variant in matched plm_hlld; do
        run "decay-$n-ideal-$variant" "$variant" configs/decay_supersonic.toml "$n" cube --state-prefix "$shared"
        run "decay-$n-diffusive-$variant" "$variant" "$work/decay_supersonic.toml" "$n" cube --state-prefix "$shared"
    done
done
python3 tools/dissipation_followup.py decay "$work" "$coefficient" > "$MHD_RESULTS/decay-comparison.json"
