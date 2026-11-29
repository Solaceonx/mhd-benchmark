#!/bin/bash -l
# Build and verify MPI-AMRVAC before generating independent 2048² references.
#SBATCH --job-name=amrvac-reference
#SBATCH --partition=normal,owners
#SBATCH --requeue
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --mem=12G
#SBATCH --time=00:40:00
#SBATCH --output=logs/%x-%j.out
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
module load devel gcc/12.4.0 openmpi/4.1.6
source jobs/common.sh
prepare_environment
prepare_codes
export OMP_NUM_THREADS=1
tests=(brio_wu_rotated orszag_tang kh_uniform)
work="${L_SCRATCH_JOB:?}"
exe="$MHD_BUNDLE/build/amrvac"
results="${SCRATCH:?}/mhd-results-amrvac-reference/$SLURM_JOB_ID"
mkdir -p "$results"

benchmark() {
    local test="$1" n="$2" case_dir target rc=0
    local -a args
    shift 2
    case_dir="$work/$test${AMRVAC_SUFFIX:-}"
    target="$results/$test${AMRVAC_SUFFIX:-}"
    mkdir -p "$target"
    args=("$test" "$n" "$case_dir" --exe "$exe" --source "$MHD_BUNDLE/upstream"
          --launch "srun --mpi=pmix --cpu-bind=cores --ntasks=${AMRVAC_RANKS:-$SLURM_NTASKS}" --restrict "$@")
    if [[ "${AMRVAC_ROBUST:-0}" == 1 ]]; then args+=(--robust); fi
    python3 "${AMRVAC_DRIVER:-codes/amrvac/amrvac_reference.py}" "${args[@]}" || rc=$?
    for artifact in "$case_dir"/{run.toml,abel.par,abel.log,amrvac.log,ref_N*_final.bin}; do
        if [[ -f "$artifact" ]]; then cp "$artifact" "$target/"; fi
    done
    return "$rc"
}

case "${1:-}" in
    verify)
        export AMRVAC_DIR="$work/upstream"
        cp -a upstream "$AMRVAC_DIR"
        mkdir -p "$work/build" "$(dirname "$exe")"
        cp codes/amrvac/mod_usr.t "$work/build/"
        (
            cd "$work/build"
            "$AMRVAC_DIR/setup.pl" -d=2 -v=3
            make hdr
            make -j"$SLURM_NTASKS"
            install -m 755 amrvac "$exe"
        )
        sha256sum "$exe" | tee "$results/executable.sha256"
        for test in "${tests[@]}"; do benchmark "$test" 128 32 64; done
        ;;
    reference)
        benchmark "${tests[${SLURM_ARRAY_TASK_ID:?}]}" 2048 256 512
        ;;
    robust-orszag)
        AMRVAC_ROBUST=1 AMRVAC_RANKS=8 AMRVAC_SUFFIX=-pilot benchmark orszag_tang 256 64 128
        AMRVAC_ROBUST=1 benchmark orszag_tang 2048 256 512
        ;;
    *) printf 'Expected verify, reference or robust-orszag\n' >&2; exit 2 ;;
esac
