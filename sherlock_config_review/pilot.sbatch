#!/bin/bash -l
#SBATCH --job-name=mhd-preset
#SBATCH --time=04:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --mem=20G
#SBATCH --output=%x-%j.out
set -euo pipefail
unset SLURM_TRES_PER_TASK
base="$SCRATCH/mhd-moretests"
export SWEEP_BUNDLE="$base/sherlock_sweep" MHD_CODES="$SCRATCH/mhd-codes-sweep"
export MHD_RESULTS="$SCRATCH/mhd-preset-$SLURM_JOB_ID"
mkdir "$MHD_RESULTS"
cd "$SWEEP_BUNDLE"
source jobs/common.sh
prepare_environment
prepare_codes
load_modules "gcc/12.4.0 openmpi/4.1.6"
for m in gsl/2.7 hdf5/1.14.4 gmp/6.2.1; do module load "$m" || true; done
source "$HOME/.venvs/mhd-h5py/bin/activate"
export OMP_NUM_THREADS=1
cd "$MHD_RESULTS"
python3 -c 'import h5py,scipy,numpy'
sha256sum "$base"/sherlock_{arepo/arepo,gizmo/gizmo}_run.py
cp "$base/sherlock_gizmo/gizmo_run.py" .
cp "$base/sherlock_arepo/arepo_run.py" .
[[ $(cd "$MHD_CODES/gizmo" && git rev-parse --short=7 HEAD) == 519be7d ]]
export GIZMO_BUILD_ROOT="$MHD_RESULTS/build"
python3 "$SLURM_SUBMIT_DIR/prepare.py" "$base/sherlock_gizmo/build.sh"
if [[ -z "${PROMOTE_FROM:-}${RESUME_FROM:-}" ]]; then
    bash build.sh mfm 1.6666666666666667 2
fi
run_case() {
    local code=$1 method=$2 test=$3 n=$4 tag=$5 exe=$6
    local dest="$MHD_RESULTS/$tag/$test-$code-$method-run-N$n-s42"
    mkdir -p "$dest"
    echo "Starting $dest at $(date)"
    sha256sum "$exe" > "$dest/binary.sha256"
    python3 "${code}_run.py" "$code" "$method" "$SWEEP_BUNDLE/configs/$test.toml" "$n" "$dest/data" --exe "$exe" \
        --mpi "srun -n 4" --geometry plane --keep-native --repeats 1 --device "$(hostname)" --device-kind cpu || return $?
    python3 "$SLURM_SUBMIT_DIR/check.py" "$dest" "$tag"
}
gamma=1.6666666666666667
stock="$MHD_CODES/gizmo-build/mfm_g${gamma}_2d/GIZMO"
fixed="$GIZMO_BUILD_ROOT/mfm_g${gamma}_2d/GIZMO"
if [[ -n "${PROMOTE_FROM:-}" ]]; then
    old="$SCRATCH/mhd-preset-$PROMOTE_FROM"
    fixed="$old/build/mfm_g${gamma}_2d/GIZMO"
    tests=$(python3 "$SLURM_SUBMIT_DIR/promote.py" "$old")
    for t in $tests; do
        for tag in keepvz stock; do
            exe="$stock"
            if [[ $tag == keepvz ]]; then exe="$fixed"; fi
            run_case gizmo mfm "$t" 256 "$tag" "$exe"
        done
    done
    exit 0
fi
if [[ -n "${RESUME_FROM:-}" ]]; then
    old="$SCRATCH/mhd-preset-$RESUME_FROM"
    fixed="$old/build/mfm_g${gamma}_2d/GIZMO"
    if [[ $PART == waves ]]; then
        for t in alfven alfven_oblique field_loop; do
            run_case gizmo mfm "$t" 128 stock "$stock"
            run_case gizmo mfm "$t" 128 keepvz "$fixed"
        done
        tests=$(python3 "$SLURM_SUBMIT_DIR/promote.py" "$old" "$MHD_RESULTS")
        for t in $tests; do
            run_case gizmo mfm "$t" 256 keepvz "$fixed"
            run_case gizmo mfm "$t" 256 stock "$stock"
        done
        exit 0
    fi
    if [[ $PART == vortex ]]; then
        for c in 0.45 0.3; do
            AREPO_COURANT=$c run_case arepo moving orszag_tang 256 "c$c" "$MHD_CODES/arepo-build/moving_g${gamma}_2d/Arepo"
        done
        for ngb in 16 20; do
            GIZMO_NGB=$ngb run_case gizmo mfm orszag_tang 256 "ngb$ngb" "$stock"
        done
        exit 0
    fi
    [[ $PART == controls ]]
fi
for n in ${GRIDS:-64 128}; do
    if [[ -z "${RESUME_FROM:-}" ]]; then
    for t in alfven alfven_oblique field_loop; do
        run_case gizmo mfm "$t" "$n" stock "$stock"
        run_case gizmo mfm "$t" "$n" keepvz "$fixed"
    done
    fi
    for t in field_loop_novz orszag_tang; do
        if [[ -n "${RESUME_FROM:-}" && $t == field_loop_novz && $n == 64 ]]; then continue; fi
        for ngb in 20 16; do
            GIZMO_NGB=$ngb run_case gizmo mfm "$t" "$n" "ngb$ngb" "$stock"
        done
        for mesh in moving static; do
            if [[ $mesh == static && $t == field_loop_novz && $n == 128 ]]; then continue; fi
            for c in 0.3 0.45; do
                AREPO_COURANT=$c run_case arepo "$mesh" "$t" "$n" "c$c" "$MHD_CODES/arepo-build/${mesh}_g${gamma}_2d/Arepo"
            done
        done
    done
done
