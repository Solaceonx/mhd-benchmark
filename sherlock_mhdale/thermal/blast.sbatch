#!/bin/bash -l
#SBATCH --job-name=ale-thermal
#SBATCH --partition=kipac,normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=01:30:00
#SBATCH --output=thermal-%j.log
set -eo pipefail
here="$SLURM_SUBMIT_DIR"
export SWEEP_BUNDLE="$SCRATCH/mhd-study/sherlock_sweep"
export MHD_CODES="$SCRATCH/mhd-codes-sweep" OMP_NUM_THREADS=1 ABEL_SUB=8 ABEL_VISC=1
export MHD_RESULTS="$here/results"
cd "$SWEEP_BUNDLE"
source jobs/common.sh
prepare_environment
prepare_codes
load_modules "gcc/12.4.0 openmpi/4.1.6"
unset SLURM_TRES_PER_TASK ABEL_RESTORE ABEL_SAVE ABEL_STOP_AFTER ABEL_FINAL_STATE ABEL_CONSERVE
cd "$here"
root="$MHD_CODES/mhdale-yipihey"
src="$root/build-abel-l2"
echo "4cccaf92fe71751cf0d770ebca73d58979724c05d566d795321b2256dbe4b39c  $src/MHD" | sha256sum -c -
mkdir build
cp -p "$src"/*.{cpp,hpp,o} "$src/makefile" build/
python3 patch.py build
make -C build -j 8 MFEM_INSTALL_DIR="$root/mfem-install" MHD
sha256sum build/MHD > built.sha256
bundle="$SCRATCH/mhd-study/sherlock_mhdale"
# Identical checkpoints in physical time, plus native checks after each step and transfer.
failed=0
for label in stock half_cfl piecewise_constant limited limited_half_cfl limited_distortion; do
    work="$here/$label"
    mkdir "$work"
    cp "$bundle"/{mhdale_run.py,make_mesh.py,options.sh} "$work/"
    export ABEL_LIMIT_HEAT=0
    if [[ $label == limited* ]]; then export ABEL_LIMIT_HEAT=1; fi
    if [[ $label == *half_cfl ]]; then
        sed -i 's/-cfl 0.5 /-cfl 0.25 /' "$work/options.sh"
        sed -i 's/courant=0.5/courant=0.25/' "$work/mhdale_run.py"
    fi
    if [[ $label == piecewise_constant ]]; then
        sed -i 's/-ot 1 /-ot 0 /' "$work/options.sh"
        sed -i 's/energy and density degree 1/energy degree 0 and density degree 1/' "$work/mhdale_run.py"
    fi
    if [[ $label == limited_distortion ]]; then
        sed -i 's/-fsr -fsri 10 /-no-fsr -mr 1.25 /' "$work/options.sh"
        sed -i 's/every 10 steps/on distortion (ratio 1.25)/' "$work/mhdale_run.py"
    fi
    out="$MHD_RESULTS/$label/blast_2d_b50-mhdale-ale_l2-run-N64-s42/data"
    mkdir -p "$(dirname "$out")"
    echo "BEGIN $label limiter $ABEL_LIMIT_HEAT"
    if ! python3 "$work/mhdale_run.py" mhdale ale_l2 "$SWEEP_BUNDLE/configs/blast_2d_b50.toml" 64 "$out" \
      --exe "$here/build/MHD" --mpi "srun -n 8" --geometry plane --seed 42 --repeats 1 --resume --device "$(hostname)" --device-kind cpu; then
        echo "Driver failed for $label"
        failed=1
    fi
done
python3 analyze.py
exit "$failed"
