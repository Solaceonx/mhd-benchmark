#!/bin/bash -l
#SBATCH --job-name=ale-wave-mass
#SBATCH --partition=kipac,normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=01:30:00
#SBATCH --output=native-%j.log
set -eo pipefail
here="$SLURM_SUBMIT_DIR"
cd "$here"
sha256sum -c inputs.sha256
export SWEEP_BUNDLE="$SCRATCH/mhd-moretests/sherlock_sweep" MHD_CODES="$SCRATCH/mhd-codes-moretests"
export MHD_RESULTS="$here" OMP_NUM_THREADS=1 ABEL_SUB=8
exe="$MHD_CODES/mhdale-build/MHD"
echo "b188cc570bc82b3adb2a9d1b4a1a8ab163bfbabb4cc957bac3c71619d7163232  $exe" | sha256sum -c -
cd "$SWEEP_BUNDLE"
source jobs/common.sh
prepare_environment
prepare_codes
load_modules "gcc/12.4.0 openmpi/4.1.6"
unset SLURM_TRES_PER_TASK ABEL_RESTORE ABEL_SAVE ABEL_STOP_AFTER ABEL_FINAL_STATE ABEL_IC_ORDER ABEL_ELEM_CELLS ABEL_POINT_VALUES ABEL_VISC
cd "$here"
src="$MHD_CODES/mhdale-build"
root="$SCRATCH/mhd-codes-sweep/mhdale-yipihey"
mkdir build
cp -p "$src"/*.{cpp,hpp,o} "$src/makefile" build/
python3 native.py prepare
touch build/MHD.cpp build/MHD_solver.cpp
make -C build -j 8 MFEM_INSTALL_DIR="$root/mfem-install" MHD
sha256sum build/MHD > built.sha256
export ABEL_WAVE_PRIOR="$SCRATCH/mhd-results-moretests/slow_wave-mhdale-ale_l2-run-N128-s42/data"
failed=0
for label in fixed2_off adaptive2_off adaptive2_on half sensor; do
    export ABEL_SHEAR_FLOOR=1
    if [[ $label == sensor ]];then export ABEL_SHEAR_FLOOR=0;fi
    echo "BEGIN $label"
    if python3 "$here/$label/mhdale_run.py" mhdale ale_l2 "$SWEEP_BUNDLE/configs/slow_wave.toml" 128 "$here/$label/data" \
        --exe "$here/build/MHD" --mpi "srun -n 8" --geometry plane --seed 42 --repeats 1 --device "$(hostname)" --device-kind cpu \
        && python3 native.py "$label"; then
        echo "CHECKED $label"
    else
        case "$label" in fixed2_off|adaptive2_off|adaptive2_on) exit 1;; esac
        failed=1
    fi
done
exit "$failed"
