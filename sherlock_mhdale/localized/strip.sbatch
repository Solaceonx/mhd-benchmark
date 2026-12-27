#!/bin/bash -l
#SBATCH --job-name=ale-strip
#SBATCH --partition=kipac,normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=01:45:00
#SBATCH --output=strip-%j.log
set -eo pipefail
here="$SLURM_SUBMIT_DIR"
export SWEEP_BUNDLE="$SCRATCH/mhd-instability/sherlock_sweep"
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
sha256sum -c inputs.sha256
mkdir build
cp -p "$src"/*.{cpp,hpp,o} "$src/makefile" build/
python3 patch.py build
make -C build -j 8 MFEM_INSTALL_DIR="$root/mfem-install" MHD
sha256sum build/MHD > built.sha256
bundle="$SCRATCH/mhd-instability/sherlock_mhdale"
unset ABEL_IC_ORDER ABEL_ELEM_CELLS ABEL_POINT_VALUES ABEL_SHOCK_PROJECTION ABEL_POSITIVE_FIT
for label in control distortion interval20;do
    work="$here/$label"
    mkdir "$work"
    cp "$bundle"/{mhdale_run.py,make_mesh.py,options.sh} "$work/"
    case "$label" in
        distortion)
          sed -i 's/-fsr -fsri 10 /-no-fsr -mr 1.25 /' "$work/options.sh"
          sed -i 's/every 10 steps/on mesh distortion (ratio 1.25)/' "$work/mhdale_run.py"
          ;;
        interval20)
          sed -i 's/-fsri 10 /-fsri 20 /' "$work/options.sh"
          sed -i 's/every 10 steps/every 20 steps/' "$work/mhdale_run.py"
          ;;
    esac
    echo "BEGIN $label"
    python3 "$work/mhdale_run.py" mhdale ale_l2 "$SWEEP_BUNDLE/configs/kh_localized.toml" 64 "$work/data" \
      --exe "$here/build/MHD" --mpi "srun -n 8" --geometry plane --seed 42 --repeats 1 --device "$(hostname)" --device-kind cpu
    python3 "$here/check.py" "$label"
done
