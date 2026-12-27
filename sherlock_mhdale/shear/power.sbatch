#!/bin/bash -l
#SBATCH --job-name=ale-power
#SBATCH --partition=kipac,normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=03:30:00
#SBATCH --output=power-%j.log
set -eo pipefail
here="$SLURM_SUBMIT_DIR"
export SWEEP_BUNDLE="$SCRATCH/mhd-study/sherlock_sweep"
export MHD_CODES="$SCRATCH/mhd-codes-sweep" OMP_NUM_THREADS=1 ABEL_SUB=8 ABEL_VISC=1
export MHD_RESULTS="$here"
cd "$SWEEP_BUNDLE"
source jobs/common.sh
prepare_environment
prepare_codes
load_modules "gcc/12.4.0 openmpi/4.1.6"
unset SLURM_TRES_PER_TASK ABEL_RESTORE ABEL_SAVE ABEL_STOP_AFTER ABEL_FINAL_STATE ABEL_POINT_VALUES ABEL_IC_ORDER ABEL_ELEM_CELLS
cd "$here"
sha256sum -c inputs.sha256
root="$MHD_CODES/mhdale-yipihey"
src="$root/build-abel-l2"
echo "4cccaf92fe71751cf0d770ebca73d58979724c05d566d795321b2256dbe4b39c  $src/MHD" | sha256sum -c -
mkdir build
cp -p "$src"/*.{cpp,hpp,o} "$src/makefile" build/
python3 power.py build
make -C build -j 8 MFEM_INSTALL_DIR="$root/mfem-install" MHD
sha256sum build/MHD > built.sha256
export ABEL_SHEAR_FLOOR=0
failed=0
for test in kh_uniform orszag_tang;do
    n=64
    if [[ $test == orszag_tang ]];then n=128;fi
    for power in 1 2 4;do
        export ABEL_SENSOR_POWER="$power"
        out="$here/$test/power-$power/$test-mhdale-ale_l2-run-N$n-s42/data"
        mkdir -p "$(dirname "$out")"
        echo "BEGIN $test $power"
        if python3 "$SCRATCH/mhd-study/sherlock_mhdale/mhdale_run.py" mhdale ale_l2 "$SWEEP_BUNDLE/configs/$test.toml" "$n" "$out" \
          --exe "$here/build/MHD" --mpi "srun -n 8" --geometry plane --seed 42 --repeats 1 --device "$(hostname)" --device-kind cpu \
          && python3 power.py "$test" "$power";then
            echo "CHECKED $test $power"
        else
            failed=1
            if [[ $power == 1 ]];then break;fi
        fi
    done
done
exit "$failed"
