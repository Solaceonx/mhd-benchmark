#!/bin/bash -l
#SBATCH --job-name=ale-rotor-degree
#SBATCH --partition=kipac,normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=02:30:00
#SBATCH --output=degree-%j.log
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
sha256sum -c inputs.sha256
mkdir build
cp -p "$src"/*.{cpp,hpp,o} "$src/makefile" build/
python3 patch.py build
python3 edges.py build
make -C build -j 8 MFEM_INSTALL_DIR="$root/mfem-install" MHD
sha256sum build/MHD > built.sha256
bundle="$SCRATCH/mhd-study/sherlock_mhdale"
unset ABEL_IC_ORDER ABEL_ELEM_CELLS ABEL_POINT_VALUES ABEL_SHOCK_PROJECTION ABEL_POSITIVE_FIT
failed=0
for n in 64 128; do
  for label in stock control adaptive energy2 limited;do
    if [[ $label == limited && ! -f $here/N$n/need_limiter ]];then continue;fi
    work="$here/N$n/$label"
    mkdir -p "$work"
    cp "$bundle"/{mhdale_run.py,make_mesh.py,options.sh} "$work/"
    variant=ale_l2_q4
    exe="$here/build/MHD"
    export ABEL_LIMIT_HEAT=0
    case "$label" in
      stock) exe="$src/MHD" ;;
      adaptive)
        sed -i 's/-fsr -fsri 10 /-no-fsr -mr 1.25 /' "$work/options.sh"
        sed -i 's/every 10 steps/on distortion (ratio 1.25)/' "$work/mhdale_run.py"
        ;;
      energy2)
        variant=ale_l2
        sed -i 's/-ot 1 /-ot 2 /' "$work/options.sh"
        sed -i 's/energy and density degree 1/energy degree 2 and density degree 1/' "$work/mhdale_run.py"
        ;;
      limited) export ABEL_LIMIT_HEAT=1 ;;
    esac
    echo "BEGIN $n $label $variant"
    if python3 "$work/mhdale_run.py" mhdale "$variant" "$SWEEP_BUNDLE/configs/rotor.toml" "$n" "$work/data" \
      --exe "$exe" --mpi "srun -n 8" --geometry plane --seed 42 --repeats 1 --device "$(hostname)" --device-kind cpu \
      && python3 "$here/degree.py" "$n" "$label";then
       echo "Checked $label"
    else
       if [[ $label == stock || $label == control ]];then exit 1;fi
       failed=1
    fi
  done
done
exit "$failed"
