#!/bin/bash -l
#SBATCH --job-name=ale-rotor-heat
#SBATCH --partition=kipac,normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=01:45:00
#SBATCH --output=rotor-%j.log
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
make -C build -j 8 MFEM_INSTALL_DIR="$root/mfem-install" MHD
sha256sum build/MHD > built.sha256
bundle="$SCRATCH/mhd-study/sherlock_mhdale"
failed=0
for n in 64 128; do
  for label in stock control transfer both constant; do
    work="$here/N$n/$label"
    mkdir -p "$work"
    cp "$bundle"/{mhdale_run.py,make_mesh.py,options.sh} "$work/"
    export ABEL_LIMIT_HEAT=0
    exe="$here/build/MHD"
    case "$label" in
      stock) exe="$src/MHD" ;;
      transfer) export ABEL_LIMIT_HEAT=2 ;;
      both) export ABEL_LIMIT_HEAT=1 ;;
      constant)
        sed -i 's/-ot 1 /-ot 0 /' "$work/options.sh"
        sed -i 's/energy and density degree 1/energy degree 0 and density degree 1/' "$work/mhdale_run.py"
        ;;
    esac
    out="$work/rotor-mhdale-ale_l2-run-N$n-s42/data"
    mkdir "$(dirname "$out")"
    echo "BEGIN $n $label limiter $ABEL_LIMIT_HEAT"
    if python3 "$work/mhdale_run.py" mhdale ale_l2 "$SWEEP_BUNDLE/configs/rotor.toml" "$n" "$out" \
      --exe "$exe" --mpi "srun -n 8" --geometry plane --seed 42 --repeats 1 --device "$(hostname)" --device-kind cpu \
      && { [[ $label == stock ]] || python3 "$here/rotor.py" "$n" "$label"; };then
      echo "Recorded $label"
    else
      if [[ $label == control || $label == stock ]];then exit 1;fi
      failed=1
    fi
  done
done
exit "$failed"
