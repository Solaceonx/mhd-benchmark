#!/bin/bash -l
#SBATCH --job-name=ale-toth
#SBATCH --partition=kipac,normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=02:30:00
#SBATCH --output=toth-%j.log
set -eo pipefail
here="$SLURM_SUBMIT_DIR"
export SWEEP_BUNDLE="$SCRATCH/mhd-moretests/sherlock_sweep"
export MHD_CODES="$SCRATCH/mhd-codes-moretests" OMP_NUM_THREADS=1 ABEL_SUB=8 ABEL_VISC=1
export MHD_RESULTS="$here/results"
cd "$SWEEP_BUNDLE"
source jobs/common.sh
prepare_environment
prepare_codes
load_modules "gcc/12.4.0 openmpi/4.1.6"
unset SLURM_TRES_PER_TASK ABEL_RESTORE ABEL_SAVE ABEL_STOP_AFTER ABEL_FINAL_STATE ABEL_CONSERVE
cd "$here"
root="$SCRATCH/mhd-codes-sweep/mhdale-yipihey"
src="$MHD_CODES/mhdale-build"
echo "b188cc570bc82b3adb2a9d1b4a1a8ab163bfbabb4cc957bac3c71619d7163232  $src/MHD" | sha256sum -c -
sha256sum -c inputs.sha256
mkdir build
cp -p "$src"/*.{cpp,hpp,o} "$src/makefile" build/
python3 patch.py build
python3 edges.py build
python3 velocity.py build
touch build/MHD.cpp build/testcase_Abel.cpp
make -C build -j 8 MFEM_INSTALL_DIR="$root/mfem-install" MHD
sha256sum build/MHD > built.sha256
bundle="$SCRATCH/mhd-moretests/sherlock_mhdale"
unset ABEL_IC_ORDER ABEL_ELEM_CELLS ABEL_POINT_VALUES ABEL_SHOCK_PROJECTION ABEL_POSITIVE_FIT
failed=0
for n in 64 128; do
  for label in stock control midpoint bilinear half bilinear_half constant bilinear_constant limited bilinear_limited;do
    work="$here/N$n/$label"
    mkdir -p "$work"
    cp "$bundle"/{mhdale_run.py,make_mesh.py,options.sh} "$work/"
    exe="$here/build/MHD"
    export ABEL_LIMIT_HEAT=0 ABEL_TOTH_V=0
    case "$label" in
      stock) exe="$src/MHD" ;;
      midpoint) export ABEL_TOTH_V=1 ;;
      bilinear*) export ABEL_TOTH_V=2 ;;
    esac
    case "$label" in
      *half)
        sed -i 's/-cfl 0.5 /-cfl 0.25 /' "$work/options.sh"
        sed -i 's/courant=0.5/courant=0.25/' "$work/mhdale_run.py" ;;
      *constant)
        sed -i 's/-ot 1 /-ot 0 /' "$work/options.sh"
        sed -i 's/energy and density degree 1/energy degree 0 and density degree 1/' "$work/mhdale_run.py" ;;
      *limited) export ABEL_LIMIT_HEAT=1 ;;
    esac
    echo "BEGIN $n $label velocity $ABEL_TOTH_V heat $ABEL_LIMIT_HEAT"
    if python3 "$work/mhdale_run.py" mhdale ale_l2 "$SWEEP_BUNDLE/configs/toth.toml" "$n" "$work/data"       --exe "$exe" --mpi "srun -n 8" --geometry plane --seed 42 --repeats 1 --device "$(hostname)" --device-kind cpu       && python3 "$here/check.py" "$n" "$label";then
       echo "Checked $label"
    else
       if [[ $label == stock || $label == control ]];then exit 1;fi
       failed=1
    fi
  done
done
exit "$failed"
