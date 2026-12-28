#!/bin/bash -l
#SBATCH --job-name=ale-toth256
#SBATCH --partition=kipac,normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=03:00:00
#SBATCH --output=budget-%j.log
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
sha256sum -c inputs.sha256
prior="$SCRATCH/mhd-ale-toth-conserve"
(cd "$prior" && sha256sum -c inputs.sha256 && sha256sum -c built.sha256)
# Stage scripts/ale_toth_initial.py alongside fine.py and include it in inputs.sha256.
# The older conservation bundle lacks the nodal velocity helper.
test -f "$here/ale_toth_initial.py"
python3 -c 'from fine import nodal; assert nodal(256, "stock").shape == (128, 3, 3)'
unset ABEL_IC_ORDER ABEL_ELEM_CELLS ABEL_POINT_VALUES ABEL_SHOCK_PROJECTION ABEL_POSITIVE_FIT
export ABEL_LIMIT_HEAT=1 ABEL_TOTH_V=2 ABEL_TOTH_HEAT=1 ABEL_CONSERVE=1
failed=0
for order in 1 0;do
  label=bilinear_balanced_limited_conserve
  if [[ $order == 0 ]];then label=bilinear_balanced_constant_limited_conserve;fi
  for schedule in control distortion;do
    work="$here/e$order-$schedule"
    mkdir "$work"
    cp "$prior/N128/$label"/{mhdale_run.py,options.sh,make_mesh.py} "$work/"
    if [[ $schedule == distortion ]];then
        sed -i 's/-fsr -fsri 10 /-no-fsr -mr 1.25 /' "$work/options.sh"
        sed -i 's/every 10 steps/on distortion (ratio 1.25)/' "$work/mhdale_run.py"
    fi
    if python3 "$work/mhdale_run.py" mhdale ale_l2 "$SWEEP_BUNDLE/configs/toth.toml" 256 "$work/data" \
      --exe "$prior/build/MHD" --mpi "srun -n 8" --geometry plane --seed 42 --repeats 1 --device "$(hostname)" --device-kind cpu --keep-native \
      && python3 fine.py "$order" "$schedule";then
      echo "CHECKED $order $schedule"
    else
      failed=1
    fi
  done
done
exit "$failed"
